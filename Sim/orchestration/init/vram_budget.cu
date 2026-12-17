#include "orchestration/init/vram_budget.h"

#include "data_set/structures/workspace_layout.h"
#include "data_set/structures/content_layout.h"
#include "visual/snapshot/snapshot.h"
#include "visual/snapshot/snapshot_buffer.h"
#include "core/igw_config.h"
#include "storage/domain_slot_layout.h"
#include "gcore/device_memory_ledger.h"
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"

#include <atomic>
#include <cmath>
#include <cstdio>
#include <stdexcept>


namespace particle_craft::orchestration::vram
{
	namespace
	{
		std::atomic<uint64_t> g_budget_bytes{ 0 };

		// Allowance for everything the explicit lines do not name: lookup
		// tables, GPU log, mech / zones registries, spawn staging (fixed), and
		// the capacity-sized small tables (tools accumulators and mirrors,
		// neighbors, active-table sync block, tracked table). Deliberately
		// generous; the `vrambudget` test holds the real number under it.
		// Measured 2026-12-08 (bond-free world): ~12 MB fixed, well under 1 KB per slot.
		constexpr uint64_t MISC_FIXED_BYTES = 32ull * 1024 * 1024;
		constexpr uint64_t MISC_PER_SLOT_LAYER_BYTES = 2ull * 1024;

		// The upper end of the capacity search (far above any real setting).
		constexpr int CAPACITY_SEARCH_MAX = 1 << 20;

		double gb(const uint64_t bytes) {
			return static_cast<double>(bytes) / (1024.0 * 1024.0 * 1024.0);
		}

		// Pages one axis can touch: `span` consecutive domains at the worst
		// offset inside a region (the span starts on a region's last domain).
		int pages_along(const int span) {
			const int region = igw::config::REGION_SIZE;
			return (span + region - 2) / region + 1;
		}

		// Worst-case resident pages for a w x h active rect (prefetch ring included).
		int pages_for_rect(const int w, const int h) {
			const int ring = 2 * PAGE_PREFETCH_MARGIN;
			return pages_along(w + ring) * pages_along(h + ring);
		}

		// Worst case over the two compact shapes of `capacity` domains: a
		// square and a 2:1 rect. Both dimension pairs are monotone in capacity,
		// so the result is too (the capacity search relies on it).
		int pages_worst_compact(const int capacity) {
			if (capacity <= 0) {
				return 0;
			}
			const int side = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(capacity))));
			const int wide = static_cast<int>(std::ceil(std::sqrt(2.0 * static_cast<double>(capacity))));
			const int narrow = (wide + 1) / 2;
			const int square = pages_for_rect(side, side);
			const int rect = pages_for_rect(wide, narrow);
			return square > rect ? square : rect;
		}

		Estimate with_capacity(SimSettings settings, const int capacity,
		                       const SimVisualSettings* visual, const int bond_buffer_size) {
			settings.generalSettings.activeDomainsMaxCount = capacity;
			return estimate(settings, visual, bond_buffer_size);
		}

		// Largest capacity whose `cost` fits `limit` (cost monotone in capacity).
		template <typename Cost>
		int search_capacity(const uint64_t limit, Cost cost) {
			if (cost(1) > limit) {
				return 0;
			}
			int lo = 1, hi = CAPACITY_SEARCH_MAX;
			while (lo < hi) {
				const int mid = lo + (hi - lo + 1) / 2;
				if (cost(mid) <= limit) {
					lo = mid;
				}
				else {
					hi = mid - 1;
				}
			}
			return lo;
		}

		void device_memory(uint64_t& free_bytes, uint64_t& total_bytes) {
			size_t free_b = 0, total_b = 0;
			CHECK_CUDA_ERROR(cudaMemGetInfo(&free_b, &total_b));
			free_bytes = free_b;
			total_bytes = total_b;
		}
	}

	Estimate estimate(const SimSettings& settings,
	                  const SimVisualSettings* visual, const int bond_buffer_size)
	{
		const auto& general = settings.generalSettings;
		const auto& physics = settings.physicsSettings;
		const bool two_layers = general.simulateTwoLayers != 0;
		const bool gravity = physics.intermolecularGravity.enabled != 0;
		const bool coulomb = physics.coulomb.enabled != 0;
		const bool bond = physics.bond.enabled != 0;

		Estimate e;
		e.capacity = general.activeDomainsMaxCount > 0 ? general.activeDomainsMaxCount : 0;
		e.layers = two_layers ? 2 : 1;
		const uint64_t slots = static_cast<uint64_t>(e.capacity);
		const uint64_t layers = static_cast<uint64_t>(e.layers);

		// Per-slot workspace: [capacity x stride] per layer (igw DomainWorkingSet).
		const auto workspace = data_set::compute_workspace_layout(gravity, coulomb, bond);
		e.aux_bytes = slots * workspace.stride * layers;

		// Content: whole pages, one slot = [back? | front | offsets], aligned.
		const auto content = data_set::compute_content_layout(bond);
		igw::storage::DomainSlotLayout slot_layout{};
		slot_layout.domain_block_size = content.block_size;
		slot_layout.has_back = two_layers;
		e.page_bytes = static_cast<uint64_t>(igw::config::PAGE_CAPACITY) * slot_layout.slot_size();
		e.pages_worst = pages_worst_compact(e.capacity);
		e.content_bytes = static_cast<uint64_t>(e.pages_worst) * e.page_bytes;
		// The evicted batch lingers until the next eviction is launched: after a
		// camera jump that is a whole previous set of pages (see the header).
		e.eviction_bytes = e.content_bytes;

		// Field grids (FieldsController): dense capacity x K^2 cells per layer
		// + the quarter-block far tier (gravity). Coulomb is counted whenever
		// enabled (the catalog-has-charges condition is unknown here).
		if (gravity || coulomb) {
			const int k = physics.fields.cellsPerDomainAxis > 0 ? physics.fields.cellsPerDomainAxis : 0;
			const uint64_t cells = slots * static_cast<uint64_t>(k) * static_cast<uint64_t>(k);
			constexpr uint64_t CELL_BYTES = sizeof(float) + sizeof(float2) + sizeof(float);    // source + E + phi
			constexpr uint64_t FAR_BYTES = 4 * (sizeof(float4) + sizeof(float2) + sizeof(float));
			uint64_t per_layer = 0;
			if (gravity) {
				per_layer += cells * CELL_BYTES + slots * FAR_BYTES;
			}
			if (coulomb) {
				per_layer += cells * CELL_BYTES;
			}
			e.fields_bytes = per_layer * layers;
		}

		e.misc_bytes = MISC_FIXED_BYTES + slots * layers * MISC_PER_SLOT_LAYER_BYTES;

		// Snapshot stack (SnapshotBuffer): BUFFER_SLOTS x layers x
		// [count + prefix + domains] over the viewed capacity, plus the bond
		// segment arrays in a bond world with a bond buffer declared.
		if (visual != nullptr) {
			const uint64_t viewed = visual->viewedDomainsMaxCount > 0
				? static_cast<uint64_t>(visual->viewedDomainsMaxCount) : 0;
			const uint64_t slots_x_layers =
				static_cast<uint64_t>(visual::SnapshotBuffer::BUFFER_SLOTS) * layers;
			uint64_t per_slot = viewed * (2 * sizeof(int) + sizeof(visual::DomainVisualSnapshot)) + sizeof(int);
			if (bond && bond_buffer_size > 0) {
				per_slot += viewed * 3 * sizeof(int) + sizeof(int)
					+ static_cast<uint64_t>(bond_buffer_size) * sizeof(visual::BondVisualSegment);
			}
			e.visual_bytes = slots_x_layers * per_slot;
		}

		return e;
	}

	int max_active_domains(const SimSettings& settings,
	                       const SimVisualSettings* visual, const int bond_buffer_size,
	                       const uint64_t limit_bytes)
	{
		return search_capacity(limit_bytes, [&](const int capacity) {
			return with_capacity(settings, capacity, visual, bond_buffer_size).total();
		});
	}

	void set_budget(const uint64_t bytes) {
		g_budget_bytes.store(bytes, std::memory_order_relaxed);
	}

	uint64_t budget() {
		return g_budget_bytes.load(std::memory_order_relaxed);
	}

	std::string describe(const Estimate& e)
	{
		char buf[512];
		std::snprintf(buf, sizeof(buf),
			"activeDomainsMaxCount=%d x layers=%d: %.2f GB = slot workspace %.2f "
			"+ content %.2f (worst case %d pages x %.1f MB, allocated on demand) "
			"+ eviction overlap %.2f + fields %.2f + misc %.2f + visual %.2f",
			e.capacity, e.layers, gb(e.total()), gb(e.aux_bytes),
			gb(e.content_bytes), e.pages_worst,
			static_cast<double>(e.page_bytes) / (1024.0 * 1024.0),
			gb(e.eviction_bytes), gb(e.fields_bytes), gb(e.misc_bytes), gb(e.visual_bytes));
		return buf;
	}

	void require_init_fits(const SimSettings& settings)
	{
		const Estimate e = estimate(settings, nullptr, 0);
		uint64_t free_bytes = 0, total_bytes = 0;
		device_memory(free_bytes, total_bytes);
		const uint64_t held = gcore::device_ledger::totals().current;
		const uint64_t limit = budget();

		LOG_MESSAGE("[vram-budget] estimate: {}", describe(e));
		LOG_MESSAGE("[vram-budget] device: {:.2f} GB free of {:.2f} GB; library holds {:.2f} GB; budget {}",
			gb(free_bytes), gb(total_bytes), gb(held),
			limit != 0 ? (std::to_string(gb(limit)) + " GB") : std::string("not set"));

		if (limit != 0 && e.total() > limit) {
			const int fits = max_active_domains(settings, nullptr, 0, limit);
			char buf[256];
			std::snprintf(buf, sizeof(buf),
				": exceeds the VRAM budget of %.2f GB. Largest activeDomainsMaxCount that fits: %d.",
				gb(limit), fits);
			throw std::runtime_error("SimAPI_Initialize refused: " + describe(e) + buf);
		}

		// The preallocated part is a certainty: it must fit the free memory now.
		const uint64_t prealloc_limit =
			free_bytes > FREE_MEMORY_SAFETY_BYTES ? free_bytes - FREE_MEMORY_SAFETY_BYTES : 0;
		if (e.preallocated() > prealloc_limit) {
			const int fits = search_capacity(prealloc_limit, [&](const int capacity) {
				return with_capacity(settings, capacity, nullptr, 0).preallocated();
			});
			char buf[320];
			std::snprintf(buf, sizeof(buf),
				": the %.2f GB preallocated at init do not fit the device: %.2f GB free of %.2f GB "
				"(%.2f GB kept as headroom). Largest activeDomainsMaxCount that fits: %d.",
				gb(e.preallocated()), gb(free_bytes), gb(total_bytes),
				gb(FREE_MEMORY_SAFETY_BYTES), fits);
			throw std::runtime_error("SimAPI_Initialize refused: " + describe(e) + buf);
		}

		// The content is allocated on demand — a worst case past the free
		// memory is a potential, not a certainty: warn, do not refuse.
		if (e.total() > prealloc_limit) {
			LOG_WARNING("[vram-budget] the worst-case demand ({:.2f} GB) exceeds the free device "
				"memory ({:.2f} GB): a fully used active area WILL be demoted to system RAM and "
				"kernels will degrade by orders of magnitude. Reduce activeDomainsMaxCount "
				"(fits entirely: {}) or set a VRAM budget (SimAPI_SetVramBudget).",
				gb(e.total()), gb(free_bytes),
				max_active_domains(settings, nullptr, 0, prealloc_limit));
		}
	}

	void require_visual_fits(const SimSettings& settings,
	                         const SimVisualSettings& visual, const int bond_buffer_size)
	{
		const Estimate e = estimate(settings, &visual, bond_buffer_size);
		uint64_t free_bytes = 0, total_bytes = 0;
		device_memory(free_bytes, total_bytes);
		const uint64_t held = gcore::device_ledger::totals().current;
		const uint64_t limit = budget();

		LOG_MESSAGE("[vram-budget] graphics step: {}", describe(e));
		LOG_MESSAGE("[vram-budget] device: {:.2f} GB free of {:.2f} GB; library holds {:.2f} GB",
			gb(free_bytes), gb(total_bytes), gb(held));

		if (limit != 0 && e.total() > limit) {
			const int fits = max_active_domains(settings, &visual, bond_buffer_size, limit);
			char buf[320];
			std::snprintf(buf, sizeof(buf),
				": with the snapshot stack (viewedDomainsMaxCount=%d) it exceeds the VRAM budget "
				"of %.2f GB. Largest activeDomainsMaxCount that fits: %d.",
				visual.viewedDomainsMaxCount, gb(limit), fits);
			throw std::runtime_error("SimAPI_RegisterUnityRender refused: " + describe(e) + buf);
		}

		const uint64_t prealloc_limit =
			free_bytes > FREE_MEMORY_SAFETY_BYTES ? free_bytes - FREE_MEMORY_SAFETY_BYTES : 0;
		if (e.visual_bytes > prealloc_limit) {
			char buf[320];
			std::snprintf(buf, sizeof(buf),
				": the %.2f GB snapshot stack (viewedDomainsMaxCount=%d) does not fit the device: "
				"%.2f GB free of %.2f GB (%.2f GB kept as headroom). Reduce viewedDomainsMaxCount.",
				gb(e.visual_bytes), visual.viewedDomainsMaxCount,
				gb(free_bytes), gb(total_bytes), gb(FREE_MEMORY_SAFETY_BYTES));
			throw std::runtime_error("SimAPI_RegisterUnityRender refused: " + describe(e) + buf);
		}

		// What is still to be allocated at worst: the full estimate minus what
		// the library already holds.
		const uint64_t remaining = e.total() > held ? e.total() - held : 0;
		if (remaining > prealloc_limit) {
			LOG_WARNING("[vram-budget] the worst-case demand still to come ({:.2f} GB) exceeds the "
				"free device memory ({:.2f} GB): a fully used active area WILL be demoted to "
				"system RAM. Reduce activeDomainsMaxCount / viewedDomainsMaxCount or set a VRAM "
				"budget (SimAPI_SetVramBudget).",
				gb(remaining), gb(free_bytes));
		}
	}
}
