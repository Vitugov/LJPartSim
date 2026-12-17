#pragma once

#include "domain_slot_layout.h"
#include "core/igw_config.h"
#include "page_io.h"
#include "gcore/math_utils.h"
#include "gcore/cuda_utils.h"
#include "gcore/log_macro.h"
#include <cstring>
#include <cassert>
#include <string>


namespace igw::storage
{
	namespace cuda_utils = ::gcore::cuda_utils;
	using gcore::floor_div;
	using gcore::floor_mod;

	// Page lifecycle (single-writer: every transition happens on the owner thread).
	//   Loading:     just created by add_domains; slots/content arrive via the load
	//                thread (disk restore or template init). -> Resident after join.
	//   Resident:    in SpatialPageManager::pages, GPU content live.
	//   PendingEvict: collected for eviction (pending batch), save not launched yet.
	//   Saving:      the save thread is writing this page's .spp file.
	// PendingEvict/Saving -> Resident is the evict/re-add resurrection path.
	// Destruction is legal from Saving (finish_saving_batch) and PendingEvict
	// (sync() cold flush).
	enum class PageState : uint8_t { Loading, Resident, PendingEvict, Saving };

	inline const char* to_string(PageState s) {
		switch (s) {
		case PageState::Loading:      return "Loading";
		case PageState::Resident:     return "Resident";
		case PageState::PendingEvict: return "PendingEvict";
		case PageState::Saving:       return "Saving";
		}
		return "?";
	}

	// Spatial page — a contiguous GPU block for storing the domains of a single region.
	// Append-only: slots are filled sequentially, deletion is not supported.
	// A self-contained unit: knows its region, accepts world coordinates (int2).
	class SpatialPage {
	private:
		static constexpr int CAPACITY = config::PAGE_CAPACITY;
		static constexpr int REGION_SIZE = config::REGION_SIZE;

		void* d_memory;
		DomainSlotLayout layout;
		int2 region;  // coordinate of the region this page belongs to
		int count;
		PageState m_state = PageState::Loading;   // lifecycle (owner-thread only)
		int slot_indices[CAPACITY];  // local_index → slot_number, -1 = empty

		static bool transition_allowed(PageState from, PageState to) {
			switch (from) {
			case PageState::Loading:      return to == PageState::Resident;
			case PageState::Resident:     return to == PageState::PendingEvict;
			case PageState::PendingEvict: return to == PageState::Saving || to == PageState::Resident;
			case PageState::Saving:       return to == PageState::Resident;
			}
			return false;
		}

		// Check whether a world position belongs to this page's region
		bool belongs_to_region(int2 world_pos) const {
			return floor_div(world_pos.x, REGION_SIZE) == region.x
				&& floor_div(world_pos.y, REGION_SIZE) == region.y;
		}

		int world_to_local_index(int2 world_pos) const {
			assert(belongs_to_region(world_pos) && "world_pos does not belong to this page's region");
			int lx = floor_mod(world_pos.x, REGION_SIZE);
			int ly = floor_mod(world_pos.y, REGION_SIZE);
			return ly * REGION_SIZE + lx;
		}

	public:
		SpatialPage(DomainSlotLayout slot_layout, int2 region_coord, cudaStream_t stream)
			: d_memory(nullptr)
			, layout(slot_layout)
			, region(region_coord)
			, count(0)
		{
			std::memset(slot_indices, -1, sizeof(slot_indices));
			const size_t total_bytes = static_cast<size_t>(CAPACITY) * layout.slot_size();
			cuda_utils::allocAndInitRawAsync(&d_memory, total_bytes, stream);
		}

		~SpatialPage() {
			free_gpu_memory();
		}

		// Lifecycle. transition() is the ONLY mutation point: an edge outside the
		// table means the residency bookkeeping is inconsistent — shout (always)
		// and assert (debug), then apply anyway (degraded mode beats a stale state).
		PageState state() const { return m_state; }
		void transition(PageState next) {
			if (!transition_allowed(m_state, next)) {
				LOG_ERROR("SpatialPage(" + std::to_string(region.x) + "," + std::to_string(region.y) +
						  "): illegal state transition " + std::string(to_string(m_state)) +
						  " -> " + std::string(to_string(next)));
				assert(false && "SpatialPage: illegal state transition");
			}
			m_state = next;
		}

		// Check whether a domain exists at a world position
		bool has_domain(int2 world_pos) const {
			return slot_indices[world_to_local_index(world_pos)] != -1;
		}

		// Allocate a slot at a world position (append)
		DomainSlot allocate_slot(int2 world_pos) {
			int local_index = world_to_local_index(world_pos);
			slot_indices[local_index] = count;
			char* slot_base = static_cast<char*>(d_memory) + static_cast<size_t>(count) * layout.slot_size();
			count++;
			return layout.resolve(slot_base);
		}

		// Get a slot by world position (for an existing domain)
		DomainSlot resolve_slot(int2 world_pos) const {
			int slot_num = slot_indices[world_to_local_index(world_pos)];
			char* slot_base = static_cast<char*>(d_memory) + static_cast<size_t>(slot_num) * layout.slot_size();
			return layout.resolve(slot_base);
		}

		int get_count() const { return count; }
		int2 get_region() const { return region; }
		static constexpr int get_capacity() { return CAPACITY; }

		// Accessors for serialization (save)
		const void* gpu_data() const { return d_memory; }
		const int* get_slot_indices() const { return slot_indices; }
		DomainSlotLayout get_layout() const { return layout; }
		size_t gpu_data_bytes() const { return static_cast<size_t>(count) * layout.slot_size(); }

		// Collect the page metadata for serialization
		spp::SppPageMetadata collect_metadata(int world_index) const {
			spp::SppPageMetadata m;
			m.world_index = world_index;
			m.domain_block_size = layout.domain_block_size;
			m.domain_count = layout.domain_count();
			m.content_version = layout.content_version;
			m.region_x = region.x;
			m.region_y = region.y;
			m.count = count;
			std::memcpy(m.slot_indices, slot_indices, sizeof(m.slot_indices));
			m.gpu_bytes = gpu_data_bytes();
			return m;
		}

		// Restore CPU metadata (sync, instant).
		// After the call: count and slot_indices are correct, allocate_slot / has_domain can be called.
		void restore_metadata(int restored_count, const int* restored_slot_indices)
		{
			count = restored_count;
			std::memcpy(slot_indices, restored_slot_indices, sizeof(slot_indices));
		}

		// Restore GPU data (async, submit H2D to the stream).
		// Call after restore_metadata.
		void restore_gpu_data(const void* host_src, size_t bytes, cudaStream_t stream)
		{
			cuda_utils::copyHostToDeviceAsync(d_memory, host_src, bytes, stream);
		}

		void free_gpu_memory() {
			// Via cuda_utils so the device-memory ledger sees the free.
			cuda_utils::freeCudaPointer(&d_memory);
		}

		// Copying and moving are forbidden (stored via unique_ptr)
		SpatialPage(const SpatialPage&) = delete;
		SpatialPage& operator=(const SpatialPage&) = delete;
		SpatialPage(SpatialPage&&) = delete;
		SpatialPage& operator=(SpatialPage&&) = delete;
	};
}
