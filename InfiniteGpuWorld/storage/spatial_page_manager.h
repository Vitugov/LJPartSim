#pragma once

#include "spatial_page.h"
#include "page_io.h"
#include "async_page_transfer.h"
#include "core/domain_grid_rect.h"
#include "domain_initializer.h"
#include "domain_content_provider.h"
#include "active/domains_update_calculator.h"
#include "core/igw_config.h"
#include "gcore/math_utils.h"
#include "gcore/int2_hash.h"
#include "gcore/log_macro.h"
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <memory>
#include <mutex>


namespace igw::storage
{
	using DomainsUpdateSet = active::DomainsUpdateSet;
	using gcore::Int2Hash;
	using gcore::Int2Equal;

	// Spatial page manager (per world).
	// A self-contained unit: GPU memory + domain initialization + activity tracking.
	// File I/O and GPU copies are delegated to PageIO.
	// Heavy operations (file I/O, GPU ops) run in background threads.
	class SpatialPageManager {
	private:
		static constexpr int REGION_SIZE = config::REGION_SIZE;

		// Pages in the GPU (source of truth for "what is in video memory")
		std::unordered_map<int2, std::unique_ptr<SpatialPage>, Int2Hash, Int2Equal> pages;

		// Pages evicted to disk
		std::unordered_set<int2, Int2Hash, Int2Equal> cached_on_disk;

		DomainSlotLayout layout;
		DomainInitializer domain_initializer;
		// Content provider: template fill at init + the per-domain generation
		// hook on the load thread. Alive for the world's lifetime.
		std::unique_ptr<DomainContentProvider> m_provider;
		int m_world_index = 0;

		// Page I/O pipeline (non-owning, shared across the whole simulation)
		PageIO* m_page_io = nullptr;

		// Thread/stream/event plumbing (load+save threads, both streams, the D3
		// load-completion flag+event protocol). This class keeps the residency
		// table, the eviction policy and the FSM; the jobs it hands to the
		// transfer carry the domain logic (disk restore, slot allocation, init
		// kernels, batch writes).
		AsyncPageTransfer m_transfer;

		// D3 eviction protocol (swap -> evict(save) -> free):
		// collected batch (not yet saved) + the batch currently being saved.
		// remove_domains only COLLECTS; the controller launches the save AFTER the
		// swap that removed the domains (launch_eviction_save), and the previous
		// batch's pages are freed once its save thread is joined.
		std::vector<std::unique_ptr<SpatialPage>> m_pending_pages;
		std::vector<PageSaveRequest>              m_pending_requests;
		std::vector<std::unique_ptr<SpatialPage>> m_saving_pages;

		// Pin counts per region: one pin per active domain position (+ one per
		// constant-active mark). A region with pin_count > 0 is never collected
		// for eviction — this is THE eviction-protection invariant.
		std::unordered_map<int2, int, Int2Hash, Int2Equal> m_pin_counts;

		// Pages created by the current add_domains, Loading until the load thread
		// is joined (owner thread only; the load thread never touches this list).
		std::vector<SpatialPage*> m_loading_pages;

		// M2: regions whose eviction save failed with NO usable .spp left behind.
		// Filled by the save thread (PageIO::save_pages result), drained by the
		// owner at join points — a region still marked cached_on_disk with no
		// file would silently regenerate from the template on its next load.
		std::mutex m_failed_save_mutex;
		std::vector<int2> m_failed_save_regions;

		static int2 position_to_region(int2 pos) {
			return make_int2(floor_div(pos.x, REGION_SIZE), floor_div(pos.y, REGION_SIZE));
		}

		// The only mutation points of m_pin_counts.
		void pin(int2 region) { m_pin_counts[region]++; }
		void unpin(int2 region);

		// Owner-side completion of a joined load: Loading -> Resident.
		void finish_loading_pages() {
			for (SpatialPage* page : m_loading_pages) {
				page->transition(PageState::Resident);
			}
			m_loading_pages.clear();
		}

		// Collect pages for eviction into the pending batch: count == 0 AND NOT in
		// active_pages. The save is launched later (launch_eviction_save).
		void collect_eviction_requests(const GridRect& active_pages);

		// Join the running save thread (if any) and free its batch's pages.
		void finish_saving_batch();

		// Is the region backed by a live page object (resident, loading batch,
		// pending batch or saving batch)?
		bool has_live_page(int2 region) const;

		// Owner-side drain of m_failed_save_regions (call after the save thread
		// is joined): unmark cached_on_disk unless a live page supersedes the
		// failed file (a newer eviction will rewrite it).
		void drain_failed_saves();

		// Evict/re-add race guard: reclaim a just-evicted page whose unique_ptr is
		// still alive in the pending or saving batch (i.e. its .spp file may not be
		// written yet). Returns the page with GPU content intact, or nullptr.
		std::unique_ptr<SpatialPage> take_evicted_page(int2 region);

		SpatialPage* find_page(int2 region_coord) const {
			auto it = pages.find(region_coord);
			if (it == pages.end()) {
				LOG_ERROR("find_page: page not found for region");
				return nullptr;
			}
			return it->second.get();
		}

	public:
		// Initialization: creates the templates, the provider fills them
		void initialize(std::unique_ptr<DomainContentProvider> provider,
			size_t domain_block_size, PageIO* page_io, int world_index = 0,
			bool has_back = true,
			int staging_capacity = config::ACTIVE_DOMAINS_MAX_COUNT,
			uint32_t content_version = 0);

		// Slot layout of this world (save-import validation reads it).
		const DomainSlotLayout& slot_layout() const { return layout; }

		// ====================================================================
		// Main interface
		// ====================================================================

		// Adding domains: ensure pages, allocate slots, launch load_thread + init kernel
		void add_domains(const std::vector<int2>& positions, const GridRect& active_pages);

		// Removing domains: count--, eviction (count==0 AND NOT in active_pages), launch save_thread
		void remove_domains(const std::vector<int2>& positions, const GridRect& active_pages);

		// Get the DomainSlot for an existing domain. Resolving is legal only on a
		// Resident page (the swap resolves after the load is joined; a page in any
		// other state here means the bookkeeping is inconsistent).
		DomainSlot resolve_domain_slot(int2 world_pos) const {
			SpatialPage* page = find_page(position_to_region(world_pos));
			if (page != nullptr && page->state() != PageState::Resident) {
				LOG_ERROR("SpatialPageManager::resolve_domain_slot: page state is " +
						  std::string(to_string(page->state())) + ", expected Resident");
			}
			return page->resolve_slot(world_pos);
		}

		// World-save input (save_worlds): the resident pages to snapshot + the
		// regions whose current state lives in the cache. Call only quiescent
		// (after sync()) — the page pointers must stay valid until the snapshot
		// D2H completes.
		PageIO::WorldSaveInput collect_save_input() const {
			PageIO::WorldSaveInput input;
			input.world_index = m_world_index;
			input.pages.reserve(pages.size());
			for (const auto& [region, page] : pages) {
				input.pages.push_back(page.get());
			}
			input.cached_regions.assign(cached_on_disk.begin(), cached_on_disk.end());
			return input;
		}

		// Mark regions as present on disk (in the cache folder) without loading them.
		// Used on load: the first camera-driven add_domains of each region then
		// restores it from cache instead of generating it.
		void seed_cached_regions(const std::vector<int2>& regions);

		// ====================================================================
		// D3 deferred-rebuild primitives (owner-thread callers)
		// ====================================================================

		// Non-blocking: has the last launched load thread finished its body?
		// (true when no load was ever launched). join_load_thread() is then instant.
		bool load_done() const { return m_transfer.load_done(); }
		void join_load_thread() {
			m_transfer.join_load();
			finish_loading_pages();
		}

		// Cross-container consistency check (see STORAGE_VALIDATE): every page's
		// state matches the container holding it, resident regions are not marked
		// cached_on_disk, pending pages have paired save requests, pinned regions
		// have pages. LOG_ERROR always, assert in Debug.
		void validate(const char* where) const;

		// Pin-count query (validator / diagnostics).
		int pin_count(int2 region) const {
			auto it = m_pin_counts.find(region);
			return (it == m_pin_counts.end()) ? 0 : it->second;
		}

		// GPU-ordering handle: completion of the LAST load's H2D + init kernels on
		// the load stream. A fresh (never recorded) event is already signaled.
		cudaEvent_t load_done_event() const { return m_transfer.load_done_event(); }

		// Fast-path residency check: every position has a resident page AND an
		// allocated slot. Legal only while no load thread is running (single-flight:
		// the controller polls load_done before starting a new rebuild).
		bool all_domains_resident(const std::vector<int2>& positions) const;

		// Eviction protocol (swap -> evict(save) -> free): join+free the previous
		// batch, then launch the save of the collected batch with its D2H ordered
		// AFTER after_event on m_save_stream (the swap's table-upload guard — FIFO
		// covers every tick that could still reference the pages).
		void launch_eviction_save(cudaEvent_t after_event);

		// Synchronization: wait for background threads and GPU operations to finish;
		// safely flushes a still-pending eviction batch (cold path: Save / shutdown).
		void sync();

		~SpatialPageManager();
	};
}
