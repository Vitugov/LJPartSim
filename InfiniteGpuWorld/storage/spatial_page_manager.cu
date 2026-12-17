#include "spatial_page_manager.h"
#include <filesystem>


namespace igw::storage
{
	namespace cuda_utils = ::gcore::cuda_utils;

	SpatialPageManager::~SpatialPageManager()
	{
		// sync() flushes a pending eviction batch (GPU + file I/O) and may throw
		// (CHECK_CUDA_ERROR); a dtor must not — best-effort and log. The streams/
		// event/threads are torn down by m_transfer's own dtor.
		try {
			sync();
		}
		catch (const std::exception& e) {
			LOG_ERROR(std::string("SpatialPageManager::~SpatialPageManager: sync failed: ") + e.what());
		}
		// Provider teardown: all background work is drained above — release the
		// provider's resources (best-effort; consumer code must not throw out).
		if (m_provider) {
			try {
				m_provider->free();
			}
			catch (const std::exception& e) {
				LOG_ERROR(std::string("SpatialPageManager: provider free failed: ") + e.what());
			}
		}
		pages.clear();
	}

	void SpatialPageManager::initialize(std::unique_ptr<DomainContentProvider> provider,
		size_t domain_block_size, PageIO* page_io, int world_index, bool has_back,
		int staging_capacity, uint32_t content_version)
	{
		m_page_io = page_io;
		m_world_index = world_index;

		m_transfer.initialize();

		layout = DomainSlotLayout{ domain_block_size, has_back, content_version };

		// Allocate the template block ([back | front] in two-layer mode, [front]
		// in one-layer mode) and zero it out.
		const size_t template_size = layout.template_size();
		void* d_template = nullptr;
		cuda_utils::allocRawMemory(&d_template, template_size);
		cuda_utils::initRawMemoryZero(d_template, template_size);

		// The provider fills the templates with content. Providers only ever fill
		// the front template; in one-layer mode there is no back block (nullptr).
		// The provider stays ALIVE for the world's lifetime — its per-domain
		// generation hook runs on every first-created batch (see add_domains).
		void* back_ptr = has_back ? d_template : nullptr;
		void* front_ptr = static_cast<char*>(d_template) + layout.front_offset();
		m_provider = std::move(provider);
		m_provider->prepare_template(back_ptr, front_ptr, domain_block_size);

		// DomainInitializer takes ownership of the single block
		domain_initializer.initialize(layout, d_template, template_size, staging_capacity);
	}

	// ============================================================================
	// Removing domains
	// ============================================================================

	void SpatialPageManager::unpin(int2 region)
	{
		auto it = m_pin_counts.find(region);
		if (it == m_pin_counts.end()) {
			LOG_WARNING("SpatialPageManager::unpin: region not pinned");
			return;
		}
		it->second--;
		if (it->second < 0) {
			LOG_WARNING("SpatialPageManager::unpin: pin count went negative for region");
		}
		if (it->second <= 0) {
			m_pin_counts.erase(it);
		}
	}

	void SpatialPageManager::collect_eviction_requests(const GridRect& active_pages)
	{
		for (auto it = pages.begin(); it != pages.end(); ) {
			int2 region = it->first;
			if (m_pin_counts.count(region) == 0 && !active_pages.contains(region)) {
				it->second->transition(PageState::PendingEvict);
				m_pending_requests.push_back({ it->second.get(), layout });
				m_pending_pages.push_back(std::move(it->second));
				cached_on_disk.insert(region);
				it = pages.erase(it);
			} else {
				++it;
			}
		}
	}

	std::unique_ptr<SpatialPage> SpatialPageManager::take_evicted_page(int2 region)
	{
		// collect_eviction_requests marks a region cached_on_disk at COLLECT time, but
		// the .spp file is written later by the save thread — in between, a load of the
		// region would read a missing or half-written file, fail, and silently
		// regenerate the region from the template (world content lost). The evicted
		// page itself is still alive here (pending batch; or saving batch until
		// finish_saving_batch joins the save thread), so reclaim it: content is intact
		// on the GPU and no disk round-trip is needed.
		for (size_t i = 0; i < m_pending_pages.size(); ++i) {
			const int2 r = m_pending_pages[i]->get_region();
			if (r.x == region.x && r.y == region.y) {
				std::unique_ptr<SpatialPage> page = std::move(m_pending_pages[i]);
				m_pending_pages.erase(m_pending_pages.begin() + i);
				// Save not launched yet — cancel the paired request outright.
				for (size_t j = 0; j < m_pending_requests.size(); ++j) {
					if (m_pending_requests[j].page == page.get()) {
						m_pending_requests.erase(m_pending_requests.begin() + j);
						break;
					}
				}
				page->transition(PageState::Resident);
				return page;
			}
		}
		for (size_t i = 0; i < m_saving_pages.size(); ++i) {
			const int2 r = m_saving_pages[i]->get_region();
			if (r.x == region.x && r.y == region.y) {
				// The save thread is already writing this page's file from a raw
				// pointer; let it finish. The caller unmarks cached_on_disk, so the
				// stale file is unreachable and the next eviction overwrites it. The
				// page object outlives the thread: a re-eviction frees pages only
				// after finish_saving_batch has joined it.
				std::unique_ptr<SpatialPage> page = std::move(m_saving_pages[i]);
				m_saving_pages.erase(m_saving_pages.begin() + i);
				page->transition(PageState::Resident);
				return page;
			}
		}
		return nullptr;
	}

	bool SpatialPageManager::has_live_page(int2 region) const
	{
		if (pages.count(region) > 0) return true;
		auto in_batch = [&](const std::vector<std::unique_ptr<SpatialPage>>& batch) {
			for (const auto& page : batch) {
				const int2 r = page->get_region();
				if (r.x == region.x && r.y == region.y) return true;
			}
			return false;
		};
		return in_batch(m_pending_pages) || in_batch(m_saving_pages);
	}

	void SpatialPageManager::drain_failed_saves()
	{
		std::vector<int2> failed;
		{
			std::lock_guard lock(m_failed_save_mutex);
			failed.swap(m_failed_save_regions);
		}
		for (const int2 region : failed) {
			// A live page supersedes the failed file: a newer eviction will
			// rewrite it (erasing here would also break the pending-batch
			// cached_on_disk invariant).
			if (has_live_page(region)) continue;
			if (cached_on_disk.erase(region) > 0) {
				LOG_ERROR("SpatialPageManager: eviction save failed for region ("
					+ std::to_string(region.x) + "," + std::to_string(region.y)
					+ ") — unmarked cached_on_disk, the region regenerates from the template on its next visit");
			}
		}
	}

	void SpatialPageManager::finish_saving_batch()
	{
		m_transfer.join_save();
		// Save thread joined => its D2H (guard-ordered after the removing swap)
		// completed => no in-flight tick references these pages. Free them
		// (destruction from Saving is a legal lifecycle exit).
		m_saving_pages.clear();
		drain_failed_saves();
		validate("finish_saving_batch");
	}

	void SpatialPageManager::launch_eviction_save(cudaEvent_t after_event)
	{
		if (m_pending_requests.empty() && m_pending_pages.empty()) return;

		// Close the previous batch first (usually long done; genuinely blocks only
		// if two region-crossings outpace a few page writes — rare and bounded).
		finish_saving_batch();

		if (m_pending_requests.empty()) {
			// Only empty pages collected (never written by sim) — free immediately.
			m_pending_pages.clear();
			return;
		}

		m_saving_pages = std::move(m_pending_pages);
		m_pending_pages.clear();
		for (auto& page : m_saving_pages) {
			page->transition(PageState::Saving);
		}
		std::vector<PageSaveRequest> requests = std::move(m_pending_requests);
		m_pending_requests.clear();

		// Eviction protocol (swap -> evict -> free): launch_save orders the save
		// stream after after_event (the swap's table-upload guard) before the
		// thread starts — stream FIFO puts the batch's D2H behind every tick that
		// could still reference the pages. A failed page write surfaces later as
		// a loud regenerate-from-template log on reload (or unmarks the region
		// via the failed-save drain).
		m_transfer.launch_save(after_event,
			[this, requests = std::move(requests)](cudaStream_t save_stream) {
				std::vector<int2> failed =
					m_page_io->save_pages(requests, m_world_index, save_stream);
				if (!failed.empty()) {
					std::lock_guard lock(m_failed_save_mutex);
					m_failed_save_regions.insert(m_failed_save_regions.end(),
						failed.begin(), failed.end());
				}
			});
		validate("launch_eviction_save");
	}

	void SpatialPageManager::remove_domains(const std::vector<int2>& positions, const GridRect& active_pages)
	{
		for (const auto& pos : positions) {
			unpin(position_to_region(pos));
		}
		// Collect only; the save is launched by the controller AFTER the swap that
		// removes these domains from the active table (launch_eviction_save).
		collect_eviction_requests(active_pages);
		validate("remove_domains");
	}

	// ============================================================================
	// Adding domains
	// ============================================================================

	void SpatialPageManager::add_domains(const std::vector<int2>& positions, const GridRect& active_pages)
	{
		// Single-flight guard (D3): the controller polls load_done() before starting
		// a new rebuild, so the previous thread is already joined here. Defensive:
		// joining an unfinished thread would silently reintroduce the old stall.
		if (m_transfer.join_load()) {
			LOG_WARNING("SpatialPageManager::add_domains: previous load thread still joinable (single-flight violated?) — joined");
		}
		// The previous load (joined by the controller or just above) is complete:
		// its pages are Resident now.
		finish_loading_pages();

		// Main thread: ensure pages exist, update metadata
		std::vector<PageLoadRequest> load_requests;

		for (const auto& pos : positions) {
			int2 region = position_to_region(pos);

			// Ensure page exists
			auto pit = pages.find(region);
			if (pit == pages.end()) {
				// Evict/re-add race: reclaim a just-evicted page (its .spp may not be
				// written yet — loading would regenerate the region from the template).
				if (auto revived = take_evicted_page(region)) {
					cached_on_disk.erase(region);
					LOG_MESSAGE("SpatialPageManager::add_domains: reclaimed just-evicted page for region ("
						+ std::to_string(region.x) + "," + std::to_string(region.y) + ")");
					pages.emplace(region, std::move(revived));
				}
				else {
					auto page = std::make_unique<SpatialPage>(layout, region, m_transfer.load_stream());
					SpatialPage* raw = page.get();
					m_loading_pages.push_back(raw);   // Loading -> Resident at join

					if (cached_on_disk.count(region) > 0) {
						load_requests.push_back({ raw, layout });
						cached_on_disk.erase(region);
					}

					pages.emplace(region, std::move(page));
				}
			}

			pin(region);
		}

		// Launch the load thread: disk restore + slot allocation + init kernel.
		// The D3 completion protocol (flag + GPU-tail event) and the failure
		// barrier live in AsyncPageTransfer.
		if (!positions.empty()) {
			m_transfer.launch_load(
				[this, load_requests = std::move(load_requests), positions]
				(cudaStream_t load_stream) {
					// 1. Load pages from disk (restore metadata + submit H2D)
					if (!load_requests.empty()) {
						m_page_io->load_pages(load_requests, m_world_index, load_stream);
					}

					// 2. Allocate slots (metadata is correct after restore)
					std::vector<DomainSlot> pending_slots;
					std::vector<int2> pending_positions;

					for (const auto& pos : positions) {
						int2 region = position_to_region(pos);
						SpatialPage* page = find_page(region);
						if (page && !page->has_domain(pos)) {
							pending_slots.push_back(page->allocate_slot(pos));
							pending_positions.push_back(pos);
						}
					}

					// 3. Init kernel (after H2D on the same stream)
					if (!pending_slots.empty()) {
						domain_initializer.create_domains_async(
							pending_slots.data(), pending_positions.data(),
							static_cast<int>(pending_slots.size()), load_stream);

						// 4. Per-domain generation hook: FIRST-created domains only
						// (cache-restored ones failed the !has_domain check above).
						// Stream FIFO orders it after the template stamp; the D3
						// load-completion event covers its GPU tail.
						m_provider->generate_domains(
							pending_slots.data(), pending_positions.data(),
							static_cast<int>(pending_slots.size()), load_stream);
					}
				});
		}
		validate("add_domains");
	}

	// ============================================================================
	// D3 fast-path residency check
	// ============================================================================

	bool SpatialPageManager::all_domains_resident(const std::vector<int2>& positions) const
	{
		for (const auto& pos : positions) {
			auto it = pages.find(position_to_region(pos));
			if (it == pages.end() || !it->second->has_domain(pos)) return false;
		}
		return true;
	}

	// ============================================================================
	// Load seeding
	// ============================================================================

	void SpatialPageManager::seed_cached_regions(const std::vector<int2>& regions)
	{
		for (const auto& r : regions) {
			cached_on_disk.insert(r);
		}
	}

	// ============================================================================
	// Synchronization
	// ============================================================================

	void SpatialPageManager::sync()
	{
		finish_saving_batch();                                  // join save + free its pages
		join_load_thread();                                     // join + Loading -> Resident
		if (m_transfer.load_stream()) cuda_utils::streamSync(m_transfer.load_stream());
		// save_stream is already synced inside save_pages

		// Cold-path flush (Save command / shutdown): a collected-but-not-launched
		// eviction batch must reach the cache before save_worlds copies the .spp
		// files (their regions are already marked cached_on_disk). No guard event
		// here — order against ANY in-flight sim work with a full device sync
		// (acceptable: this path is a barrier already).
		if (!m_pending_requests.empty()) {
			CHECK_CUDA_ERROR(cudaDeviceSynchronize());
			std::vector<int2> failed =
				m_page_io->save_pages(m_pending_requests, m_world_index, m_transfer.save_stream());
			m_pending_requests.clear();
			if (!failed.empty()) {
				std::lock_guard lock(m_failed_save_mutex);
				m_failed_save_regions.insert(m_failed_save_regions.end(),
					failed.begin(), failed.end());
			}
		}
		m_pending_pages.clear();   // destruction from PendingEvict (cold-flush exit)
		drain_failed_saves();
		validate("sync");
	}

	// ========================================================================
	// Cross-container consistency validation (STORAGE_VALIDATE). Owner thread,
	// O(pages + batches) map lookups per call — called per rebuild step, never
	// per frame. LOG_ERROR always (production telemetry), assert in Debug.
	// ========================================================================
	void SpatialPageManager::validate(const char* where) const
	{
		if (!config::STORAGE_VALIDATE) return;

		auto fail = [where](const std::string& what) {
			LOG_ERROR("SpatialPageManager::validate[" + std::string(where) + "]: " + what);
			assert(false && "SpatialPageManager::validate failed");
		};
		auto region_str = [](int2 r) {
			return "(" + std::to_string(r.x) + "," + std::to_string(r.y) + ")";
		};

		for (const auto& [region, page] : pages) {
			if (page->state() != PageState::Resident && page->state() != PageState::Loading) {
				fail("page " + region_str(region) + " in pages has state " + to_string(page->state()));
			}
			if (cached_on_disk.count(region) > 0) {
				fail("resident page " + region_str(region) + " is also marked cached_on_disk");
			}
		}
		for (SpatialPage* page : m_loading_pages) {
			if (page->state() != PageState::Loading) {
				fail("page " + region_str(page->get_region()) + " in loading list has state " + to_string(page->state()));
			}
		}
		for (const auto& page : m_pending_pages) {
			if (page->state() != PageState::PendingEvict) {
				fail("page " + region_str(page->get_region()) + " in pending batch has state " + to_string(page->state()));
			}
			if (cached_on_disk.count(page->get_region()) == 0) {
				fail("pending page " + region_str(page->get_region()) + " not marked cached_on_disk");
			}
			bool paired = false;
			for (const auto& req : m_pending_requests) {
				if (req.page == page.get()) { paired = true; break; }
			}
			if (!paired) {
				fail("pending page " + region_str(page->get_region()) + " has no paired save request");
			}
		}
		for (const auto& page : m_saving_pages) {
			if (page->state() != PageState::Saving) {
				fail("page " + region_str(page->get_region()) + " in saving batch has state " + to_string(page->state()));
			}
		}
		for (const auto& [region, count] : m_pin_counts) {
			if (count <= 0) {
				fail("pin count " + std::to_string(count) + " for region " + region_str(region) + " (zero entries must be erased)");
			}
			if (pages.count(region) == 0) {
				fail("pinned region " + region_str(region) + " has no resident page");
			}
		}
	}
}
