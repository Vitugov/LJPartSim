#pragma once

#include "core/igw_config.h"
#include "active/domain_pointers.h"
#include "active/domains_update_calculator.h"
#include "spatial_page_manager.h"
#include "page_io.h"
#include <unordered_map>
#include <vector>
#include <memory>


namespace igw::storage
{
	// Storage controller — a single facade for working with domains.
	// Owns the SpatialPageManagers per world.
	// Routes by world_index.
	class StorageController {
	private:
		std::unordered_map<int, std::unique_ptr<SpatialPageManager>> world_pages;
		PageIO m_page_io;
		std::filesystem::path m_cache_dir_override;   // empty -> ./cache

		// Find the PageManager by world_index, logs an error if not found
		SpatialPageManager* find_world(int world_index);

	public:
		StorageController() = default;
		~StorageController();

		// Override the disk-cache directory. Call before the first add_world.
		void set_cache_dir(std::filesystem::path dir) { m_cache_dir_override = std::move(dir); }

		// ====================================================================
		// World management
		// ====================================================================

		int add_world(std::unique_ptr<DomainContentProvider> provider, size_t domain_block_size, bool has_back, int staging_capacity, uint32_t content_version = 0);

		// ====================================================================
		// Working with domains
		// ====================================================================

		// Storage update: routing deltas by world
		void update_storage(const DomainsUpdateSet& deltas);

		// Get GPU pointers for the domains
		bool get_domain_pointers(const std::vector<int2>& positions, int world_index, DomainPointers* out);

		// ====================================================================
		// D3 deferred-rebuild primitives (thin per-world forwards)
		// ====================================================================

		// Non-blocking: the world's last prefetch load finished its host work.
		bool prefetch_done(int world_index);
		// Join the (finished) load thread — instant after prefetch_done() == true.
		void join_load_thread(int world_index);
		// GPU tail of the world's last load (order a swap's table upload after it).
		cudaEvent_t load_done_event(int world_index);
		// Fast-path check: every position has a resident page + allocated slot.
		bool all_domains_resident(const std::vector<int2>& positions, int world_index);
		// Swap-applied notification: the removing swap's table upload is enqueued
		// and table_upload_event guards it. What happens next (launching the
		// collected eviction batch's save with its D2H ordered after the event,
		// freeing the previous batch) is internal to the storage side.
		void on_swap_applied(int world_index, cudaEvent_t table_upload_event);

		// ====================================================================
		// Synchronization
		// ====================================================================

		// Wait for all async operations across all worlds to finish
		void sync();

		// ====================================================================
		// World save/load
		// ====================================================================

		// Save all worlds to disk. Blocks only on the D2H snapshot of the resident
		// pages (~ms); compression + file writes continue on a background thread.
		// A concurrent eviction of a cached region waits until the save has copied
		// its file (PageIO conflict guard) — the save captures snapshot-time state.
		// Errors on the background thread are sticky (SimAPI_GetLastError).
		void save_worlds(const std::filesystem::path& save_dir);

		// Is the background phase of the last save_worlds still running?
		bool save_in_progress() const { return m_page_io.save_in_progress(); }

		// Load worlds from a save folder: validate every .spp header against the
		// live worlds' layouts (format + content_version — old saves are rejected
		// loudly, no migration), then copy the pages into the cache and seed each
		// world's cached-on-disk set so the pages restore on demand.
		// Must run after add_world (cache exists) and before any camera update.
		// False = the save was rejected; nothing was imported.
		bool load_worlds(const std::filesystem::path& save_dir);

		// Join the background save (gate before Load / shutdown)
		void wait_for_save();

		// Cache directory (valid after the first add_world).
		const std::filesystem::path& cache_dir() const { return m_page_io.cache_dir(); }

		// ====================================================================
		// Resource management
		// ====================================================================

		void free();
	};
}
