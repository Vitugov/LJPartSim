#pragma once

#include "gcore/pinned_buffer_pool.h"
#include "domain_slot_layout.h"
#include "core/igw_config.h"
#include "gcore/int2_hash.h"
#include <cuda_runtime.h>
#include <filesystem>
#include <vector>
#include <unordered_map>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <atomic>
#include <cstdint>


namespace igw::storage
{
	class SpatialPage;

	using gcore::PinnedBufferPool;
	using gcore::PinnedTransferBuffer;
	using gcore::Int2Hash;
	using gcore::Int2Equal;

	// ============================================================================
	// spp — the .spp page-file format (pure CPU: LZ4 + file I/O)
	// ============================================================================

	namespace spp
	{
		// Page metadata for serialization (CPU side)
		struct SppPageMetadata
		{
			int32_t world_index = 0;
			size_t domain_block_size = 0;
			int32_t domain_count = 0;   // domains per slot (1 or 2) — topology guard on restore
			uint32_t content_version = 0;   // consumer content schema (DomainSlotLayout.content_version)
			int32_t region_x = 0;
			int32_t region_y = 0;
			int32_t count = 0;
			int32_t slot_indices[config::PAGE_CAPACITY]{};
			size_t gpu_bytes = 0;
		};

		// Path of a region's .spp file: base_dir / world_<N> / r_<x>_<y>.spp
		std::filesystem::path page_path(int2 region, int world_index,
			const std::filesystem::path& base_dir);

		// Write a page to a .spp file. host_data — decompressed GPU data in host
		// memory. Writes to a .tmp sibling and renames over the destination, so a
		// half-written file never sits under the live name (a concurrent reader of
		// the old file makes the rename fail on Windows — bounded retry).
		// Returns success; on failure the destination keeps its previous content
		// (if any) and the temp file is removed.
		bool write_page(const void* host_data, const SppPageMetadata& metadata,
			const std::filesystem::path& dest_path);

		// Read a .spp file: metadata + decompressed data into dest_buffer.
		// Returns true on success.
		bool read_page(const std::filesystem::path& src_path,
			SppPageMetadata& metadata, void* dest_buffer, size_t buffer_capacity);

		// Read ONLY the header (magic/version checked, metadata returned) — cheap
		// validation without decompressing the payload. Returns true on success.
		bool peek_metadata(const std::filesystem::path& src_path,
			SppPageMetadata& metadata);
	}

	// ============================================================================
	// Requests to load/save pages
	// ============================================================================

	struct PageLoadRequest
	{
		SpatialPage* page;
		DomainSlotLayout layout;
	};

	struct PageSaveRequest
	{
		const SpatialPage* page;
		DomainSlotLayout layout;
	};

	// ============================================================================
	// PageIO — the single disk I/O pipeline for spatial pages
	// ============================================================================

	// Owns the pinned-buffer pool and the cache directory; serves both runtime
	// paging (load_pages / save_pages, called from SpatialPageManager background
	// threads) and whole-world save/load (save_worlds_async / import_save, called
	// on the owner thread).
	//
	// load_pages:        blocks the calling thread (file I/O). H2D copies are
	//                    async on the stream; buffers are released via a
	//                    cudaLaunchHostFunc callback.
	// save_pages:        blocks the calling thread. Processes the batch in chunks
	//                    of at most pool_size pages (D2H chunk -> sync -> compress
	//                    + write + release), so a batch larger than the pool can
	//                    not deadlock on acquire().
	// save_worlds_async: blocks only on the D2H snapshot of the resident pages
	//                    (single pinned allocation); compression, file writes and
	//                    cache-file copies continue on a background thread.
	//                    Consistency vs concurrent evictions: an eviction that
	//                    wants to overwrite a cache file first waits until the
	//                    in-flight save has copied it (ensure_cached_copy_done),
	//                    so the save always captures the snapshot-time content.
	class PageIO
	{
	private:
		PinnedBufferPool m_pool;
		int m_pool_size = 0;
		std::filesystem::path m_cache_dir;
		bool m_initialized = false;

		// World-save session (one in flight at most)
		cudaStream_t m_export_stream = nullptr;
		std::thread m_export_thread;
		std::atomic<bool> m_save_in_progress{ false };

		// Cache files the in-flight world save still has to copy into the save
		// folder. Shared between the export thread and eviction save threads.
		enum class CopyState : uint8_t { Pending, InProgress, Done };
		using RegionCopyMap = std::unordered_map<int2, CopyState, Int2Hash, Int2Equal>;
		std::mutex m_copy_mutex;
		std::condition_variable m_copy_cv;
		std::unordered_map<int, RegionCopyMap> m_pending_copies;   // world -> regions
		std::filesystem::path m_export_dir;

		// Callback for cudaLaunchHostFunc — releases the buffer after H2D completes
		static void CUDART_CB release_buffer_callback(void* user_data);

		// Copy one cached region's .spp from the cache into the save folder.
		bool copy_cached_file(int world_index, int2 region);

		// Claim one pending copy under the lock and perform it; marks it Done and
		// notifies waiters. Returns false when nothing was Pending.
		bool claim_and_copy_next();

		// Eviction-side conflict guard: block until the in-flight world save no
		// longer needs the region's current cache file (copies it inline if the
		// export thread has not reached it yet).
		void ensure_cached_copy_done(int world_index, int2 region);

		// Body of the world-save export thread.
		void export_thread_proc(void* pinned,
			std::vector<std::pair<size_t, spp::SppPageMetadata>> regions,
			std::filesystem::path save_dir);

	public:
		PageIO() = default;
		~PageIO();

		PageIO(const PageIO&) = delete;
		PageIO& operator=(const PageIO&) = delete;

		// Initialization: create the cache directory, allocate the pinned-buffer pool
		void initialize(const std::filesystem::path& cache_dir,
			size_t buffer_size, int pool_size = 16);

		// Release resources (joins the export thread, removes the cache directory)
		void shutdown();

		const std::filesystem::path& cache_dir() const { return m_cache_dir; }

		// ====================================================================
		// Runtime paging (SpatialPageManager background threads)
		// ====================================================================

		// Load pages from the cache. Blocks the calling thread (file I/O).
		// H2D copies are queued on the stream async; buffers release via callback.
		// A page whose file is missing/corrupt/mismatched keeps its template
		// content — logged loudly as PAGE_REGEN_FROM_TEMPLATE.
		void load_pages(const std::vector<PageLoadRequest>& requests,
			int world_index, cudaStream_t stream);

		// Save evicted pages into the cache. Blocks the calling thread.
		// Returns the regions left WITHOUT a usable .spp file (write failed and no
		// previous file exists) — the caller must unmark them cached_on_disk.
		std::vector<int2> save_pages(const std::vector<PageSaveRequest>& requests,
			int world_index, cudaStream_t stream);

		// ====================================================================
		// Whole-world save/load (owner thread)
		// ====================================================================

		struct WorldSaveInput
		{
			int world_index = 0;
			std::vector<const SpatialPage*> pages;   // resident pages (snapshot D2H)
			std::vector<int2> cached_regions;        // regions to copy from the cache
		};

		// Snapshot all resident pages (blocks on D2H only) and launch the
		// background write: cache-file copies first, then the snapshot pages.
		// Errors on the background thread go through the error sink (error_sink.h).
		void save_worlds_async(const std::vector<WorldSaveInput>& worlds,
			const std::filesystem::path& save_dir);

		bool save_in_progress() const { return m_save_in_progress.load(std::memory_order_acquire); }

		// Join the export thread (gate before Load / a second Save / shutdown).
		void wait_for_save();

		// Scan a save folder (world_<N>/r_<x>_<y>.spp) and copy its pages into the
		// cache. Returns the region list per world index (for seed_cached_regions).
		std::unordered_map<int, std::vector<int2>> import_save(
			const std::filesystem::path& save_dir);

		// Validate EVERY .spp header in a save folder against the expected layout
		// of its world BEFORE importing: file format version, content schema
		// version, block size, layer topology. Any mismatch → LOG_ERROR with the
		// offending file and values, and false (the save must be rejected whole —
		// importing it would silently regenerate the mismatched regions from the
		// template). A world directory with no expectation entry fails too.
		struct SaveWorldExpectation
		{
			int world_index = 0;
			DomainSlotLayout layout;
		};
		bool validate_save(const std::filesystem::path& save_dir,
			const std::vector<SaveWorldExpectation>& expected);
	};
}
