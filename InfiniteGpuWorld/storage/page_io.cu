#include "page_io.h"
#include "spatial_page.h"
#include "core/io_utils.h"
#include "gcore/cuda_utils.h"
#include "gcore/log_macro.h"
#include "core/error_sink.h"
#include <lz4.h>
#include <fstream>
#include <algorithm>
#include <chrono>
#include <utility>


namespace igw::storage
{
	namespace io = ::igw::io_utils;
	namespace cuda_utils = ::gcore::cuda_utils;

	// ============================================================================
	// spp — the .spp file format
	// ============================================================================

	namespace spp
	{
		static constexpr uint32_t SPP_MAGIC = 0x53505000;
		// v2 (2026-07): SppPageMetadata gained content_version (consumer content
		// schema stamp). v1 saves are rejected — no migration by design.
		static constexpr uint32_t SPP_VERSION = 2;

		struct SppFileHeader
		{
			uint32_t magic = SPP_MAGIC;
			uint32_t version = SPP_VERSION;
			SppPageMetadata metadata;
			int32_t compressed_size = 0;
		};

		std::filesystem::path page_path(int2 region, int world_index,
			const std::filesystem::path& base_dir)
		{
			std::string dir_name = "world_" + std::to_string(world_index);
			std::string filename = "r_" + std::to_string(region.x) + "_" + std::to_string(region.y) + ".spp";
			return base_dir / dir_name / filename;
		}

		bool write_page(const void* host_data, const SppPageMetadata& metadata,
			const std::filesystem::path& dest_path)
		{
			// LZ4 compress
			const int max_compressed = LZ4_compressBound(static_cast<int>(metadata.gpu_bytes));
			std::vector<char> compressed(max_compressed);

			const int compressed_size = LZ4_compress_default(
				static_cast<const char*>(host_data),
				compressed.data(),
				static_cast<int>(metadata.gpu_bytes),
				max_compressed);

			if (compressed_size <= 0) {
				LOG_ERROR("spp::write_page: LZ4_compress_default failed");
				return false;
			}

			// Assemble the header
			SppFileHeader header;
			header.metadata = metadata;
			header.compressed_size = compressed_size;

			// Create the directory if it does not exist
			if (!io::ensure_directory(dest_path.parent_path(),
				"spp::write_page: failed to create directory")) return false;

			// Write to a temp sibling: a half-written file must never sit under
			// the live name (crash / failed write leaves the previous file intact).
			std::filesystem::path tmp_path = dest_path;
			tmp_path += ".tmp";

			{
				std::ofstream file;
				if (!io::open_for_write(file, tmp_path,
					"spp::write_page: failed to open temp file")) return false;

				const bool written =
					io::write_bytes(file, &header, sizeof(header),
						"spp::write_page: failed to write header")
					&& io::write_bytes(file, compressed.data(), compressed_size,
						"spp::write_page: failed to write compressed data");

				if (!written) {
					file.close();
					std::error_code ec;
					std::filesystem::remove(tmp_path, ec);
					return false;
				}
			}

			// Atomic publish: rename over the destination. A concurrent reader of
			// the old file makes the rename fail on Windows — bounded retry.
			std::error_code ec;
			for (int attempt = 0; attempt < 100; ++attempt) {
				std::filesystem::rename(tmp_path, dest_path, ec);
				if (!ec) return true;
				std::this_thread::sleep_for(std::chrono::milliseconds(10));
			}

			LOG_ERROR("spp::write_page: rename failed for " + dest_path.string()
				+ ": " + ec.message());
			std::filesystem::remove(tmp_path, ec);
			return false;
		}

		bool read_page(const std::filesystem::path& src_path,
			SppPageMetadata& metadata, void* dest_buffer, size_t buffer_capacity)
		{
			std::ifstream file;
			if (!io::open_for_read(file, src_path,
				"spp::read_page: failed to open file")) return false;

			// Read the header
			SppFileHeader header;
			if (!io::read_bytes(file, &header, sizeof(header),
				"spp::read_page: failed to read header")) return false;

			if (header.magic != SPP_MAGIC) {
				LOG_ERROR("spp::read_page: invalid .spp magic");
				return false;
			}
			if (header.version != SPP_VERSION) {
				LOG_ERROR("spp::read_page: unsupported .spp version");
				return false;
			}
			if (header.metadata.gpu_bytes > buffer_capacity) {
				LOG_ERROR("spp::read_page: buffer too small");
				return false;
			}

			// Read the compressed data
			std::vector<char> compressed(header.compressed_size);
			if (!io::read_bytes(file, compressed.data(), header.compressed_size,
				"spp::read_page: failed to read compressed data")) return false;

			// LZ4 decompress
			const int decompressed = LZ4_decompress_safe(
				compressed.data(),
				static_cast<char*>(dest_buffer),
				header.compressed_size,
				static_cast<int>(header.metadata.gpu_bytes));

			if (decompressed < 0) {
				LOG_ERROR("spp::read_page: LZ4_decompress_safe failed");
				return false;
			}

			metadata = header.metadata;

			return true;
		}

		bool peek_metadata(const std::filesystem::path& src_path,
			SppPageMetadata& metadata)
		{
			std::ifstream file;
			if (!io::open_for_read(file, src_path,
				"spp::peek_metadata: failed to open file")) return false;

			SppFileHeader header;
			if (!io::read_bytes(file, &header, sizeof(header),
				"spp::peek_metadata: failed to read header")) return false;

			if (header.magic != SPP_MAGIC) {
				LOG_ERROR("spp::peek_metadata: invalid .spp magic: " + src_path.string());
				return false;
			}
			if (header.version != SPP_VERSION) {
				LOG_ERROR("spp::peek_metadata: unsupported .spp version "
					+ std::to_string(header.version) + " (expected "
					+ std::to_string(SPP_VERSION) + ") — old save format: "
					+ src_path.string());
				return false;
			}

			metadata = header.metadata;
			return true;
		}
	}

	// ============================================================================
	// CallbackData — passed to cudaLaunchHostFunc for auto-release of the buffer
	// ============================================================================

	struct CallbackData
	{
		PinnedBufferPool* pool;
		PinnedTransferBuffer buffer;
	};

	// ============================================================================
	// Lifecycle
	// ============================================================================

	PageIO::~PageIO()
	{
		shutdown();
	}

	void PageIO::initialize(const std::filesystem::path& cache_dir,
		size_t buffer_size, int pool_size)
	{
		m_cache_dir = cache_dir;
		m_pool_size = pool_size;

		if (std::filesystem::exists(m_cache_dir) && !std::filesystem::is_empty(m_cache_dir)) {
			LOG_WARNING("PageIO: cache directory is not empty, previous session may not have shut down correctly");
			std::error_code ec;
			std::filesystem::remove_all(m_cache_dir, ec);
		}

		std::filesystem::create_directories(m_cache_dir);

		m_pool.initialize(pool_size, buffer_size);
		cuda_utils::streamCreate(&m_export_stream);
		m_initialized = true;
	}

	void PageIO::shutdown()
	{
		if (!m_initialized) return;

		wait_for_save();
		m_pool.shutdown();
		if (m_export_stream) {
			cuda_utils::streamDestroy(m_export_stream);
			m_export_stream = nullptr;
		}

		// Remove the cache directory with all .spp files
		std::error_code ec;
		std::filesystem::remove_all(m_cache_dir, ec);

		m_initialized = false;
	}

	// ============================================================================
	// Callback
	// ============================================================================

	void CUDART_CB PageIO::release_buffer_callback(void* user_data)
	{
		CallbackData* cb = static_cast<CallbackData*>(user_data);
		cb->pool->release(cb->buffer);
		delete cb;
	}

	// ============================================================================
	// Runtime paging: load
	// ============================================================================

	void PageIO::load_pages(const std::vector<PageLoadRequest>& requests,
		int world_index, cudaStream_t stream)
	{
		for (auto& req : requests) {
			const int2 region = req.page->get_region();
			const auto path = spp::page_path(region, world_index, m_cache_dir);

			// Acquire pinned buffer
			PinnedTransferBuffer buffer = m_pool.acquire();

			// Any restore failure means the page keeps its template content —
			// world content is LOST for this region. Shout with a distinct marker.
			auto regenerate = [&](const char* why) {
				LOG_ERROR("PAGE_REGEN_FROM_TEMPLATE: region ("
					+ std::to_string(region.x) + "," + std::to_string(region.y)
					+ ") world " + std::to_string(world_index) + " — " + why
					+ "; the region regenerates from the template");
				m_pool.release(buffer);
			};

			// Read + decompress into the pinned buffer
			spp::SppPageMetadata metadata;
			if (!spp::read_page(path, metadata, buffer.ptr, buffer.capacity)) {
				regenerate("cache read failed");
				continue;
			}

			// Validate domain_block_size and the slot topology (domains per slot).
			// A page saved in two-layer mode has a different byte layout than a
			// one-layer slot — restoring it across a topology mismatch would corrupt
			// memory. Reject rather than mis-restore.
			if (metadata.domain_block_size != req.layout.domain_block_size) {
				regenerate("domain_block_size mismatch");
				continue;
			}
			if (metadata.domain_count != req.layout.domain_count()) {
				regenerate("domain_count (layer topology) mismatch");
				continue;
			}
			if (metadata.content_version != req.layout.content_version) {
				regenerate("content_version mismatch");
				continue;
			}

			// Restore: metadata (sync CPU) + GPU data (async H2D)
			req.page->restore_metadata(metadata.count, metadata.slot_indices);
			req.page->restore_gpu_data(buffer.ptr, metadata.gpu_bytes, stream);

			// Auto-release the buffer after H2D completes
			CallbackData* cb = new CallbackData{ &m_pool, buffer };
			cuda_utils::launchHostFunc(stream, release_buffer_callback, cb);
		}
	}

	// ============================================================================
	// Runtime paging: save (eviction)
	// ============================================================================

	std::vector<int2> PageIO::save_pages(const std::vector<PageSaveRequest>& requests,
		int world_index, cudaStream_t stream)
	{
		std::vector<int2> failed;

		// Chunks of at most pool_size pages: the pool can not hand out more
		// buffers than it owns, and every buffer is released only after its
		// write below — a bigger batch in one pass would deadlock on acquire().
		const size_t chunk = static_cast<size_t>(m_pool_size);

		for (size_t base = 0; base < requests.size(); base += chunk) {
			const size_t end = std::min(base + chunk, requests.size());

			// Submit the chunk's D2H async + gather metadata
			std::vector<std::pair<PinnedTransferBuffer, spp::SppPageMetadata>> pending;
			pending.reserve(end - base);

			for (size_t i = base; i < end; ++i) {
				spp::SppPageMetadata metadata = requests[i].page->collect_metadata(world_index);
				if (metadata.gpu_bytes == 0) continue;

				PinnedTransferBuffer buffer = m_pool.acquire();
				cuda_utils::copyDeviceToHostAsync(
					buffer.ptr, requests[i].page->gpu_data(), metadata.gpu_bytes, stream);

				pending.emplace_back(buffer, metadata);
			}

			if (pending.empty()) continue;

			// A single sync per chunk — its D2H all completed
			cuda_utils::streamSync(stream);

			// Compress + write + release
			for (auto& [buffer, metadata] : pending) {
				const int2 region = make_int2(metadata.region_x, metadata.region_y);

				// An in-flight world save must capture the OLD file content
				// before this eviction overwrites it.
				ensure_cached_copy_done(world_index, region);

				const auto path = spp::page_path(region, world_index, m_cache_dir);
				if (!spp::write_page(buffer.ptr, metadata, path)) {
					if (std::filesystem::exists(path)) {
						// A previous eviction's file survives (temp+rename):
						// stale but restorable — better than regenerating.
						LOG_ERROR("PageIO::save_pages: write failed for region ("
							+ std::to_string(region.x) + "," + std::to_string(region.y)
							+ "), keeping the STALE cache file");
					}
					else {
						failed.push_back(region);
					}
				}
				m_pool.release(buffer);
			}
		}
		return failed;
	}

	// ============================================================================
	// World save: cache-file copy coordination
	// ============================================================================

	// m_export_dir is written under the lock before the session starts and stays
	// stable until the export thread ends — safe to read from copy workers.
	bool PageIO::copy_cached_file(int world_index, int2 region)
	{
		const auto src = spp::page_path(region, world_index, m_cache_dir);
		const auto dest = spp::page_path(region, world_index, m_export_dir);

		std::error_code ec;
		std::filesystem::create_directories(dest.parent_path(), ec);
		std::filesystem::copy_file(src, dest,
			std::filesystem::copy_options::overwrite_existing, ec);
		if (ec) {
			const std::string msg = "PageIO: failed to copy cached page "
				+ src.string() + ": " + ec.message();
			LOG_ERROR(msg);
			report_error(-1, msg.c_str());
			return false;
		}
		return true;
	}

	bool PageIO::claim_and_copy_next()
	{
		int world = 0;
		int2 region{};
		{
			std::lock_guard lock(m_copy_mutex);
			bool found = false;
			for (auto& [w, regions] : m_pending_copies) {
				for (auto& [r, state] : regions) {
					if (state == CopyState::Pending) {
						world = w;
						region = r;
						state = CopyState::InProgress;
						found = true;
						break;
					}
				}
				if (found) break;
			}
			if (!found) return false;
		}

		copy_cached_file(world, region);

		{
			std::lock_guard lock(m_copy_mutex);
			auto wit = m_pending_copies.find(world);
			if (wit != m_pending_copies.end()) {
				auto rit = wit->second.find(region);
				if (rit != wit->second.end()) rit->second = CopyState::Done;
			}
		}
		m_copy_cv.notify_all();
		return true;
	}

	void PageIO::ensure_cached_copy_done(int world_index, int2 region)
	{
		std::unique_lock lock(m_copy_mutex);

		auto wit = m_pending_copies.find(world_index);
		if (wit == m_pending_copies.end()) return;
		auto rit = wit->second.find(region);
		if (rit == wit->second.end()) return;

		if (rit->second == CopyState::Pending) {
			// Copy it ourselves; the export thread only claims Pending entries.
			rit->second = CopyState::InProgress;
			lock.unlock();
			copy_cached_file(world_index, region);
			lock.lock();
			// Re-find: the table may have been cleared while unlocked (session end).
			wit = m_pending_copies.find(world_index);
			if (wit != m_pending_copies.end()) {
				rit = wit->second.find(region);
				if (rit != wit->second.end()) rit->second = CopyState::Done;
			}
			m_copy_cv.notify_all();
			return;
		}

		// InProgress on the export thread — wait for Done (or the table clearing).
		m_copy_cv.wait(lock, [&] {
			auto w = m_pending_copies.find(world_index);
			if (w == m_pending_copies.end()) return true;
			auto r = w->second.find(region);
			return r == w->second.end() || r->second == CopyState::Done;
		});
	}

	// ============================================================================
	// World save
	// ============================================================================

	void PageIO::save_worlds_async(const std::vector<WorldSaveInput>& worlds,
		const std::filesystem::path& save_dir)
	{
		wait_for_save();

		// Snapshot sizes
		size_t total_bytes = 0;
		size_t cached_count = 0;
		for (const auto& w : worlds) {
			for (const SpatialPage* page : w.pages) total_bytes += page->gpu_data_bytes();
			cached_count += w.cached_regions.size();
		}
		if (total_bytes == 0 && cached_count == 0) return;

		// Publish the pending cache-file copy table: from here on, an eviction of
		// a listed region waits for its copy (ensure_cached_copy_done).
		{
			std::lock_guard lock(m_copy_mutex);
			m_pending_copies.clear();
			m_export_dir = save_dir;
			for (const auto& w : worlds) {
				for (const int2 region : w.cached_regions) {
					m_pending_copies[w.world_index].emplace(region, CopyState::Pending);
				}
			}
		}
		m_save_in_progress.store(true, std::memory_order_release);

		// D2H snapshot: all resident pages into one pinned buffer — the ONLY part
		// the caller blocks on. After the sync the buffer is an immutable snapshot;
		// the simulation is free to mutate / evict / destroy the pages.
		void* pinned = nullptr;
		std::vector<std::pair<size_t, spp::SppPageMetadata>> regions;
		try {
			if (total_bytes > 0) {
				cuda_utils::allocPinnedMemory(&pinned, total_bytes);
			}

			size_t offset = 0;
			for (const auto& w : worlds) {
				for (const SpatialPage* page : w.pages) {
					const size_t bytes = page->gpu_data_bytes();
					if (bytes == 0) continue;

					cuda_utils::copyDeviceToHostAsync(
						static_cast<char*>(pinned) + offset,
						page->gpu_data(), bytes, m_export_stream);

					regions.emplace_back(offset, page->collect_metadata(w.world_index));
					offset += bytes;
				}
			}

			if (total_bytes > 0) {
				cuda_utils::streamSync(m_export_stream);
			}
		}
		catch (...) {
			// No export thread will run: release the copy table (an eviction may
			// already be waiting on it) and the buffer, then let the owner's
			// failure barrier handle the exception.
			{
				std::lock_guard lock(m_copy_mutex);
				m_pending_copies.clear();
			}
			m_copy_cv.notify_all();
			m_save_in_progress.store(false, std::memory_order_release);
			if (pinned) cudaFreeHost(pinned);
			throw;
		}

		// Background: cache-file copies first (they gate evictions), then the
		// snapshot pages. Ends the session even on failure.
		m_export_thread = std::thread(&PageIO::export_thread_proc, this,
			pinned, std::move(regions), save_dir);
	}

	void PageIO::export_thread_proc(void* pinned,
		std::vector<std::pair<size_t, spp::SppPageMetadata>> regions,
		std::filesystem::path save_dir)
	{
		// Thread root: report errors through the sink and keep going — a failed
		// save must never wedge the eviction guard or kill the process.
		try {
			// Phase 1: cache-file copies (evictions of these regions wait on them)
			while (claim_and_copy_next()) {}

			// Phase 2: snapshot pages
			for (const auto& [offset, metadata] : regions) {
				const auto path = spp::page_path(
					make_int2(metadata.region_x, metadata.region_y),
					metadata.world_index, save_dir);
				if (!spp::write_page(static_cast<const char*>(pinned) + offset,
					metadata, path)) {
					report_error(-1,
						("world save: failed to write " + path.string()).c_str());
				}
			}
		}
		catch (const std::exception& e) {
			LOG_ERROR(std::string("PageIO: world-save thread failed: ") + e.what());
			report_error(-1, e.what());
		}

		// Always end the session: release the copy table (wake any waiting
		// eviction), free the snapshot, drop the flag.
		{
			std::lock_guard lock(m_copy_mutex);
			m_pending_copies.clear();
		}
		m_copy_cv.notify_all();
		if (pinned) cudaFreeHost(pinned);
		m_save_in_progress.store(false, std::memory_order_release);
	}

	void PageIO::wait_for_save()
	{
		if (m_export_thread.joinable()) m_export_thread.join();
	}

	// ============================================================================
	// World load (from a save folder)
	// ============================================================================

	// "world_<N>" -> N
	static bool parse_world_index(const std::string& dir_name, int& out)
	{
		if (dir_name.rfind("world_", 0) != 0) return false;
		try { out = std::stoi(dir_name.substr(6)); }
		catch (...) { return false; }
		return true;
	}

	// "r_<x>_<y>.spp" -> {x, y} (x/y may be negative)
	static bool parse_region_filename(const std::string& fname, int2& out)
	{
		if (fname.rfind("r_", 0) != 0) return false;
		std::string body = fname.substr(2);                 // "<x>_<y>.spp"
		const auto dot = body.rfind(".spp");
		if (dot == std::string::npos) return false;
		body = body.substr(0, dot);                         // "<x>_<y>"
		const auto us = body.find('_');                     // single separator
		if (us == std::string::npos) return false;
		try {
			out.x = std::stoi(body.substr(0, us));
			out.y = std::stoi(body.substr(us + 1));
		}
		catch (...) { return false; }
		return true;
	}

	std::unordered_map<int, std::vector<int2>> PageIO::import_save(
		const std::filesystem::path& save_dir)
	{
		namespace fs = std::filesystem;
		std::unordered_map<int, std::vector<int2>> result;

		if (!fs::exists(save_dir)) {
			LOG_ERROR(std::string("PageIO::import_save: save dir not found: ") + save_dir.string());
			return result;
		}

		std::error_code ec;
		for (const auto& entry : fs::directory_iterator(save_dir)) {
			if (!entry.is_directory()) continue;

			int world_index = 0;
			if (!parse_world_index(entry.path().filename().string(), world_index)) continue;

			const fs::path cache_world = m_cache_dir / ("world_" + std::to_string(world_index));
			fs::create_directories(cache_world, ec);

			for (const auto& f : fs::directory_iterator(entry.path())) {
				if (!f.is_regular_file()) continue;
				const std::string fname = f.path().filename().string();
				int2 region;
				if (!parse_region_filename(fname, region)) continue;

				fs::copy_file(f.path(), cache_world / fname, fs::copy_options::overwrite_existing, ec);
				if (ec) {
					LOG_ERROR(std::string("PageIO::import_save: failed to copy ") + fname + ": " + ec.message());
					ec.clear();
					continue;
				}
				result[world_index].push_back(region);
			}
		}
		return result;
	}

	bool PageIO::validate_save(const std::filesystem::path& save_dir,
		const std::vector<SaveWorldExpectation>& expected)
	{
		namespace fs = std::filesystem;

		if (!fs::exists(save_dir)) {
			LOG_ERROR(std::string("PageIO::validate_save: save dir not found: ") + save_dir.string());
			return false;
		}

		bool ok = true;
		for (const auto& entry : fs::directory_iterator(save_dir)) {
			if (!entry.is_directory()) continue;

			int world_index = 0;
			if (!parse_world_index(entry.path().filename().string(), world_index)) continue;

			const SaveWorldExpectation* exp = nullptr;
			for (const auto& e : expected) {
				if (e.world_index == world_index) { exp = &e; break; }
			}
			if (exp == nullptr) {
				LOG_ERROR("PageIO::validate_save: save contains world "
					+ std::to_string(world_index) + " with no matching active world");
				ok = false;
				continue;
			}

			for (const auto& f : fs::directory_iterator(entry.path())) {
				if (!f.is_regular_file()) continue;
				int2 region;
				if (!parse_region_filename(f.path().filename().string(), region)) continue;

				spp::SppPageMetadata m;
				if (!spp::peek_metadata(f.path(), m)) {
					// peek already logged (bad magic / old .spp version / io error)
					ok = false;
					continue;
				}
				if (m.content_version != exp->layout.content_version) {
					LOG_ERROR("PageIO::validate_save: content_version mismatch in "
						+ f.path().string() + ": save has "
						+ std::to_string(m.content_version) + ", expected "
						+ std::to_string(exp->layout.content_version)
						+ " — old save format, rejected (no migration)");
					ok = false;
				}
				if (m.domain_block_size != exp->layout.domain_block_size) {
					LOG_ERROR("PageIO::validate_save: domain_block_size mismatch in "
						+ f.path().string() + ": save has "
						+ std::to_string(m.domain_block_size) + ", expected "
						+ std::to_string(exp->layout.domain_block_size));
					ok = false;
				}
				if (m.domain_count != exp->layout.domain_count()) {
					LOG_ERROR("PageIO::validate_save: domain_count (layer topology) mismatch in "
						+ f.path().string() + ": save has "
						+ std::to_string(m.domain_count) + ", expected "
						+ std::to_string(exp->layout.domain_count()));
					ok = false;
				}
			}
		}
		return ok;
	}
}
