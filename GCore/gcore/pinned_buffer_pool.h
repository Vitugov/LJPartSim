#pragma once

#include "log_macro.h"
#include "cuda_utils.h"
#include <cuda_runtime.h>
#include <stack>
#include <mutex>
#include <condition_variable>
#include <stdexcept>
#include <string>


namespace gcore
{
	// ============================================================================
	// Pinned buffer for asynchronous H2D/D2H copies
	// ============================================================================

	struct PinnedTransferBuffer
	{
		void* ptr = nullptr;
		size_t capacity = 0;
	};

	// ============================================================================
	// Thread-safe pool of pinned buffers (stack)
	// ============================================================================

	// A single pool for the entire simulation. Used from the background threads
	// of SpatialPageManagers and from the CUDA driver thread (cudaLaunchHostFunc callback).
	// All methods are thread-safe (mutex + condition_variable).
	class PinnedBufferPool
	{
	private:
		std::stack<PinnedTransferBuffer> m_available;
		std::mutex m_mutex;
		std::condition_variable m_cv;
		int m_total_count = 0;
		int m_outstanding = 0;   // acquired and not yet released
		bool m_initialized = false;

	public:
		PinnedBufferPool() = default;
		~PinnedBufferPool() { shutdown(); }

		PinnedBufferPool(const PinnedBufferPool&) = delete;
		PinnedBufferPool& operator=(const PinnedBufferPool&) = delete;

		// Allocate count pinned buffers of buffer_size bytes each
		void initialize(int count, size_t buffer_size)
		{
			std::lock_guard lock(m_mutex);

			for (int i = 0; i < count; ++i) {
				PinnedTransferBuffer buf;
				buf.capacity = buffer_size;

				cudaError_t status = cudaMallocHost(&buf.ptr, buffer_size);
				if (status != cudaSuccess) {
					throw std::runtime_error(
						std::string("PinnedBufferPool: cudaMallocHost failed: ")
						+ cudaGetErrorString(status));
				}

				m_available.push(buf);
			}

			m_total_count = count;
			m_initialized = true;
		}

		// Take a buffer from the pool. If the pool is empty, wait with a warning.
		// Rejects loudly outside the initialized lifetime — an acquire after
		// shutdown would hand out a buffer that is never freed (or crash later).
		PinnedTransferBuffer acquire()
		{
			std::unique_lock lock(m_mutex);

			if (!m_initialized) {
				throw std::runtime_error(
					"PinnedBufferPool: acquire() outside the initialized lifetime "
					"(before initialize() or after shutdown())");
			}

			if (m_available.empty()) {
				LOG_WARNING("PinnedBufferPool: all buffers busy, waiting...");

				m_cv.wait(lock, [this] { return !m_available.empty(); });
			}

			PinnedTransferBuffer buf = m_available.top();
			m_available.pop();
			++m_outstanding;
			return buf;
		}

		// Return a buffer to the pool. Called from any thread (including the CUDA driver thread).
		void release(PinnedTransferBuffer buf)
		{
			{
				std::lock_guard lock(m_mutex);
				m_available.push(buf);
				--m_outstanding;
			}
			m_cv.notify_one();
		}

		// Free all buffers. Buffers still in flight are a caller bug (the pool
		// cannot free pinned memory that a copy may still be using) — shout,
		// leak them deliberately, and free what was returned.
		void shutdown()
		{
			std::lock_guard lock(m_mutex);

			if (!m_initialized) return;

			if (m_outstanding > 0) {
				LOG_ERROR("PinnedBufferPool: shutdown with {} buffer(s) still in flight — "
				          "they are leaked; the owner must join its transfers first",
				          m_outstanding);
			}

			while (!m_available.empty()) {
				PinnedTransferBuffer buf = m_available.top();
				m_available.pop();
				if (buf.ptr) {
					cuda_utils::freePinnedMemory(buf.ptr);
				}
			}

			m_total_count = 0;
			m_outstanding = 0;
			m_initialized = false;
		}
	};
}
