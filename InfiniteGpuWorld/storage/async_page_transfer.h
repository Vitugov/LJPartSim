#pragma once

#include "gcore/cuda_utils.h"
#include "core/error_sink.h"
#include "gcore/log_macro.h"
#include <cuda_runtime.h>
#include <thread>
#include <atomic>
#include <string>


namespace igw::storage
{
	// ============================================================================
	// AsyncPageTransfer — thread/stream/event plumbing of the paging pipelines
	// ============================================================================

	// Owns the load/save streams, the background threads and the load-completion
	// protocol (flag + event). The DOMAIN work (what to load/save, slot allocation,
	// init kernels) stays with the caller and comes in as a job callable
	// `void(cudaStream_t)`; this class contributes only the invariants around it:
	//
	//  - failure barrier: a job exception never escapes the thread — it is
	//    reported through the error sink (error_sink.h) and the completion
	//    protocol still fires (or the owner would poll the rebuild machine
	//    forever);
	//  - load completion (D3): the event marks the GPU tail of the load on the
	//    load stream (a swap orders the table upload after it, GPU-side); the flag
	//    tells the owner the HOST work is finished. A fresh (never recorded) event
	//    is already signaled — the first swap's streamWaitEvent is a no-op;
	//  - eviction ordering: launch_save enqueues the after_event wait on the save
	//    stream BEFORE the thread starts, on the calling (owner) thread.
	//
	// Single-flight per direction: the caller joins a load/save before launching
	// the next one; launch_load reports a violation via join_load()'s return.
	class AsyncPageTransfer
	{
	private:
		cudaStream_t m_load_stream = nullptr;
		cudaStream_t m_save_stream = nullptr;

		std::thread m_load_thread;
		std::thread m_save_thread;

		// True when the last launched load thread finished its body (and when no
		// load was ever launched) — join_load() is then instant.
		std::atomic<bool> m_load_done{ true };
		cudaEvent_t       m_load_done_event = nullptr;

		// Thread root: an escaping exception would terminate the process. Record
		// it (sticky last-error) and let the owner limp on.
		template<class Job>
		static void run_guarded(const char* who, Job& job, cudaStream_t stream)
		{
			try {
				job(stream);
			}
			catch (const gcore::CudaError& e) {
				LOG_ERROR(std::string(who) + " failed: " + e.what());
				report_error(static_cast<int>(e.code()), e.what());
			}
			catch (const std::exception& e) {
				LOG_ERROR(std::string(who) + " failed: " + e.what());
				report_error(-1, e.what());
			}
		}

	public:
		AsyncPageTransfer() = default;

		AsyncPageTransfer(const AsyncPageTransfer&) = delete;
		AsyncPageTransfer& operator=(const AsyncPageTransfer&) = delete;

		void initialize()
		{
			namespace cu = ::gcore::cuda_utils;
			// Two streams: loading and saving in parallel.
			cu::streamCreate(&m_load_stream);
			cu::streamCreate(&m_save_stream);
			cu::eventCreate(&m_load_done_event);
		}

		~AsyncPageTransfer()
		{
			namespace cu = ::gcore::cuda_utils;
			// Best-effort teardown: join the threads, then destroy (NOTHROW).
			if (m_load_thread.joinable()) m_load_thread.join();
			if (m_save_thread.joinable()) m_save_thread.join();
			if (m_load_done_event) {
				cu::eventDestroy(m_load_done_event);
				m_load_done_event = nullptr;
			}
			if (m_load_stream) {
				cu::streamDestroy(m_load_stream);
				m_load_stream = nullptr;
			}
			if (m_save_stream) {
				cu::streamDestroy(m_save_stream);
				m_save_stream = nullptr;
			}
		}

		// Streams (page allocation / H2D live on the load stream; the cold-path
		// eviction flush writes through the save stream on the owner thread).
		cudaStream_t load_stream() const { return m_load_stream; }
		cudaStream_t save_stream() const { return m_save_stream; }

		// ====================================================================
		// Load pipeline (D3 completion protocol)
		// ====================================================================

		bool load_done() const { return m_load_done.load(std::memory_order_acquire); }

		// GPU-ordering handle: completion of the LAST load's H2D + init kernels
		// on the load stream.
		cudaEvent_t load_done_event() const { return m_load_done_event; }

		// Join the (finished) load thread. Returns true if a thread was actually
		// joined — at a launch point that means the single-flight protocol was
		// violated (the controller should have joined after load_done()).
		bool join_load()
		{
			if (!m_load_thread.joinable()) return false;
			m_load_thread.join();
			return true;
		}

		// Run job(load_stream) on a fresh load thread under the failure barrier;
		// on success the completion event is recorded after the job (the GPU tail
		// of the load); the flag is set EVEN on failure — or the owner would poll
		// the rebuild machine forever. The caller must have joined the previous load.
		template<class Job>
		void launch_load(Job job)
		{
			if (join_load()) {
				LOG_WARNING("AsyncPageTransfer::launch_load: previous load thread still joinable (single-flight violated?) — joined");
			}
			m_load_done.store(false, std::memory_order_relaxed);
			m_load_thread = std::thread([this, job = std::move(job)]() mutable {
				namespace cu = ::gcore::cuda_utils;
				try {
					job(m_load_stream);
					// D3 completion: the event marks the GPU tail of this load on
					// the load stream (a swap orders the table upload after it).
					cu::eventRecord(m_load_done_event, m_load_stream);
				}
				catch (const gcore::CudaError& e) {
					LOG_ERROR(std::string("AsyncPageTransfer: load thread failed: ") + e.what());
					report_error(static_cast<int>(e.code()), e.what());
				}
				catch (const std::exception& e) {
					LOG_ERROR(std::string("AsyncPageTransfer: load thread failed: ") + e.what());
					report_error(-1, e.what());
				}
				m_load_done.store(true, std::memory_order_release);
			});
		}

		// ====================================================================
		// Save pipeline (eviction ordering)
		// ====================================================================

		void join_save()
		{
			if (m_save_thread.joinable()) m_save_thread.join();
		}

		// Order the save stream after after_event (the removing swap's
		// table-upload guard — stream FIFO puts the batch's D2H behind every tick
		// that could still reference the pages), then run job(save_stream) on a
		// fresh save thread under the failure barrier. The caller must have
		// joined the previous save (join_save()).
		template<class Job>
		void launch_save(cudaEvent_t after_event, Job job)
		{
			join_save();   // defensive; the caller's batch protocol already joined
			CHECK_CUDA_ERROR(cudaStreamWaitEvent(m_save_stream, after_event, 0));
			m_save_thread = std::thread([this, job = std::move(job)]() mutable {
				run_guarded("AsyncPageTransfer: save thread", job, m_save_stream);
			});
		}
	};
}
