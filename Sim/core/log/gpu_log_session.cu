#include "core/log/gpu_log_session.h"
#include "gcore/log_session.h"
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include <stdexcept>

namespace particle_craft::core::log
{
#if PC_GPU_LOG_ENABLED

    GpuLogSession::GpuLogSession(const GpuLogConfig& config)
        : flush_parity_(0)
        , stream_(nullptr) 
    {
        // Create a separate stream for the GPU log (non-blocking)
        CHECK_CUDA_ERROR(cudaStreamCreateWithFlags(&stream_, cudaStreamNonBlocking));

        // Allocate memory via RAII
        dev_entries_.allocate(config.capacity);
        dev_tail_.allocate(1);
        dev_dropped_.allocate(1);
        host_entries_.allocate(config.capacity);

        // Pinned ping-pong slots for the async tail snapshot; start "empty" so the
        // first frames never trigger a spurious flush before any copy has landed.
        host_tail_.allocate(2);
        host_tail_.data()[0] = 0;
        host_tail_.data()[1] = 0;

        // Flush-time counter snapshot + the ordering event (see do_flush).
        host_counters_.allocate(2);
        host_counters_.data()[0] = 0;
        host_counters_.data()[1] = 0;
        CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&order_event_, cudaEventDisableTiming));

        // Zero the counters
        CHECK_CUDA_ERROR(cudaMemsetAsync(dev_tail_.data(), 0, sizeof(uint32_t), stream_));
        CHECK_CUDA_ERROR(cudaMemsetAsync(dev_dropped_.data(), 0, sizeof(uint32_t), stream_));
        CHECK_CUDA_ERROR(cudaStreamSynchronize(stream_));

        LOG_DEBUG("GpuLogSession created (capacity: {} entries, {} MB, stream: {})",
            dev_entries_.size(),
            (dev_entries_.size() * sizeof(GpuLogEntry)) / (1024 * 1024),
            reinterpret_cast<void*>(stream_));
    }

    GpuLogSession::~GpuLogSession() noexcept
    {
        try {
            // Final flush (best-effort)
            do_flush();

            // Destroy the stream and the ordering event
            if (order_event_) {
                cudaEventDestroy(order_event_);
                order_event_ = nullptr;
            }
            if (stream_) {
                cudaStreamDestroy(stream_);
                stream_ = nullptr;
            }

            // dev_entries_, dev_tail_, dev_dropped_, host_entries_
            // are freed automatically via the d_array/h_array destructors

            LOG_DEBUG("GpuLogSession destroyed");
        }
        catch (...) {
            // Suppress all exceptions in the destructor
        }
    }

    GpuLogBufferDesc GpuLogSession::get_descriptor(uint32_t tick)
    {
        return GpuLogBufferDesc{
            dev_entries_.data(),
            dev_tail_.data(),
            dev_dropped_.data(),
            static_cast<uint32_t>(dev_entries_.size()),
            tick
        };
    }

    void GpuLogSession::flush_if_needed()
    {
        // Per-frame DETECTION must not drain the GPU. A synchronous cudaMemcpy of the
        // 4-byte tail on the null stream forces the WHOLE frame of kernels to finish
        // before returning — every frame, even when nothing was logged. That single
        // readback was the dominant per-frame stall (≈51% GPU idle; see the sync
        // profiling report). Instead we snapshot dev_tail_ asynchronously on the
        // non-blocking log stream and read the value that landed a previous frame.
        //
        // No messages can be lost: dev_tail_ is only reset inside do_flush(), so a tail
        // that goes >0 stays >0 until flushed — detecting it one frame late merely DELAYS
        // the flush. do_flush() itself re-reads the up-to-date tail behind a real ordering
        // barrier (an event on the injected sim stream), so it always captures every
        // written entry.
        //
        // Ping-pong of two pinned slots makes it race-free: we READ slot (parity^1),
        // filled by an earlier frame's now-complete copy, while we WRITE slot (parity).
        const unsigned write_slot = flush_parity_ & 1u;
        const unsigned read_slot  = write_slot ^ 1u;

        if (host_tail_.data()[read_slot] > 0) {
            do_flush();   // rare: only when a kernel actually logged something
        }

        // Queue the next snapshot (non-blocking, no host wait, no null-stream drain).
        // If do_flush ran, dev_tail_ was just reset on stream_, so this copy — also on
        // stream_ — observes 0 and won't re-trigger next frame.
        CHECK_CUDA_ERROR(cudaMemcpyAsync(
            host_tail_.data() + write_slot,
            dev_tail_.data(),
            sizeof(uint32_t),
            cudaMemcpyDeviceToHost,
            stream_
        ));

        flush_parity_ = read_slot;   // next frame writes the other slot
    }

    void GpuLogSession::flush()
    {
        do_flush();
    }

    void GpuLogSession::do_flush()
    {
        // Get the CPU logger (throw if not available). A sink-parameterized
        // session (energymeter) drains into its sink instead and does not
        // require the CPU logger.
        auto* cpu_logger = gcore::log::LogSession::current_logger();
        if (!cpu_logger && !sink_) {
            throw std::runtime_error(
                "GpuLogSession::flush() called but CPU logger not available! "
                "Ensure LogSession is created before GpuLogSession."
            );
        }

        // Ordering barrier (L11, pre-D2): the counters/entries are written by
        // kernels on the SIM stream. With the ordering stream injected, the reads
        // below are ordered after it explicitly: record an event on it and make
        // stream_ wait — no null-stream drain, no reliance on the sim stream
        // being BLOCKING (which D2 will eventually remove).
        // Fallback (no ordering stream, e.g. teardown after the sim stream is
        // destroyed): synchronous null-stream copies — these drain all blocking
        // streams, which is exactly the legacy pre-D2 guarantee.
        uint32_t tail = 0;
        uint32_t dropped = 0;

        if (order_stream_ != nullptr) {
            CHECK_CUDA_ERROR(cudaEventRecord(order_event_, order_stream_));
            CHECK_CUDA_ERROR(cudaStreamWaitEvent(stream_, order_event_, 0));

            CHECK_CUDA_ERROR(cudaMemcpyAsync(
                &host_counters_.data()[0], dev_tail_.data(),
                sizeof(uint32_t), cudaMemcpyDeviceToHost, stream_));
            CHECK_CUDA_ERROR(cudaMemcpyAsync(
                &host_counters_.data()[1], dev_dropped_.data(),
                sizeof(uint32_t), cudaMemcpyDeviceToHost, stream_));
            CHECK_CUDA_ERROR(cudaStreamSynchronize(stream_));

            tail = host_counters_.data()[0];
            dropped = host_counters_.data()[1];
        }
        else {
            CHECK_CUDA_ERROR(cudaMemcpy(
                &tail,
                dev_tail_.data(),
                sizeof(uint32_t),
                cudaMemcpyDeviceToHost
            ));

            CHECK_CUDA_ERROR(cudaMemcpy(
                &dropped,
                dev_dropped_.data(),
                sizeof(uint32_t),
                cudaMemcpyDeviceToHost
            ));
        }

        if (tail == 0) {
            return;  // No entries
        }

        // Check for overflow
        const uint32_t capacity = static_cast<uint32_t>(dev_entries_.size());
        const uint32_t count = (tail > capacity) ? capacity : tail;
        const bool overflow = (tail > capacity);

        // Asynchronously copy the entries into pinned memory (host_entries_)
        CHECK_CUDA_ERROR(cudaMemcpyAsync(
            host_entries_.data(),
            dev_entries_.data(),
            count * sizeof(GpuLogEntry),
            cudaMemcpyDeviceToHost,
            stream_
        ));

        // Synchronize the stream to read the entries
        CHECK_CUDA_ERROR(cudaStreamSynchronize(stream_));

        // Sink-parameterized session: hand the drained entries over and skip
        // the CPU-log formatting entirely (the sink owns overflow reporting).
        if (sink_) {
            sink_(host_entries_.data(), count, dropped, overflow);

            CHECK_CUDA_ERROR(cudaMemsetAsync(dev_tail_.data(), 0, sizeof(uint32_t), stream_));
            CHECK_CUDA_ERROR(cudaMemsetAsync(dev_dropped_.data(), 0, sizeof(uint32_t), stream_));
            CHECK_CUDA_ERROR(cudaStreamSynchronize(stream_));
            return;
        }

        // Format and output the entries
        for (uint32_t i = 0; i < count; ++i) {
            const GpuLogEntry& entry = host_entries_.data()[i];

            // Decode blockIdx and threadIdx
            const uint32_t block_x = entry.block & 0xFFFF;
            const uint32_t block_y = entry.block >> 16;
            const uint32_t thread_x = entry.thread & 0xFFFF;
            const uint32_t thread_y = entry.thread >> 16;

            // Output to the CPU log
            cpu_logger->info(
                "[GPU][tick={}][{}][b=({},{}),t=({},{})] a={}, b={}, c={}, d={}",
                entry.tick,
                decode_gpu_log_code(entry.code),
                block_x, block_y,
                thread_x, thread_y,
                entry.a, entry.b, entry.c, entry.d
            );
        }

        // Overflow warning
        if (overflow) {
            cpu_logger->warn(
                "[GPU] Buffer overflow: {} entries written, capacity: {}, dropped: {}",
                tail, capacity, dropped
            );
        }
        else if (dropped > 0) {
            cpu_logger->warn("[GPU] Dropped {} entries due to overflow", dropped);
        }

        // Asynchronously zero the counters
        CHECK_CUDA_ERROR(cudaMemsetAsync(dev_tail_.data(), 0, sizeof(uint32_t), stream_));
        CHECK_CUDA_ERROR(cudaMemsetAsync(dev_dropped_.data(), 0, sizeof(uint32_t), stream_));

        // Synchronize the stream
        CHECK_CUDA_ERROR(cudaStreamSynchronize(stream_));
    }

#endif  // PC_GPU_LOG_ENABLED

}