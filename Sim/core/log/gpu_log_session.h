#pragma once

#include <cuda_runtime.h>
#include <functional>
#include "core/log/gpu_log_entry.h"
#include "core/log/gpu_log_settings.h"
#include "core/log/gpu_log_desc.cuh"
#include "gcore/d_array.h"
#include "gcore/h_array.h"

namespace particle_craft::core::log
{
#if PC_GPU_LOG_ENABLED

    /**
     * RAII session for GPU logging
     *
     * LIFETIME:
     * - Created AFTER LogSession (CPU log)
     * - Destroyed BEFORE LogSession (so flush can still write to the CPU log)
     *
     * THREADING:
     * - Uses a separate CUDA stream for asynchronous operations
     * - flush() synchronizes only this stream, without blocking others
     *
     * USAGE:
     * - Create in SimulationInitializer
     * - Call flush_if_needed() at the end of each frame/iteration
     * - Pass get_descriptor() into kernels via parameters
     */
    class GpuLogSession {
    private:
        // ✅ Explicit using for the types
        using d_array_entry = gcore::d_array<GpuLogEntry>;
        using d_array_uint = gcore::d_array<uint32_t>;
        using h_array_entry = gcore::h_array<GpuLogEntry>;
        using h_array_uint = gcore::h_array<uint32_t>;

        // RAII wrappers for GPU memory
        d_array_entry dev_entries_;    // Device entries buffer
        d_array_uint dev_tail_;        // Device entry counter
        d_array_uint dev_dropped_;     // Device dropped counter
        h_array_entry host_entries_;   // Host buffer (pinned) for copying

        // Pinned ping-pong slots for the per-frame async tail snapshot. flush_if_needed
        // queues a non-blocking D2H copy of dev_tail_ into one slot and reads the OTHER
        // slot (filled a previous frame) to decide whether to flush — so detection never
        // drains the null stream. Reading slot[f^1] while writing slot[f] keeps it race-free.
        h_array_uint host_tail_;       // 2 entries: tail snapshots (pinned)
        unsigned flush_parity_;        // slot to WRITE this frame (toggles each call)

        // Flush-time counter snapshot (pinned): tail + dropped, copied on stream_
        // behind the ordering event (see do_flush).
        h_array_uint host_counters_;   // 2 entries: [0]=tail, [1]=dropped

        cudaStream_t stream_;        // Separate stream for the GPU log

        // L11 (pre-D2): do_flush must order its reads after the SIM work that
        // writes the log buffer. With no ordering stream set it falls back to
        // synchronous null-stream copies — correct only while the sim stream is
        // BLOCKING. The initializer injects the sim stream right after creating
        // it (and clears it before destroying it), making the ordering explicit
        // and D2-proof: an event recorded on the ordering stream is waited on by
        // stream_ before any counter/entry read.
        cudaStream_t order_stream_ = nullptr;
        cudaEvent_t  order_event_  = nullptr;

        // Optional drain destination override (see set_sink).
        std::function<void(const GpuLogEntry*, uint32_t, uint32_t, bool)> sink_;

    public:
        /**
         * Creates a GPU log session with the given configuration
         * Creates a separate CUDA stream for asynchronous operations
         *
         * @param config GPU log configuration
         * @throws std::runtime_error on CUDA errors
         */
        explicit GpuLogSession(const GpuLogConfig& config);

        /**
         * Destructor: final flush, stream destruction, memory release
         * All CUDA resources are freed automatically via RAII
         */
        ~GpuLogSession() noexcept;

        // Disallow copy and move
        GpuLogSession(const GpuLogSession&) = delete;
        GpuLogSession& operator=(const GpuLogSession&) = delete;
        GpuLogSession(GpuLogSession&&) = delete;
        GpuLogSession& operator=(GpuLogSession&&) = delete;

        /**
         * Get a descriptor to pass into kernels
         * @param tick Current frame/iteration (must be up to date!)
         */
        GpuLogBufferDesc get_descriptor(uint32_t tick);

        /**
         * Inject the stream whose kernels write the log buffer (the sim stream).
         * do_flush records an event on it and orders all its reads after that
         * event. Pass nullptr before destroying the injected stream (teardown
         * falls back to null-stream ordering).
         */
        void set_ordering_stream(cudaStream_t stream) { order_stream_ = stream; }

        /**
         * Drain sink parameterization (energymeter, plan §A П.7): a second
         * session instance reuses the WHOLE delivery tract (buffer, ordering
         * event, ping-pong detection, pinned copy) and only the drain
         * destination differs. Default (no sink) = format to the CPU log —
         * the diagnostics session is unchanged. The sink runs on the flushing
         * (owner) thread and receives the drained entries in buffer order.
         */
        using DrainSink = std::function<void(
            const GpuLogEntry* entries, uint32_t count, uint32_t dropped, bool overflow)>;
        void set_sink(DrainSink sink) { sink_ = std::move(sink); }

        /**
         * Flush the buffer if there are entries
         * Synchronizes only its own stream, without blocking other operations
         * Automatically zeroes the buffer after flush
         */
        void flush_if_needed();

        /**
         * Forced flush (even if the buffer is empty)
         */
        void flush();

    private:
        /**
         * Internal flush method
         */
        void do_flush();
    };

#else  // PC_GPU_LOG_ENABLED == 0

    // ========== STUB for the Release build ==========

    class GpuLogSession {
    public:
        explicit GpuLogSession(const GpuLogConfig&) {}
        ~GpuLogSession() noexcept = default;

        GpuLogSession(const GpuLogSession&) = delete;
        GpuLogSession& operator=(const GpuLogSession&) = delete;
        GpuLogSession(GpuLogSession&&) = delete;
        GpuLogSession& operator=(GpuLogSession&&) = delete;

        GpuLogBufferDesc get_descriptor(uint32_t) const { return {}; }
        void set_ordering_stream(cudaStream_t) {}
        using DrainSink = std::function<void(
            const GpuLogEntry*, uint32_t, uint32_t, bool)>;
        void set_sink(DrainSink) {}
        void flush_if_needed() {}
        void flush() {}
    };

#endif  // PC_GPU_LOG_ENABLED

}
