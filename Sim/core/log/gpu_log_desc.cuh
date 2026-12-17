#pragma once

#include <cstdint>
#include "core/configs/gpu_log_config_flags.h"
#include "core/log/gpu_log_entry.h"

namespace particle_craft::core::log
{
#if PC_GPU_LOG_ENABLED

    /**
     * GPU log buffer descriptor (passed into kernels)
     * INVARIANT: tick must be updated before each kernel launch
     * via get_descriptor() after set_tick()
     */
    struct GpuLogBufferDesc {
        GpuLogEntry* dev_entries;  // Pointer to the entries buffer (device)
        uint32_t* dev_tail;     // Pointer to the entry counter (device)
        uint32_t* dev_dropped;  // Pointer to the dropped-entry counter (device)
        uint32_t     capacity;     // Buffer size
        uint32_t     tick;         // Current frame/iteration
        // D7 (two-layer): OR'd into a logged domain_idx to tag its layer WITHOUT
        // changing the record format — 0 for front, 0x80000000 (high bit) for
        // back. Host→kernel plumbing only; the GpuLogEntry layout is untouched.
        // Set by WorldSimulationManager per layer; active-slot indices are small
        // (<= active capacity) so the high bit is always free.
        uint32_t     layer_bit = 0;

        __host__ __device__ __forceinline__ bool valid() const {
            return dev_entries != nullptr
                && dev_tail != nullptr
                && dev_dropped != nullptr
                && capacity > 0;
        }

        // D7: tag a domain (active-slot) index with the current layer bit before
        // logging it. Used only at push_fields sites that log a domain index.
        __host__ __device__ __forceinline__ uint32_t encode_dom(uint32_t domain_idx) const {
            return domain_idx | layer_bit;
        }

#if defined(__CUDACC__) || defined(__INTELLISENSE__)
        /**
         * Pack blockIdx (x | y<<16)
         */
        __device__ __forceinline__ uint32_t pack_block() const {
            return blockIdx.x | (blockIdx.y << 16);
        }

        /**
         * Pack threadIdx (x | y<<16)
         */
        __device__ __forceinline__ uint32_t pack_thread() const {
            return threadIdx.x | (threadIdx.y << 16);
        }

        /**
         * Write an entry into the buffer (from any thread)
         * Drop-new: on overflow we increment dev_dropped
         */
        __device__ __forceinline__ void push(const GpuLogEntry& entry) const {
            const uint32_t pos = atomicAdd(dev_tail, 1u);
            if (pos < capacity) {
                dev_entries[pos] = entry;
            }
            else {
                atomicAdd(dev_dropped, 1u);
            }
        }

        /**
         * Write only from lane 0 in the warp
         */
        __device__ __forceinline__ void push_warp0(const GpuLogEntry& entry) const {
            if ((threadIdx.x & 31) == 0) {
                push(entry);
            }
        }

        /**
         * Convenience method: assemble an entry and write it (from any thread)
         */
        __device__ __forceinline__ void push_fields(
            uint32_t code,
            uint32_t a,
            uint32_t b,
            uint32_t c,
            uint32_t d) const
        {
            GpuLogEntry e;
            e.code = code;
            e.tick = tick;
            e.block = pack_block();
            e.thread = pack_thread();
            e.a = a; e.b = b; e.c = c; e.d = d;
            push(e);
        }

        /**
         * Convenience method: assemble an entry and write it only from lane 0
         */
        __device__ __forceinline__ void push_warp0_fields(
            uint32_t code,
            uint32_t a,
            uint32_t b,
            uint32_t c,
            uint32_t d) const
        {
            if ((threadIdx.x & 31) == 0) {
                push_fields(code, a, b, c, d);
            }
        }
#endif // __CUDACC__ || __INTELLISENSE__
    };

#else  // PC_GPU_LOG_ENABLED == 0

    // Stub for builds with logging disabled: same signatures, empty bodies.
    // IMPORTANT: the methods are called from device kernels (push_fields inside guards), so the stub MUST
    // be device-callable — just like the full version. Empty bodies + __forceinline__ → DCE removes both
    // the call and the argument preparation. (Previously this was a host-only inline — it compiled only
    // because the flag was always 1; switching it to 0 exposed this.)
    struct GpuLogBufferDesc {
        // D7 parity with the enabled build: the host sets .layer_bit on both
        // builds; the stub simply ignores it (no records are written).
        uint32_t layer_bit = 0;

        __host__ __device__ __forceinline__ bool valid() const { return false; }

        // D7 parity with the enabled build (call sites reference it unconditionally).
        __host__ __device__ __forceinline__ uint32_t encode_dom(uint32_t domain_idx) const { return domain_idx; }

        __host__ __device__ __forceinline__ void push(const void*) const {}
        __host__ __device__ __forceinline__ void push_warp0(const void*) const {}

        __host__ __device__ __forceinline__ void push_fields(
            uint32_t, uint32_t, uint32_t, uint32_t, uint32_t) const {
        }

        __host__ __device__ __forceinline__ void push_warp0_fields(
            uint32_t, uint32_t, uint32_t, uint32_t, uint32_t) const {
        }
    };

#endif // PC_GPU_LOG_ENABLED

}