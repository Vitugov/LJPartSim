#pragma once

#include <cuda_runtime.h>
#include "core/log/gpu_log_desc.cuh"
#include "core/log/gpu_log_entry.h"

namespace particle_craft::physics_engine
{
    /**
     * Chunk coordinate validator with clamp logging.
     *
     * Operations — GridOperations<Config> or InteractionWindowOperations<Config>,
     * both provide:
     *   - define_chunk_coords_no_clamp(float2) -> char2
     *   - is_valid_chunk(char2) -> bool
     *   - clamp_chunk_coords(char2) -> char2
     *   - chunk_coords_to_index(char2) -> uint16_t
     */
    struct ChunkCoordValidator
    {
#if defined(__CUDACC__) || defined(__INTELLISENSE__)
        /**
         * Determines the chunk index from a position with validation.
         * If the raw coordinates are invalid — logs and clamps.
         * Returns a guaranteed-valid linear chunk index.
         *
         * @tparam Operations  GridOperations<Config> or InteractionWindowOperations<Config>
         * @param  log_code    code for gpu_log (GpuLogCode), lets you distinguish the call-site
         * @param  gpu_log     GPU log-buffer descriptor
         */
        template<typename Operations>
        __device__ __forceinline__
        static uint16_t define_chunk_index_validated(
            const float2 position,
            const uint32_t log_code,
            const core::log::GpuLogBufferDesc& gpu_log)
        {
            const char2 raw = Operations::pos_to_chunk_coords_raw(position);

            if (Operations::is_valid_chunk(raw)) {
                return Operations::chunk_coords_to_index(raw);
            }

            // Coordinates are invalid — clamp and log
            const char2 clamped = Operations::clamp_chunk_coords(raw);

            gpu_log.push_fields(
                log_code,
                __float_as_uint(position.x),
                __float_as_uint(position.y),
                static_cast<uint32_t>(static_cast<uint8_t>(raw.x)) |
                    (static_cast<uint32_t>(static_cast<uint8_t>(raw.y)) << 8) |
                    (static_cast<uint32_t>(static_cast<uint8_t>(clamped.x)) << 16) |
                    (static_cast<uint32_t>(static_cast<uint8_t>(clamped.y)) << 24),
                0u
            );

            return Operations::chunk_coords_to_index(clamped);
        }
#endif  // __CUDACC__ || __INTELLISENSE__
    };
}
