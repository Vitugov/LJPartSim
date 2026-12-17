#pragma once
#include <cuda_runtime.h>
#include "data_set/primitives/mol_ref.h"
#include "data_set/primitives/chunk.h"
#include "data_set/structures/spatial_data.h"


namespace particle_craft::physics_engine
{
    template<typename WindowType>
    __device__ __forceinline__
        void unfold_chunk_to_linear_indices(
            const WindowType& window,
            const int chunk_idx,
 //           Chunk* sh_chunks,               // Added a parameter for shared memory
            data_set::mol_ref* sh_indices)
    {
        // Load the chunk into shared memory
        const data_set::Chunk chunk = window.layout.chunks[chunk_idx];

        if (chunk.length == 0) return;

        const data_set::ChunkLoadingInfo& loading_info = window.chunks_loading_info[chunk_idx];
        const uint8_t domain_direction = loading_info.domain_direction;
        const uint16_t base_index = loading_info.source_start_index;

        for (int local_idx = 0; local_idx < chunk.length; ++local_idx) {
            const int win_idx = chunk.start + local_idx;
            sh_indices[win_idx] = data_set::mol_ref(
                domain_direction,
                static_cast<uint16_t>(base_index + local_idx)
            );
        }
    }
}

