#pragma once

#include <cuda_runtime.h>

/*******************************************************************
*  NEIGHBOR BOUNDS STRUCTURE
*******************************************************************/

namespace particle_craft::core::operations {
    struct NeighborChunkBounds {
        char2 min;
        char2 max;

        NeighborChunkBounds() = default;

        __host__ __device__ __forceinline__
            NeighborChunkBounds(const char2 min, const char2 max) : min(min), max(max) {}
    };
}