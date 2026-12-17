#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_launcher_concepts.h"
#include "kernel_launcher/grid_3d.cuh"


// Grid Maps - define how domains are laid out on the CUDA grid and the indexing methods.
//
// A domain is an independent unit of work containing a set of elements to process.
// Examples: a region of particles, a batch of data, an independent task, etc.
//
// Grid Maps are responsible for:
// 1. Creating the CUDA grid dimensions
// 2. Computing the domain index from thread/block coordinates
// 3. Providing helper indexing functions inside the kernels

namespace particle_craft::kernel_launcher {

    // Parallel traversal of elements within each domain.
    // Domains are distributed along the grid's Y axis, the elements of each domain are processed
    // in parallel according to the Traversal strategy
    template<class Traversal, int ElementsLimitPerDomain = 1>
    requires TraversalConcept<Traversal>
    struct PerDomainElementGrid {
        // Every thread of a block maps to the SAME domain (blockIdx.y), so the
        // framework's per-thread domain guard exits block-uniformly — any
        // __syncthreads inside the operation stays legal.
        static constexpr bool BLOCK_UNIFORM_DOMAIN = true;

        template<int BlockSize>
        static constexpr Grid3D MAKE_GRID(const unsigned int domains_count) {
            const unsigned int blocks_x = Traversal::CALCULATE_BLOCKS_COUNT(ElementsLimitPerDomain, BlockSize);
            return { blocks_x, domains_count, 1 };
        }

        __device__ __forceinline__ static int domain_idx() { return blockIdx.y; }

        __device__ __forceinline__ static int thread_in_block_idx() { return threadIdx.x; }

        __device__ __forceinline__ static int element_idx() { return blockIdx.x * blockDim.x + threadIdx.x; }

        __device__ __forceinline__ static int block_idx() { return blockIdx.x; }

        __device__ __forceinline__ static int block_size() { return blockDim.x; }
    };

    // Traversal over domains. Each thread processes one or more domains.
    // Domains are distributed across the threads of the X axis
    template<class Traversal>
    requires TraversalConcept<Traversal>
	struct PerDomainGrid {
        // One domain per THREAD: a block spans many domains, so the framework's
        // per-thread domain guard exits PARTIALLY — operations on this map must
        // be sync-free (declare BLOCK_COOPERATIVE = false).
        static constexpr bool BLOCK_UNIFORM_DOMAIN = false;

        template<int BlockSize>
        static constexpr Grid3D MAKE_GRID(const unsigned int domains_count) {
            const unsigned int blocks_x = Traversal::CALCULATE_BLOCKS_COUNT(domains_count, BlockSize);
            return { blocks_x, 1, 1 };
        }

        __device__ __forceinline__ static int domain_idx() { return blockIdx.x * blockDim.x + threadIdx.x; }

        __device__ __forceinline__ static int block_idx() { return blockIdx.x; }

        __device__ __forceinline__ static int thread_in_block_idx() { return threadIdx.x; }

        __device__ __forceinline__ static int block_size() { return blockDim.x; }
    };


    template<int ThreadsPerDomain>
    struct ThreadsPerDomainGrid {
        // A block packs several domains (block_size / ThreadsPerDomain), so the
        // framework's per-thread domain guard exits PARTIALLY — operations on
        // this map must be sync-free (declare BLOCK_COOPERATIVE = false).
        static constexpr bool BLOCK_UNIFORM_DOMAIN = false;

        // Computes the number of domains that fit in one block
        static constexpr int CALCULATE_DOMAINS_PER_BLOCK(const int block_size) {
            return block_size / ThreadsPerDomain;
        }

        template<int BlockSize>
            requires ThreadsPerDomainGridConcept<BlockSize, ThreadsPerDomain>
        static constexpr Grid3D MAKE_GRID(const unsigned int domains_count) {
            constexpr int DOMAINS_PER_BLOCK = CALCULATE_DOMAINS_PER_BLOCK(BlockSize);
            const unsigned int blocks_y = (domains_count + DOMAINS_PER_BLOCK - 1) / DOMAINS_PER_BLOCK;
            return { 1, blocks_y, 1 };
        }

        // Global domain index
        __device__ __forceinline__
            static int domain_idx() {
            const int domains_per_block = blockDim.x / ThreadsPerDomain;
            return blockIdx.y * domains_per_block + domain_in_block_idx();
        }

        // Local domain index within the block (0..DOMAINS_PER_BLOCK-1)
        __device__ __forceinline__ static int domain_in_block_idx() { return threadIdx.x / ThreadsPerDomain; }

        // Thread index within the domain (0..ThreadsPerDomain-1)
        __device__ __forceinline__ static int thread_in_domain_idx() { return threadIdx.x % ThreadsPerDomain; }

        // Thread index within the block
        __device__ __forceinline__ static int thread_in_block_idx() { return threadIdx.x; }

        // Block size
        __device__ __forceinline__ static int block_size() { return blockDim.x; }
    };
}
