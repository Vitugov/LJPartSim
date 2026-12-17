#pragma once

#include <cuda_runtime.h>
#include <concepts>

#include "kernel_launcher/grid_3d.cuh"


namespace particle_craft::kernel_launcher {

    // Concept for the traversal strategy (Traversal)
    template<typename T>
    concept TraversalConcept = requires {
        // Must have a static constexpr function CALCULATE_BLOCKS_COUNT
        { T::CALCULATE_BLOCKS_COUNT(int{}, int{}) } -> std::same_as<int>;
    };

    // Concept for the grid map (GridMap), checked against the block size of
    // the operation that uses it (MAKE_GRID may constrain BlockSize — e.g.
    // ThreadsPerDomainGrid requires divisibility).
    template<typename T, int BlockSize>
    concept GridMapConcept = requires {
        // Must have a templated static constexpr function MAKE_GRID callable
        // with the operation's block size
        { T::template MAKE_GRID<BlockSize>(int{}) } -> std::same_as<Grid3D>;
    }&& requires {
        // Must have a static device function domain_idx
        // (we can't check __device__, only its existence)
        { T::domain_idx() } -> std::same_as<int>;
    }&& requires {
        // Block-uniformity of the framework's per-thread domain guard: true =
        // the whole block shares one domain (sync-safe exit); false = partial
        // exit, the operation must be sync-free (see generic_kernel.cuh).
        { T::BLOCK_UNIFORM_DOMAIN } -> std::convertible_to<bool>;
    };

    // Concept for the operation (Operation)
    template<typename T>
    concept OperationConcept = requires {
        // Must have a type alias Data
        typename T::Data;
        // Must have a constant DYNAMIC_SHARED_MEMORY_BYTES of type size_t
        { T::DYNAMIC_SHARED_MEMORY_BYTES } -> std::convertible_to<size_t>;
        // Must have a constant BLOCK_SIZE of type int
        { T::BLOCK_SIZE } -> std::convertible_to<int>;
        // BLOCK_SIZE must be within the allowed range
            requires (T::BLOCK_SIZE >= 32 && T::BLOCK_SIZE <= 1024);
        // Must have a VALID grid map for that block size (not merely some
        // alias named GridMap)
            requires GridMapConcept<typename T::GridMap, T::BLOCK_SIZE>;
    }&& requires(const typename T::Data& data, int domains_count) {
        // Must have a static function process
        { T::process(data, domains_count) } -> std::same_as<void>;
    };

    template<int BlockSize, int ThreadsPerDomain>
    concept ThreadsPerDomainGridConcept =
        (BlockSize % ThreadsPerDomain == 0) &&
        (BlockSize % 32 == 0) &&
        (BlockSize >= 32) &&
        (BlockSize <= 1024);
}
