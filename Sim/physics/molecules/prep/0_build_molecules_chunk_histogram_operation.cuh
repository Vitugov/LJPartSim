#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/helpers/chunk_coord_validator.cuh"
#include "core/log/loop_bound_check.cuh"

namespace particle_craft::physics_engine::molecules::preparation::chunk_sort {

    struct BuildChunkHistogramOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal,
            DomOps::Cfg::MOLECULES_LIMIT>;

        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
            DomOps::Cfg::CHUNKS_COUNT * sizeof(int);  // hist[]

        static constexpr int BLOCK_SIZE = 256;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count) {
            const int domain_idx = GridMap::domain_idx();

            const data_set::Domain* domain = data.get_domain(domain_idx);
            if (domain == nullptr) return;

            // Shared memory for the histogram
            __shared__ int hist[DomOps::Cfg::CHUNKS_COUNT];

            const int thread_idx = GridMap::thread_in_block_idx();
            const int block_size = GridMap::block_size();
            const int molecules_count = domain->molecules_count;

            // Initialize shared memory
            for (int i = thread_idx; i < DomOps::Cfg::CHUNKS_COUNT; i += block_size) {
                hist[i] = 0;
            }
            __syncthreads();

            const bool* leave_flags =
                data.workspaces.workspace(domain_idx)->molecules_data.transfer_helper.leave_flags;

            // Phase 1: Build the histogram (stride loop)
            PC_SAFE_LOOP_BOUND(n_mol_hist, thread_idx == 0, data.gpu_log, domain_idx,
                molecules_count, DomOps::Cfg::MOLECULES_LIMIT, core::log::LBS_MOL_CHUNK_HISTOGRAM);
            for (int molecule_idx = thread_idx; molecule_idx < n_mol_hist; molecule_idx += block_size) {
                // Skip particles that have migrated to other domains
                if (const bool is_leaving = leave_flags[molecule_idx]; is_leaving) {
                    continue;
                }

                // Get the particle position
                const float2 pos = domain->molecules.position[molecule_idx];
                assert(!DomOps::Bounds::is_outside(pos));
                const int chunk_id = ChunkCoordValidator::define_chunk_index_validated<DomOps::Grid>(
                    pos, core::log::CHUNK_CLAMP_MOL_GRID, data.gpu_log);

                // Atomically increment the counter for this chunk
                atomicAdd(&hist[chunk_id], 1);
            }
            __syncthreads();

            // Phase 2: Prefix sum to obtain the start positions
            if (thread_idx == 0) {
                auto* chunks =
                    &data.workspaces.workspace(domain_idx)->molecules_data.chunks;

                int running_sum = 0;
                for (int i = 0; i < DomOps::Cfg::CHUNKS_COUNT; i++) {
                    chunks->chunks[i] = data_set::Chunk{ static_cast<uint16_t>(running_sum), static_cast<uint16_t>(hist[i]) };
                    running_sum += hist[i];
                }
                chunks->total_elements = running_sum;
            }
        }
    };

}