#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/physics_aliases.h"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::lj::preparation::domain_indices {

    // ========================================================================
    // Kernel for building the domain -> spatial index mapping
    // Uses Rank calculation for coalesced writes
    // ========================================================================
    struct BuildDomainSpatialIndicesOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal >;

        static constexpr int BLOCK_SIZE = 256;

        using Shmem = SharedLayout<
            Slot<uint32_t, DomOps::Cfg::LJ_LIMIT>>;           // 0: sh_domain_spatial_indices
        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            data_set::LJWorkspace& lj_data = domain_workspace->lj_data;

            const int thread_idx = threadIdx.x;
            const int block_size = blockDim.x;

            // Shared memory buffer (offset from the Shmem layout)
            extern __shared__ char shared_mem[];
            uint32_t* sh_domain_spatial_indices = Shmem::get<0>(shared_mem);

            // ============================================================
            // STAGE 1: Build domain_spatial_indices in shared memory
            // ============================================================

            // The per-chunk writes below land at dom_offset+rank in [0, total_lj_in_domain); both the
            // shared and global domain-spatial buffers hold LJ_PER_DOMAIN_LIMIT — shout if exceeded and
            // clamp every index to the buffer (n_dom_lj) so a spike can't walk off the array.
            PC_SAFE_LOOP_BOUND(n_dom_lj, thread_idx == 0, data.gpu_log, domain_idx,
                lj_data.dom_spatial.layout.total_elements, core::config::lj::PER_DOMAIN_LIMIT,
                core::log::LBS_DOM_SPATIAL_INDICES);
            for (int dom_chunk_idx = thread_idx; dom_chunk_idx < DomOps::Cfg::CHUNKS_COUNT; dom_chunk_idx += block_size)
            {
                const data_set::Chunk dom_chunk = lj_data.dom_spatial.layout.chunks[dom_chunk_idx];
                const int dom_offset = dom_chunk.start;
                const int dom_count = dom_chunk.length;

                // Convert dom_chunk_idx to domain coordinates
                const char2 dom_chunk_coords = DomOps::Grid::chunk_index_to_coords(dom_chunk_idx);

                // Convert domain coordinates to window coordinates
                const char2 win_chunk_coords = WinH1Ops::Window::domain_to_window_chunk(dom_chunk_coords);

                // Convert window coordinates to a linear win_chunk_idx
                const uint8_t win_chunk_idx = WinH1Ops::Grid::chunk_coords_to_index(win_chunk_coords);

                // Get the offset for the window chunk
                const int win_offset = lj_data.win_spatial.layout.chunks[win_chunk_idx].start;

                // Iterate over all potentials of this domain chunk
                for (int rank = 0; rank < dom_count; rank++) {
                    const int dom_idx = dom_offset + rank;
                    if (dom_idx >= n_dom_lj) continue;   // clamp to buffer (excess already logged)
                    const uint16_t spatial_idx = static_cast<uint16_t>(win_offset + rank);

                    sh_domain_spatial_indices[dom_idx] = spatial_idx;
                }
            }

            __syncthreads();

            // ============================================================
            // STAGE 2: Copy from shared to global memory (coalesced)
            // ============================================================
            // Build both dom_spatial mappings in one coalesced pass:
            //   to_win_spatial[dom_idx] -> win_spatial_idx (the spatial index just computed);
            //   to_molecule[dom_idx]    -> the enriched mol_scatter_ref (mol_ref + lj_rank + mol_type),
            //                              gathered from win_spatial.molecule_ref (written by the
            //                              earlier scatter pass). This is the dom_idx-keyed reverse map
            //                              the fused force kernel reads instead of the scattered
            //                              molecule_ref[win_spatial_idx] gather + per-site mol_type read.

            for (int i = thread_idx; i < n_dom_lj; i += block_size) {
                const uint16_t spatial_idx = static_cast<uint16_t>(sh_domain_spatial_indices[i]);
                lj_data.dom_spatial.to_win_spatial[i] = spatial_idx;
                lj_data.dom_spatial.to_molecule[i] = lj_data.win_spatial.molecule_ref[spatial_idx];
            }
        }
    };
}
