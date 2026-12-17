#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/physics_aliases.h"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::lj::preparation::update_positions {

    // ========================================================================
    // Kernel for updating LJ potential positions based on molecule positions
    // Iterates over potentials in spatial order for coalesced access
    // ========================================================================
    struct UpdateLJPositionsOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal >;

        static constexpr int BLOCK_SIZE = 256;

        using Shmem = SharedLayout<
            Slot<palette::PalSitesShared>,                              // 0: sh_sites (palette site CSR prefix)
            Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,          // 1: sh_positions
            Slot<data_set::Domain*, igw::directions::COUNT>>;           // 2: sh_domains
        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];
            data_set::LJWorkspace& lj_data = domain_workspace->lj_data;

            const int thread_idx = threadIdx.x;
            const int block_size = blockDim.x;

            // Shared memory buffers (offsets from the Shmem layout)
            extern __shared__ char shared_mem[];
            palette::PalSitesShared* sh_sites = Shmem::get<0>(shared_mem);
            const data_set::TypePalette* ws_palette = &lj_data.palette;
            data_set::lj_pos_t* sh_positions = Shmem::get<1>(shared_mem);
            data_set::Domain** sh_domains = Shmem::get<2>(shared_mem);

            // ============================================================
            // STAGE 0: Load relative positions + neighbor domain pointers
            // ============================================================

            sh_sites->load_from(ws_palette, thread_idx, block_size);

            // Per-direction domain pointers, resolved ONCE per block instead of
            // per site. Entries for absent directions may be stale/null (see the
            // gate policy at window_slot_position) and are never dereferenced.
            if (thread_idx < igw::directions::COUNT) {
                sh_domains[thread_idx] = data.get_domain(domain_neighbors.neighbor_indices[thread_idx]);
            }

            __syncthreads();

            // ============================================================
            // STAGE 1: Update positions in spatial order
            // ============================================================

            const int total_lj = lj_data.win_spatial.layout.total_elements;

            PC_SAFE_LOOP_BOUND(n_lj, thread_idx == 0, data.gpu_log, domain_idx,
                total_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_UPDATE_LJ_POS_BUILD);
            for (int spatial_idx = thread_idx; spatial_idx < n_lj; spatial_idx += block_size)
            {
                // Read mol_lj_ref (coalesced); the full per-slot chain
                // (gates/park/pose/quantize) lives in lj_site_geometry.cuh.
                const data_set::mol_lj_ref lj_site_ref = lj_data.win_spatial.molecule_ref[spatial_idx];
                sh_positions[spatial_idx] = window_slot_position(
                    data, domain_idx, domain_neighbors, lj_site_ref, sh_domains, sh_sites, ws_palette);
            }

            // ============================================================
            // STAGE 2: Copy positions from shared to global memory
            // ============================================================
            __syncthreads();

            PC_SAFE_LOOP_BOUND(n_lj_copy, thread_idx == 0, data.gpu_log, domain_idx,
                total_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_UPDATE_LJ_POS_COPY);
            for (int i = thread_idx; i < n_lj_copy; i += block_size) {
                lj_data.win_spatial.position[i] = sh_positions[i];
            }
        }
    };
}
