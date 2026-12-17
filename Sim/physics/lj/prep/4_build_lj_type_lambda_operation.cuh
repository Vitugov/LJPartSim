#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/physics_aliases.h"
#include "core/log/loop_bound_check.cuh"
#include "physics/helpers/palette_shared.cuh"


namespace particle_craft::physics_engine::lj::preparation::build_type_lambda {

    // ========================================================================
    // Kernel for building the LjTypeLambda array for LJ potentials
    // Iterates over potentials in spatial order for coalesced access
    // ========================================================================
    struct BuildLJTypeLambdaOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal >;

        static constexpr int BLOCK_SIZE = 256;

        using Shmem = SharedLayout<
            Slot<palette::PalSitesShared>,                              // 0: sh_sites (palette site CSR prefix)
            Slot<data_set::LjTypeLambda, WinH1Ops::Cfg::LJ_LIMIT>>;     // 1: sh_type_lambda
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
            data_set::LjTypeLambda* sh_type_lambda = Shmem::get<1>(shared_mem);
            const data_set::TypePalette* ws_palette = &lj_data.palette;

            // ============================================================
            // STAGE 0: Load lookups into shared memory
            // ============================================================

            sh_sites->load_from(ws_palette, thread_idx, block_size);

            __syncthreads();

            // ============================================================
            // STAGE 1: Build LjTypeLambda in spatial order
            // ============================================================

            const int total_lj = lj_data.win_spatial.layout.total_elements;

            PC_SAFE_LOOP_BOUND(n_lj, thread_idx == 0, data.gpu_log, domain_idx,
                total_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_LJ_TYPE_LAMBDA_BUILD);
            for (int spatial_idx = thread_idx; spatial_idx < n_lj; spatial_idx += block_size)
            {
                // 1. Read mol_lj_ref (coalesced)
                const data_set::mol_lj_ref lj_site_ref = lj_data.win_spatial.molecule_ref[spatial_idx];
                const uint8_t domain_direction = lj_site_ref.get_domain_dir();
                const uint16_t mol_local_idx = lj_site_ref.get_mol_idx();
                const uint8_t lj_idx = lj_site_ref.get_lj_id();

                // 2. Get the domain and load the molecule data
                const int source_domain_idx = domain_neighbors.neighbor_indices[domain_direction];
                const data_set::Domain* source_domain = data.get_domain(source_domain_idx);

                const data_set::lambda_t mol_lambda = source_domain->molecules.lambda[mol_local_idx];

                // 3. The site's LJ PALETTE index: ref extra byte = molecule palette
                //    slot -> CSR row -> lj palette (two-tier read)
                const data_set::lj_type_t lj_type = sh_sites->lj_pal(ws_palette,
                    sh_sites->row(lj_site_ref.get_additional_data(), lj_idx));

                // 5. Assemble LjTypeLambda and write to shared (coalesced!)
                sh_type_lambda[spatial_idx] = data_set::LjTypeLambda{lj_type, mol_lambda};
            }

            // ============================================================
            // STAGE 2: Copy the data from shared to global memory
            // ============================================================
            __syncthreads();

            PC_SAFE_LOOP_BOUND(n_lj_copy, thread_idx == 0, data.gpu_log, domain_idx,
                total_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_LJ_TYPE_LAMBDA_COPY);
            for (int i = thread_idx; i < n_lj_copy; i += block_size) {
                lj_data.win_spatial.lj_type_lambda[i] = sh_type_lambda[i];
            }
        }
    };
}
