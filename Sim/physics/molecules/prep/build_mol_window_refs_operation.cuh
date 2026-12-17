#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "physics/molecules/prep/unfold_chunk_indices.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/physics_aliases.h"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::molecules::preparation::mol_refs {

    // ========================================================================
    // Kernel for building the array of window molecule references
    // Unfolds the chunk-based molecule window structure into a linear array.
    // Runs at the TAIL of molecules prep (right after the IW build): the flat
    // H2 reference list is a molecules-level product — fresh after BOTH ring
    // preps (Settle + TrailingSettle), so post-sort consumers (LJ prep,
    // coulomb window, bond resolve) always see the current layout.
    // ========================================================================
    struct BuildMolWindowRefsOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal,
            WinH2Ops::Cfg::CHUNKS_COUNT>;

        static constexpr int BLOCK_SIZE = 128;

        using Shmem = SharedLayout<
            Slot<data_set::mol_ref, WinH2Ops::Cfg::MOLECULES_LIMIT>>;   // 0: sh_mol_refs
        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            const data_set::WinDataH2& mol_window = domain_workspace->molecules_data.window;

            // Early exit if the window is empty
            const int total_mols = mol_window.layout.total_elements;
            if (total_mols == 0) return;

            data_set::LJWorkspace& lj_data = domain_workspace->lj_data;

            const int thread_idx = threadIdx.x;
            const int block_size = blockDim.x;

            // Shared memory buffer (offset from the Shmem layout)
            extern __shared__ char shared_mem[];
            data_set::mol_ref* sh_mol_refs = Shmem::get<0>(shared_mem);

            // ============================================================
            // STAGE 1: Unfold the molecule window chunks into shared memory
            // ============================================================

            for (int chunk_idx = thread_idx; chunk_idx < WinH2Ops::Cfg::CHUNKS_COUNT; chunk_idx += block_size)
            {
                unfold_chunk_to_linear_indices(mol_window, chunk_idx, sh_mol_refs);
            }

            // ============================================================
            // STAGE 2: Copy the data from shared to global memory
            // ============================================================
            __syncthreads();

            PC_SAFE_LOOP_BOUND(n_mols, thread_idx == 0, data.gpu_log, domain_idx,
                total_mols, WinH2Ops::Cfg::MOLECULES_LIMIT, core::log::LBS_MOL_WINDOW_REFS);
            for (int i = thread_idx; i < n_mols; i += block_size) {
                lj_data.win_molecular.mol_refs[i] = sh_mol_refs[i];
            }
        }
    };
}
