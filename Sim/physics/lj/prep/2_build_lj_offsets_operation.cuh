#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "core/common/base_prefix_sum.cuh"


namespace particle_craft::physics_engine::lj::preparation::offsets {

    using particle_craft::physics_engine::build_chunk_prefix_sum;

    // ========================================================================
    // Kernel for building offsets from histograms (AOS Chunk layout)
    // Processes all three histograms (spatial, domain, molecular)
    // Reads chunks[i].length, writes chunks[i] = {start, length}
    // ========================================================================
    struct BuildLJOffsetsOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal>;

        static constexpr int BLOCK_SIZE = 256;

        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
            (BLOCK_SIZE / 32) * sizeof(int) +     // warp_sums[] in build_chunk_prefix_sum
            sizeof(int);                          // sh_running_total in build_chunk_prefix_sum

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            data_set::LJWorkspace& lj_data = domain_workspace->lj_data;

            // ================================================================
            // Build offsets for the spatial histogram (64 elements). Capped to the WINDOW LJ buffer:
            // a high-density / multi-site pile-up can otherwise push total_elements past LJ_LIMIT and
            // corrupt adjacent workspace fields (the Benzene flow+gravity crash).
            // ================================================================
            build_chunk_prefix_sum<BLOCK_SIZE, WinH1Ops::Cfg::LJ_LIMIT>(
                lj_data.win_spatial.layout.chunks,
                WinH1Ops::Cfg::CHUNKS_COUNT,
                &lj_data.win_spatial.layout.total_elements
            );

            // ================================================================
            // Build offsets for the domain histogram (36 elements). Capped to the DOMAIN LJ buffer.
            // ================================================================
            build_chunk_prefix_sum<BLOCK_SIZE, DomOps::Cfg::LJ_LIMIT>(
                lj_data.dom_spatial.layout.chunks,
                DomOps::Cfg::CHUNKS_COUNT,
                &lj_data.dom_spatial.layout.total_elements
            );

            // ================================================================
            // Build offsets for the molecular histogram (variable length).
            // part_count is already filled in by build_lj_histograms. Since bond prep §2
            // the molecular spans hold FULL per-molecule site counts (H2 molecules incl.
            // sites outside the H1 window) — capacity is the H2 element space.
            // ================================================================
            build_chunk_prefix_sum<BLOCK_SIZE, WinH2Ops::Cfg::LJ_LIMIT>(
                lj_data.win_molecular.layout.chunks,
                lj_data.win_molecular.layout.part_count,
                &lj_data.win_molecular.layout.total_elements
            );

            // ================================================================
            // Sentinel init of the molecular -> win_spatial mapping (bond prep §2):
            // every slot starts as "not in the H1 window"; the scatter's canonical
            // copy-out overwrites exactly the placed sites. Riding this launch keeps
            // the fill behind a global barrier before the scatter reads/writes it.
            // ================================================================
            const int thread_idx = threadIdx.x;
            for (int i = thread_idx; i < WinH2Ops::Cfg::LJ_LIMIT; i += BLOCK_SIZE) {
                lj_data.win_molecular.to_win_spatial[i] = data_set::LjDataH1ByMolH2::TO_WIN_SPATIAL_NONE;
            }
        }
    };
}
