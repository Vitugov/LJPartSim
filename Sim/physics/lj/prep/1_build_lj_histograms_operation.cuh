#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "physics/molecules/prep/unfold_chunk_indices.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/physics_aliases.h"
#include "physics/helpers/chunk_coord_validator.cuh"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::lj::preparation::histograms {

    // Optimized function to compute the mask of threads sharing the same digit value
    __device__ __forceinline__ unsigned int compute_digit_mask(uint8_t digit) {
        unsigned int active_mask = __activemask();  // Get actually active threads
        unsigned int group_mask = active_mask;      // Start with active threads only

        #pragma unroll
        for (int bit = 0; bit < 8; bit++) {
            bool my_bit = (digit >> bit) & 1;
            unsigned int ballot_ones = __ballot_sync(active_mask, my_bit);
            group_mask &= ballot_ones ^ (my_bit ? 0u : ~0u);
        }

        return group_mask;
    }

    struct BuildLJHistogramsOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal,
            WinH1Ops::Cfg::CHUNKS_COUNT>;

        static constexpr int BLOCK_SIZE = 256;

        using Shmem = SharedLayout<
            Slot<data_set::mol_ref, WinH2Ops::Cfg::MOLECULES_LIMIT>,    // 0: sh_mol_indices
            Slot<int, WinH1Ops::Cfg::CHUNKS_COUNT>,           // 1: sh_spatial_hist
            Slot<int, DomOps::Cfg::CHUNKS_COUNT>,             // 2: sh_domain_hist
            Slot<int, WinH2Ops::Cfg::MOLECULES_LIMIT>,        // 3: sh_molecular_hist
            Slot<palette::PalSitesShared>>;                   // 4: sh_sites (palette site CSR prefix)
        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            const int thread_idx = threadIdx.x;

            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            const data_set::WinDataH2& mol_window = domain_workspace->molecules_data.window;
            const int total_mols_in_window = mol_window.layout.total_elements;
            const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];

            // Shared memory buffers (offsets from the Shmem layout)
            extern __shared__ char shared_mem[];

            data_set::mol_ref* sh_mol_indices = Shmem::get<0>(shared_mem);
            int* sh_spatial_hist = Shmem::get<1>(shared_mem);
            int* sh_domain_hist = Shmem::get<2>(shared_mem);
            int* sh_molecular_hist = Shmem::get<3>(shared_mem);
            palette::PalSitesShared* sh_sites = Shmem::get<4>(shared_mem);
            const data_set::TypePalette* ws_palette = &domain_workspace->lj_data.palette;

            const int block_size = blockDim.x;

            // ============================================================
            // STAGE 0: Load lookups into shared memory
            // ============================================================

            // Stage the window palette's site CSR prefix (palette_shared.cuh)
            sh_sites->load_from(ws_palette, thread_idx, block_size);

            // Initialize the spatial histogram
            for (int i = thread_idx; i < WinH1Ops::Cfg::CHUNKS_COUNT; i += block_size) {
                sh_spatial_hist[i] = 0;
            }

            __syncthreads();

            // ============================================================
            // STAGE 1: Unfold the molecule window chunks into a linear array
            // ============================================================

            for (int chunk_idx = thread_idx; chunk_idx < WinH2Ops::Cfg::CHUNKS_COUNT; chunk_idx += block_size)
            {
                unfold_chunk_to_linear_indices(mol_window, chunk_idx, sh_mol_indices);
            }
            __syncthreads();

            // ============================================================
            // STAGE 2: Build the histograms
            // ============================================================

            PC_SAFE_LOOP_BOUND(n_win_mols, thread_idx == 0, data.gpu_log, domain_idx,
                total_mols_in_window, WinH2Ops::Cfg::MOLECULES_LIMIT, core::log::LBS_LJ_HIST_MOLS);
            for (int mol_win_idx = thread_idx; mol_win_idx < n_win_mols; mol_win_idx += block_size)
            {
                const data_set::mol_ref mol_info = sh_mol_indices[mol_win_idx];
                const uint8_t domain_direction = mol_info.get_domain_dir();
                const uint16_t mol_local_idx = mol_info.get_mol_idx();

                // Get the molecule's source domain
                const int source_domain_idx = domain_neighbors.neighbor_indices[domain_direction];
                const data_set::Domain* source_domain = data.get_domain(source_domain_idx);

                // Phantom molecule: a direction with no neighbor (table desync) or a null pointer.
                // Cut it off here (0 LJ -> won't reach compaction or phase C), log the neighbor
                // state and close the latent null-deref on the line below.
                if (is_phantom_slot(domain_neighbors, domain_direction, source_domain)) {
                    uint32_t hn_mask = 0;
                    for (int dd = 0; dd < igw::directions::COUNT; ++dd) {
                        if (domain_neighbors.has_neighbor[dd]) hn_mask |= (1u << dd);
                    }
                    data.gpu_log.push_fields(core::log::NULL_SRC_DOMAIN_HIST,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(domain_direction),
                        hn_mask,
                        static_cast<uint32_t>(source_domain_idx));
                    sh_molecular_hist[mol_win_idx] = 0;
                    continue;
                }

                // The molecule's palette slot (PAL_NONE = not admitted this
                // update: no sites, the plan's overflow policy).
                const uint8_t pal_slot = ws_palette->win_mol_pal[mol_win_idx];
                if (pal_slot == data_set::TypePalette::PAL_NONE) {
                    sh_molecular_hist[mol_win_idx] = 0;
                    continue;
                }

                // Molecule pose (fetch + direction offset + cos/sin — lj_site_geometry.cuh)
                const MoleculePose pose = fetch_molecule_pose(source_domain, mol_local_idx, domain_direction, pal_slot);

                // Site count from the palette CSR
                const int lj_count = sh_sites->count(pose.mol_type);

                // Iterate over the molecule's LJ sites
                PC_SAFE_LOOP_BOUND(n_sites, true, data.gpu_log, domain_idx,
                    lj_count, core::config::lj::PER_MOLECULE_LIMIT, core::log::LBS_LJ_HIST_SITES);
                for (int lj_idx = 0; lj_idx < n_sites; ++lj_idx)
                {
                    // Absolute LJ site position (lj_site_geometry.cuh)
                    const float2 rel_pos = sh_sites->rel_pos(ws_palette, sh_sites->row(pose.mol_type, lj_idx)).to_float2();
                    const float2 lj_pos = lj_site_position(pose, rel_pos);

                    // LJ window bounds check (halo=1)
                    if (WinH1Ops::Bounds::is_outside(lj_pos)) {
                        continue;
                    }

                    // Compute the chunk_id for the LJ in the window
                    const int lj_window_chunk_idx = ChunkCoordValidator::define_chunk_index_validated<WinH1Ops::Grid>(
                        lj_pos, core::log::CHUNK_CLAMP_LJ_WIN, data.gpu_log);

                    // Optimized spatial-histogram increment with warp-level aggregation
                    const unsigned int lane = threadIdx.x & 31;
                    unsigned int group_mask = compute_digit_mask((uint8_t)lj_window_chunk_idx);

                    // Only the leader of the thread group sharing the same chunk_idx does the atomic
                    if ((group_mask & ((1u << lane) - 1)) == 0)
                    {
                        atomicAdd(&sh_spatial_hist[lj_window_chunk_idx], __popc(group_mask));
                    }
                }

                // Write the molecular histogram (1 molecule = 1 thread, no collisions).
                // FULL site count (bond prep §2), not the placed-in-window count: the
                // molecular span is a dense lj-rank slot array — (h2 mol, rank) ->
                // element slot becomes direct addressing; out-of-window ranks stay
                // sentinel slots. The spatial histogram above keeps placed semantics.
                sh_molecular_hist[mol_win_idx] = n_sites;
            }
            __syncthreads();

            // ============================================================
            // STAGE 2.5: Build the domain histogram from the window spatial histogram
            // ============================================================

            // Filter the spatial histogram: keep only the domain chunks
            // No initialization needed - iterating over all window chunks is guaranteed to cover all domain chunks
            for (int win_chunk_idx = thread_idx; win_chunk_idx < WinH1Ops::Cfg::CHUNKS_COUNT; win_chunk_idx += block_size)
            {
                // Get the chunk coordinates in the window
                const char2 win_chunk_coords = WinH1Ops::Grid::chunk_index_to_coords(win_chunk_idx);

                // Check whether the chunk is inside the domain (not in the halo)
                if (!WinH1Ops::Window::is_outer_chunk(win_chunk_coords)) {
                    // Convert window coordinates to domain coordinates
                    const char2 domain_chunk_coords = WinH1Ops::Window::window_to_domain_chunk(win_chunk_coords);

                    // Get the linear index in the domain
                    const int domain_chunk_idx = DomOps::Grid::chunk_coords_to_index(domain_chunk_coords);

                    // Copy the value from the spatial histogram
                    sh_domain_hist[domain_chunk_idx] = sh_spatial_hist[win_chunk_idx];
                }
            }
            __syncthreads();

            // ============================================================
            // STAGE 3: Copy the histograms into global memory
            // ============================================================

            data_set::LJWorkspace& lj_data = domain_workspace->lj_data;

            for (int i = thread_idx; i < WinH1Ops::Cfg::CHUNKS_COUNT; i += block_size) {
                lj_data.win_spatial.layout.chunks[i] = data_set::Chunk{ 0, static_cast<uint16_t>(sh_spatial_hist[i]) };
            }

            for (int i = thread_idx; i < DomOps::Cfg::CHUNKS_COUNT; i += block_size) {
                lj_data.dom_spatial.layout.chunks[i] = data_set::Chunk{ 0, static_cast<uint16_t>(sh_domain_hist[i]) };
            }

            for (int i = thread_idx; i < n_win_mols; i += block_size) {
                lj_data.win_molecular.layout.chunks[i] = data_set::Chunk{ 0, static_cast<uint16_t>(sh_molecular_hist[i]) };
            }

            // Fill in part_count for the dynamic layout (contract: before calling prefix sum).
            // n_win_mols (clamped in STAGE 2), not raw total_mols_in_window: part_count is used
            // downstream as the chunks[] index bound, which the prefix-sum LIMIT does not cap.
            if (thread_idx == 0) {
                lj_data.win_molecular.layout.part_count = n_win_mols;
            }
        }
    };
}
