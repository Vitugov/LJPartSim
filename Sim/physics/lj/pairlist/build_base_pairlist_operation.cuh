#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/pairlist/pairlist_writer.cuh"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "core/log/loop_bound_check.cuh"
#include "physics/helpers/palette_shared.cuh"


namespace particle_craft::physics_engine::lj::pairlist_build {

    struct BuildBasePairListOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal>;

        static constexpr int BLOCK_SIZE = 512;

        using Shmem = SharedLayout<
            Slot<palette::PalPotentialsShared>,                         // 0: sh_potentials (palette, whole)
            Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,          // 1: sh_positions
            Slot<data_set::Chunk, WinH1Ops::Cfg::CHUNKS_COUNT>,         // 2: sh_chunks
            Slot<data_set::lj_pairlist_info, WinH1Ops::Cfg::LJ_LIMIT>>;   // 3: sh_pairlist_info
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

            // ============================================================
            // STAGE 0: Shared memory (offsets from the Shmem layout)
            // ============================================================
            extern __shared__ char shared_mem[];

            palette::PalPotentialsShared* sh_potentials = Shmem::get<0>(shared_mem);
            data_set::lj_pos_t* sh_positions = Shmem::get<1>(shared_mem);
            data_set::Chunk* sh_chunks = Shmem::get<2>(shared_mem);
            data_set::lj_pairlist_info* sh_pairlist_info = Shmem::get<3>(shared_mem);

            // ============================================================
            // STAGE 1: Load lookup tables and layout into shared memory
            // ============================================================
            sh_potentials->load_from(&lj_data.palette, thread_idx, block_size);

            for (int i = thread_idx; i < WinH1Ops::Cfg::CHUNKS_COUNT; i += block_size) {
                sh_chunks[i] = lj_data.win_spatial.layout.chunks[i];
            }

            __syncthreads();

            // ============================================================
            // STAGE 2: Load positions and build sh_pairlist_info
            // ============================================================
            const int total_win_lj = lj_data.win_spatial.layout.total_elements;
            assert(total_win_lj <= WinH1Ops::Cfg::LJ_LIMIT);

            PC_SAFE_LOOP_BOUND(n_win_lj, thread_idx == 0, data.gpu_log, domain_idx,
                total_win_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_VERLET_SPATIAL);
            for (int win_spatial_idx = thread_idx; win_spatial_idx < n_win_lj; win_spatial_idx += block_size)
            {
                // Load the position
                sh_positions[win_spatial_idx] = lj_data.win_spatial.position[win_spatial_idx];

                // Load mol_lj_ref and lj_type_lambda from global memory
                const data_set::mol_lj_ref site_ref = lj_data.win_spatial.molecule_ref[win_spatial_idx];
                const data_set::LjTypeLambda type_lambda = lj_data.win_spatial.lj_type_lambda[win_spatial_idx];

                // Get sigma_half from the lookup table
                const data_set::lj_type_t lj_type = type_lambda.lj_type;
                const data_set::sigma_half_t sigma_half = sh_potentials->get(lj_type).get_sigma_half_raw();

                // Create lj_pairlist_info from mol_lj_ref + sigma_half
                sh_pairlist_info[win_spatial_idx] = data_set::lj_pairlist_info(site_ref, sigma_half);
            }

            __syncthreads();

            // ============================================================
            // STAGE 3: Build BasePairLists for the domain potentials
            // ============================================================
            const int total_dom_lj = lj_data.dom_spatial.layout.total_elements;
            // Clamp to the capacity of partners[][LJ_PER_DOMAIN_LIMIT] (assert is disabled in Release).
            // Otherwise, under clustering (total_dom_lj > limit), the write partners[pack][dom_idx]
            // goes out of bounds -> OOB, overwriting neighboring workspace memory. Logged by LJInteraction.
            PC_CHECK_LOOP_BOUND(thread_idx == 0, data.gpu_log, domain_idx,
                total_dom_lj, core::config::lj::PER_DOMAIN_LIMIT, core::log::LBS_VERLET_DOM);
            const int dom_lj_count = (total_dom_lj > core::config::lj::PER_DOMAIN_LIMIT) ? core::config::lj::PER_DOMAIN_LIMIT : total_dom_lj;

            for (int dom_idx = thread_idx; dom_idx < dom_lj_count; dom_idx += block_size)
            {
                assert(dom_idx < total_dom_lj);
                // Convert the domain index to a window spatial index
                const uint16_t win_spatial_idx = lj_data.dom_spatial.to_win_spatial[dom_idx];
                // Get the data from shared memory
                const data_set::lj_pairlist_info& lj_info = sh_pairlist_info[win_spatial_idx];
                const float2 lj_pos = sh_positions[win_spatial_idx].to_float2();
                const float self_sigma_half = lj_info.get_additional_data().to_float();

                // Load the chunk index and convert it to window coordinates
                const uint8_t chunk_idx = lj_data.win_spatial.chunk_idx[win_spatial_idx];
                const char2 window_chunk_coords = WinH1Ops::Grid::chunk_index_to_coords(chunk_idx);
                const auto bounds = WinH1Ops::Window::neighbor_bounds_unsafe(window_chunk_coords);

                // The shared tic-tac writer (pairlist_writer.cuh): pack
                // accumulation in registers, explicit warp-uniform flush.
                pairlist::PairListWriter writer;

                // Iterate over neighboring chunks
                for (int chunk_y = bounds.min.y; chunk_y <= bounds.max.y; ++chunk_y) {
                    for (int chunk_x = bounds.min.x; chunk_x <= bounds.max.x; ++chunk_x)
                    {

                        const char2 neighbor_chunk_coords = make_char2(chunk_x, chunk_y);
                        assert(WinH1Ops::Grid::is_valid_chunk(neighbor_chunk_coords));
                        const uint16_t neighbor_chunk_id = WinH1Ops::Grid::chunk_coords_to_index(neighbor_chunk_coords);

                        const data_set::Chunk neighbor_chunk = sh_chunks[neighbor_chunk_id];
                        const uint16_t chunk_start = neighbor_chunk.start;
                        const uint16_t chunk_end = chunk_start + neighbor_chunk.length;

                        // Iterate over the potentials in the chunk
                        for (uint16_t neighbor_win_idx = chunk_start; neighbor_win_idx < chunk_end; ++neighbor_win_idx)
                        {
                            // Index within the chunk - the same for all warp threads
                            const uint16_t idx_in_chunk = neighbor_win_idx - chunk_start;

                            // Warp-uniform flush point every MAX_PARTNERS chunk
                            // elements, BEFORE any divergent continue (the writer
                            // protocol — see pairlist_writer.cuh for the tic-tac
                            // invariant behind the modulus).
                            if (idx_in_chunk % data_set::PairListPartners6::MAX_PARTNERS == 0) {
                                writer.flush_pending(domain_workspace->lj_data.base_pairlist, dom_idx);
                            }

                            assert(neighbor_win_idx < total_win_lj);
                            const data_set::lj_pairlist_info& neighbor_info = sh_pairlist_info[neighbor_win_idx];

                            // Check 1: Potentials of the same molecule do not interact
                            if (lj_info.get_mol_ref() == neighbor_info.get_mol_ref()) continue;

                            // Check 2: Distance
                            const float2 neighbor_pos = sh_positions[neighbor_win_idx].to_float2();
                            const float distance_x = neighbor_pos.x - lj_pos.x;
                            const float distance_y = neighbor_pos.y - lj_pos.y;
                            const float distance_sq = distance_x * distance_x + distance_y * distance_y;
                            const float sigma = self_sigma_half + neighbor_info.get_additional_data().to_float();
                            assert(sigma >= core::config::base::SIGMA_MIN && sigma <= core::config::lj::SIGMA_MAX);
                            const float cutoff = core::config::lj::CUT_RADIUS_IN_SIGMA * sigma + core::config::lj::GUARD;
                            const float cutoff_sq = cutoff * cutoff;

                            if (distance_sq > cutoff_sq) continue;

                            // Add the partner (difference of window indices).
                            // Range guard (L10): outside the encoding range the mask
                            // would wrap into a valid-looking WRONG partner — the
                            // silent-force-corruption mode of the density ceiling.
                            // Log loudly and DROP the pair (a missing interaction is
                            // local and detectable, a wrong one is neither);
                            // VERLET_READ_OOB in the force kernel stays as the second
                            // net. Two compares vs compile-time constants — negligible
                            // next to the distance check above.
                            const int relative_idx = neighbor_win_idx - win_spatial_idx;
                            if (!data_set::PairListPartners6::delta_in_range(relative_idx)) {
                                data.gpu_log.push_fields(core::log::VERLET_ENCODE_OOR,
                                    data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                                    static_cast<uint32_t>(dom_idx),
                                    static_cast<uint32_t>(relative_idx),
                                    static_cast<uint32_t>(win_spatial_idx));
                                continue;
                            }
                            writer.push(static_cast<int16_t>(relative_idx));
                        }
                    }
                }

                // Write the pending pack (if any) + the current partial pack.
                writer.finish(domain_workspace->lj_data.base_pairlist, dom_idx);

                // write_block_raw is already protected against OOB, but on overflow it silently drops partners
                // (incomplete neighbor lists -> distorted forces). Log the overflow event.
                if (writer.blocks() > data_set::BasePairList::PARTNERS_STRUCT_LIMIT) {
                    data.gpu_log.push_fields(core::log::CAP_OVERFLOW_VERLET,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(dom_idx),
                        static_cast<uint32_t>(writer.blocks()),
                        static_cast<uint32_t>(data_set::BasePairList::PARTNERS_STRUCT_LIMIT));
                }
            }
        }
    };
}
