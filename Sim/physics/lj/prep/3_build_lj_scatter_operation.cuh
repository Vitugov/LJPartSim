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
#include "physics/helpers/segment_sort.cuh"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::lj::preparation::scatter {

    struct BuildLJScatterOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal>;

        static constexpr int BLOCK_SIZE = 256;

        using Shmem = SharedLayout<
            Slot<int, WinH1Ops::Cfg::CHUNKS_COUNT>,           // 0: sh_spatial_offsets
            Slot<data_set::mol_lj_ref, WinH1Ops::Cfg::LJ_LIMIT>,        // 1: sh_mol_refs
            Slot<uint8_t, WinH1Ops::Cfg::LJ_LIMIT>,           // 2: sh_chunk_idx
            Slot<uint16_t, WinH1Ops::Cfg::LJ_LIMIT>,          // 3: sh_molecular_to_spatial
            Slot<palette::PalSitesShared>>;                   // 4: sh_sites (palette site CSR prefix)
        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            const data_set::WinDataH2& mol_window = domain_workspace->molecules_data.window;
            const int total_mols_in_window = mol_window.layout.total_elements;
            const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];

            // Shared memory buffers (offsets from the Shmem layout)
            extern __shared__ char shared_mem[];

            int* sh_spatial_offsets = Shmem::get<0>(shared_mem);
            data_set::mol_lj_ref* sh_mol_refs = Shmem::get<1>(shared_mem);
            uint8_t* sh_chunk_idx = Shmem::get<2>(shared_mem);
            uint16_t* sh_molecular_to_spatial = Shmem::get<3>(shared_mem);
            palette::PalSitesShared* sh_sites = Shmem::get<4>(shared_mem);
            const data_set::TypePalette* ws_palette = &domain_workspace->lj_data.palette;

            const int thread_idx = threadIdx.x;
            const int block_size = blockDim.x;

            data_set::LJWorkspace& lj_data = domain_workspace->lj_data;

            // ============================================================
            // STAGE 0: Load spatial_offsets and lookups into shared memory
            // ============================================================

            // Load spatial_offsets into shared memory
            for (int i = thread_idx; i < WinH1Ops::Cfg::CHUNKS_COUNT; i += block_size) {
                sh_spatial_offsets[i] = lj_data.win_spatial.layout.chunks[i].start;
            }

            // Sentinel init of the placed-slot -> molecular-slot backrefs (bond
            // prep §2): overflow-dropped reservations leave gaps in the placed
            // range — an unwritten backref must read as "no molecular slot",
            // never as garbage (it indexes a global write in STAGE 2).
            for (int i = thread_idx; i < WinH1Ops::Cfg::LJ_LIMIT; i += block_size) {
                sh_molecular_to_spatial[i] = data_set::LjDataH1ByMolH2::TO_WIN_SPATIAL_NONE;
            }

            // Stage the window palette's site CSR prefix (palette_shared.cuh)
            sh_sites->load_from(ws_palette, thread_idx, block_size);

            __syncthreads();

            // ============================================================
            // STAGE 1: Scatter - place the LJ potentials into the window spatial partition
            // ============================================================

            PC_SAFE_LOOP_BOUND(n_win_mols, thread_idx == 0, data.gpu_log, domain_idx,
                total_mols_in_window, WinH2Ops::Cfg::MOLECULES_LIMIT, core::log::LBS_LJ_SCATTER_MOLS);
            for (int mol_win_idx = thread_idx; mol_win_idx < n_win_mols; mol_win_idx += block_size)
            {
                // Read the molecule reference from global memory
                const data_set::mol_ref mol_info = lj_data.win_molecular.mol_refs[mol_win_idx];
                const uint8_t domain_direction = mol_info.get_domain_dir();
                const uint16_t mol_local_idx = mol_info.get_mol_idx();

                // Get the molecule's source domain
                const int source_domain_idx = domain_neighbors.neighbor_indices[domain_direction];
                const data_set::Domain* source_domain = data.get_domain(source_domain_idx);

                // Consistent with BuildLJHistograms: skip the phantom molecule by the SAME
                // criterion (is_phantom_slot). Otherwise scatter would lay out sites for
                // which no spatial offset was reserved by the histogram -> desync/overwrite.
                // The histogram already logs this (NULL_SRC_DOMAIN_HIST); here it is a silent skip.
                if (is_phantom_slot(domain_neighbors, domain_direction, source_domain)) {
                    continue;
                }

                // The molecule's palette slot; PAL_NONE = not admitted this
                // update -> its sites are skipped (the histogram reserved none).
                const uint8_t pal_slot = ws_palette->win_mol_pal[mol_win_idx];
                if (pal_slot == data_set::TypePalette::PAL_NONE) {
                    continue;
                }

                // Molecule pose (fetch + direction offset + cos/sin — lj_site_geometry.cuh)
                const MoleculePose pose = fetch_molecule_pose(source_domain, mol_local_idx, domain_direction, pal_slot);

                // Site count from the palette CSR
                const int lj_count = sh_sites->count(pose.mol_type);

                // Base of this molecule's span in the FULL molecular element space
                // (bond prep §2): slot = span start + lj rank, dense by construction.
                const int mol_span_start = domain_workspace->lj_data.win_molecular.layout.chunks[mol_win_idx].start;

                // Iterate over the molecule's LJ sites
                PC_SAFE_LOOP_BOUND(n_sites, true, data.gpu_log, domain_idx,
                    lj_count, core::config::lj::PER_MOLECULE_LIMIT, core::log::LBS_LJ_SCATTER_SITES);

                // ====================================================================
                // Task B: intra-chunk molecular contiguity.
                // Instead of one atomicAdd-per-site (arbitrary within-chunk order), we
                // group this molecule's valid sites BY CHUNK and reserve a CONTIGUOUS
                // block per chunk with a single atomicAdd(count). A molecule's sites in
                // a chunk thus occupy consecutive win_spatial slots -> consecutive
                // dom_idx (the dom-spatial index builder is rank-aligned) -> the same
                // warp in the force pass -> cg::labeled_partition folds them into one
                // atomic. Per-chunk totals are unchanged (only the within-chunk order),
                // so chunk offsets, histograms and chunk boundaries are untouched; the
                // PairList build (which runs after) rebuilds deltas against the new order
                // and the perturbation is bounded by the chunk occupancy.
                // ====================================================================
                constexpr int MAX_SITES = core::config::lj::PER_MOLECULE_LIMIT;
                uint8_t v_chunk[MAX_SITES];   // window chunk id of each valid site
                uint8_t v_ljidx[MAX_SITES];   // lj rank within the molecule
                bool    v_placed[MAX_SITES];  // grouping bookkeeping
                int n_valid = 0;

                // Phase 1: compute each site's window chunk (with the same bounds /
                // clamp-logging behavior as before) and collect the valid ones.
                for (int lj_idx = 0; lj_idx < n_sites && n_valid < MAX_SITES; ++lj_idx)
                {
                    // Absolute LJ site position (lj_site_geometry.cuh)
                    const float2 rel_pos = sh_sites->rel_pos(ws_palette, sh_sites->row(pose.mol_type, lj_idx)).to_float2();
                    const float2 lj_pos = lj_site_position(pose, rel_pos);

                    // LJ window bounds check (halo=1)
                    if (WinH1Ops::Bounds::is_outside(lj_pos)) {
                        continue;
                    }

                    // Compute the chunk_id for the LJ in the window
                    const uint8_t lj_window_chunk_id = static_cast<uint8_t>(
                        ChunkCoordValidator::define_chunk_index_validated<WinH1Ops::Grid>(
                            lj_pos, core::log::CHUNK_CLAMP_LJ_WIN, data.gpu_log)
                    );

                    v_chunk[n_valid] = lj_window_chunk_id;
                    v_ljidx[n_valid] = static_cast<uint8_t>(lj_idx);
                    v_placed[n_valid] = false;
                    ++n_valid;
                }

                // Phase 2: for each distinct chunk among the molecule's sites, reserve a
                // contiguous block and write the sites into consecutive slots.
                for (int i = 0; i < n_valid; ++i)
                {
                    if (v_placed[i]) continue;
                    const uint8_t ch = v_chunk[i];

                    int cnt = 0;
                    for (int j = i; j < n_valid; ++j)
                        if (!v_placed[j] && v_chunk[j] == ch) ++cnt;

                    // Reserve cnt CONTIGUOUS slots in this chunk's spatial region.
                    const int base = atomicAdd(&sh_spatial_offsets[ch], cnt);

                    int k = 0;
                    for (int j = i; j < n_valid; ++j)
                    {
                        if (v_placed[j] || v_chunk[j] != ch) continue;
                        v_placed[j] = true;
                        const int win_spatial_offset = base + k;
                        ++k;

                        // Guard against overflow of the window shared buffers (size WIN LJ_LIMIT):
                        // log and skip the OOB write. The reservation already advanced the offset
                        // (matching the old per-site atomicAdd), so the slot is just dropped.
                        if (win_spatial_offset >= WinH1Ops::Cfg::LJ_LIMIT) {
                            data.gpu_log.push_fields(core::log::CAP_OVERFLOW_LJ_SCATTER,
                                data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                                static_cast<uint32_t>(ch),
                                static_cast<uint32_t>(win_spatial_offset),
                                static_cast<uint32_t>(WinH1Ops::Cfg::LJ_LIMIT));
                            continue;
                        }

                        // Assemble mol_scatter_ref - a reference to the molecule's LJ site relative to
                        // the domain, with the PALETTE slot packed into the additional-data slot
                        // (docs/type_palette_plan.md: ref => palette, Domain => global id). It is
                        // layout-fixed for this update, so every per-site consumer reads its type
                        // tables through the palette without a global molecule_type_id read.
                        const data_set::mol_scatter_ref lj_site_ref = data_set::mol_scatter_ref(
                            mol_info,
                            v_ljidx[j],
                            static_cast<data_set::mol_type_t>(pose.mol_type)
                        );

                        // Write into shared memory at the indices
                        sh_mol_refs[win_spatial_offset] = lj_site_ref;
                        sh_chunk_idx[win_spatial_offset] = ch;

                        // Backref to the molecular slot (bond prep §2). The prefix cap
                        // leaves truncated spans with honest (uncapped) starts — a slot
                        // past the H2 element space stays NONE (memory-safe drop, same
                        // class as the reservation drop above).
                        const int mol_slot = mol_span_start + v_ljidx[j];
                        sh_molecular_to_spatial[win_spatial_offset] =
                            (mol_slot < WinH2Ops::Cfg::LJ_LIMIT)
                                ? static_cast<uint16_t>(mol_slot)
                                : data_set::LjDataH1ByMolH2::TO_WIN_SPATIAL_NONE;
                    }
                }
            }

            // ============================================================
            // STAGE 2: canonical copy-out (determinism D1, Part B).
            //
            // Task B above is GROUPING, not sorting: within a reserved block
            // the site order is fixed (ascending lj rank), but the ORDER OF
            // BLOCKS within a chunk is the racy reservation-arrival order. On
            // the way out, every site is written to `segment_start + rank`
            // where rank is its canonical position within the chunk segment
            // under the key (mol_ref raw, lj_id) — a pure function of the
            // (D1-Part-A-canonical) molecule slots (see segment_sort.cuh; a
            // physical in-shared sort was tried first and measured well over
            // the NCU budget). The key is UNIQUE within the window (each site
            // is placed once), so ranks are a permutation and the writes are
            // disjoint. This is strictly stronger than the Task-B contiguity
            // the fused force kernel relies on: one molecule's sites stay
            // adjacent (same mol_ref prefix) in fixed internal order (lj_id).
            //
            // sh_chunk_idx is CONSTANT within a segment, so its linear copy
            // is untouched. Segment bounds are read back from the layout (the
            // shared copy of the starts was consumed as cursors) through
            // sh_spatial_offsets, repacked as (start | length << 16). Dropped
            // slots never entered shared; under OVERFLOW the drop set itself
            // stays nondeterministic — declared out of the determinism scope
            // (non-overflowing runs only), and the clamps below only preserve
            // memory safety on that path.
            // ============================================================
            __syncthreads();

            for (int i = thread_idx; i < WinH1Ops::Cfg::CHUNKS_COUNT; i += block_size) {
                const data_set::Chunk chunk = lj_data.win_spatial.layout.chunks[i];
                const int start = min(static_cast<int>(chunk.start), WinH1Ops::Cfg::LJ_LIMIT);
                const int len = min(static_cast<int>(chunk.length), WinH1Ops::Cfg::LJ_LIMIT - start);
                sh_spatial_offsets[i] = start | (len << 16);
            }

            const int total_lj = lj_data.win_spatial.layout.total_elements;

            // Memory-safety net: total_lj must never exceed the window LJ buffer capacity (LJ_LIMIT).
            // If it does, the upstream histogram/offsets produced an over-limit or corrupted count.
            // Do NOT swallow it silently — scream into the log, then clamp the copy so we stay
            // memory-safe instead of OOB-reading the shared buffers.
            int safe_total_lj = total_lj;
            if (total_lj > WinH1Ops::Cfg::LJ_LIMIT) {
                if (thread_idx == 0) {
                    data.gpu_log.push_fields(core::log::CAP_OVERFLOW_LJ_WIN_TOTAL,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(total_lj),
                        static_cast<uint32_t>(WinH1Ops::Cfg::LJ_LIMIT),
                        static_cast<uint32_t>(total_mols_in_window));
                }
                safe_total_lj = WinH1Ops::Cfg::LJ_LIMIT;
            }
            __syncthreads();

            auto site_key = [&](const int idx) {
                const data_set::mol_scatter_ref ref = sh_mol_refs[idx];
                return (static_cast<uint32_t>(ref.get_mol_ref().get_raw()) << 8)
                     | ref.get_lj_id();
            };

            for (int i = thread_idx; i < safe_total_lj; i += block_size) {
                lj_data.win_spatial.chunk_idx[i] = sh_chunk_idx[i];

                const int packed = sh_spatial_offsets[sh_chunk_idx[i]];
                const int seg_start = packed & 0xFFFF;
                const int seg_len = packed >> 16;
                const int me = i - seg_start;
                const uint16_t mol_slot = sh_molecular_to_spatial[i];

                // Corrupt-overflow guard: a site outside its segment bounds
                // (clamped upstream) gets the identity copy, no ranking.
                if (me < 0 || me >= seg_len) {
                    lj_data.win_spatial.molecule_ref[i] = sh_mol_refs[i];
                    if (mol_slot != data_set::LjDataH1ByMolH2::TO_WIN_SPATIAL_NONE) {
                        lj_data.win_molecular.to_win_spatial[mol_slot] = static_cast<uint16_t>(i);
                    }
                    continue;
                }

                const uint32_t my_key = site_key(i);
                const int rank = helpers::segment_rank(seg_len, me,
                    [&](int j, int) { return site_key(seg_start + j) < my_key; });

                lj_data.win_spatial.molecule_ref[seg_start + rank] = sh_mol_refs[i];

                // Molecular slot -> FINAL (canonical) win_spatial index (bond prep §2).
                // One writer per slot ((molecule, rank) is unique), canonical value —
                // D1 clean; unplaced slots keep the offsets-pass sentinel.
                if (mol_slot != data_set::LjDataH1ByMolH2::TO_WIN_SPATIAL_NONE) {
                    lj_data.win_molecular.to_win_spatial[mol_slot] = static_cast<uint16_t>(seg_start + rank);
                }
            }
        }
    };
}
