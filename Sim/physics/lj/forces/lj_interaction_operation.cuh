#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <cooperative_groups.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/helpers/acceleration_helpers.cuh"
#include "core/common/float2_operations.h"
#include "core/log/loop_bound_check.cuh"
// LJ pair force math: get_pair_lj_parameters / compute_interaction.
#include "physics/lj/forces/lj_force_math.cuh"
// Site geometry (window_slot_position) for the fused positions stage 1b.
#include "physics/lj/prep/lj_site_geometry.cuh"
// The shared packed partner-list walker (pack decode + prefetch + OOB guard).
#include "physics/lj/pairlist/pairlist_walk.cuh"


namespace particle_craft::physics_engine::lj::forces {

    namespace cg = cooperative_groups;

    // ============================================================================
    // LJ interaction kernel: force + per-molecule aggregation in one fused pass.
    //   - each interior site computes its total_force (pair-list traversal) and
    //     its torque contribution in-place (force math in lj_force_math.cuh);
    //   - lanes of the same molecule are aggregated by a warp-level reduction
    //     (cg::labeled_partition on the molecule key + cg::reduce);
    //   - the representative lane performs a single global atomicAdd per molecule.
    //
    // History: this single-pass kernel replaced the original two-phase scheme
    // (stage 3 force into sh_force_x/y ~18 KB -> __syncthreads -> stage 4
    // per-molecule shared aggregation); the old operation and its A/B golden
    // harness are deleted.
    //
    // Site -> molecule reverse map (A0): already present in global memory as
    // win_spatial.molecule_ref[] (a mol_lj_ref, written by BuildLJScatterOperation),
    // giving (domain_dir, mol_local_idx, lj_rank) per site. Nothing new to build.
    //
    // Clamp (A2): partial per-block sums are NOT clamped here (clamping a split
    // molecule's fragment would be wrong). The full-sum clamp already lives in the
    // integrator (LeapfrogIntegrationOperation: clamp_acceleration /
    // clamp_angular_acceleration), which reads acceleration_* after all blocks land.
    //
    // Positions fusion (2026-07-15, production default): stage 1b COMPUTES the
    // window LJ positions straight into sh_positions (the shared per-slot chain
    // window_slot_position in lj_site_geometry.cuh — bit-identical to
    // UpdateLJPositionsOperation) instead of loading them from global memory;
    // the separate UpdateLJPositions kernel no longer runs in the narrow loop
    // (prep still runs it — every other reader of win_spatial.position works at
    // Stage/Prepared on the prep-written values). Saves one global write + one
    // global read of the whole window position array per narrow iteration
    // (measured -13% of the lj_forces phase on the water bench). The fusion
    // needed ZERO extra shared (sh_positions / sh_lj_positions_lookup /
    // sh_domains already existed) and holds the 40-register / 3-blocks-per-SM
    // occupancy point.
    // ============================================================================
    struct LJInteractionOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal>;

        static constexpr int BLOCK_SIZE = 512;
        static constexpr int MIN_BLOCKS_PER_SM = 3;

        // Single-stage shared layout (no sh_force_x/y, no stage re-layout):
        //   window positions + types/lambdas + LJ potential lookup + molecular
        //   lookups (rel positions / inverse mass / inverse moment of inertia)
        //   + neighbor domain pointers.
        // ~= LJ_LIMIT*(sizeof(lj_pos_t)+sizeof(LjTypeLambda)) + the fixed lookups
        // (~24 KB at the current LJ_LIMIT — the shmem smoke prints the exact
        // number) -> 3 blocks/SM on sm_80.
        using Shmem = SharedLayout<
            Slot<palette::PalPotentialsShared>,                                       // 0: sh_potentials (palette, whole)
            Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,                        // 1: sh_positions
            Slot<data_set::LjTypeLambda, WinH1Ops::Cfg::LJ_LIMIT>,                    // 2: sh_lj_type_lambda
            Slot<palette::PalSitesShared>,                                            // 3: sh_sites (palette CSR prefix)
            Slot<palette::PalMolShared>,                                              // 4: sh_mol (1/m, 1/I prefix)
            Slot<data_set::Domain*, igw::directions::COUNT>>;                         // 5: sh_domains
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
            // STAGE 0: Shared memory allocation (offsets from the Shmem layout)
            // ============================================================
            extern __shared__ char shared_mem[];

            auto* sh_potentials = Shmem::get<0>(shared_mem);
            auto* sh_positions = Shmem::get<1>(shared_mem);
            auto* sh_lj_type_lambda = Shmem::get<2>(shared_mem);
            auto* sh_sites = Shmem::get<3>(shared_mem);
            auto* sh_mol = Shmem::get<4>(shared_mem);
            auto* sh_domains = Shmem::get<5>(shared_mem);
            const data_set::TypePalette* ws_palette = &lj_data.palette;

            // ============================================================
            // STAGE 1: Stage the window palette + window into shared memory
            // (palette_shared.cuh: potentials whole, site rows / molecule
            // scalars as two-tier prefixes)
            // ============================================================
            sh_potentials->load_from(ws_palette, thread_idx, block_size);
            sh_sites->load_from(ws_palette, thread_idx, block_size);
            sh_mol->load_from(ws_palette, thread_idx, block_size);

            const int total_win_lj = lj_data.win_spatial.layout.total_elements;
            PC_SAFE_LOOP_BOUND(n_win_lj, thread_idx == 0, data.gpu_log, domain_idx,
                total_win_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_LJ_FORCE_SPATIAL);
            for (int win_spatial_idx = thread_idx; win_spatial_idx < n_win_lj; win_spatial_idx += block_size)
            {
                sh_lj_type_lambda[win_spatial_idx] = lj_data.win_spatial.lj_type_lambda[win_spatial_idx];
            }

            const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];
            // Neighbor domain pointers (for the per-molecule source domain lookup)
            if (thread_idx < igw::directions::COUNT) {
                sh_domains[thread_idx] = data.get_domain(domain_neighbors.neighbor_indices[thread_idx]);
            }

            __syncthreads();

            // ============================================================
            // STAGE 1b (fused UpdateLJPositions): compute the window LJ
            // positions straight into sh_positions from the molecule poses.
            // The full per-slot chain (has_neighbor/null gates + phantom
            // parking + fetch -> rotate -> translate -> quantize) is THE
            // shared definition in lj_site_geometry.cuh — bit-identical to
            // UpdateLJPositionsOperation. The global win_spatial.position
            // array is NOT written: inside the narrow loop nobody reads it
            // (all other consumers run at Stage/Prepared on the
            // prep-written values).
            // Needs sh_lj_positions_lookup + sh_domains -> after the sync.
            // ============================================================
            for (int spatial_idx = thread_idx; spatial_idx < n_win_lj; spatial_idx += block_size)
            {
                const data_set::mol_lj_ref lj_site_ref = lj_data.win_spatial.molecule_ref[spatial_idx];
                sh_positions[spatial_idx] = preparation::window_slot_position(
                    data, domain_idx, domain_neighbors, lj_site_ref, sh_domains, sh_sites, ws_palette);
            }

            __syncthreads();

            // ============================================================
            // STAGE 2 (fused): force + per-molecule warp aggregation
            // ============================================================
            const int total_dom_lj = lj_data.dom_spatial.layout.total_elements;

            // Overflow guard: dom_spatial.to_win_spatial[] and
            // partners[][dom_idx] are sized for LJ_PER_DOMAIN_LIMIT.
            int dom_lj_count = total_dom_lj;
            if (dom_lj_count > core::config::lj::PER_DOMAIN_LIMIT) {
                if (thread_idx == 0) {
                    data.gpu_log.push_fields(core::log::CAP_OVERFLOW_DOM_LJ,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(total_dom_lj),
                        static_cast<uint32_t>(core::config::lj::PER_DOMAIN_LIMIT),
                        0u);
                }
                dom_lj_count = core::config::lj::PER_DOMAIN_LIMIT;
            }

            // Static 32-lane warp tile. Its collective ops (labeled_partition / reduce)
            // operate on ALL 32 lanes and reconverge them internally — unlike
            // cg::coalesced_threads(), which after the divergent pair-list traversal (variable
            // partner counts under independent thread scheduling) returns a FRAGMENTED set
            // and would yield singleton groups even when adjacent lanes share a molecule.
            cg::thread_block_tile<32> warp = cg::tiled_partition<32>(cg::this_thread_block());

            // Uniform iteration count so every lane of a warp reaches the collective each
            // iteration (per-lane validity rides in scatter_ref's sentinel, not the loop bound).
            // INACTIVE_DIR (0xF) is never a real domain direction (0..igw::directions::COUNT-1), so a
            // sentinel scatter_ref both (a) gives inactive lanes a labeled_partition key that can't
            // collide with any active molecule, and (b) lets the representative lane reject inactive
            // groups by domain_dir alone -- no separate `active` predicate kept live across the whole
            // reduction (that predicate otherwise spills to local).
            static constexpr uint8_t INACTIVE_DIR = 0xF;
            const data_set::mol_scatter_ref INACTIVE_REF = data_set::mol_scatter_ref(data_set::mol_ref(INACTIVE_DIR, 0), 0, 0);
            const int iters = (dom_lj_count + block_size - 1) / block_size;
            const int dom_idx_end = iters * block_size;

            for (int dom_idx = thread_idx; dom_idx < dom_idx_end; dom_idx += block_size)
            {
                float2 total_force = make_float2(0.0f, 0.0f);
                float torque = 0.0f;
                // Carried through the warp reduction: a single packed mol_scatter_ref instead of
                // separate mol_key / mol_local_idx / mol_type / domain_dir / active scalars. The
                // representative lane re-extracts everything it needs (key, mol_idx, domain_dir,
                // mol_type) from it after the reduction, so only one register survives the collective.
                data_set::mol_scatter_ref scatter_ref = INACTIVE_REF;   // overwritten below for in-range lanes

                if (dom_idx < dom_lj_count)
                {
                    // Hoist the pack-0 global load to the very top: it depends only on dom_idx,
                    // so issuing it first overlaps its long-scoreboard latency with the
                    // to_win_spatial load + the shared setup below (instead of stalling at the
                    // loop's first .size()).
                    auto packed_neighbors = domain_workspace->lj_data.base_pairlist
                        .partners[0][dom_idx];

                    const uint16_t win_spatial_idx = lj_data.dom_spatial.to_win_spatial[dom_idx];

                    const data_set::LjTypeLambda lj_type_lambda = sh_lj_type_lambda[win_spatial_idx];
                    const data_set::LJPotential lj_type_data = sh_potentials->get(lj_type_lambda.lj_type);
                    const float2 lj_pos = sh_positions[win_spatial_idx].to_float2();

                    // --- partner traversal: the shared walker (pairlist_walk.cuh) ---
                    // Pack mechanics (decode + one-ahead prefetch + termination) live in
                    // walk_pairlist; pack 0 stays hoisted above. This kernel is the
                    // canonical VERLET_READ_OOB logger (observers pass a no-op).
                    // The OOB bound is the CLAMPED n_win_lj (= what is actually staged
                    // in sh_positions): in a CAP_OVERFLOW anomaly the raw total would
                    // admit reads past the shared arrays. The log still reports the
                    // raw total for diagnostics.
                    pairlist::walk_pairlist(domain_workspace->lj_data.base_pairlist,
                        dom_idx, packed_neighbors, win_spatial_idx, n_win_lj,
                        [&](const uint16_t neighbor_win_idx)
                        {
                            const float2 neighbor_pos = sh_positions[neighbor_win_idx].to_float2();
                            const data_set::LjTypeLambda neighbor_type_lambda = sh_lj_type_lambda[neighbor_win_idx];
                            const data_set::LJPotential neighbor_type_data = sh_potentials->get(neighbor_type_lambda.lj_type);

                            LjPairParameters pair_parameters = get_pair_lj_parameters(
                                lj_type_data, lj_type_lambda.lambda,
                                neighbor_type_data, neighbor_type_lambda.lambda);
                            assert(pair_parameters.sigma >= core::config::base::SIGMA_MIN && pair_parameters.sigma <= core::config::lj::SIGMA_MAX);

                            if (float2 force; compute_interaction(pair_parameters, lj_pos, neighbor_pos, &force)) {
                                total_force += force;
                                // No Newton-3rd-law scatter by design: the fused scheme consumes
                                // each site's force in-place, so there is no neighbor force slot
                                // to scatter into (pairs are visited from both sides).
                            }
                        },
                        [&](const uint16_t neighbor_win_idx)
                        {
                            data.gpu_log.push_fields(core::log::VERLET_READ_OOB,
                                data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                                static_cast<uint32_t>(win_spatial_idx),
                                static_cast<uint32_t>(neighbor_win_idx),
                                static_cast<uint32_t>(total_win_lj));
                        });

                    // (The WCA boundary wall was REMOVED here: since the frozen
                    // skin landed, no live site can get within its ~1.12*sigma
                    // range of a no-neighbor edge — the skin freezes molecules
                    // 3 chunks out. The open-boundary mode has no walls by
                    // definition. Two competing mechanisms, the skin won.)

                    // --- Site -> molecule scatter target (dom_spatial -> molecule) ---
                    // Precomputed in preparation (BuildDomainSpatialIndices): one coalesced read,
                    // no scattered molecule_ref[win_spatial_idx] gather and no per-site global
                    // molecule_type_id read. Scatter already filtered phantom molecules, so every
                    // laid-out site here has a valid source domain (neighbor topology is fixed between
                    // preparation steps) — the per-site phantom guard + its logging are gone.
                    scatter_ref = lj_data.dom_spatial.to_molecule[dom_idx];
                    const data_set::mol_ref mol_reference = scatter_ref.get_mol_ref();

                    // --- Torque contribution (the only layout-variant part: orientation rotates) ---
                    // Temps scoped so they die immediately, leaving only `torque` live.
                    {
                        data_set::Domain* sd = sh_domains[mol_reference.get_domain_dir()];
                        const data_set::orient_t mol_orient = sd->molecules.orientation[mol_reference.get_mol_idx()];
                        const float2 mol_cos_sin = mol_orient.cos_sin();
                        const float2 lj_relative_pos = sh_sites->rel_pos(ws_palette,
                            sh_sites->row(scatter_ref.get_additional_data(), scatter_ref.get_lj_id())).to_float2();
                        const float2 rotated_pos = make_float2(
                            lj_relative_pos.x * mol_cos_sin.x - lj_relative_pos.y * mol_cos_sin.y,
                            lj_relative_pos.x * mol_cos_sin.y + lj_relative_pos.y * mol_cos_sin.x
                        );
                        torque = rotated_pos.x * total_force.y - rotated_pos.y * total_force.x;
                    }
                }

                // --- Warp-level aggregation over same-molecule lanes (whole tile) ---
                // Inactive lanes carry the INACTIVE_DIR sentinel key -> they cluster into their own
                // group (key can't collide with any active molecule) and are rejected at the scatter
                // below. A molecule straddling the 32-lane tile boundary yields two representatives
                // -> two atomics, which is correct (additive under atomicAdd) and acceptable.
                const uint32_t mol_key = static_cast<uint32_t>(scatter_ref.get_mol_ref().get_raw());
                cg::coalesced_group group = cg::labeled_partition(warp, mol_key);

                // Manual reduce-to-leader over the labeled group, replacing cg::reduce (whose
                // generic-size implementation emits a non-inlined CALL + caller-save spills).
                // group.shfl_down shuffles by RANK WITHIN the group (cg hides the rank->lane
                // mapping, so non-contiguous groups are fine). CRITICAL: mask each accumulation
                // by (rank + off < size). Molecule groups are 1..PER_MOLECULE_LIMIT sites and
                // almost never a power of two; the mask both makes non-pow2 sizes (3/5/6) sum
                // correctly and excludes the garbage shfl_down returns past the group end.
                // Validated against cg::reduce on a synthetic harness (exact match incl. cancellation).
                // The full sum lands in rank 0 (the representative).
                const int grp_rank = group.thread_rank();
                const int grp_size = group.size();
                float sum_fx = total_force.x;
                float sum_fy = total_force.y;
                float sum_tq = torque;
                for (int off = 1; off < grp_size; off <<= 1) {
                    // One reused shuffle temp (vs three live at once) to trim reduction-tail
                    // register pressure. All three shfl_down still run on every lane (uniform
                    // collective); only the accumulation is masked for non-pow2 group sizes.
                    const bool acc = (grp_rank + off < grp_size);
                    float o;
                    o = group.shfl_down(sum_fx, off); if (acc) sum_fx += o;
                    o = group.shfl_down(sum_fy, off); if (acc) sum_fy += o;
                    o = group.shfl_down(sum_tq, off); if (acc) sum_tq += o;
                }

                // Representative lane = rank 0 of the labeled subgroup; reject the inactive
                // sentinel group by domain_dir (no separate `active` predicate carried).
                if (grp_rank == 0 && scatter_ref.get_mol_ref().get_domain_dir() != INACTIVE_DIR) {
                    // Re-extract everything from the packed scatter target (no scalars carried
                    // through the reduction across all 32 lanes).
                    const data_set::mol_ref mol_reference = scatter_ref.get_mol_ref();
                    const uint16_t mol_local_idx = mol_reference.get_mol_idx();
                    const data_set::mol_type_t mol_type = scatter_ref.get_additional_data();
                    data_set::Domain* source_domain = sh_domains[mol_reference.get_domain_dir()];

                    // D2: encode the partial sum to int32 fixed point (per-
                    // contribution magnitude clamp — the owner-sanctioned
                    // physics change is documented at the encode helpers);
                    // integer atomicAdd makes the accumulation order-free.
                    // inv_mass and inv_moment are read in sequence (not both up-front) so they
                    // never coexist -> one fewer float live at the tail's register peak.
                    const float inv_mass = sh_mol->inv_mass_of(ws_palette, mol_type);
                    const int2 q_acc = encode_accel(make_float2(sum_fx * inv_mass, sum_fy * inv_mass));
                    atomicAdd(&source_domain->molecules.acceleration_x[mol_local_idx], q_acc.x);
                    atomicAdd(&source_domain->molecules.acceleration_y[mol_local_idx], q_acc.y);
                    const float inv_moment_of_inertia =
                        sh_mol->inv_moi_of(ws_palette, mol_type);
                    atomicAdd(&source_domain->molecules.angular_acceleration[mol_local_idx],
                        encode_ang_accel(sum_tq * inv_moment_of_inertia));
                }
            }
        }
    };
}
