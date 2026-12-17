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
#include "physics/lj/forces/lj_force_math.cuh"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "physics/bond/bond_book_math.cuh"
#include "data_set/structures/bond_workspace.h"


namespace particle_craft::physics_engine::bond::forces {

    namespace cg = cooperative_groups;

    // ========================================================================
    // The BOND-WORLD force kernel (schema Б′ blend, plan §2.1) — the
    // LJInteraction skeleton (fused positions, warp aggregation, single
    // encode_accel per molecule) with three partner walks per own dom site:
    //
    //   LJ    (base pairlist, ALL pairs — no bond filter, Д2):
    //             liq_pair · λ · F_LJ(ε_M)
    //   WCA   (wca_list = wall − bonded − saturated pairs):
    //             (1 − liq_pair) · λ · F_WCA(ε_wall)
    //   BOND  (bond packs): (1 − liq_pair) · [F_WCA(ε_wall) + tapered Morse]
    //             (wall retype 2026-08-01: the core's wall runs on ε_wall,
    //             not ε_B — bonding only ADDS the well) —
    //             ONE cold channel of weight (1 − liq_pair): a wall for the
    //             unbonded, the bond core for the bonded. λ is NOT read on
    //             the bond leg (λ = 1 by the birth maturity gate and never
    //             decays). The taper is part of the applied force so the
    //             book U_M·T stays its exact antiderivative
    //             (bond_book_math.cuh, the mirror contract).
    //
    // The weight is DERIVED at use (w_pair below); the plane carries the
    // stored liq coordinate — the saturating thermometer (base_types §liq_t):
    // gates read the coordinate, forces read the weight; under BAND = 0 the
    // two coincide, the runway band (Ф5) splits them.
    //
    // Launches ONLY in bond worlds (the host gate in lj::ForcesPhase);
    // plain worlds keep the untouched LJInteraction — bit-exact legacy.
    // Extra staging vs LJI: the liq plane (2 B/site) + the П3 bond-scalars
    // lookup — the A1 lesson honored (plain worlds never pay).
    // ========================================================================
    struct BondInteractionOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal>;

        static constexpr int BLOCK_SIZE = 512;
        static constexpr int MIN_BLOCKS_PER_SM = 3;

        using Shmem = SharedLayout<
            Slot<palette::PalPotentialsShared>,                                       // 0: palette potentials (whole)
            // Positions are staged RAW float2 (2026-08-01, the drift-pump
            // necropsy): int16-quantized staging made the force field
            // piecewise-constant = non-conservative for coupled DOF — a cold
            // bonded lattice self-pumped ∝ (ε·ᾱ)². float2 doubles the slot
            // (4→8 B/site, +12.3 KB shared) — the owner accepted the
            // occupancy cost. NEVER written to global memory.
            Slot<float2, WinH1Ops::Cfg::LJ_LIMIT>,                                    // 1: positions
            Slot<data_set::LjTypeLambda, WinH1Ops::Cfg::LJ_LIMIT>,                    // 2: type+lambda
            Slot<palette::PalSitesShared>,                                            // 3: palette CSR prefix
            Slot<palette::PalMolShared>,                                              // 4: 1/m, 1/I prefix
            Slot<data_set::Domain*, igw::directions::COUNT>,                          // 5
            Slot<data_set::liq_t, WinH1Ops::Cfg::LJ_LIMIT>,                           // 6: phase plane
            Slot<palette::PalBondScalarsShared>>;                                     // 7: П3 scalars (palette, whole)
        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

        __device__ __forceinline__
        static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
            data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);

            const int thread_idx = threadIdx.x;
            const int block_size = blockDim.x;

            extern __shared__ char shared_mem[];
            auto* sh_potentials = Shmem::get<0>(shared_mem);
            auto* sh_positions = Shmem::get<1>(shared_mem);
            auto* sh_lj_type_lambda = Shmem::get<2>(shared_mem);
            auto* sh_sites = Shmem::get<3>(shared_mem);
            auto* sh_mol = Shmem::get<4>(shared_mem);
            auto* sh_domains = Shmem::get<5>(shared_mem);
            auto* sh_liq = Shmem::get<6>(shared_mem);
            auto* sh_bond_scalars = Shmem::get<7>(shared_mem);
            const data_set::TypePalette* ws_palette = &lj_data.palette;

            sh_potentials->load_from(ws_palette, thread_idx, block_size);
            sh_sites->load_from(ws_palette, thread_idx, block_size);
            sh_mol->load_from(ws_palette, thread_idx, block_size);
            sh_bond_scalars->load_from(ws_palette, thread_idx, block_size);

            const int total_win_lj = lj_data.win_spatial.layout.total_elements;
            PC_SAFE_LOOP_BOUND(n_win_lj, thread_idx == 0, data.gpu_log, domain_idx,
                total_win_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_BOND_FORCE_SPATIAL);
            for (int w = thread_idx; w < n_win_lj; w += block_size) {
                sh_lj_type_lambda[w] = lj_data.win_spatial.lj_type_lambda[w];
                // The per-SITE weight saturate at staging (Б′ §2.2, Ф5): the
                // plane carries the full-window coordinate; the WEIGHT clamps
                // at the band base — w = min(p, P_BAND_BASE)/P_BAND_BASE.
                // Clamping the u16 here keeps the pair math one FMA and the
                // shared slot 2 B/site.
                sh_liq[w] = min(bond_ws->liq[w],
                    static_cast<data_set::liq_t>(core::config::bondwca::P_BAND_BASE));
            }

            const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];
            if (thread_idx < igw::directions::COUNT) {
                sh_domains[thread_idx] = data.get_domain(domain_neighbors.neighbor_indices[thread_idx]);
            }
            __syncthreads();

            // Fused positions (the LJI stage 1b — the shared per-slot chain).
            for (int spatial_idx = thread_idx; spatial_idx < n_win_lj; spatial_idx += block_size)
            {
                const data_set::mol_lj_ref lj_site_ref = lj_data.win_spatial.molecule_ref[spatial_idx];
                sh_positions[spatial_idx] = lj::preparation::window_slot_position_raw(
                    data, domain_idx, domain_neighbors, lj_site_ref, sh_domains, sh_sites, ws_palette);
            }
            __syncthreads();

            const int total_dom_lj = lj_data.dom_spatial.layout.total_elements;
            int dom_lj_count = total_dom_lj;
            if (dom_lj_count > core::config::lj::PER_DOMAIN_LIMIT) {
                if (thread_idx == 0) {
                    data.gpu_log.push_fields(core::log::CAP_OVERFLOW_DOM_LJ,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(total_dom_lj),
                        static_cast<uint32_t>(core::config::lj::PER_DOMAIN_LIMIT), 0u);
                }
                dom_lj_count = core::config::lj::PER_DOMAIN_LIMIT;
            }
            // The loop bounds live in SHARED and are re-read every outer
            // iteration through a volatile view (an LDS each, not a register):
            // under the 40-register cap (MIN_BLOCKS_PER_SM = 3) ptxas kept
            // spilling exactly these two long-lived scalars to local memory
            // and reloading them per iteration (SASS, 2026-10-23). The launcher
            // guarantees blockDim == BLOCK_SIZE (a power of two), so the padded
            // end is a mask.
            static_assert((BLOCK_SIZE & (BLOCK_SIZE - 1)) == 0, "the padded loop end is a mask of BLOCK_SIZE");
            __shared__ int sh_bounds[2];
            if (thread_idx == 0) {
                sh_bounds[0] = dom_lj_count;
                sh_bounds[1] = (dom_lj_count + BLOCK_SIZE - 1) & ~(BLOCK_SIZE - 1);
            }
            __syncthreads();
            const volatile int* bounds = sh_bounds;

            cg::thread_block_tile<32> warp = cg::tiled_partition<32>(cg::this_thread_block());
            static constexpr uint8_t INACTIVE_DIR = 0xF;
            const data_set::mol_scatter_ref INACTIVE_REF =
                data_set::mol_scatter_ref(data_set::mol_ref(INACTIVE_DIR, 0), 0, 0);
            for (int dom_idx = thread_idx; dom_idx < bounds[1]; dom_idx += BLOCK_SIZE)
            {
                float2 total_force = make_float2(0.0f, 0.0f);
                float torque = 0.0f;
                data_set::mol_scatter_ref scatter_ref = INACTIVE_REF;

                if (dom_idx < bounds[0])
                {
                    auto packed_neighbors = lj_data.base_pairlist.partners[0][dom_idx];
                    const uint16_t win_spatial_idx = lj_data.dom_spatial.to_win_spatial[dom_idx];

                    const data_set::LjTypeLambda lj_type_lambda = sh_lj_type_lambda[win_spatial_idx];
                    const data_set::LJPotential lj_type_data =
                        sh_potentials->get(lj_type_lambda.lj_type);
                    const float2 lj_pos = sh_positions[win_spatial_idx];
                    // Own HALF of the pair weight, pre-scaled: liq_pair =
                    // own_liq_h + nb·HALF_SCALE — one FMA per pair in every
                    // walk instead of an add + mul (register-pressure relief:
                    // the blend weights pushed the kernel into a 16 B spill).
                    // The staged values are band-clamped, so /P_BAND_BASE is
                    // the honest weight scale (= /LIQ_FULL at BAND = 0).
                    constexpr float HALF_SCALE =
                        0.5f / static_cast<float>(core::config::bondwca::P_BAND_BASE);
                    const float own_liq_h =
                        static_cast<float>(sh_liq[win_spatial_idx]) * HALF_SCALE;
                    const data_set::LJBondScalars own_bs =
                        sh_bond_scalars->get(lj_type_lambda.lj_type);

                    // ---- WALK 1: LJ over the base pairlist, liq_pair-weighted ----
                    lj::pairlist::walk_pairlist(lj_data.base_pairlist,
                        dom_idx, packed_neighbors, win_spatial_idx, n_win_lj,
                        [&](const uint16_t nw)
                        {
                            const float2 neighbor_pos = sh_positions[nw];
                            const data_set::LjTypeLambda ntl = sh_lj_type_lambda[nw];
                            const data_set::LJPotential npot =
                                sh_potentials->get(ntl.lj_type);
                            lj::forces::LjPairParameters pp = lj::forces::get_pair_lj_parameters(
                                lj_type_data, lj_type_lambda.lambda, npot, ntl.lambda);
                            if (float2 force; lj::forces::compute_interaction(pp, lj_pos, neighbor_pos, &force)) {
                                const float liq_pair = own_liq_h
                                    + static_cast<float>(sh_liq[nw]) * HALF_SCALE;
                                total_force += liq_pair * force;
                            }
                        },
                        [&](const uint16_t nw)
                        {
                            data.gpu_log.push_fields(core::log::VERLET_READ_OOB,
                                data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                                static_cast<uint32_t>(win_spatial_idx),
                                static_cast<uint32_t>(nw),
                                static_cast<uint32_t>(total_win_lj));
                        });

                    // ---- WALK 2: WCA over the wca_list (unbonded, liq < 1) ----
                    {
                        const auto wca0 = bond_ws->wca_list.partners[0][dom_idx];
                        lj::pairlist::walk_pairlist(bond_ws->wca_list,
                            dom_idx, wca0, win_spatial_idx, n_win_lj,
                            [&](const uint16_t nw)
                            {
                                const float2 npos = sh_positions[nw];
                                const float dx = lj_pos.x - npos.x;
                                const float dy = lj_pos.y - npos.y;
                                const float r2 = dx * dx + dy * dy;
                                const data_set::LjTypeLambda ntl = sh_lj_type_lambda[nw];
                                const data_set::LJPotential npot =
                                    sh_potentials->get(ntl.lj_type);
                                const data_set::LJBondScalars nbs =
                                    sh_bond_scalars->get(ntl.lj_type);
                                const float sigma_ab = lj_type_data.get_sigma_half()
                                    + npot.get_sigma_half();
                                const float eps_wall = own_bs.sqrt_w * nbs.sqrt_w;
                                const float f_over_r = bond_wca_force_over_r(r2, sigma_ab, eps_wall);
                                if (f_over_r != 0.0f) {
                                    const float liq_w = 1.0f - own_liq_h
                                        - static_cast<float>(sh_liq[nw]) * HALF_SCALE;
                                    const float lambda = fminf(lj_type_lambda.lambda.get_index(),
                                        ntl.lambda.get_index());
                                    const float s = liq_w * lambda * f_over_r;
                                    total_force += make_float2(s * dx, s * dy);
                                }
                            },
                            [](const uint16_t) {});
                    }

                    // ---- WALK 3: the bond core over the packs, blend weight
                    // (1 − liq_pair) — Б′: the bonded pair's COLD channel; no
                    // λ (maturity invariant). At liq_pair = 1 the leg is an
                    // exact zero: a bond in the melt is force-invisible, which
                    // is WHY the 2.5σ cut needs no second reaper. ----
                    {
                        const auto bond0 = bond_ws->pairlist.partners[0][dom_idx];
                        lj::pairlist::walk_pairlist(bond_ws->pairlist,
                            dom_idx, bond0, win_spatial_idx, n_win_lj,
                            [&](const uint16_t nw)
                            {
                                const float2 npos = sh_positions[nw];
                                const float dx = lj_pos.x - npos.x;
                                const float dy = lj_pos.y - npos.y;
                                const float r2 = dx * dx + dy * dy;
                                const data_set::LjTypeLambda ntl = sh_lj_type_lambda[nw];
                                const data_set::LJPotential npot =
                                    sh_potentials->get(ntl.lj_type);
                                const data_set::LJBondScalars nbs =
                                    sh_bond_scalars->get(ntl.lj_type);
                                const BondPairScalars pair = combine_bond_pair(
                                    own_bs, nbs,
                                    lj_type_data.get_sigma_half(), npot.get_sigma_half());
                                const float w_pair = 1.0f - own_liq_h
                                    - static_cast<float>(sh_liq[nw]) * HALF_SCALE;
                                const float s = w_pair * bond_core_force_over_r(r2, pair);
                                total_force += make_float2(s * dx, s * dy);
                            },
                            [](const uint16_t) {});
                    }

                    scatter_ref = lj_data.dom_spatial.to_molecule[dom_idx];
                    const data_set::mol_ref mol_reference = scatter_ref.get_mol_ref();
                    {
                        data_set::Domain* sd = sh_domains[mol_reference.get_domain_dir()];
                        const data_set::orient_t mol_orient = sd->molecules.orientation[mol_reference.get_mol_idx()];
                        const float2 mol_cos_sin = mol_orient.cos_sin();
                        const float2 lj_relative_pos = sh_sites->rel_pos(ws_palette,
                            sh_sites->row(scatter_ref.get_additional_data(), scatter_ref.get_lj_id())).to_float2();
                        const float2 rotated_pos = make_float2(
                            lj_relative_pos.x * mol_cos_sin.x - lj_relative_pos.y * mol_cos_sin.y,
                            lj_relative_pos.x * mol_cos_sin.y + lj_relative_pos.y * mol_cos_sin.x);
                        torque = rotated_pos.x * total_force.y - rotated_pos.y * total_force.x;
                    }
                }

                // ---- warp aggregation + the single scatter (the LJI tail) ----
                const uint32_t mol_key = static_cast<uint32_t>(scatter_ref.get_mol_ref().get_raw());
                cg::coalesced_group group = cg::labeled_partition(warp, mol_key);
                const int grp_rank = group.thread_rank();
                const int grp_size = group.size();
                float sum_fx = total_force.x;
                float sum_fy = total_force.y;
                float sum_tq = torque;
                for (int off = 1; off < grp_size; off <<= 1) {
                    const bool acc = (grp_rank + off < grp_size);
                    float o;
                    o = group.shfl_down(sum_fx, off); if (acc) sum_fx += o;
                    o = group.shfl_down(sum_fy, off); if (acc) sum_fy += o;
                    o = group.shfl_down(sum_tq, off); if (acc) sum_tq += o;
                }
                if (grp_rank == 0 && scatter_ref.get_mol_ref().get_domain_dir() != INACTIVE_DIR) {
                    const data_set::mol_ref mol_reference = scatter_ref.get_mol_ref();
                    const uint16_t mol_local_idx = mol_reference.get_mol_idx();
                    const data_set::mol_type_t mol_type = scatter_ref.get_additional_data();
                    data_set::Domain* source_domain = sh_domains[mol_reference.get_domain_dir()];
                    const float inv_mass = sh_mol->inv_mass_of(ws_palette, mol_type);
                    const int2 q_acc = encode_accel(
                        make_float2(sum_fx * inv_mass, sum_fy * inv_mass));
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
