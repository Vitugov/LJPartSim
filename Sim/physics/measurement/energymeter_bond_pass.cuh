#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/lj/forces/lj_force_math.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "physics/bond/bond_book_math.cuh"
#include "data_set/structures/bond_workspace.h"
#include "core/configs/energy_config.h"
#include "core/log/loop_bound_check.cuh"
#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include <nvtx3/nvtx3.hpp>
#include "physics/helpers/palette_shared.cuh"

namespace particle_craft::physics_engine::measurement
{
	// ========================================================================
	// The BOND-WORLD pair pass of the energymeter (schema Б′, ONE blend
	// formula — Д6 died with variant Г). In bond worlds the pair-potential
	// measurement MOVES to a record AFTER the bond block: the applied forces
	// read THIS update's liq plane and packs, which are born after the bake —
	// the Verlet-slot P-pass would book a stale-by-one-update liq. Positions
	// do not move inside the Stage, so the measurement point is the same.
	//
	// Books, per own dom site (½ per side — pairs visited from both owners),
	// ALL into the u_lj accumulator (FOLDED: the column is "the pair
	// potential", worklog 2026-07-22) — the EXACT antiderivatives of the
	// three applied force legs, same weights:
	//   liq_pair·λ·[U_LJ − U_LJ(r_c)]      over the base pairlist (Д2)
	//   (1−liq_pair)·λ·U_WCA(ε_wall)       over the wca_list
	//   (1−liq_pair)·[U_WCA(ε_B) + U_M·T]  over the bond packs (no λ —
	//                                       the maturity invariant)
	// ========================================================================
	struct MeterBondPpassOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal>;

		static constexpr int BLOCK_SIZE = 256;

		using Shmem = SharedLayout<
			Slot<palette::PalPotentialsShared>,                     // 0: palette potentials (whole)
			Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,      // 1: positions
			Slot<data_set::LjTypeLambda, WinH1Ops::Cfg::LJ_LIMIT>,  // 2
			Slot<data_set::liq_t, WinH1Ops::Cfg::LJ_LIMIT>,         // 3: phase plane
			Slot<palette::PalBondScalarsShared>,                    // 4: palette bond scalars (whole)
			Slot<long long, BLOCK_SIZE>>;                           // 5: reduce
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::LJWorkspace& lj_data =
				data.workspaces.workspace(domain_idx)->lj_data;
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);

			extern __shared__ char shared_mem[];
			auto* sh_potentials = Shmem::get<0>(shared_mem);
			auto* sh_positions = Shmem::get<1>(shared_mem);
			auto* sh_lj_type_lambda = Shmem::get<2>(shared_mem);
			auto* sh_liq = Shmem::get<3>(shared_mem);
			auto* sh_bond_scalars = Shmem::get<4>(shared_mem);
			auto* sh_reduce = Shmem::get<5>(shared_mem);

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;
			sh_potentials->load_from(&lj_data.palette, thread_idx, block_size);
			sh_bond_scalars->load_from(&lj_data.palette, thread_idx, block_size);

			int total_win_lj = lj_data.win_spatial.layout.total_elements;
			if (total_win_lj > WinH1Ops::Cfg::LJ_LIMIT) {
				total_win_lj = WinH1Ops::Cfg::LJ_LIMIT;
			}
			for (int w = thread_idx; w < total_win_lj; w += block_size) {
				sh_positions[w] = lj_data.win_spatial.position[w];
				sh_lj_type_lambda[w] = lj_data.win_spatial.lj_type_lambda[w];
				// Per-site weight saturate at staging — the SAME clamp the
				// force kernel applies (U must be the antiderivative of the
				// applied force, weights included).
				sh_liq[w] = min(bond_ws->liq[w],
					static_cast<data_set::liq_t>(core::config::bondwca::P_BAND_BASE));
			}
			__syncthreads();

			int dom_lj_count = lj_data.dom_spatial.layout.total_elements;
			if (dom_lj_count > core::config::lj::PER_DOMAIN_LIMIT) {
				dom_lj_count = core::config::lj::PER_DOMAIN_LIMIT;
			}

			long long u_quanta = 0;
			for (int dom_idx = thread_idx; dom_idx < dom_lj_count; dom_idx += block_size) {
				const auto pack0 = lj_data.base_pairlist.partners[0][dom_idx];
				const uint16_t win_spatial_idx = lj_data.dom_spatial.to_win_spatial[dom_idx];
				const data_set::LjTypeLambda lj_type_lambda = sh_lj_type_lambda[win_spatial_idx];
				const data_set::LJPotential lj_type_data =
					sh_potentials->get(lj_type_lambda.lj_type);
				const float2 lj_pos = sh_positions[win_spatial_idx].to_float2();
				const float own_liq = static_cast<float>(sh_liq[win_spatial_idx]);
				const data_set::LJBondScalars own_bs =
					sh_bond_scalars->get(lj_type_lambda.lj_type);

				double u_site = 0.0;

				// liq_pair·λ·U_LJ_shifted over the base pairlist (Д2).
				lj::pairlist::walk_pairlist(lj_data.base_pairlist, dom_idx, pack0,
					win_spatial_idx, total_win_lj,
					[&](const uint16_t nw)
					{
						const data_set::LjTypeLambda ntl = sh_lj_type_lambda[nw];
						const lj::forces::LjPairParameters pp =
							lj::forces::get_pair_lj_parameters(
								lj_type_data, lj_type_lambda.lambda,
								sh_potentials->get(ntl.lj_type),
								ntl.lambda);
						float u = lj::forces::compute_pair_potential(pp,
							lj_pos, sh_positions[nw].to_float2());
						if (fabsf(u) > core::config::energy::METER_PAIR_U_CLIP) {
							u = copysignf(core::config::energy::METER_PAIR_U_CLIP, u);
						}
						const float liq_pair = (own_liq + static_cast<float>(sh_liq[nw]))
							* (0.5f / static_cast<float>(core::config::bondwca::P_BAND_BASE));
						u_site += static_cast<double>(liq_pair * u);
					},
					[](const uint16_t) {});

				// (1−liq_pair)·λ·U_WCA(ε_wall) over the wca_list.
				{
					const auto wca0 = bond_ws->wca_list.partners[0][dom_idx];
					lj::pairlist::walk_pairlist(bond_ws->wca_list, dom_idx, wca0,
						win_spatial_idx, total_win_lj,
						[&](const uint16_t nw)
						{
							const float2 npos = sh_positions[nw].to_float2();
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
#ifdef __CUDA_ARCH__
							const float r = r2 > 0.0f ? r2 * rsqrtf(r2) : 0.0f;
#else
							const float r = sqrtf(r2);
#endif
							const float u_w = physics_engine::bond::bond_u_wca(
								r, sigma_ab, own_bs.sqrt_w * nbs.sqrt_w);
							if (u_w != 0.0f) {
								const float liq_w = 1.0f - (own_liq
									+ static_cast<float>(sh_liq[nw]))
									* (0.5f / static_cast<float>(core::config::bondwca::P_BAND_BASE));
								const float lambda = fminf(lj_type_lambda.lambda.get_index(),
									ntl.lambda.get_index());
								u_site += static_cast<double>(liq_w * lambda * u_w);
							}
						},
						[](const uint16_t) {});
				}

				// (1−liq_pair)·U_bond over the packs — the blend weight of the
				// applied bond force (Б′; no λ — the maturity invariant).
				{
					const auto bond0 = bond_ws->pairlist.partners[0][dom_idx];
					lj::pairlist::walk_pairlist(bond_ws->pairlist, dom_idx, bond0,
						win_spatial_idx, total_win_lj,
						[&](const uint16_t nw)
						{
							const float2 npos = sh_positions[nw].to_float2();
							const float dx = lj_pos.x - npos.x;
							const float dy = lj_pos.y - npos.y;
							const float r2 = dx * dx + dy * dy;
							const data_set::LjTypeLambda ntl = sh_lj_type_lambda[nw];
							const data_set::LJPotential npot =
								sh_potentials->get(ntl.lj_type);
							const data_set::LJBondScalars nbs =
								sh_bond_scalars->get(ntl.lj_type);
							const physics_engine::bond::BondPairScalars pair =
								physics_engine::bond::combine_bond_pair(own_bs, nbs,
									lj_type_data.get_sigma_half(), npot.get_sigma_half());
#ifdef __CUDA_ARCH__
							const float r = r2 > 0.0f ? r2 * rsqrtf(r2) : 0.0f;
#else
							const float r = sqrtf(r2);
#endif
							const float w_pair = 1.0f - (own_liq
								+ static_cast<float>(sh_liq[nw]))
								* (0.5f / static_cast<float>(core::config::bondwca::P_BAND_BASE));
							u_site += static_cast<double>(w_pair
								* physics_engine::bond::bond_u_bond(r, pair));
						},
						[](const uint16_t) {});
				}

				u_quanta += __double2ll_rn(0.5 * u_site
					* core::config::energy::METER_INV_QUANTUM);
			}

			// Block reduction (int64, order-free) -> the u_lj accumulator.
			sh_reduce[thread_idx] = u_quanta;
			__syncthreads();
			for (int s = block_size / 2; s > 0; s >>= 1) {
				if (thread_idx < s) sh_reduce[thread_idx] += sh_reduce[thread_idx + s];
				__syncthreads();
			}
			if (thread_idx == 0) {
				data.workspaces.workspace(domain_idx)->measurement.u_lj = sh_reduce[0];
			}
		}
	};

	// The launch wrapper (the phase idiom) for the WSM record.
	struct EnergymeterBondPassPhase {
		static void execute(KernelDataSet& data, const int domains_count,
			cudaStream_t stream = nullptr)
		{
			nvtx3::scoped_range _nvtx{ "measure_bond" };
			launch<MeterBondPpassOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};
}
