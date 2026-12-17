#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/pairlist/pairlist_writer.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "data_set/structures/bond_workspace.h"
#include "core/configs/bond_wca_config.h"
#include "core/log/loop_bound_check.cuh"
#include "physics/helpers/palette_shared.cuh"


namespace particle_craft::physics_engine::bond::lists {

	// ========================================================================
	// WallList builder (bond dynamics plan §A4): the r-half of the splitter.
	// Per OWN dom site, walk the fresh base_pairlist segment and keep every
	// partner with r² < WALL_COVERAGE_RADIUS²(σ_AB), where
	// WALL_COVERAGE_RADIUS = 2^(1/6)·σ_AB + 0.6·σ_min (the §2 named
	// contract). Bonds INCLUDED, liq-BLIND — this is the future chemistry /
	// formation-candidate list; the liq-half (WCA filter) runs later in the
	// bond block on the baked liq.
	//
	// SORTED BY CONSTRUCTION: emission inherits the Verlet segment's
	// ascending window-index order (the NAMED INVARIANT of the Verlet build
	// traversal — design doc §6); the WCA merge filter downstream stands on
	// it (its debug tripwire asserts the order).
	//
	// Overflow (> WALL_PARTNERS_LIMIT kept): excess partners are dropped by
	// the writer, logged LOUDLY via CAP_OVERFLOW_WALL_LIST. The test is
	// n_kept > LIMIT — NOT writer.blocks() (the exact-fill trap: 18 = 3
	// full packs makes finish() emit a 4th empty terminator, blocks() = 4 —
	// a false positive; execution Q&A В11).
	//
	// Positions/types are staged to shared à la the BasePairList build;
	// positions are Stage-constant, so the record slot (after the meter
	// group, before K0/K1) reads the same bytes the Verlet build saw.
	// Bond-gated (type-1); DORMANT product until the forces package.
	// ========================================================================
	struct BuildWallListOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal>;

		static constexpr int BLOCK_SIZE = 256;

		using Shmem = SharedLayout<
			Slot<palette::PalPotentialsShared>,                     // 0: sh_potentials (palette, whole)
			Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,      // 1: sh_positions
			Slot<data_set::sigma_half_t, WinH1Ops::Cfg::LJ_LIMIT>>; // 2: sh_sigma_half
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			namespace bondwca = core::config::bondwca;

			const int domain_idx = GridMap::domain_idx();

			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			extern __shared__ char shared_mem[];
			auto* sh_potentials = Shmem::get<0>(shared_mem);
			auto* sh_positions = Shmem::get<1>(shared_mem);
			auto* sh_sigma_half = Shmem::get<2>(shared_mem);

			// ============================================================
			// STAGE 1: stage positions + per-site sigma_half (via lj_type)
			// ============================================================
			sh_potentials->load_from(&lj_data.palette, thread_idx, block_size);
			__syncthreads();

			const int total_win_lj = lj_data.win_spatial.layout.total_elements;
			PC_SAFE_LOOP_BOUND(n_win_lj, thread_idx == 0, data.gpu_log, domain_idx,
				total_win_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_WALL_LIST_SITES);
			for (int w = thread_idx; w < n_win_lj; w += block_size) {
				sh_positions[w] = lj_data.win_spatial.position[w];
				const data_set::LjTypeLambda tl = lj_data.win_spatial.lj_type_lambda[w];
				sh_sigma_half[w] = sh_potentials->get(tl.lj_type).get_sigma_half_raw();
			}
			__syncthreads();

			// ============================================================
			// STAGE 2: per own dom site — walk the Verlet segment, r-filter
			// ============================================================
			const int total_dom_lj = lj_data.dom_spatial.layout.total_elements;
			const int dom_lj_count = (total_dom_lj > DomOps::Cfg::LJ_LIMIT)
				? DomOps::Cfg::LJ_LIMIT : total_dom_lj;

			for (int dom_idx = thread_idx; dom_idx < dom_lj_count; dom_idx += block_size)
			{
				// Pack-0 hoist (the walker contract).
				auto packed_neighbors = lj_data.base_pairlist.partners[0][dom_idx];

				const uint16_t own_win = lj_data.dom_spatial.to_win_spatial[dom_idx];
				const float2 own_pos = sh_positions[own_win].to_float2();
				const float own_sigma_half = sh_sigma_half[own_win].to_float();

				lj::pairlist::PairListWriter writer;
				int n_kept = 0;

				lj::pairlist::walk_pairlist(lj_data.base_pairlist,
					dom_idx, packed_neighbors, own_win, n_win_lj,
					[&](const uint16_t neighbor_win_idx)
					{
						// Tic-tac contract: <= 1 push per visit.
						writer.flush_pending(bond_ws->wall_list, dom_idx);

						const float2 nb_pos = sh_positions[neighbor_win_idx].to_float2();
						const float dx = nb_pos.x - own_pos.x;
						const float dy = nb_pos.y - own_pos.y;
						const float r_sq = dx * dx + dy * dy;

						const float sigma = own_sigma_half + sh_sigma_half[neighbor_win_idx].to_float();
						const float cov = core::config::base::TWO_POW_ONE_SIXTH * sigma
							+ bondwca::WALL_COVERAGE_MARGIN;
						if (r_sq >= cov * cov) return;

						// Delta came from a decoded 10-bit pack — re-encodable
						// by construction; ascending order inherited.
						writer.push(static_cast<int16_t>(
							static_cast<int>(neighbor_win_idx) - static_cast<int>(own_win)));
						++n_kept;
					},
					[](const uint16_t) { /* observer: LJI is the canonical OOB logger */ });

				writer.finish(bond_ws->wall_list, dom_idx);

				if (n_kept > bondwca::WALL_PARTNERS_LIMIT) {
					data.gpu_log.push_fields(core::log::CAP_OVERFLOW_WALL_LIST,
						data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
						static_cast<uint32_t>(dom_idx),
						static_cast<uint32_t>(n_kept),
						static_cast<uint32_t>(bondwca::WALL_PARTNERS_LIMIT));
				}
			}
		}
	};
}
