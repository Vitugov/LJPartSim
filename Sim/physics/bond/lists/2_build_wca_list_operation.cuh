#pragma once

#include <cuda_runtime.h>
#include <cassert>
#include <climits>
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


namespace particle_craft::physics_engine::bond::lists {

	// ========================================================================
	// WCAList materialization (bond dynamics plan §A6): the liq-half of the
	// splitter. Per OWN dom site, a TWO-CURSOR MERGE of the sorted WallList
	// segment × the sorted bond packs (§A5) — drop bonded pairs and
	// saturated pairs (both at LIQ_FULL — wall weight zero), keep the rest:
	//   WCAList = WallList − bonded − (liq_i = liq_j = LIQ_FULL).
	//
	// Both inputs are ASCENDING by construction (WallList inherits the
	// Verlet traversal order — the NAMED INVARIANT; packs are §A5-sorted);
	// the debug tripwire below is the invariant's load-bearing guard: any
	// Verlet-build reorder must update this filter in the same commit
	// (design doc §6). WCAList ⊆ WallList — no own capacity, no overflow.
	//
	// Runs AFTER the packs build AND after the liq bake (order (б)): the
	// plane it reads is the APPLIED weight of this update — a pair dropped
	// here as saturated is exactly a pair the force kernel would weight at
	// zero. Bond-gated.
	// ========================================================================
	struct BuildWcaListOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr int BOND_SLOTS = core::config::bondwca::BOND_PER_SITE_LIMIT;

		using Shmem = SharedLayout<
			Slot<data_set::liq_t, WinH1Ops::Cfg::LJ_LIMIT>>;   // 0: the baked phase plane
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
			data_set::liq_t* sh_liq = Shmem::get<0>(shared_mem);

			// ============================================================
			// STAGE 1: stage the baked liq plane (two reads per merged pair)
			// ============================================================
			const int total_win_lj = lj_data.win_spatial.layout.total_elements;
			PC_SAFE_LOOP_BOUND(n_win_lj, thread_idx == 0, data.gpu_log, domain_idx,
				total_win_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_WCA_LIST_SITES);
			for (int w = thread_idx; w < n_win_lj; w += block_size) {
				sh_liq[w] = bond_ws->liq[w];
			}
			__syncthreads();

			// ============================================================
			// STAGE 2: per own dom site — merge WallList × bond packs
			// ============================================================
			const int total_dom_lj = lj_data.dom_spatial.layout.total_elements;
			const int dom_lj_count = (total_dom_lj > DomOps::Cfg::LJ_LIMIT)
				? DomOps::Cfg::LJ_LIMIT : total_dom_lj;

			for (int dom_idx = thread_idx; dom_idx < dom_lj_count; dom_idx += block_size)
			{
				// Decode this site's bond deltas into registers (<= 12,
				// ascending by the §A5 emission sort).
				int16_t bond_deltas[BOND_SLOTS];
				int n_bond = 0;
				{
					auto pack = bond_ws->pairlist.partners[0][dom_idx];
					for (int pack_idx = 0;
						pack_idx < data_set::BondPairList::PARTNERS_STRUCT_LIMIT; ++pack_idx)
					{
						const int sz = static_cast<int>(pack.size());
						for (int i = 0; i < sz; ++i) {
							bond_deltas[n_bond++] = pack.get(i);
						}
						if (sz < static_cast<int>(data_set::PairListPartners6::MAX_PARTNERS)) break;
						if (pack_idx + 1 < data_set::BondPairList::PARTNERS_STRUCT_LIMIT) {
							pack = bond_ws->pairlist.partners[pack_idx + 1][dom_idx];
						}
					}
				}

				const uint16_t own_win = lj_data.dom_spatial.to_win_spatial[dom_idx];
				const data_set::liq_t own_liq = sh_liq[own_win];

				// Pack-0 hoist (the walker contract) — the WALL list side.
				auto packed_neighbors = bond_ws->wall_list.partners[0][dom_idx];

				lj::pairlist::PairListWriter writer;
				int cursor = 0;                 // bond-side merge cursor
				int prev_delta = INT_MIN;       // ascending-order tripwire (debug)

				lj::pairlist::walk_pairlist(bond_ws->wall_list,
					dom_idx, packed_neighbors, own_win, n_win_lj,
					[&](const uint16_t neighbor_win_idx)
					{
						writer.flush_pending(bond_ws->wca_list, dom_idx);

						const int delta = static_cast<int>(neighbor_win_idx)
							- static_cast<int>(own_win);

						// TRIPWIRE (named invariant, design doc §6): the
						// WallList segment must ascend — the merge stands on
						// the Verlet build traversal order.
						assert(delta > prev_delta);
						prev_delta = delta;

						// Advance the bond cursor; equal delta = bonded pair.
						while (cursor < n_bond && bond_deltas[cursor] < delta) ++cursor;
						if (cursor < n_bond && bond_deltas[cursor] == delta) return;

						// liq_pair = 1 (both at/above the band base — the
						// weight saturates at P_BAND_BASE) — wall weight zero.
						// Same predicate the force kernel's clamped staging
						// yields: a pair dropped here is exactly a pair the
						// force would weight at zero.
						if (own_liq >= core::config::bondwca::P_BAND_BASE
							&& sh_liq[neighbor_win_idx] >= core::config::bondwca::P_BAND_BASE) return;

						writer.push(static_cast<int16_t>(delta));
					},
					[](const uint16_t) { /* observer: LJI is the canonical OOB logger */ });

				writer.finish(bond_ws->wca_list, dom_idx);
			}
		}
	};
}
