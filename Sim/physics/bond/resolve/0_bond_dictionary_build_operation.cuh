#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/helpers/segment_sort.cuh"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "core/common/block_prefix_scan.cuh"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::bond::resolve {

	// ========================================================================
	// Tag dictionary build (bond_preparation_plan §3): the per-window batch
	// hashmap — tag -> H2 window molecule index. The counting-sort idiom
	// (histogram -> prefix -> scatter) over known keys: perfect CSR layout,
	// no atomicCAS; collisions become a read-side segment scan.
	//
	// Tag sources: each H2 molecule's bond_tag from ITS OWN domain's catalog —
	// residents directly, halo molecules via the peer-read pattern
	// (mol_refs[h2] = (direction, source idx), the row-scatter precedent).
	// Tag 0 = "no bonds" — skipped (can be nobody's partner; entering them
	// would pile every bond-free molecule into bucket 0).
	//
	// Determinism: the provisional scatter draws slots with a racy shared
	// atomicAdd, then the canonical copy-out re-ranks every entry within its
	// bucket segment by the strict total order (tag, h2 index) — the LJ
	// scatter STAGE-2 pattern (segment_rank) — so the OUTPUT bytes are a pure
	// function of the (D1-canonical) window layout.
	// ========================================================================
	struct BondDictionaryBuildOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			WinH2Ops::Cfg::MOLECULES_LIMIT>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr int BUCKETS  = data_set::BondDictionary::BUCKETS;
		static constexpr int CAPACITY = data_set::BondDictionary::CAPACITY;
		static constexpr uint32_t BUCKET_MASK = static_cast<uint32_t>(BUCKETS - 1);

		using Shmem = SharedLayout<
			Slot<int, BUCKETS>,               // 0: sh_hist -> starts -> scatter cursors
			Slot<uint32_t, CAPACITY>,         // 1: sh_entry_tag (provisional order)
			Slot<uint16_t, CAPACITY>>;        // 2: sh_entry_mol (provisional order)
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
			(BLOCK_SIZE / 32) * sizeof(int) +   // warp_sums[] in block_exclusive_prefix_scan
			sizeof(int);                        // sh_running_total in block_exclusive_prefix_scan

		// The molecule's bond tag, via its OWN domain's catalog (0 = none /
		// phantom slot — both mean "not in the dictionary").
		__device__ __forceinline__
		static uint32_t gather_tag(const Data& data,
			const igw::DomainNeighbors& neighbors,
			const data_set::mol_ref mol_info)
		{
			const uint8_t domain_direction = mol_info.get_domain_dir();
			const int source_domain_idx = neighbors.neighbor_indices[domain_direction];
			const data_set::Domain* source_domain = data.get_domain(source_domain_idx);
			if (lj::preparation::is_phantom_slot(neighbors, domain_direction, source_domain)) {
				return 0;
			}
			return data.domain_accessor.bond_catalog(source_domain_idx)
				->bond_tag[mol_info.get_mol_idx()];
		}

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();

			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			const data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];
			data_set::BondDictionary& dict = data.workspaces.bond(domain_idx)->dict;

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			extern __shared__ char shared_mem[];
			int*      sh_hist      = Shmem::get<0>(shared_mem);
			uint32_t* sh_entry_tag = Shmem::get<1>(shared_mem);
			uint16_t* sh_entry_mol = Shmem::get<2>(shared_mem);

			// ============================================================
			// STAGE 0: zero the bucket histogram + the NOTES-INIT RIDER
			// (dynamics plan §C2): kill the PREVIOUS round's formation notes
			// (skin rows included) before the notes pass writes fresh ones —
			// different arrays, no conflict with the dictionary work; the
			// dictionary->notes launch boundary is the barrier.
			// ============================================================
			for (int b = thread_idx; b < BUCKETS; b += block_size) {
				sh_hist[b] = 0;
			}
			{
				uint32_t* notes = data.workspaces.bond(domain_idx)->notes;
				for (int i = thread_idx; i < core::config::lj::PER_DOMAIN_LIMIT; i += block_size) {
					notes[i] = data_set::BOND_NOTE_NONE;
				}
				// (The thermal-notes rider died with the channel — schema Б′.)
			}
			__syncthreads();

			// ============================================================
			// STAGE 1: gather tags -> bucket histogram (tagged molecules only)
			// ============================================================
			PC_SAFE_LOOP_BOUND(n_win_mols, thread_idx == 0, data.gpu_log, domain_idx,
				lj_data.win_molecular.layout.part_count, CAPACITY, core::log::LBS_BOND_DICT_MOLS);
			for (int i = thread_idx; i < n_win_mols; i += block_size) {
				const uint32_t tag = gather_tag(data, domain_neighbors, lj_data.win_molecular.mol_refs[i]);
				if (tag == 0) continue;
				atomicAdd(&sh_hist[tag & BUCKET_MASK], 1);
			}
			__syncthreads();

			// ============================================================
			// STAGE 2: exclusive prefix -> CSR starts (shared + global)
			// ============================================================
			core::common::kernel_prefabs::block_exclusive_prefix_scan<BLOCK_SIZE>(
				[&](const int b) { return sh_hist[b]; },
				[&](const int b, const int value, const int prefix) {
					dict.bucket_start[b] = static_cast<uint16_t>(prefix);
				},
				[&](const int total) {
					dict.bucket_start[BUCKETS] = static_cast<uint16_t>(total);
				},
				BUCKETS);
			__syncthreads();

			// sh_hist becomes the scatter cursors (starts, advanced by atomicAdd).
			// dict.bucket_start already holds the immutable copy for the copy-out.
			for (int b = thread_idx; b < BUCKETS; b += block_size) {
				sh_hist[b] = dict.bucket_start[b];
			}
			__syncthreads();

			// ============================================================
			// STAGE 3: provisional scatter (second gather; storing all tags in
			// shared instead would push the layout past the 48 KB gate)
			// ============================================================
			for (int i = thread_idx; i < n_win_mols; i += block_size) {
				const uint32_t tag = gather_tag(data, domain_neighbors, lj_data.win_molecular.mol_refs[i]);
				if (tag == 0) continue;
				const int p = atomicAdd(&sh_hist[tag & BUCKET_MASK], 1);
				sh_entry_tag[p] = tag;
				sh_entry_mol[p] = static_cast<uint16_t>(i);
			}
			__syncthreads();

			// ============================================================
			// STAGE 4: canonical copy-out — rank within the bucket segment by
			// (tag, h2 index); the pair is unique, so ranks are a permutation.
			// ============================================================
			const int total_entries = dict.bucket_start[BUCKETS];
			for (int p = thread_idx; p < total_entries; p += block_size) {
				const uint32_t my_tag = sh_entry_tag[p];
				const uint16_t my_mol = sh_entry_mol[p];
				const int b = static_cast<int>(my_tag & BUCKET_MASK);
				const int seg_start = dict.bucket_start[b];
				const int seg_len = dict.bucket_start[b + 1] - seg_start;
				const int me = p - seg_start;

				const int rank = helpers::segment_rank(seg_len, me,
					[&](int j, int) {
						const uint32_t t = sh_entry_tag[seg_start + j];
						if (t != my_tag) return t < my_tag;
						return sh_entry_mol[seg_start + j] < my_mol;
					});

				dict.entry_tag[seg_start + rank] = my_tag;
				dict.entry_mol[seg_start + rank] = my_mol;
			}
		}
	};
}
