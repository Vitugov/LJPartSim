#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "core/common/block_prefix_scan.cuh"
#include "core/log/gpu_log_entry.h"
#include "data_set/structures/type_palette.h"


namespace particle_craft::physics_engine::molecules::preparation::palette {

	// ========================================================================
	// Type palette build (docs/type_palette_plan.md §4): one block per
	// domain, right after BuildMolWindowRefs (so on BOTH ring preps).
	//
	//   1. presence bitset over the GLOBAL molecule types of the H2 window
	//      molecules (atomicOr — order-free);
	//   2. canonical rank by ascending global id (prefix popcount over the
	//      bitset words) -> mol_global[] (the first MOL_SLOTS present types);
	//   3. site CSR over the candidates (exclusive scan of the catalog site
	//      counts) -> the admitted PREFIX that fits SITE_SLOTS;
	//   4. LJ union over the admitted prefix (bitset + rank) -> lj_global[];
	//      if it exceeds LJ_SLOTS the admitted prefix is cut greedily
	//      (thread 0, pathological path only) and the union is rebuilt;
	//   5. materialization: site rows {rel_pos, lj palette index}, per-type
	//      scalars, per-LJ-type potentials/bond scalars — byte copies of the
	//      catalog entries;
	//   6. win_mol_pal[i] for every window molecule (PAL_NONE = not admitted
	//      or phantom source); PALETTE_OVERFLOW logged once per domain when
	//      anything was cut.
	//
	// Admission is a PREFIX of the canonical order — deterministic, and the
	// test "rank < mol_count" is the admission test everywhere.
	// ========================================================================
	struct BuildTypePaletteOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<kernel_launcher::StrideTraversal, 1>;

		static constexpr int BLOCK_SIZE = 512;   // one block per domain: latency-bound gathers, more in flight

		using Palette = data_set::TypePalette;
		// The presence bitsets cover the full MolType index range (15 bits).
		static constexpr int TYPE_BITS  = 1 << 15;
		static constexpr int WORDS      = TYPE_BITS / 32;   // 1024

		using Shmem = SharedLayout<
			Slot<uint32_t, WORDS>,                       // 0: mol presence bitset
			Slot<uint32_t, WORDS>,                       // 1: lj presence bitset
			Slot<uint16_t, WORDS>,                       // 2: mol word prefix (exclusive popcount)
			Slot<uint16_t, WORDS>,                       // 3: lj word prefix
			Slot<data_set::Domain*, igw::directions::COUNT>,   // 4: neighbor domains
			Slot<int, 8>,                                // 5: scalars (totals / cuts / counters)
			Slot<uint16_t, WinH2Ops::Cfg::MOLECULES_LIMIT>>;   // 6: global type per window molecule (TYPE_NONE = phantom)
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		// scalar slots
		static constexpr int S_MOL_TOTAL = 0;   // present molecule types
		static constexpr int S_LJ_TOTAL  = 1;   // lj types of the admitted prefix
		static constexpr int S_ADMITTED  = 2;   // admitted prefix length
		static constexpr int S_SITES     = 3;   // site rows of the admitted prefix
		static constexpr int S_REJECTED  = 4;   // window molecules with PAL_NONE
		static constexpr int S_OVERFLOW  = 5;   // OVERFLOW_* bits

		__device__ __forceinline__
		static int rank_of(const uint32_t* bits, const uint16_t* wprefix, const int id) {
			const int w = id >> 5;
			const uint32_t below = bits[w] & ((1u << (id & 31)) - 1u);
			return static_cast<int>(wprefix[w]) + __popc(below);
		}

		__device__ __forceinline__
		static bool is_set(const uint32_t* bits, const int id) {
			return (bits[id >> 5] >> (id & 31)) & 1u;
		}

		// Exclusive prefix popcount over the first `words` bitset words ->
		// wprefix; total -> sh_scalars[slot]. Block-cooperative (ends on the
		// scan's own barriers; the caller syncs before reading the results).
		// `words` is the CATALOG's word count, not WORDS: a 9-type catalog
		// scans one word, not 1024 (the barrier cost of the scan is per
		// iteration, ncu 2026-10-23: 40 % of the kernel sat on CTA barriers).
		__device__ __forceinline__
		static void rank_words(const uint32_t* bits, uint16_t* wprefix, int* total_slot, const int words) {
			core::common::kernel_prefabs::block_exclusive_prefix_scan<BLOCK_SIZE>(
				[&](const int w) { return __popc(bits[w]); },
				[&](const int w, const int, const int exclusive) { wprefix[w] = static_cast<uint16_t>(exclusive); },
				[&](const int total) { *total_slot = total; },
				words);
		}

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			data_set::DomainWorkspace* ws = data.workspaces.workspace(domain_idx);
			data_set::LJWorkspace& lj_data = ws->lj_data;
			Palette& pal = lj_data.palette;
			const data_set::CatalogTables& cat = data.lookup_tables.catalog;
			const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

			extern __shared__ char shared_mem[];
			uint32_t* mol_bits   = Shmem::get<0>(shared_mem);
			uint32_t* lj_bits    = Shmem::get<1>(shared_mem);
			uint16_t* mol_prefix = Shmem::get<2>(shared_mem);
			uint16_t* lj_prefix  = Shmem::get<3>(shared_mem);
			data_set::Domain** sh_domains = Shmem::get<4>(shared_mem);
			int* sh = Shmem::get<5>(shared_mem);
			uint16_t* sh_types = Shmem::get<6>(shared_mem);
			constexpr uint16_t TYPE_NONE = 0xFFFF;

			// The H2 MOLECULE window count (the mol refs list length — what
			// BuildMolWindowRefs just wrote). NOT win_molecular.layout: that is
			// the LJ prep's SITE-slot layout, stale/zero at this point.
			int n_win = ws->molecules_data.window.layout.total_elements;
			if (n_win > WinH2Ops::Cfg::MOLECULES_LIMIT) n_win = WinH2Ops::Cfg::MOLECULES_LIMIT;

			// The bitset work is sized by the CATALOG (global ids < mol_types /
			// lj_types), not by the 32k MolType range — see rank_words.
			const int mol_words = min((cat.mol_types + 31) >> 5, WORDS);
			const int lj_words  = min((cat.lj_types + 31) >> 5, WORDS);

			// ---- 0. clear ----
			for (int w = thread_idx; w < mol_words; w += block_size) mol_bits[w] = 0u;
			for (int w = thread_idx; w < lj_words; w += block_size) lj_bits[w] = 0u;
			if (thread_idx < igw::directions::COUNT) {
				sh_domains[thread_idx] = neighbors.has_neighbor[thread_idx]
					? data.get_domain(neighbors.neighbor_indices[thread_idx]) : nullptr;
			}
			if (thread_idx < 8) sh[thread_idx] = 0;
			__syncthreads();

			// ---- 1. presence of the window molecules' GLOBAL types (the
			// gathered type is cached per window molecule for step 6 — the
			// ref -> Domain chain is the kernel's only latency-bound part) ----
			// Warp-aggregated presence: lanes of a warp that hit the SAME bitset
			// word combine their bits (match + reduce) and ONE lane writes —
			// a single-type window used to fire one shared atomicOr per molecule
			// into one word (32-way intra-warp serialization). The loop is
			// warp-uniform (the bound is applied inside) so the collectives see
			// a full mask.
			// UNROLL molecules per thread per round: the type gathers of a
			// round are issued back to back (independent), so the round pays
			// ONE latency instead of UNROLL — the block's critical path is this
			// loop (12 waves x per-block latency on a 2000-domain scene).
			constexpr int UNROLL = 4;
			for (int base = 0; base < n_win; base += block_size * UNROLL) {
				// Round 1: the UNROLL window refs (coalesced, independent).
				data_set::mol_ref ref[UNROLL];
				#pragma unroll
				for (int u = 0; u < UNROLL; ++u) {
					const int i = base + u * block_size + thread_idx;
					ref[u] = (i < n_win) ? lj_data.win_molecular.mol_refs[i]
					                     : data_set::mol_ref(static_cast<uint8_t>(igw::directions::COUNT), 0);
				}
				// Round 2: the UNROLL type gathers (independent of each other).
				uint16_t g[UNROLL];
				#pragma unroll
				for (int u = 0; u < UNROLL; ++u) {
					g[u] = TYPE_NONE;
					const uint8_t dir = ref[u].get_domain_dir();
					if (dir < igw::directions::COUNT) {
						const data_set::Domain* dom = sh_domains[dir];
						if (dom != nullptr) g[u] = dom->molecules.molecule_type_id[ref[u].get_mol_idx()].index();
					}
				}
				#pragma unroll
				for (int u = 0; u < UNROLL; ++u) {
					const int i = base + u * block_size + thread_idx;
					if (i < n_win) sh_types[i] = g[u];
					const unsigned live = __ballot_sync(0xFFFFFFFFu, g[u] != TYPE_NONE);
					if (g[u] != TYPE_NONE) {
						const int word = g[u] >> 5;
						const unsigned peers = __match_any_sync(live, word);
						const uint32_t bits = __reduce_or_sync(peers, 1u << (g[u] & 31));
						if ((peers & (peers - 1u)) == 0u || (__ffs(peers) - 1) == (thread_idx & 31)) {
							atomicOr(&mol_bits[word], bits);
						}
					}
				}
			}
			__syncthreads();

			// ---- 2. canonical rank -> candidates ----
			rank_words(mol_bits, mol_prefix, &sh[S_MOL_TOTAL], mol_words);
			__syncthreads();
			const int present = sh[S_MOL_TOTAL];
			const int n_cand = (present < Palette::MOL_SLOTS) ? present : Palette::MOL_SLOTS;
			if (thread_idx == 0 && present > Palette::MOL_SLOTS) sh[S_OVERFLOW] |= Palette::OVERFLOW_MOL;
			for (int w = thread_idx; w < mol_words; w += block_size) {
				uint32_t bits = mol_bits[w];
				int r = mol_prefix[w];
				while (bits != 0u) {
					const int b = __ffs(bits) - 1;
					if (r < n_cand) pal.mol_global[r] = static_cast<uint16_t>((w << 5) | b);
					bits &= bits - 1u;
					++r;
				}
			}
			__syncthreads();

			// ---- 3. site CSR over the candidates; cut to SITE_SLOTS ----
			core::common::kernel_prefabs::block_exclusive_prefix_scan<BLOCK_SIZE>(
				[&](const int p) { return cat.site_count(pal.mol_global[p]); },
				[&](const int p, const int, const int exclusive) { pal.site_base[p] = static_cast<uint16_t>(exclusive); },
				[&](const int total) { pal.site_base[n_cand] = static_cast<uint16_t>(total); sh[S_SITES] = total; },
				n_cand);
			__syncthreads();
			if (thread_idx == 0) {
				int m = n_cand;
				if (sh[S_SITES] > Palette::SITE_SLOTS) {
					sh[S_OVERFLOW] |= Palette::OVERFLOW_SITES;
					while (m > 0 && static_cast<int>(pal.site_base[m]) > Palette::SITE_SLOTS) --m;
				}
				sh[S_ADMITTED] = m;
			}
			__syncthreads();

			// ---- 4. LJ union over the admitted prefix; cut to LJ_SLOTS ----
			for (int pass = 0; pass < 2; ++pass) {
				const int m = sh[S_ADMITTED];
				for (int p = thread_idx; p < m; p += block_size) {
					const int g = pal.mol_global[p];
					const int n = cat.site_count(g);
					for (int k = 0; k < n; ++k) {
						const int l = cat.site_lj_type_of(g, k);
						atomicOr(&lj_bits[l >> 5], 1u << (l & 31));
					}
				}
				__syncthreads();
				rank_words(lj_bits, lj_prefix, &sh[S_LJ_TOTAL], lj_words);
				__syncthreads();
				if (pass == 1 || sh[S_LJ_TOTAL] <= Palette::LJ_SLOTS) break;
				// Pathological: more distinct atom types than LJ_SLOTS. Greedy
				// prefix by thread 0 over a fresh union; then rebuild (pass 1).
				for (int w = thread_idx; w < lj_words; w += block_size) lj_bits[w] = 0u;
				__syncthreads();
				if (thread_idx == 0) {
					sh[S_OVERFLOW] |= Palette::OVERFLOW_LJ;
					int count = 0, m_cut = 0;
					for (; m_cut < m; ++m_cut) {
						const int g = pal.mol_global[m_cut];
						const int n = cat.site_count(g);
						int fresh = 0;
						for (int k = 0; k < n; ++k) {
							const int l = cat.site_lj_type_of(g, k);
							if (!is_set(lj_bits, l)) { lj_bits[l >> 5] |= 1u << (l & 31); ++fresh; }
						}
						if (count + fresh > Palette::LJ_SLOTS) break;
						count += fresh;
					}
					sh[S_ADMITTED] = m_cut;
				}
				__syncthreads();
				for (int w = thread_idx; w < lj_words; w += block_size) lj_bits[w] = 0u;
				__syncthreads();
			}
			const int m = sh[S_ADMITTED];
			const int lj_count = sh[S_LJ_TOTAL];
			const int site_count = pal.site_base[m];

			// ---- 5. materialization ----
			for (int w = thread_idx; w < lj_words; w += block_size) {
				uint32_t bits = lj_bits[w];
				int r = lj_prefix[w];
				while (bits != 0u) {
					const int b = __ffs(bits) - 1;
					pal.lj_global[r] = static_cast<uint16_t>((w << 5) | b);
					bits &= bits - 1u;
					++r;
				}
			}
			for (int p = thread_idx; p < m; p += block_size) {
				const int g = pal.mol_global[p];
				pal.inv_mass[p] = cat.inv_mass_of(g);
				pal.inv_moi[p]  = cat.inv_moi_of(g);
				const int base = pal.site_base[p];
				const int n = static_cast<int>(pal.site_base[p + 1]) - base;
				for (int k = 0; k < n; ++k) {
					pal.site_rel_pos[base + k] = cat.site_rel_pos_of(g, k);
					pal.site_lj_pal[base + k] = static_cast<uint8_t>(
						rank_of(lj_bits, lj_prefix, cat.site_lj_type_of(g, k)));
				}
			}
			// lj_global is written (global memory) by other threads in the loop
			// above and READ by the potentials loop below — the barrier is the
			// visibility guarantee (its absence corrupted the potentials for
			// windows whose LJ palette changed between updates: stale ids).
			__syncthreads();
			for (int l = thread_idx; l < lj_count; l += block_size) {
				const int g = pal.lj_global[l];
				pal.potential[l]    = cat.potential_of(g);
				pal.bond_scalars[l] = cat.bond_scalars_of(g);
			}

			// ---- 6. palette slot per window molecule ----
			int rejected = 0;
			for (int i = thread_idx; i < n_win; i += block_size) {
				const uint16_t g = sh_types[i];
				uint8_t slot = Palette::PAL_NONE;
				if (g != TYPE_NONE) {
					const int r = rank_of(mol_bits, mol_prefix, g);
					if (r < m) slot = static_cast<uint8_t>(r);
					else ++rejected;
				}
				pal.win_mol_pal[i] = slot;
			}
			if (rejected != 0) atomicAdd(&sh[S_REJECTED], rejected);
			__syncthreads();

			if (thread_idx == 0) {
				pal.mol_count = static_cast<uint16_t>(m);
				pal.lj_count = static_cast<uint16_t>(lj_count);
				pal.site_count = static_cast<uint16_t>(site_count);
				pal.present_count = static_cast<uint16_t>(present);
				pal.overflow = static_cast<uint32_t>(sh[S_OVERFLOW]);
				pal.rejected_molecules = static_cast<uint32_t>(sh[S_REJECTED]);
				if (sh[S_OVERFLOW] != 0) {
					// WARNING (owner 2026-10-23): the window exceeded a palette
					// limit — the rejected molecules carry no sites this update.
					data.gpu_log.push_fields(core::log::PALETTE_OVERFLOW,
						data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
						static_cast<uint32_t>(sh[S_OVERFLOW]),
						static_cast<uint32_t>(present - m),
						static_cast<uint32_t>(sh[S_REJECTED]));
				}
			}
		}
	};
}
