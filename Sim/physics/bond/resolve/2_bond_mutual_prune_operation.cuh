#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::bond::resolve {

	// ========================================================================
	// The MUTUALITY PRUNE (Ф5; the Ф2 sleep-vs-cut seam closed). The 2.5σ cut
	// is bit-exact on BOTH halves — but only when both halves RESOLVE. A
	// dispersing pair can be cut on the side that still sees the partner
	// while the other side SLEEPS (dictionary miss = keep, never rupture —
	// the Ф2 letter); the sleeping half becomes a CORPSE. Harmless while
	// asleep (no emission, no force) — but if the pair RE-APPROACHES, the
	// corpse resolves and RE-ARMS a ONE-SIDED force: non-conservative, an
	// energy pump, and a broken catalog mirror (caught live by the
	// bondformation E mirror gate at 4.2 Å — inside the cut).
	//
	// The invariant restored: A RECORD STAYS LIVE ONLY WHILE IT IS MUTUAL.
	// Per own dom site: resolve each record through the dictionary (miss /
	// phantom → keep asleep — mutuality is UNKNOWABLE without the partner,
	// and an unresolvable corpse cannot emit anyway); resolved → scan the
	// partner's own row (≤ 12 tags) for our tag; absent → the partner cut
	// us while we slept → DROP.
	//
	// TWO LAUNCHES, race-free by construction:
	//   MARK  — reads catalog rows ONLY, writes per-row verdict bitmasks
	//           into the workspace (prune_mask). No row mutates while any
	//           thread scans peer rows.
	//   APPLY — consumes the masks and rewrites the dirty rows (unique
	//           writer per row = area owner; stable-order compaction, zero
	//           tail — the fused write-back discipline).
	// A single fused check would tear: peer-row scans racing the same
	// launch's compactions could miss a live tag and MANUFACTURE the very
	// one-sidedness this pass kills — and make the outcome scheduling-
	// dependent (the D1 constitution forbids that on catalog bytes).
	//
	// Gated by data.bond_cut (the mutual drop is a cut-class mutation): the
	// dump path (bond_cut = 0) skips both launches — a dump never mutates.
	// ========================================================================

	namespace prune_detail {

		// The shared dictionary-resolve idiom of the pass (the fused
		// kernel's collision-run discipline): tag -> H2 molecule index, or
		// -1 for every MISS class.
		__device__ __forceinline__
		int resolve_tag(const KernelDataSet& data,
			const data_set::LJWorkspace& lj_data,
			const data_set::BondDictionary& dict,
			const igw::DomainNeighbors& domain_neighbors,
			const uint32_t tag, const uint8_t ord)
		{
			constexpr uint32_t BUCKET_MASK =
				static_cast<uint32_t>(data_set::BondDictionary::BUCKETS - 1);

			const int b = static_cast<int>(tag & BUCKET_MASK);
			const int seg_end = dict.bucket_start[b + 1];
			int e = dict.bucket_start[b];
			while (e < seg_end && dict.entry_tag[e] != tag) ++e;
			if (e == seg_end) return -1;
			int h2 = dict.entry_mol[e];
			if (e + 1 < seg_end && dict.entry_tag[e + 1] == tag) {
				h2 = -1;
				for (; e < seg_end && dict.entry_tag[e] == tag; ++e) {
					const data_set::mol_ref cand =
						lj_data.win_molecular.mol_refs[dict.entry_mol[e]];
					const int src_idx =
						domain_neighbors.neighbor_indices[cand.get_domain_dir()];
					const data_set::Domain* src = data.get_domain(src_idx);
					if (lj::preparation::is_phantom_slot(
						domain_neighbors, cand.get_domain_dir(), src)) continue;
					const int cand_type =
						src->molecules.molecule_type_id[cand.get_mol_idx()].index();
					if (ord < data.lookup_tables.catalog.site_count(cand_type)) {
						h2 = dict.entry_mol[e];
						break;
					}
				}
			}
			return h2;
		}
	}

	struct BondMutualMarkOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			DomOps::Cfg::LJ_LIMIT>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;
		static_assert(ROW_SLOTS <= 16, "prune_mask is a u16 bitmask");

		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();

			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			const data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);
			const data_set::BondDictionary& dict = bond_ws->dict;
			const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			PC_SAFE_LOOP_BOUND(n_dom_sites, thread_idx == 0, data.gpu_log, domain_idx,
				lj_data.dom_spatial.layout.total_elements, DomOps::Cfg::LJ_LIMIT,
				core::log::LBS_BOND_PACKS_SITES);
			for (int r = thread_idx; r < n_dom_sites; r += block_size)
			{
				uint16_t mask = 0;
				const data_set::mol_scatter_ref own_ref = lj_data.dom_spatial.to_molecule[r];
				const uint8_t own_dir = own_ref.get_mol_ref().get_domain_dir();
				const int own_src_idx = domain_neighbors.neighbor_indices[own_dir];
				const data_set::Domain* own_src = data.get_domain(own_src_idx);
				if (!lj::preparation::is_phantom_slot(domain_neighbors, own_dir, own_src))
				{
					const data_set::BondCatalog* catalog =
						data.domain_accessor.bond_catalog(own_src_idx);
					const int own_mol = own_ref.get_mol_ref().get_mol_idx();
					const int row = catalog->mol_to_sites[own_mol].start + own_ref.get_lj_id();
					const int cnt = min(static_cast<int>(catalog->partner_count[row]), ROW_SLOTS);
					const uint32_t own_tag = catalog->bond_tag[own_mol];
					const uint8_t own_ord = static_cast<uint8_t>(own_ref.get_lj_id());

					for (int s = 0; s < cnt; ++s)
					{
						const uint32_t tag = catalog->partner_tag[row][s];
						if (tag == 0) continue;
						const uint8_t ord = catalog->partner_ord[row][s];
						const int h2 = prune_detail::resolve_tag(
							data, lj_data, dict, domain_neighbors, tag, ord);
						if (h2 < 0) {
							// A MISS sleeps — PURE paging semantics again
							// (вариант 1, owner 2026-07-28): deaths are
							// closed inside their own update by the
							// BondDeathDrop pass after each consolidation,
							// so a miss here can only mean a paged-out
							// partner. The S3 obituary branch retired.
							continue;
						}

						const data_set::mol_ref p_ref = lj_data.win_molecular.mol_refs[h2];
						const uint8_t p_dir = p_ref.get_domain_dir();
						const int p_src_idx = domain_neighbors.neighbor_indices[p_dir];
						const data_set::Domain* p_src = data.get_domain(p_src_idx);
						if (lj::preparation::is_phantom_slot(domain_neighbors, p_dir, p_src)) {
							continue;   // MISS class — keep asleep
						}
						const int p_mol = p_ref.get_mol_idx();
						const data_set::BondCatalog* p_catalog =
							data.domain_accessor.bond_catalog(p_src_idx);
						const int p_row = p_catalog->mol_to_sites[p_mol].start + ord;
						const int p_cnt = min(
							static_cast<int>(p_catalog->partner_count[p_row]), ROW_SLOTS);
						bool mutual = false;
						for (int s2 = 0; s2 < p_cnt; ++s2) {
							// PER-ATOM mutuality (owner 2026-08-07): the
							// reciprocal record must name OUR site, not merely
							// our molecule — with per-atom bonds a sibling
							// record (same tag, other site) must not shield a
							// corpse. Single-site worlds: ord 0 == ord 0,
							// bit-identical to the old tag-only scan.
							if (p_catalog->partner_tag[p_row][s2] == own_tag
								&& p_catalog->partner_ord[p_row][s2] == own_ord) {
								mutual = true;
								break;
							}
						}
						if (!mutual) mask |= static_cast<uint16_t>(1u << s);
					}
				}
				bond_ws->prune_mask[r] = mask;
			}
		}
	};

	struct BondMutualApplyOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			DomOps::Cfg::LJ_LIMIT>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;

		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();

			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			const data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);
			const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			PC_SAFE_LOOP_BOUND(n_dom_sites, thread_idx == 0, data.gpu_log, domain_idx,
				lj_data.dom_spatial.layout.total_elements, DomOps::Cfg::LJ_LIMIT,
				core::log::LBS_BOND_PACKS_SITES);
			for (int r = thread_idx; r < n_dom_sites; r += block_size)
			{
				const uint16_t mask = bond_ws->prune_mask[r];
				if (mask == 0) continue;
				const data_set::mol_scatter_ref own_ref = lj_data.dom_spatial.to_molecule[r];
				const uint8_t own_dir = own_ref.get_mol_ref().get_domain_dir();
				const int own_src_idx = domain_neighbors.neighbor_indices[own_dir];
				const data_set::Domain* own_src = data.get_domain(own_src_idx);
				if (lj::preparation::is_phantom_slot(domain_neighbors, own_dir, own_src)) continue;
				data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(own_src_idx);
				const int own_mol = own_ref.get_mol_ref().get_mol_idx();
				const int row = catalog->mol_to_sites[own_mol].start + own_ref.get_lj_id();
				const int cnt = min(static_cast<int>(catalog->partner_count[row]), ROW_SLOTS);

				uint32_t keep_tag[ROW_SLOTS];
				uint8_t  keep_ord[ROW_SLOTS];
				int n_keep = 0;
				for (int s = 0; s < cnt; ++s) {
					if (mask & (1u << s)) continue;   // the corpse — dropped
					keep_tag[n_keep] = catalog->partner_tag[row][s];
					keep_ord[n_keep] = catalog->partner_ord[row][s];
					++n_keep;
				}
				catalog->partner_count[row] = static_cast<uint8_t>(n_keep);
				for (int s = 0; s < ROW_SLOTS; ++s) {
					catalog->partner_tag[row][s] = (s < n_keep) ? keep_tag[s] : 0;
					catalog->partner_ord[row][s] = (s < n_keep) ? keep_ord[s] : 0;
				}
			}
		}
	};
}
