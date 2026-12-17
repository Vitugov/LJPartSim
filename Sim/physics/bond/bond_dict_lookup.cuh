#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "physics/kernel_data_set.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/bond/bond_book_math.cuh"
#include "data_set/structures/bond_workspace.h"
#include "data_set/structures/bond_catalog.h"
#include "core/configs/bond_wca_config.h"
#include "core/configs/domains_config.h"

// ============================================================================
// SEAM-SYMMETRIC tag dictionary lookup + the reaction death-debt /
// re-parameterization walks (bonds × reactions part B, bond_inheritance_plan
// находка-2).
//
// The resolve's own duplicate-run disambiguation («first candidate whose type
// has a site of this rank», 3_bond_resolve_fused_operation.cuh) is CANONICAL
// but WINDOW-LOCAL: dictionary entries are ordered by (tag, my H2 index), and
// two domains looking at the same tag from opposite sides of a seam hold
// different H2 orderings. That is legal for the resolve (a row has exactly one
// writer) — but the K2 debt gate is evaluated INDEPENDENTLY on both sides of
// every candidate pair and must come out bit-identical, or the mirrored
// verdicts diverge (a reactant is consumed without its event executing).
//
// This lookup therefore picks, among the valid candidates of a duplicate run,
// the one with the MINIMAL viewer-independent key (owner grid, slot) —
// lexicographic over absolute domain offsets and the owner-local slot index.
// Both viewers enumerate the same candidate set (the same molecules stand in
// both windows: a bond partner is within 2σ of a reaction candidate — deep
// inside every relevant halo) and the key never reads a window index — the
// pick agrees across the seam by construction. Distances are computed in the
// SUBJECT molecule's home frame (grid deltas × the domain edge — exact float
// integers), so both viewers run identical float ops on identical bits.
// ============================================================================

namespace particle_craft::physics_engine::bond
{
	struct DictHit {
		bool found;
		data_set::mol_ref ref;   // viewer-3×3 reference (dir + owner slot)
		int src_idx;             // resolved owner domain index
	};

	// Viewer context: the looking domain's dictionary, H2 refs and 3×3 grids.
	struct DictViewer {
		const data_set::BondDictionary* dict;
		const data_set::mol_ref* mol_refs;         // win_molecular.mol_refs
		const igw::DomainNeighbors* neighbors;
		const int2* grids;                          // [directions::COUNT] absolute offsets
	};

	__device__ __forceinline__
	DictHit bond_dict_lookup_symmetric(const KernelDataSet& data,
		const DictViewer& v, const uint32_t tag, const uint8_t ord)
	{
		DictHit hit{ false, data_set::mol_ref::from_raw(0), -1 };
		const int b = static_cast<int>(tag
			& (core::config::bondwca::BOND_DICT_BUCKETS - 1));
		const int seg_end = v.dict->bucket_start[b + 1];
		int e = v.dict->bucket_start[b];
		while (e < seg_end && v.dict->entry_tag[e] != tag) ++e;
		if (e == seg_end) return hit;

		// Scan the WHOLE duplicate run; keep the valid candidate with the
		// minimal (grid.x, grid.y, slot) key — viewer-independent.
		long long best_key = 0;
		for (; e < seg_end && v.dict->entry_tag[e] == tag; ++e) {
			const data_set::mol_ref cand = v.mol_refs[v.dict->entry_mol[e]];
			const uint8_t dir = cand.get_domain_dir();
			const int src_idx = v.neighbors->neighbor_indices[dir];
			const data_set::Domain* src = data.get_domain(src_idx);
			if (lj::preparation::is_phantom_slot(*v.neighbors, dir, src)) continue;
			const int cand_type = src->molecules.molecule_type_id[cand.get_mol_idx()].index();
			if (ord >= data.lookup_tables.catalog.site_count(cand_type)) continue;
			const int2 g = v.grids[dir];
			const long long key =
				((static_cast<long long>(g.x) & 0xFFFFF) << 32)
				| ((static_cast<long long>(g.y) & 0xFFFFF) << 12)
				| cand.get_mol_idx();
			if (!hit.found || key < best_key) {
				hit.found = true;
				hit.ref = cand;
				hit.src_idx = src_idx;
				best_key = key;
			}
		}
		return hit;
	}

	// liq_pair — the ONE pair-weight convention (extracted from the fused
	// birth site, resolve :391-396): band-saturated per-side weights, mean.
	__device__ __forceinline__
	float bond_liq_pair(const data_set::liq_t a, const data_set::liq_t b)
	{
		const int lo = min(static_cast<int>(a), core::config::bondwca::P_BAND_BASE);
		const int lp = min(static_cast<int>(b), core::config::bondwca::P_BAND_BASE);
		return static_cast<float>(lo + lp)
			* (0.5f / static_cast<float>(core::config::bondwca::P_BAND_BASE));
	}

	// The RUPTURE DEBT of one molecule's whole live bond set (part B decision
	// 6): removing a bond at distance r swaps the pair's cold channel back —
	// the cost is the full pair value 2·δ = (1−liq_pair)·(U_wall − U_bond),
	// counted once per bond by the DYING side (the partner's half dies free —
	// the §4c convention). Seam-symmetric bits: positions in the SUBJECT's
	// home frame, commutative pair scalars, the symmetric lookup above.
	// Verdict-gated callers pre-check molecule_is_bonded — a degree-0 subject
	// returns 0 after one span read.
	__device__ __forceinline__
	float bond_react_death_debt(const KernelDataSet& data, const DictViewer& v,
		const uint8_t subject_dir, const int subject_slot)
	{
		const int subject_idx = v.neighbors->neighbor_indices[subject_dir];
		const data_set::Domain* subject_dom = data.get_domain(subject_idx);
		if (subject_dom == nullptr) return 0.0f;
		const data_set::BondCatalog* cat = data.domain_accessor.bond_catalog(subject_idx);
		const data_set::Chunk span = cat->mol_to_sites[subject_slot];
		if (span.length == 0) return 0.0f;

		const data_set::CatalogTables& ctab = data.lookup_tables.catalog;
		const int2 s_grid = v.grids[subject_dir];
		const float2 s_pos = subject_dom->molecules.position[subject_slot];
		const int s_type = subject_dom->molecules.molecule_type_id[subject_slot].index();
		const data_set::liq_t s_liq = cat->liq[subject_slot];

		float debt = 0.0f;
		for (int k = 0; k < span.length; ++k) {
			const int row = span.start + k;
			const int cnt = min(static_cast<int>(cat->partner_count[row]),
				data_set::BondCatalog::ROW_SLOTS);
			const int own_site = ctab.site_lj_type_of(s_type, k);
			for (int s = 0; s < cnt; ++s) {
				const uint32_t p_tag = cat->partner_tag[row][s];
				if (p_tag == 0u) continue;
				const uint8_t p_ord = cat->partner_ord[row][s];
				const DictHit h = bond_dict_lookup_symmetric(data, v, p_tag, p_ord);
				if (!h.found) continue;   // sleeping half — no live pair, no debt
				const data_set::Domain* p_dom = data.get_domain(h.src_idx);
				const int p_slot = h.ref.get_mol_idx();
				const int p_type = p_dom->molecules.molecule_type_id[p_slot].index();
				const int2 p_grid = v.grids[h.ref.get_domain_dir()];
				const float2 p_pos = p_dom->molecules.position[p_slot];
				// The SUBJECT's home frame: grid deltas are exact float ints.
				const float dx = (p_pos.x
					+ static_cast<float>(p_grid.x - s_grid.x)
					* core::config::domains::WIDTH_F) - s_pos.x;
				const float dy = (p_pos.y
					+ static_cast<float>(p_grid.y - s_grid.y)
					* core::config::domains::HEIGHT_F) - s_pos.y;
				const float r2 = dx * dx + dy * dy;
				const int p_site = ctab.site_lj_type_of(p_type, p_ord);
				const BondPairScalars pair = combine_bond_pair(
					ctab.bond_scalars_of(own_site),
					ctab.bond_scalars_of(p_site),
					ctab.potential_of(own_site).get_sigma_half(),
					ctab.potential_of(p_site).get_sigma_half());
				const float liq_pair = bond_liq_pair(s_liq,
					data.domain_accessor.bond_catalog(h.src_idx)->liq[p_slot]);
#ifdef __CUDA_ARCH__
				const float r = r2 > 0.0f ? r2 * rsqrtf(r2) : 0.0f;
#else
				const float r = sqrtf(r2);
#endif
				debt += 2.0f * bond_event_delta_per_side(r, pair, liq_pair);
			}
		}
		return debt;
	}
}
