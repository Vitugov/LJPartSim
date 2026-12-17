#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <cstdint>
#include "core/configs/fields_config.h"
#include "data_set/primitives/chunk.h"
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/basic_pairlist.h"
#include "data_set/structures/charge_lambda.h"

// F12 Coulomb per-slot workspace (D4/D5). Renamed from the field-side
// ChargeWorkspace and moved here as a slot-neighbour of LJWorkspace. Holds the
// charge-site H1 window (bucketed by SITE position, CANONICAL layout — rank
// copy-out by win_ref, the D1 discipline), the own-domain target list, the
// packed ChargePairList, and (D4b) the grid-tier per-molecule acceleration
// caches — slot-indexed section members, no longer flat tile-indexed
// controller arrays.
namespace particle_craft::data_set
{
	// The Coulomb instance of the packed partner-list family (basic_pairlist.h):
	// same 10-bit window-index deltas, 6 per word, column-major — walked by
	// lj::pairlist::walk_pairlist, written by lj::pairlist::PairListWriter.
	using ChargePairList = BasicPairList<
		core::config::fields::CHARGE_PARTNERS_LIMIT,
		core::config::fields::CHARGE_DOM_LIMIT>;

	// --- Charge Spatial: window (8x8 = 64 chunks) — the LjSpDataH1 twin ---
	//
	// Charge sites in the SAME window grid the LJ window uses (WinH1 = the
	// 6x6 domain + one 12.5 halo chunk layer = 8x8 over [-12.5, 87.5)²),
	// chunk-partitioned by SITE position, CANONICAL within-chunk order
	// (mol_ref, then charge rank — the exact BuildLJScatter key). Formats are
	// the simplified pair: positions = the LJ 32-bit quantized lj_pos_t (the
	// window sits well inside its encoding range), charge+λ = the 32-bit
	// ChargeLambda container (fp16 charge — a product of two halves is EXACT
	// in fp32 — plus the molecule's intro-ramp λ, the LjTypeLambda twin).
	struct ChargeSpDataH1 {
		using Grid = WinH1;
		using Layout = FixedPartitionLayout<Grid::CHUNKS_COUNT>;

		Layout layout;

		lj_pos_t     position     [core::config::fields::CHARGE_WIN_LIMIT];  // site positions
		ChargeLambda charge_lambda[core::config::fields::CHARGE_WIN_LIMIT];  // fp16 charge + intro-λ
		mol_lj_ref   molecule_ref [core::config::fields::CHARGE_WIN_LIMIT];  // (dir, mol idx, charge rank)
		uint8_t      chunk_idx    [core::config::fields::CHARGE_WIN_LIMIT];  // window chunk index
	};

	struct CoulombWorkspace {
		// Spatial partition of the charge window (the LJ win_spatial image).
		ChargeSpDataH1 win_spatial;

		// Own-domain force targets (site in an inner window chunk = position
		// inside [0, 75)²), in canonical window order (single-warp ballot
		// compaction at build) — the flat analog of LjSpDataH0.to_win_spatial.
		int dom_count = 0;
		uint16_t dom_to_win[core::config::fields::CHARGE_DOM_LIMIT];

		// Packed partner lists (deltas relative to the site's WINDOW index,
		// lists indexed by the site's DOM index — the LJ convention).
		ChargePairList charge_pairlist;

		// Grid-tier per-molecule acceleration cache (D4b), one slot per possible
		// molecule of the domain. Written by the grid sample, applied fused in
		// the pair kernel every narrow iteration.
		float2 mol_cache_lin[core::config::molecules::PER_DOMAIN_LIMIT];
		float  mol_cache_ang[core::config::molecules::PER_DOMAIN_LIMIT];
	};
}
