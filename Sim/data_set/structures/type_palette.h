#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/lj_potential.h"
#include "data_set/structures/lj_bond_scalars.h"


namespace particle_craft::data_set
{
	// ========================================================================
	// Type palette — the per-DOMAIN, per-UPDATE compaction of the catalog to
	// the types present in the domain's H2 window (docs/type_palette_plan.md
	// §2/§3.2). Workspace-only: rebuilt by the molecules prep (after the mol
	// window refs, on BOTH ring preps), never persisted, never transferred —
	// the persistent type stays the GLOBAL id (MolType), so migration,
	// paging, saves and reactions need no remap.
	//
	// Every per-site byte of the LJ workspace (the mol_scatter_ref extra
	// byte, LjTypeLambda.lj_type) is an index INTO THIS PALETTE from plan
	// step 3 on; the global id is recovered through mol_global / lj_global.
	//
	// Order: ascending GLOBAL id (canonical rank over a presence bitset —
	// deterministic, D1-safe; owner 2026-10-23: frequency order only if
	// measured faster). The LJ palette is the ascending set of the global LJ
	// ids used by the admitted molecule types.
	//
	// Sites are a CSR in palette order: site_base[p] .. site_base[p+1] are the
	// rows of palette type p, row = site_base[p] + rank (rank = the catalog's
	// site ordinal = the bond-row / lj_id ordinal).
	//
	// ADMISSION (one rule, plan §4 step 4): a molecule type present in the
	// window is admitted iff its palette slot < MOL_SLOTS, its sites fit in
	// SITE_SLOTS and every LJ type it uses fits in LJ_SLOTS (greedy in
	// palette order). A NON-admitted type has win_mol_pal == PAL_NONE for
	// its molecules: the LJ scatter skips their sites (no forces, no
	// partners, ballistic drift for this update — owner decision) and the
	// build logs PALETTE_OVERFLOW once per domain per update. The limits are
	// window-scene invariants (a 95 A window holds <= ~2700 molecules), not
	// catalog limits.
	// ========================================================================
	struct TypePalette {
		// mol_type_t (u8) addresses the palette; 0xFF is the "not admitted"
		// sentinel, so 255 molecule types per window.
		static constexpr int MOL_SLOTS  = 255;
		static constexpr int LJ_SLOTS   = 256;   // lj_type_t (u8), no sentinel needed
		// Capacity of the site CSR = the H1 window's site capacity (derived
		// from the density limit, owner 2026-10-23).
		static constexpr int SITE_SLOTS = WinH1::LJ_LIMIT;
		static constexpr uint8_t PAL_NONE = 0xFF;

		// Overflow kinds (bit set), for the log and the dump.
		static constexpr uint32_t OVERFLOW_MOL   = 1u;
		static constexpr uint32_t OVERFLOW_SITES = 2u;
		static constexpr uint32_t OVERFLOW_LJ    = 4u;

		uint16_t mol_count;        // admitted molecule types
		uint16_t lj_count;         // LJ types of the admitted molecule types
		uint16_t site_count;       // = site_base[mol_count]
		uint16_t present_count;    // molecule types present in the window (>= mol_count)
		uint32_t overflow;         // OVERFLOW_* bits (0 = everything admitted)
		uint32_t rejected_molecules;   // window molecules with PAL_NONE

		uint16_t mol_global[MOL_SLOTS];        // palette slot -> global molecule type
		uint16_t lj_global[LJ_SLOTS];          // LJ palette slot -> global LJ type
		uint16_t site_base[MOL_SLOTS + 1];     // CSR row starts (palette order)
		rel_pos_t site_rel_pos[SITE_SLOTS];    // 4 B per row
		uint8_t   site_lj_pal[SITE_SLOTS];     // LJ PALETTE index per row
		float     inv_mass[MOL_SLOTS];
		float     inv_moi[MOL_SLOTS];
		LJPotential   potential[LJ_SLOTS];
		LJBondScalars bond_scalars[LJ_SLOTS];

		// Palette slot of every WINDOW molecule (parallel to
		// win_molecular.mol_refs), PAL_NONE when not admitted.
		uint8_t win_mol_pal[WinH2::MOLECULES_LIMIT];

		__host__ __device__ __forceinline__ int site_count_of(const int pal) const {
			return static_cast<int>(site_base[pal + 1]) - static_cast<int>(site_base[pal]);
		}
		__host__ __device__ __forceinline__ int site_row(const int pal, const int rank) const {
			return static_cast<int>(site_base[pal]) + rank;
		}
	};

	static_assert(TypePalette::MOL_SLOTS <= 255, "the palette slot must fit mol_type_t with 0xFF free as PAL_NONE");
	static_assert(TypePalette::LJ_SLOTS <= 256, "the LJ palette slot must fit lj_type_t");
}
