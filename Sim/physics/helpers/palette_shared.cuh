#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "data_set/structures/type_palette.h"
#include "data_set/structures/lj_potential.h"
#include "data_set/structures/lj_bond_scalars.h"


namespace particle_craft::physics_engine::palette
{
	// ========================================================================
	// Shared-memory staging of the window's TypePalette (docs/type_palette_plan.md
	// §3.3) — the ONLY way kernels touch per-type data from the palette switch on.
	//
	// Two-tier rule: the palette lives in the domain WORKSPACE (global memory,
	// `LJWorkspace::palette`); a kernel stages a PREFIX of the site rows and of
	// the per-type scalars into shared and reads the tail straight from the
	// workspace. Both tiers hold identical bytes, so the SHARED_* knobs can
	// never change a result — they are pure ncu knobs. The potentials table is
	// read PER PAIR inside the partner walk and is therefore staged WHOLE (no
	// tier branch on the hot loop); everything else is read per site or per
	// molecule.
	//
	// Every stager's load_from is block-cooperative; the caller owns the
	// trailing __syncthreads (all staged tables sync together).
	// ========================================================================

	using Palette = data_set::TypePalette;

	// ncu knobs (plan step 7). 512 rows x 5 B = 2.5 KB — the owner's halved
	// budget for the two site tables; 64 types x 8 B for the molecule scalars.
	static constexpr int SHARED_SITE_SLOTS = 512;
	static constexpr int SHARED_MOL_SLOTS  = 64;

	static_assert(SHARED_SITE_SLOTS <= Palette::SITE_SLOTS, "the shared prefix cannot exceed the palette");
	static_assert(SHARED_MOL_SLOTS <= Palette::MOL_SLOTS, "the shared prefix cannot exceed the palette");

	// ---- site rows: base (whole, read per site) + {rel_pos, lj_pal} prefix ----
	struct PalSitesShared {
		uint16_t  site_base[Palette::MOL_SLOTS + 1];
		data_set::rel_pos_t site_rel_pos[SHARED_SITE_SLOTS];
		uint8_t   site_lj_pal[SHARED_SITE_SLOTS];

		__device__ __forceinline__
		void load_from(const Palette* ws, const int thread_idx, const int block_size) {
			const int mol_count = ws->mol_count;
			for (int p = thread_idx; p <= mol_count; p += block_size) site_base[p] = ws->site_base[p];
			int rows = ws->site_count;
			if (rows > SHARED_SITE_SLOTS) rows = SHARED_SITE_SLOTS;
			for (int r = thread_idx; r < rows; r += block_size) {
				site_rel_pos[r] = ws->site_rel_pos[r];
				site_lj_pal[r]  = ws->site_lj_pal[r];
			}
		}

		__device__ __forceinline__ int row(const int pal, const int rank) const {
			return static_cast<int>(site_base[pal]) + rank;
		}
		__device__ __forceinline__ int count(const int pal) const {
			return static_cast<int>(site_base[pal + 1]) - static_cast<int>(site_base[pal]);
		}
		// Explicit branches (not selects): the tail path's global load must
		// never be issued speculatively on the shared path.
		__device__ __forceinline__ data_set::rel_pos_t rel_pos(const Palette* ws, const int row_idx) const {
			if (row_idx < SHARED_SITE_SLOTS) return site_rel_pos[row_idx];
			return ws->site_rel_pos[row_idx];
		}
		__device__ __forceinline__ uint8_t lj_pal(const Palette* ws, const int row_idx) const {
			if (row_idx < SHARED_SITE_SLOTS) return site_lj_pal[row_idx];
			return ws->site_lj_pal[row_idx];
		}
	};

	// ---- per-molecule-type scalars prefix (read per molecule) ----
	struct PalMolShared {
		float inv_mass[SHARED_MOL_SLOTS];
		float inv_moi[SHARED_MOL_SLOTS];

		__device__ __forceinline__
		void load_from(const Palette* ws, const int thread_idx, const int block_size) {
			int n = ws->mol_count;
			if (n > SHARED_MOL_SLOTS) n = SHARED_MOL_SLOTS;
			for (int p = thread_idx; p < n; p += block_size) {
				inv_mass[p] = ws->inv_mass[p];
				inv_moi[p]  = ws->inv_moi[p];
			}
		}
		__device__ __forceinline__ float inv_mass_of(const Palette* ws, const int pal) const {
			if (pal < SHARED_MOL_SLOTS) return inv_mass[pal];
			return ws->inv_mass[pal];
		}
		__device__ __forceinline__ float inv_moi_of(const Palette* ws, const int pal) const {
			if (pal < SHARED_MOL_SLOTS) return inv_moi[pal];
			return ws->inv_moi[pal];
		}
	};

	// ---- potentials: WHOLE (read per pair) ----
	struct PalPotentialsShared {
		data_set::LJPotential potential[Palette::LJ_SLOTS];

		__device__ __forceinline__
		void load_from(const Palette* ws, const int thread_idx, const int block_size) {
			const int n = ws->lj_count;
			for (int l = thread_idx; l < n; l += block_size) potential[l] = ws->potential[l];
		}
		__device__ __forceinline__ data_set::LJPotential get(const int lj_pal) const {
			return potential[lj_pal];
		}
	};

	// ---- bond scalars: WHOLE (bond kernels; read per pair in the bond walks) ----
	struct PalBondScalarsShared {
		data_set::LJBondScalars bond_scalars[Palette::LJ_SLOTS];

		__device__ __forceinline__
		void load_from(const Palette* ws, const int thread_idx, const int block_size) {
			const int n = ws->lj_count;
			for (int l = thread_idx; l < n; l += block_size) bond_scalars[l] = ws->bond_scalars[l];
		}
		__device__ __forceinline__ data_set::LJBondScalars get(const int lj_pal) const {
			return bond_scalars[lj_pal];
		}
	};
}
