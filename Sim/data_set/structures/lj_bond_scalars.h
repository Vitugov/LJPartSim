#pragma once

namespace particle_craft::data_set
{
	// П3 per-site bond chemistry scalars (bond_physics_spec §2.2, catalog v3):
	// NO pair (type x type) tables exist at runtime — every pair value either
	// factorizes into these per-type scalars or is inline algebra of σ_AB:
	//   eps_B_AB   = sqrt_eps_B[A] * sqrt_eps_B[B]
	//   eps_wall_AB = sqrt_w[A] * sqrt_w[B]      (w = eps_B if bond{} else eps)
	//   alpha_abs  = alpha_abs_half[A] + alpha_abs_half[B]   (mean of ABSOLUTE α)
	// Baked at load from the catalog's bond{eps_B, alpha_bar}; zero for atoms
	// without bond{} (sqrt_w falls back to the LJ eps scale — the mixed-pair
	// wall continuity rule §2.1). Kept separate from the hot 4-byte
	// LJPotential (the A1 lesson: never widen the force-kernel staging
	// structure). Lives in CatalogTables (global LJ id) and in the window
	// palette (LJ palette index).
	struct LJBondScalars {
		float sqrt_eps_B;      // sqrt(eps_B), 0 when the atom has no bond{}
		float sqrt_w;          // sqrt(eps_B if bond{} else eps) — the wall scale
		float alpha_abs_half;  // alpha_bar / (2*sigma), 0 when no bond{}
	};
}
