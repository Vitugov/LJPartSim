#pragma once

#include "core/configs/domains_config.h"
#include "core/configs/lj_config.h"
#include "core/configs/molecules_config.h"

namespace particle_craft::core::config::fields {

	/*******************************************************************
	*  FIELD MODULE (F11 self-gravity / F12 Coulomb) CONSTANTS
	*
	*  Long-range field module: dense cell grid over the constant-active
	*  rect + precomputed Green-function kernel table (G2) + domain-COM
	*  far tier (gravity). All runtime-facing parameters live in the
	*  FieldsSettings / IntermolecularGravitySettings / CoulombSettings
	*  substructures (.sdef, D8); these are the hard bounds validated at init.
	*******************************************************************/

	// Grid resolution bounds (cells per domain axis; init parameter, G3).
	// Lower bound keeps the cell below the domain scale; upper bound keeps
	// the convolution block (cells²) within the 1024-thread CUDA limit.
	static constexpr int CELLS_PER_DOMAIN_DEFAULT = 24;
	static constexpr int CELLS_PER_DOMAIN_MIN     = 8;
	static constexpr int CELLS_PER_DOMAIN_MAX     = 32;
	static_assert(CELLS_PER_DOMAIN_MAX * CELLS_PER_DOMAIN_MAX <= 1024,
		"convolution block = cells² threads must fit a CUDA block");

	// Gravity softening default: one chunk (12.5 Å). LJ owns the near field
	// (F11-R4) — at r <= cutoff the softened gravity is negligible vs LJ.
	static constexpr float GRAVITY_EPS_SOFT_DEFAULT = 12.5f;

	// Provisional force-law default (owner picks by look on the collapse
	// scene, G8/F11-R2; both laws stay resident forever).
	static constexpr int GRAVITY_LAW_P_DEFAULT = 2;

	// Grid cutoff = one domain (75 Å): the convolution gathers 3x3 domain
	// tiles; the kernel table is ring-clipped at this radius with a smooth
	// outer taper starting at TAPER_START_FRACTION * cutoff (§3.4 — the
	// taper kills cell-entry force jumps as the window slides).
	static constexpr float GRID_CUT_RADIUS = domains::WIDTH_F;
	static constexpr float TAPER_START_FRACTION = 0.85f;

	// Domain-COM far tier: all-pairs over active domains at Chebyshev
	// distance >= 2 in the domain grid (the 3x3 neighborhood is the grid
	// tier's job; the ring between the grid's 75 Å box and Chebyshev-2 is a
	// documented coverage seam of the visual-physics approximation).
	static constexpr int COM_TIER_MIN_CHEBYSHEV = 2;

	// Coulomb pair zone (G4): runtime-configurable radius, hard max = one
	// chunk — the candidate search stays own-chunk + 8 neighbors.
	static constexpr float COULOMB_R_PAIR_DEFAULT = 6.0f;
	static constexpr float COULOMB_R_PAIR_MAX = domains::WIDTH_F / 6.0f;   // 12.5

	// Coulomb short-range singularity guard (G6): a hard distance cap,
	// exactly like the LJ tech_min_distance clamp. No softening function.
	static constexpr float MIN_COULOMB_DISTANCE = 1.2f;

	// Coulomb force prefactor (charge² / distance² -> acceleration units).
	// Calibration constant for CHARGE_LIMIT (F12-R7): chosen so a capped-
	// distance |q|=CHARGE_LIMIT opposite pair stays within the acceleration
	// clamp (see validation_config.h derivation comment).
	static constexpr float COULOMB_PREFACTOR = 1000.0f;

	// Complementary switching window for the Coulomb pair/grid stitch
	// (§3.4): the pair kernel carries S(r) (1 below r_switch, 0 at r_pair),
	// the grid table bakes 1 - S(r). r_switch = this fraction of r_pair.
	static constexpr float COULOMB_SWITCH_START_FRACTION = 0.6f;

	// Charge site instance capacities. The all-ion worst case (G10 budget
	// scene) is single-charge ions -> sites/domain <= molecules/domain, so
	// the domain limit equals the molecule limit; denser multi-charge
	// catalogs are capped with the loud code-77-style log signal instead of
	// paying their worst-case memory everywhere.
	static constexpr int CHARGE_DOM_LIMIT = molecules::PER_DOMAIN_LIMIT;
	// Window limit scales by the H1 window/domain area ratio (64/36 chunks),
	// aligned up to 128.
	static constexpr int CHARGE_WIN_LIMIT =
		((CHARGE_DOM_LIMIT * 64 / 36) + 127) / 128 * 128;
	// ChargePairList partners per site (absolute uint16 window indices).
	// r_pair(max 12.5) + skin at LJ-cap site density ~ 179 would overflow —
	// the DEFAULT r_pair 6.0 at realistic ion densities fits comfortably;
	// overflow is capped + logged (a missing pair is local and detectable).
	static constexpr int CHARGE_PARTNERS_LIMIT = 64;
	// pairlist skin: molecules drift <= MAX_TRANSLATION_PER_STEP per narrow
	// iteration; the list is rebuilt every update (= NARROW_PHASE_ITERATIONS
	// drifts x two approaching molecules) — GUARD is exactly that budget,
	// same discipline as the LJ BasePairList machinery.
	static constexpr float CHARGE_PAIRLIST_SKIN = lj::GUARD;

	// v1.5 energymeter: radial sample count of the far-tier φ profile (linear
	// device interp over [0, R_ref = active-rect diagonal]; rebuilt on rebind).
	static constexpr int PHI_FAR_PROFILE_SAMPLES = 4096;

	static_assert(GRAVITY_EPS_SOFT_DEFAULT > 0.0f, "softening must be positive");
	static_assert(COULOMB_R_PAIR_DEFAULT <= COULOMB_R_PAIR_MAX,
		"default pair radius must respect the one-chunk hard max");
	static_assert(MIN_COULOMB_DISTANCE > 0.0f, "distance cap must be positive");
}
