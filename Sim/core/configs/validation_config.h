#pragma once

#include "core/configs/simulation_core_config.h"
#include "core/configs/lj_config.h"

namespace particle_craft::core::config::validation {

	/*******************************************************************
	*  CATALOG VALIDATION BOUNDS (F10 §6.2)
	*
	*  Owner-tunable acceptance bounds for runtime-defined substances.
	*  These are validator-only limits: the physics force/velocity clamps
	*  are the hard "cannot crash" guarantee; these bounds keep user
	*  catalogs inside the regime where the clamps stay a safety net
	*  rather than the dominant dynamics.
	*******************************************************************/

	// Upper bound for atom epsilon. The stock Solid substance binds at 382479;
	// far beyond ~1e6 every contact saturates ABSOLUTE_FORCE_LIMIT and the pair
	// dynamics degenerate into the clamp (stable, but physically meaningless).
	// 1e6 → 4e6 (owner 2026-08-05, drift-hunt finale): a SANITY range, not a
	// physics plank — the §3.1.4 stiffness budget is the real fence (at
	// ᾱ = 1, σ-max it admits ε_B up to ~2.4e6; higher ᾱ cuts far sooner).
	// Raised so the machinery ladder could be measured to 2^21: ε = 1M and
	// 2M sit on the zero floor at β = 0 on the fixed EPS_WALL.
	static constexpr float EPSILON_MAX = 4.0e6f;
	static_assert(EPSILON_MAX >= 382479.0f,
		"EPSILON_MAX must admit the stock Solid substance (eps = 382479)");

	// Upper bound for atom mass. Beyond this, per-molecule accelerations are so
	// small that motion quantization (half-precision velocities) dominates.
	static constexpr float MASS_MAX = 1.0e6f;
	static_assert(MASS_MAX >= 1000.0f,
		"MASS_MAX must admit the stock Solid substance (molecule mass 1000)");

	// |q| bound for charge sites. Placeholder until F12 calibrates the Coulomb
	// prefactor; larger charges would saturate the pair-force distance cap on
	// every approach.
	static constexpr float CHARGE_LIMIT = 10.0f;
	static_assert(CHARGE_LIMIT > 0.0f, "CHARGE_LIMIT must be positive");

	// Charge sites per molecule. Placeholder equal to lj::PER_MOLECULE_LIMIT
	// until F12 builds the charge lookups and firms the real shared-memory bound.
	static constexpr int CHARGES_PER_MOLECULE_LIMIT = lj::PER_MOLECULE_LIMIT;
	static_assert(CHARGES_PER_MOLECULE_LIMIT > 0,
		"CHARGES_PER_MOLECULE_LIMIT must be positive");

	// A charge site farther than this from EVERY LJ site of its molecule is
	// reported as a NAKED_CHARGE warning: no LJ core shields the Coulomb
	// singularity (the F12 pair-kernel distance cap still prevents NaNs).
	static constexpr float NAKED_CHARGE_RADIUS = 0.5f * base::SIGMA_MIN;
	static_assert(NAKED_CHARGE_RADIUS > 0.0f, "NAKED_CHARGE_RADIUS must be positive");

	// Per-molecule heat capacity c bounds (catalog v3, owner 2026-07-20).
	// Validated on the FLOAT value BEFORE the fp16 quantization of the GPU
	// lookup (rounding to half is de-minimis — no representability rule).
	// The low floor serves the speed-normalization doctrine's low-c working
	// gas; beyond 100 the buffer dwarfs kinetics: it takes heat as fast as at
	// 100 (the per-event step does not depend on c) but hands it back c times
	// slower — a nearly one-way heat sink. The ceiling was 100 until
	// 2026-12-18; raised to 2000 for the star-system scene, where the sink is
	// the point (fp16 holds integers exactly up to 2048). Uncalibrated above
	// 100: betascan measured the buffer share only for c <= 6.
	static constexpr float HEAT_CAPACITY_MIN = 0.01f;
	static constexpr float HEAT_CAPACITY_MAX = 2000.0f;
	static_assert(HEAT_CAPACITY_MIN > 0.0f && HEAT_CAPACITY_MIN < HEAT_CAPACITY_MAX,
		"heat capacity bounds must form a positive window");
}
