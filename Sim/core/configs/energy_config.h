#pragma once

#include <cstdint>
#include "core/configs/physics_config.h"
#include "core/configs/molecules_config.h"

namespace particle_craft::core::config::energy {
	/*******************************************************************
	*  INTERNAL ENERGY BUFFERS (E_int) — fixed-point representation
	*  (energy design §3, owner-approved 2026-07-09)
	*
	*  Per-molecule internal energy rides as uint32 fixed point (e_int_t):
	*  integer transfers keep the world ledger bit-exact (the exchange
	*  moves the same integer δ out of one buffer into the other), the
	*  D2 accumulator philosophy applied to bookkeeping. The value is
	*  UNSIGNED — e_int >= 0 always (design §4.4); every subtraction
	*  clamps to the available balance first, every deposit saturates
	*  at the cap (both with a gpu_log marker).
	*******************************************************************/

	// One quantum = 2^-7 energy units: exact float conversions, thermal
	// scale (~1..100 units) resolved to ~1%, transfers of interest
	// (~0.05 units) representable.
	static constexpr float E_INT_QUANTUM     = 1.0f / 128.0f;
	static constexpr float E_INT_INV_QUANTUM = 128.0f;

	// Cap = the full uint32 range in quanta (≈ 3.36e7 energy units).
	static constexpr float E_INT_CAP =
		E_INT_QUANTUM * 4294967295.0f;

	// Validation bound for the reaction-rule |deltaE| (energy design §3.1,
	// GRAVITY_LIMIT pattern): rejects absurd catalog inputs — one rule's
	// energy release enters the E_EVENT budget below. Working catalogs sit
	// orders of magnitude lower (combust uses deltaE = 120).
	static constexpr float DELTA_E_LIMIT = 1.0e6f;

	// Worst-case single deposit bound (design §3.1, soft estimate):
	//   translational  ½·μ_max·(2·V_LIM)² = ½·250·127.8² ≈ 2.0e6
	//   rotational     2·½·I·ω_lim², I ~ MASS_LIMIT·R², R ~ 5 Å ≈ 1.0e6
	//   rule ΔE        <= DELTA_E_LIMIT                          1.0e6
	// The estimate is deliberately a rounded literal (R is a typical
	// radius, not a config bound); the hard guard is the saturating add.
	static constexpr float E_EVENT_MAX_BOUND = 4.0e6f;

	/*******************************************************************
	*  ENERGYMETER (docs/energy_meter_design.md §8) — int64 fixed-point
	*  per-domain accumulators; one family with E_INT above.
	*******************************************************************/

	// One meter quantum = 2^-24 energy units; int64 range ≈ ±5.5e11 units.
	// e_buf is the exception: it sums the native 2^-7 e_int quanta exactly.
	static constexpr float METER_QUANTUM     = 1.0f / 16777216.0f;   // 2^-24
	static constexpr float METER_INV_QUANTUM = 16777216.0f;          // 2^24

	// P-pass pair-contribution clip (design §9.3): a close contact at the
	// force floor (0.3σ) books ~7.5e6·ε per pair — formally unbounded by the
	// velocity/mass caps, so the meter clips ONE PAIR's |u| here (DELTA_E_LIMIT
	// family) and counts it in the `saturations` column + a gpu_log marker.
	// Valid scenes sit orders of magnitude lower; int64 overflow would need
	// ~5.5e5 clipped pairs.
	static constexpr float METER_PAIR_U_CLIP = DELTA_E_LIMIT;

	static_assert(METER_QUANTUM * METER_INV_QUANTUM == 1.0f,
		"meter quantum must be an exact power of two");

	static_assert(E_INT_QUANTUM * E_INT_INV_QUANTUM == 1.0f,
		"quantum must be an exact power of two");
	static_assert(E_INT_CAP >= 8.0f * E_EVENT_MAX_BOUND,
		">=8 saturated deposits must fit before the cap");
	static_assert(DELTA_E_LIMIT <= E_EVENT_MAX_BOUND,
		"the deltaE validation bound is part of the event budget");

	/*******************************************************************
	*  X1/X2 EXCHANGE CAPS (E2, energy design §4.3)
	*
	*  Both caps act by SHRINKING the relaxation step toward the target
	*  (a smaller effective β for the event) — the transfer stays an
	*  exact integer move, nothing is lost to either cap. Initial
	*  values; the E3 calibration scenario owns their tuning.
	*******************************************************************/

	// Max |K_n' − K_n| per event: bounds the per-update pumping rate
	// (a 5000-unit deposit drains over a few updates at β = 1).
	static constexpr float EXCHANGE_EPS_MAX = 2000.0f;

	// Cap on the RESULTING radial speed |v_n'| as a fraction of
	// VELOCITY_LIMIT — a release never launches a pair near the global
	// velocity clamp (which would burn the excess in the integrator).
	static constexpr float EXCHANGE_V_CAP_FRACTION = 0.5f;
	static constexpr float EXCHANGE_V_CAP =
		EXCHANGE_V_CAP_FRACTION * physics::VELOCITY_LIMIT;
	static constexpr float EXCHANGE_V_CAP_SQ = EXCHANGE_V_CAP * EXCHANGE_V_CAP;

	// Do IMMATURE (λ ticking) molecules exchange? Default false (owner,
	// 2026-07-09): a phantom sits outside ALL event systems until mature —
	// a product's sealed buffer is its built-in fuse (design §6).
	static constexpr bool IMMATURE_MOLECULES_EXCHANGE = false;

	static_assert(EXCHANGE_EPS_MAX > 0.0f, "eps cap must be positive");
	static_assert(EXCHANGE_V_CAP_FRACTION > 0.0f && EXCHANGE_V_CAP_FRACTION <= 1.0f,
		"v cap is a fraction of VELOCITY_LIMIT");

	/*******************************************************************
	*  THERMAL FISSION CHANNEL (E4, energy design §8)
	*
	*  buffers ON: fission = self-decay from the internal energy —
	*  the channel REPLACES the legacy impact channel (one mechanism
	*  per mode, not a third channel). Arrhenius-like per-update rate:
	*
	*    p_fire = PREFACTOR · exp(−THRESHOLD_SCALE · E_diss / E_int)
	*    guarded by the FIXED sufficiency check E_int >= E_diss
	*
	*  Two DECOUPLED pieces (fissioncal finding): the guard is pure
	*  bookkeeping (the committed event pays E_diss — always covered,
	*  cascade-proof, §4.4); the tunable Arrhenius slope rides the
	*  Boltzmann-like factor with the buffer as the temperature
	*  reservoir (§8: термо ∝ exp(−E′/⟨E_int⟩), E′ = K_T·E_diss).
	*  The slope is usable when the scene's operating point holds
	*  <E_int> at/above E_diss; below that the guard tail dominates
	*  and the channel dies out (the c-knob semantics). Exactly TWO
	*  global dimensionless parameters — per-rule semantics ride
	*  dissociationEnergy (modal meaning, §8). The values below are
	*  the fissioncal fit (E5; refitted 2026-07-14 on the production
	*  exchange: synchronized frame ON, NO sign rule) at the reference
	*  operating point (β = 0.5, c = 10, E_diss = 3 kT): the closest
	*  achievable slope (the thermal T-response is structurally steeper
	*  than the impact one — see the fissioncal scan) with the
	*  prefactor matched at the geometric mean of the two fit
	*  temperatures. Deviations at the reference: x0.18 / x0.58 / x1.09
	*  over the T-range — tolerance accepted by the owner (2026-07-10;
	*  revisit only on data from the first combustion scenes);
	*  recalibrate per operating regime via the debug_flags.h override.
	*******************************************************************/

	static constexpr float THERMAL_FISSION_THRESHOLD_SCALE = 5.0f;
	static constexpr float THERMAL_FISSION_PREFACTOR = 0.61f;

	static_assert(THERMAL_FISSION_THRESHOLD_SCALE > 0.0f,
		"thermal channel threshold scale");
	static_assert(THERMAL_FISSION_PREFACTOR > 0.0f, "thermal channel prefactor");
}
