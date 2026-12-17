#pragma once

#include "core/configs/simulation_core_config.h"
#include "core/configs/physics_config.h"
#include "core/configs/domains_config.h"
#include "core/configs/energy_config.h"

namespace particle_craft::core::config::mech {
	/*******************************************************************
	*  MECH OBJECTS (v2 generalized bodies) — mechanical bodies: anchor
	*  mask x per-layer payloads x [drive] x [aperture].
	*
	*  Registry capacities and aperture-jump physics constants. Objects are
	*  tens, not thousands: the GPU registry is preallocated at init ONLY
	*  for two-layer worlds (zero runtime allocations invariant).
	*******************************************************************/

	// World registry capacity (ONE id space for every body, apertures
	// included — the v1 separate tunnel registry is gone).
	static constexpr int MAX_BODIES  = 64;

	// Aperture coverage cells. The budget of 4 cells per body is EXACT, not
	// optimistic: a footprint of length L along an axis covers
	// floor((a+L)/W) - floor(a/W) + 1 cells, which is <= 2 for ANY placement
	// iff L <= W. Both aperture sizes are validated to keep their footprint
	// within one domain size (see MAX_MOBILE_APERTURE_D below), so no
	// placement can ever need a third row or column — and the clip in the
	// coverage resolve is a tripwire, never a routine truncation.
	static constexpr int MAX_APERTURE_CELLS = MAX_BODIES * 4;

	// Drive stability ceiling (v2 §6): the regulator tau = c*(target - omega)
	// relaxes with the time constant Sigma_I / c, integrated explicitly at
	// TIME_STEP — the discrete scheme needs c*dt/Sigma << 1 (it diverges at 2).
	// Set() rejects loudly above this bound; the same number guards the linear
	// form with Sigma_m. A quarter of the divergence limit leaves room for the
	// caps and for the force the drive fights.
	static constexpr float DRIVE_STABILITY_CAP = 0.25f;

	// Spark level sanity bound (docs/spark_plug_plan.md §4): the API energy
	// is validated into (0, SPARK_ENERGY_LIMIT] — the reaction-rule |deltaE|
	// bound of energy_config.h (working levels are ~Ea/2, hundreds of units).
	static constexpr float SPARK_ENERGY_LIMIT = energy::DELTA_E_LIMIT;
	static_assert(SPARK_ENERGY_LIMIT * energy::E_INT_INV_QUANTUM < energy::E_INT_CAP * energy::E_INT_INV_QUANTUM,
		"the spark level must stay representable in e_int quanta");

	// Tunnel jump commits per update (fills at T2; overflow -> gpu_log
	// TUNNEL_JUMP_CAP + the extra jumps are cancelled, molecules stay put).
	static constexpr int MAX_JUMPS_PER_UPDATE = 1024;

	// The update-scale time step the jump probability integrates over:
	// T1 samples |a| once per update (the last narrow iteration).
	static constexpr float TUNNEL_DT_UPDATE =
		base::TIME_STEP * base::NARROW_PHASE_ITERATIONS;

	// Jump probability p = 1 - exp(-K * |a| * TUNNEL_DT_UPDATE), where |a|
	// is the magnitude of the molecule's FULL accumulated acceleration (LJ +
	// pair-Coulomb + fields + hand) in the last narrow iteration's gap.
	// Deliberate "features" (owner-approved): field accelerations grant a
	// jump chance (a free-falling molecule can jump; different field
	// pictures of the two layers bias the equilibrium); attraction counts
	// as interaction (a droplet slowly seeps through); |sum F| not sum |F|
	// (an ideal lattice at T->0 does not jump).
	// Starting value is an eyeball calibration (owner feel-test pending):
	// thermal |a| ~ 1e2..1e3 -> p ~ 0.005..0.05 per update; at the
	// acceleration clamp (61000) p ~ 0.95.
	static constexpr float TUNNEL_K = 0.005f;

	// Conservative coverage margin for MOBILE apertures (v2 §7): the host
	// resolves the footprint from the ASYNC mirror pose, which lags by up to
	// ~2 update epochs; a capped molecule cannot travel farther than
	// VELOCITY_LIMIT * TUNNEL_DT_UPDATE per update, so this margin bounds the
	// drift the host cannot see. Coverage is ONLY a launch gate — being too
	// generous costs a scan, never a physics difference (the exact r^2 test
	// runs on the device against the FRESH pose).
	static constexpr float APERTURE_COVER_MARGIN =
		physics::VELOCITY_LIMIT * TUNNEL_DT_UPDATE * 2.0f;

	// Largest aperture a MOBILE body (one with payloads) may carry: its
	// CONSERVATIVE footprint is d + 2*MARGIN, and that length — not d — is
	// what must fit inside one domain for the 2x2 bound above to hold. An
	// ANCHORED aperture (a payload-less body: it cannot drift, so the resolve
	// adds no margin) has footprint exactly d and may use the full domain.
	// Dropping this bound would make the coverage of a near-maximal mobile
	// aperture 3x3 = 9 cells, overflow the budget, and — because the clipped
	// cell set is resolved from the ASYNC mirror pose — make the SET OF
	// SCANNED CELLS wall-clock dependent, which is exactly the race the
	// coverage-superset invariant forbids (tunnel_weigh_operation.cuh).
	static constexpr float MAX_MOBILE_APERTURE_D =
		(domains::WIDTH_F < domains::HEIGHT_F ? domains::WIDTH_F : domains::HEIGHT_F)
		- 2.0f * APERTURE_COVER_MARGIN;
	static_assert(MAX_MOBILE_APERTURE_D > 0.0f,
		"the coverage margin must leave room for a mobile aperture");

	static_assert(MAX_BODIES > 0 && MAX_APERTURE_CELLS >= MAX_BODIES,
		"registry capacities must be positive (>= 4 coverage cells per body)");
	static_assert(MAX_JUMPS_PER_UPDATE > 0, "jump buffer capacity must be positive");
	static_assert(TUNNEL_K > 0.0f, "tunnel weight coefficient must be positive");
	static_assert(TUNNEL_DT_UPDATE > 0.0f, "update time step must be positive");
	static_assert(APERTURE_COVER_MARGIN > 0.0f, "coverage margin must be positive");
}
