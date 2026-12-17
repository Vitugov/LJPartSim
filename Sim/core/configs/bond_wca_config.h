#pragma once

#include "core/configs/simulation_core_config.h"
#include "core/configs/lj_config.h"


namespace particle_craft::core::config::bondwca {

	// Wall list capacity per site (packed words: 6 partners per word, 3 words).
	// >= ceil(1.5 x geometric contact ring 8.46) — dense-media headroom;
	// membership is RADIUS-driven (WALL_COVERAGE_RADIUS contract), not top-N.
	// See docs/bond_links_design.md §2 (constants & capacity contract).
	static constexpr int WALL_PARTNERS_LIMIT = 18;

	// WALL_COVERAGE_RADIUS(σ_AB) = 2^(1/6)·σ_AB + WALL_COVERAGE_MARGIN — the
	// §2 named contract: every pair that can come inside the WCA contact
	// 1.122σ_AB before the next build IS in the WallList, AND the formation
	// window's top √2·σ_AB always fits (owner 2026-07-17: margin 0.5 → 0.6
	// σ_min + the load-bearing assert below). The 1.122 factor is
	// LOAD-BEARING: without it the largest pair loses 0.55 of the margin.
	static constexpr float WALL_COVERAGE_MARGIN = 0.6f * base::SIGMA_MIN;

	// Formation-window coverage (dynamics plan §0): fires if anyone ever
	// widens the σ bounds (current margin holds up to σ_max ≈ 5.25 Å).
	static_assert((base::SQRT2_F - base::TWO_POW_ONE_SIXTH) * lj::SIGMA_MAX
		<= 0.6f * base::SIGMA_MIN,
		"the formation window's top sqrt(2)*sigma_AB must fit inside "
		"WALL_COVERAGE_RADIUS for every catalog pair — widen "
		"WALL_COVERAGE_MARGIN before widening the sigma bounds");

	// Bond records per site (= per-molecule cap for single-site types).
	// Capacity contract: inflow is ring-bounded (~9 by the formation window),
	// outflow guaranteed only at 2.5σ (package 2-minimal; was 2.0σ) —
	// stretched transients hold slots, and displaced second-shell bonds
	// (1.944σ — INSIDE the cut) now persist by design until the deferred
	// liq-gated destruction channel lands (the ladder's step 2-full).
	// At the cap: symmetric reject + logged marker, never a half-record.
	static constexpr int BOND_PER_SITE_LIMIT = 12;

	// Bond transfer out-buffer capacity, in site ROWS (a row = one site's
	// records). Sized for the molecular PER_DOMAIN_TRANSFER_LIMIT (128) of
	// single-site leavers with x2 slack for multi-site mixes; overflow drops
	// the molecule's BOND DATA loudly (CAP_OVERFLOW_BOND_TRANSFER) — the
	// molecule itself transfers fine. Cheap to raise (the doctrine).
	static constexpr int BOND_TRANSFER_ROWS_LIMIT = 256;

	// --- Solid authoring (docs/solid_authoring_plan.md) ---
	// S2: batch cap for the auto-bond mode of SimAPI_SpawnMolecules — the
	// host pair sweep is O(N^2 * sites^2); a designed part is hundreds of
	// molecules, not a worldgen fill. Loud whole-call reject above.
	static constexpr int SPAWN_AUTO_BOND_BATCH_LIMIT = 4096;
	// S4: BondZone lifetime in updates (owner decision: explicit K, default
	// 30 — formation is mutual-argmin, ONE bond per molecule per round, so a
	// seam needs several rounds; one update would underweld).
	static constexpr int BOND_ZONE_UPDATES = 30;
	// S3: per-domain obituary capacity (dead partner tags per prune window).
	// Generous vs realistic death rates; on overflow the domain's list is
	// IGNORED for that update (a deterministic soft degradation: those
	// partners sleep) + the loud BOND_OBITUARY_CAP marker.
	static constexpr int BOND_OBITUARY_CAPACITY = 2048;
	// Inheritance (bond_inheritance_plan.md, part B): the canonical
	// first-per-rule reagent MUTATES in place keeping its live bonds — its
	// bonded partners see the NEW pair parameters instantly (λ never enters
	// the bond forces, decision 5). The cap bounds the one-step force jump:
	// the inheritor's σ may not move more than this fraction of the old σ.
	// Default 0.25 pending the step-3 jerk-stand calibration (the report
	// records the final number).
	static constexpr float BOND_INHERIT_SIGMA_CAP = 0.25f;
	static_assert(SPAWN_AUTO_BOND_BATCH_LIMIT > 0, "auto-bond batch cap must be positive");
	static_assert(BOND_ZONE_UPDATES > 0, "bond zone lifetime must be positive");
	static_assert(BOND_OBITUARY_CAPACITY > 0, "obituary capacity must be positive");
	static_assert(BOND_INHERIT_SIGMA_CAP > 0.0f && BOND_INHERIT_SIGMA_CAP < 1.0f,
		"inherit sigma cap is a relative fraction");

	// The UNIVERSAL wall scale (owner verdict 2026-08-05, drift hunt): the
	// WCA wall — the bond core's and the world's (wall/wca lists) — always
	// runs on THIS constant, decoupled from both ε_B and the atom's LJ eps.
	// History: the builder used to bake w = eps_B for bond-capable atoms,
	// which kept the bonded pair's compression stiffness at (57+2ᾱ²)·ε_B/σ²
	// AFTER the f7ffba8 retype had already dropped 57·ε_B from the validator
	// budget — the validator admitted substances with real ω·dt up to 0.33,
	// and the ENTIRE high-ε drift tail was ordinary under-resolved stiffness
	// (the f64 offline model reproduces the engine ladder point-for-point
	// with the ε_B wall and floors with this one — drift_hunt_handoff_4).
	static constexpr float EPS_WALL = 40.0f;
	static_assert(EPS_WALL > 0.0f, "the wall scale must be positive");

	// Pair validator planks (bond_physics_spec §3.1, catalog v3).
	// ALPHA_BAR_MIN: a QUALITY floor, not a conservation guard (owner ruling
	// 2026-08-01: «ограничения идеологические»). The ledger is exact at ANY
	// ᾱ (the taper is in both the force and the book; the well depth stays
	// exactly eps_B — the taper REDISTRIBUTES the tail work, it does not eat
	// it). What degrades below ~2.5 is the FORCE SHAPE: the taper's ridge
	// −U·T′ in [2.1σ, 2.5σ] grows from ~1% of F_max (ᾱ=6) to ~30–50% (ᾱ=2.5)
	// to ~4×F_max (ᾱ=1) — below ~2 the bond's rupture profile is set by the
	// smoothstep, not by Morse, and the passport formulas (F_max = εᾱ/2σ,
	// elongation ln2/ᾱ) stop describing the material. The floor now only
	// fences off absurdity; the ridge-dominated zone ᾱ < 2.5 is OPEN for
	// stands (bonddrift a15/a10 legs) and, if measured worthy, for tiers.
	static constexpr float ALPHA_BAR_MIN = 1.0f;
	// STIFFNESS_BUDGET: the frozen-oscillator dt budget (ω·dt)² per the
	// pairstiff stand calibration — 0.04 = percent-class drift (0.01 = <1%).
	// A bonded pair oscillates FOREVER, so the plank is harder than for
	// transient collisions: (2ᾱ²·eps_B + 57·eps_M)·dt²/(μ·σ_AB²) ≤ BUDGET
	// (wall retype 2026-08-01: the core's wall rides eps_M).
	static constexpr float STIFFNESS_BUDGET = 0.04f;
	static_assert(ALPHA_BAR_MIN > 0.0f, "alpha_bar floor must be positive");
	static_assert(STIFFNESS_BUDGET > 0.0f, "stiffness budget must be positive");

	// (The v1 BOND_TAU_HI/LO liq-window derivation died with catalog v3:
	// melt windows are ABSOLUTE author numbers in substances.json §2.3 —
	// the engine derives nothing.)

	// --- The runway band (Б′ §2.3, Ф5) ---------------------------------------
	// The top BAND_FRACTION of the melt window is the RUNWAY: the force weight
	// is pinned at 1 there (liq = min(p16/P_BAND_BASE, 1)) — bonds are born
	// and die for free ((1−liq_pair) ≡ 0), the LJ lattice carries the
	// structure, and the stored coordinate is the only thing that moves,
	// CAPPED at BOND_BAND_CAP per update. The band's job is NOT «bond only
	// here» — it is «do not start the fade while the bonds are not there»:
	// the §3.1 descent-sign table needs n_b ≥ z/R (67% of coordination at the
	// κ_exo guarantee) BEFORE liq leaves 1, and the cap buys that time
	// (≥ BAND_MIN_UPDATES per transit — two bond oscillation periods + slack).
	//
	// The BOUNDARY-STOP rule (owner 2026-07-27, «шаг останавливается на
	// границе»): the branch is chosen by WHERE THE MOLECULE STANDS, and no
	// step crosses P_BAND_BASE — the band step clamps at the base from above,
	// the ramp latch clamps its target at the base from below. A crossing
	// therefore costs one extra update parked exactly ON the base — and in
	// exchange every change of the WEIGHT is booked exactly (the plan's
	// letter, an OR-condition branch, would leave up to CAP/P_BAND_BASE ≈
	// 0.7% of a full-transit booking unbooked per crossing, systematically,
	// on every molecule — the P3 leak class).
	//
	// Test modes by one constant (§2.3): BAND_MIN_UPDATES = 1 → CAP ≥ the
	// band width = «no cap» (fast quench skips the band → dust);
	// BAND_FRACTION = 0 → no band at all (P_BAND_BASE = LIQ_FULL, the band
	// branch is unreachable — the Ф4 behavior, byte-for-byte).
	static constexpr float BOND_BAND_FRACTION = 0.3f;
	static constexpr int   BOND_BAND_MIN_UPDATES = 60;
	// The band base in liq_t units (the plan's anchor number for 0.3).
	static constexpr int   P_BAND_BASE =
		static_cast<int>((1.0f - BOND_BAND_FRACTION) * 65535.0f + 0.5f);
	// The per-update cap on the stored coordinate INSIDE the band. Floor
	// division: the transit guarantee is a MINIMUM (width/CAP ≥ MIN_UPDATES).
	static constexpr int   BOND_BAND_CAP = (BOND_BAND_MIN_UPDATES > 1)
		? (65535 - P_BAND_BASE) / BOND_BAND_MIN_UPDATES
		: 65535;   // MIN_UPDATES = 1 ⇒ «no cap» test mode
	static_assert(BOND_BAND_FRACTION >= 0.0f && BOND_BAND_FRACTION < 1.0f,
		"the band is a top fraction of the window");
	static_assert(P_BAND_BASE > 0 && P_BAND_BASE <= 65535,
		"the band base must sit inside the liq_t range");
	static_assert(BOND_BAND_FRACTION == 0.0f || BOND_BAND_CAP >= 1,
		"a nonzero band must admit at least one quantum per update");

	// --- Phase-coordinate planks (schema Б′) ---------------------------------
	// The BOOKING ANCHOR deadband, in liq_t units: while |f(e) − anchor| stays
	// under it the stored liq FREEZES (the «тихий стационар») and nothing is
	// booked. Anchoring is load-bearing — an unconditional store turns the
	// deadband into a leak: a slow monotone crawl of ≤1 quantum per update
	// crosses the whole window unbooked (measured +27k units, worklog P3).
	// Anchored, the unbooked residue is bounded by ±DEADBAND per molecule TOTAL.
	// Ф3 held 256 (the u8 predecessor's physical width) to keep that step a
	// pure resolution change; the latch (Ф4) lowers it to single units —
	// ≈0.00025 energy-window fractions per molecule, ~64x below the u8 floor.
	static constexpr int BOND_PHASE_DEADBAND = 4;
	static_assert(BOND_PHASE_DEADBAND > 0, "the anchor deadband must be positive");

	// The latch denominator guard (Б′ §2.6). The latch step solves the linear
	// self-consistency liq_new = f(e − S_i·Δliq): liq_new = (f + St·liq_prev)
	// / (1 + St), St = S_i/(c·ΔT). For S_i > 0 (bonded material) the root
	// St/(1+St) < 1 kills ringing STRUCTURALLY. For S_i < 0 (unbonded molecule
	// in the window: surface, defect, gas) 1+St can cross zero — physically a
	// first-order-transition click, mathematically a singularity. The guard
	// caps the per-update gain at 1/DENOM_MIN = ×4; past it the clamp and the
	// stall (the payability door) bound the step. Numerically real: c = 10,
	// ΔT = 5, ε_M = 40 gives St ≈ −2.8.
	static constexpr float BOND_LATCH_DENOM_MIN = 0.25f;
	static_assert(BOND_LATCH_DENOM_MIN > 0.0f && BOND_LATCH_DENOM_MIN < 1.0f,
		"the latch guard must clip the denominator into (0, 1)");

	// (The thermal-rupture engine planks P_MAX (the Arrhenius rate clamp) and
	// MAX_P0 (the pass-1 pre-sample threshold, init-computed) DIED with the
	// channel — schema Б′, docs/bond_blend_latch_plan.md §5. The geometric
	// 2.5σ cut has no rate, no draw and no clamp: it is a threshold on r².)

	// (The formation-CLAP plank (CLAP_VLIMIT_FRACTION, spec §3.1.5) and the
	// CORRIDOR planks (TAU_EST / T_EST_MARGIN / CORRIDOR_MIN_LOG, §3.1.6) are
	// DELETED in schema Б′ (2026-07-25, docs/bond_blend_latch_plan.md §5):
	//  - the clap cannot happen — a bond is born with weight (1−liq_pair) = 0
	//    at the top of the melt window, so there is no drop to the well bottom;
	//  - the corridor gated the THERMAL-rupture sighting (K, P0), a channel that
	//    no longer exists — the geometric 2.5σ cut is the only reaper.
	// Both were also ESTIMATE-based (a predicted sum over assumed coordination),
	// which the plan §4 boundary rule forbids outright: only the FACTUAL
	// payability of a step (measured S_i against the real e_i) may gate.)

	// Tag-dictionary bucket count (bond resolve, bond_preparation_plan §3):
	// the per-window batch hashmap over H2 molecules — histogram -> prefix ->
	// canonical scatter, key = tag & (BUCKETS - 1). ~4.8K tagged molecules
	// max per window / 2048 buckets ≈ 2.4 avg segment scan on lookup.
	// Power of two (the mask IS the hash). Cheap to raise (the doctrine).
	static constexpr int BOND_DICT_BUCKETS = 2048;

	static_assert(WALL_PARTNERS_LIMIT > 0, "wall list capacity must be positive");
	static_assert(BOND_PER_SITE_LIMIT > 0, "bond block capacity must be positive");
	static_assert(BOND_TRANSFER_ROWS_LIMIT > 0, "bond transfer capacity must be positive");
	static_assert(BOND_DICT_BUCKETS > 0 && (BOND_DICT_BUCKETS & (BOND_DICT_BUCKETS - 1)) == 0,
		"dictionary bucket count must be a power of two — the mask is the hash");
}
