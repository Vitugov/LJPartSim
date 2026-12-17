# Worklog: energy buffers E0–E5 — full implementation report

A consolidated document (2026-07-10): the executor's report on E0–E2 + the worklog
of the autonomous run E3–E5 (incorporated from `energy_e3_e5_worklog.md`
without cuts). Spec: `docs/energy_buffers_design.md`; substrate:
`docs/collision_pipeline_plan.md`.

Result: **E0 accepted, E1–E5 implemented in full** — commits in master
(not pushed): E0 acceptance `133d659`, E1 `ae52717`, E2 `b5ef473`,
E3 `9af8ed3`, E4 `0500c21`, E5 `27b8fcd`. All gates green.

---

## E0 — acceptance of the plumbing (commit 133d659)

Audit of the §2 checklist of the spec: **8 of 9 items were already in master via the tracked wave**,
only the acceptance Σ tripwire was missing. Done:

- **Debug hook `SimAPI_DebugSeedEInt`** (host side, inbox pattern
  of StampTracked) — seeds `e_int` with a hash of the position bits.
- **Three Σ legs inside the tracked test**:
  1. a transfer-heavy run of 300 updates (16 320 molecules,
     Σ = 8 359 936 **bit-for-bit**);
  2. **paging** — page-out/page-in of a non-zero field (finding: PageIO used to
     shuttle ONLY zeros — a coverage hole, now closed);
  3. save/load.
  All three — bit-for-bit.

A side detail (introduced at E2): the seeding debug hook got a multiplier in
the high 16 bits of the salt (the ledger scenes need guaranteed magnitudes); the salt of the
tracked test gives ×1 — its Σ invariant did not shift.

---

## E1 — deposit (commit ae52717)

- **`EnergySettings {enabled, heatCapacity, exchangeBeta}`** — a new
  substructure of `SimPhysicsSettings` in `.sdef`: an explicit on/off knob
  separate from `c = 0`. Persistence — the `energyBuffers` subtree in settings.json
  (old saves load as "off"); validation when enabled follows the
  FieldsController pattern (β ∈ (0, 1]).
- **`energy_config.h`**: quantum 2⁻⁷, cap, the budget asserts from §3.1;
  `DELTA_E_LIMIT = 1e6` in the reaction validator (code `DELTAE_LIMIT`,
  + two cases in reactval).
- **Deposit in TailExecutor** (gate on): the pool is computed from the s=0 baseline using the actually
  written v/ω — the ω cap is automatically in the bookkeeping; the kinetic share
  `pool/(1+2c)` goes out through the existing axial kick, the cap under-delivery
  is returned to the buffers; a 1-product banks the entire pool — **the hash kick and its
  per-event momentum violation are dead**. The cross terms of the kick cancel exactly
  (for fusion v_C0 = v_D0, for fission ω×(r_A−r_B) ⊥ axis) — K_actual without
  approximations. Writers go through `energy_helpers.cuh` (a saturating
  quantizer — the encode_accel rule for e_int); markers
  `E_INT_SATURATED` / `E_INT_POOL_NEGATIVE`.
- **Gate off = bit-for-bit proven**: golden d0_star (recorded BEFORE E1)
  matched over 200 updates, smoke 15/15, saveloadeq green.
- **Unit estimate of POOL** (reactions scene 8): a 1-product e_int(C) = 63.328
  against the analytic 63.333 (exactly the quantization), momentum exact;
  2 products — shares of 20.555 each, full ledger T+Σe = 69.998 ≈
  T₀+ΔE = 70.

Tails on the owner's side: the SimSettings layout changed (a field in
SimPhysicsSettings) — **Unity must be rebuilt with the new SharedDefs** at the
next Editor run; the §9 statuses of the spec (filled in).

---

## E2 — exchange X1/X2 + buffer-inclusive gate (commit b5ef473)

- **`physics/energy/` — an isolated X1/X2 system** (exchange_phase.cuh):
  X1 independently re-checks reciprocity from the K1 notes (the price of isolation per the
  registry §10), computes the whole transaction read-only and writes only the scratch
  of its own molecule; behind the barrier X2 applies the impulse + e_int to its own.
  The scratch is permanent LJWorkspace fields (dv/e/apply, one writer per slot,
  **zero atomics**).
- **Physics per §4.2/4.3**: relaxation to equipartition 1:c:c with a β step,
  the sign rule (release only on separation, absorption on approach),
  caps ε_max = 2000 / v_cap = 0.5·VLIM by shrinking the step — no losses at the caps
  by construction.
- **Cross-domain bit-identity WITHOUT a canonical pair order**: IEEE
  negation is exact, so two rigid templates were enough — the axis
  `(partner_local − self_local) + dir·(W,H)` (precisely with this grouping —
  any other breaks exact negation across the seam; a load-bearing line of constitution §6) and
  the integer sum E_i+E_j. **Open question No. 2 of the registry is closed**:
  independent per-buffer trunc-to-zero clamps, kinetics receives exactly
  −(δᵢ+δⱼ)·quantum — the pair ledger is integer-exact.
- **CollisionPass split**: NotesPass (K0/K1, gate `catalog ∨ energy` —
  the exchange works with an empty catalog) / DecidePass (K2, gate `catalog`,
  sees the post-exchange world). **A buffer-inclusive fusion gate** in K2:
  `rel_ke + (E_i+E_j)·Q ≥ max(Ea, −ΔE)` with gate on; with off the term is
  zero, bit-neutral. Fission-impact is untouched (§8a; channel replacement —
  stage 2/E4).
- **Gates** (scene 9 of reactions — a manual ledger test): the first exchange
  event — exactly **284 quanta** per buffer, as in the manual calculation
  (fired at update 33 — right after the intro-λ ramp: the spawn is immature, and
  the X1 mature filter honestly waited); ledger KE+Σe = 20.0000 bit-clean;
  the sign rule keeps a hot approaching pair untouched for 45 updates;
  separation bleeds 3291 units into kinetics with the ledger 9875.10 → 9875.10;
  the gate Ea=30 at an impact of 3.33 opens with hot buffers only
  with gate on. Smoke 15/15, golden d0_star bit-for-bit (gate off = pre-E2
  behaviour), mech 5 green (the two-layer interleaved path with a per-layer
  exchange insertion).

---

# Worklog: energy buffers E3–E5 (autonomous run 2026-07-10)

Executor: Claude (autonomous mode under the owner's mandate).
Format: done / decisions taken with justification / numbers / tails.
Preceded by: E0 accepted, E1 (deposit, `ae52717`) and E2 (exchange X1/X2 + buffer-
inclusive gate, `b5ef473`) — in master, all gates green.

---

## E3 — the `energyledger` scenario

### Decisions taken (before implementation)

1. **The substance for measurements — our own single-site catalog** (one
   molecule "G", mass 10, moi=0): R ≡ 0 removes the rotational term from the
   ledger, the buffer share in the ideal case = c/(2+c) (two translational modes + the buffer).
   Justification: the LMOL dump does not carry moi; single-site makes Σ(T+E)
   computable test-side without catalog parsing.
2. **The ledger-exact leg — LJ OFF** (`SimAPI_DebugSetLJInteraction(0)`):
   in an LJ gas Σ(T+R+E_int) is not conserved (there is a potential V
   that oscillates) — an honest exact ledger exists only without forces. Pairing/exchange
   work without LJ too (Verlet notes are always built) — proven by scene s9.
   Legs with LJ ON are measurement legs (thermometer/τ), gated softly.
3. **Relaxation τ — a global seeding instead of a half-domain one** (§7 item 3 of the doc
   says "in a half-domain"): the half-domain variant measures heat TRANSPORT
   (diffusion), the global one — the rate of the exchange itself, buffer↔kinetics, which is
   the calibration quantity for E4/E5. A transport measurement is a separate
   piece of work if the scenes need it.
4. **β_eff (the match share) — from the τ fit, without new counters**: the per-update
   relaxation factor k(β,c) is fitted from the Σe(t) curve; k/β = the effective event
   share per molecule (including the share of those that matched) — exactly what is needed
   to recompute β_eff. Instrumenting X1 with counters turned out to be unnecessary.
5. **Analysis over INTERIOR domains only** (not touching the boundary of the active
   set): the frozen skin holds the seeded buffers forever (the exchange filters it out)
   and pollutes the shares/τ. For an exact ledger — the sum over the WHOLE
   set (the skin holds both T and E constant — the sum is closed).

### Progress

**DONE** (scenario `SimTests.exe energyledger`, 4 legs, all gates PASS):

- **A. Exact ledger** (LJ off, seeded, 300 updates, 12495 molecules):
  drift of Σ(T+E) = **8.27e-09** relative at an exchange traffic of 42 348
  units (T 56050→98398, E 500367→458019). The integer ledger works;
  the only noise is the float writes of velocities. It is also proven that the frozen
  skin preserves velocity values (otherwise there would be a T leak).
  **PASS criterion (registry question No. 3): drift < 1e-4 relative**
  (a ×10⁴ margin over the measured) + exact conservation of the molecule count.
- **B. Thermometer** (LJ on, stationary, interior 4×4 domains):

  | c | share E/(T+E) @1200 upd | ideal c/(2+c) |
  |---|---|---|
  | 0.5 | 0.2135 | 0.2000 |
  | 1.0 | 0.3685 | 0.3333 |
  | 3.0 | 0.6495 | 0.6000 |

  A systematic +7..10% above the ideal (pairing/sign rule/caps — expected,
  §6 of the doc: calibrate from the table). Gates: share > 0.01 and monotonic in c.
- **C. Relaxation τ** (LJ on, hot seeding ×50, log-linear fit):

  | β | c | k /upd | τ, upd | k/β |
  |---|---|---|---|---|
  | 0.25 | 1 | 0.0156 | 64 | 0.0623 |
  | 0.25 | 3 | 0.0097 | 103 | 0.0387 |
  | 1.00 | 1 | 0.0306 | 33 | 0.0306 |
  | 1.00 | 3 | 0.0169 | 59 | 0.0169 |

  k/β = the effective share of a relaxing event per molecule (a β_eff proxy,
  decision No. 4 above): SUBlinear in β — at large β the sign rule more often
  saturates the half-cycles. Gates: k > 0 everywhere, k monotonic in β.
- **D. Reaction scene (INFO, not gated per §7.5)**: A+A→C, ΔE=50,
  P=0.05, 300 updates, ~3950 events, dropped=0. λ/V pump: gate OFF
  247.7 units/event (pre-existing physics: the merge-at-distance product
  lands on neighbours, the λ ramp injects the overlap potential), gate ON
  357.1 units/event. **The difference ~109 units/event = the inelastic
  sink eliminated**: the rel-KE of the pair, which with off silently vanished into the merge, is now
  banked into the buffers (this is the declared feature of §1, not a leak). Σe grew to
  638k — the deposits work in a dense scene, E_INT_SATURATED did not fire.

A note for scene calibration: the λ/V pump (250-360 units/event in a dense
gas σ3/radius4) DOMINATES ΔE=50 — recalibrating the combustion catalogs
must measure it, and not treat ΔE as the only source of heat.

---

## E4 — thermal split

### Decisions taken

1. **The form of the thermal rate**: `p_fire = K_P · exp(−K_T · E_diss / E_int)` with
   the sufficiency guard `E_int ≥ E_diss` (below the cost the decay does not
   fire — §4.4/§8). K_T (threshold) and K_P (prefactor) are TWO GLOBAL
   dimensionless channel parameters; the per-rule semantics travel via E_diss
   (the regime semantics of dissociationEnergy, §8) — exactly two parameters for the
   fissioncal fit over two T points.
2. **Cost write-off — only in the thermal channel**: a new verdict kind
   THERMAL_FISSION; the children's pool = (E_C − E_diss) + ΔE + the ledger correction.
   The stochastic rate_per_step channel (radioactivity) does NOT pay the cost
   even in on mode — its energetics is expressed by the rule's ΔE; otherwise
   the semantics of the channels would be mixed.
3. **K_T/K_P — constexpr defaults in energy_config + the debug knob**
   `SimAPI_DebugSetThermalFission` (atomics, the pattern of
   SimAPI_DebugSetLJInteraction): fissioncal iterates over candidates without
   re-initialization; the production values after calibration are baked into the
   constexpr defaults. They are NOT persisted in the save (channel constants, like
   FISSION_PLACEMENT_OFFSET).

### Progress

**DONE** (the E4 commit; scene 10 of the reactions test):

- The regime fork in K2 as designed; BUT the parametrization survived
  two revisions on the fissioncal data (see E5): the final form —
  **the guard is FIXED at E_diss** (sufficiency/bookkeeping, the write-off is always
  covered, cascades are structurally impossible), **the Arrhenius slope carries
  exp(−K_T·E_diss/e)** (the buffer as a temperature reservoir, E′ = K_T·E_diss
  from §8). The intermediate form "K_T scales the guard" was cancelled: it
  cannot MAKE the slope ABOVE the tail one (K_T ≥ 1 — a floor), and the tail of a narrow
  distribution of e is always steeper than the impact slope.
- The E_diss write-off — a new verdict kind FISSION_THERMAL; the rate_per_step channel
  (radioactivity) does not pay in either mode (its energetics is the rule's ΔE).
- Scene 10: a lone resting C with a hot buffer decays on its own WITHOUT
  a partner (partnerless — a declared property of §8); the children's ledger =
  E_C − E_diss with an accuracy of 0.001 out of 22552.5; momentum 0; equal halves of
  the buffers; gate off — the same scene is inert (velocity threshold, no partner).
- `SimAPI_DebugSetThermalFission(K_T, K_P)` — atomics (the pattern of
  SetLJInteraction), not persisted.

---

## E5 — fissioncal

### Decisions taken (final — after 5 iterations of the protocol)

1. ~~Reference LJ OFF~~ **CANCELLED**: in a ballistic gas the thermal drift
   is ~0.001 Å/update — the set of pairs is STATIC: the threshold impact burns out in one
   burst (not a rate), and exchange without partner mixing does not heat the
   buffers further. **Reference = LJ ON** — both channels live in real
   collisional dynamics.
2. **The F5 thermostat over the whole zone is mandatory** (as §8 prescribed): without it
   the λ pump of fission placements (~250 units/event, the E3-D measurement) accelerates the world
   to detonation (kT 21 → 3000 within the settle window).
3. **The rate — from the committed COUNTER, not from the population**: the population
   ln(N0/N1) has a migration floor of ~1e-4 (the interior count breathes at the
   analysis boundary), masking slow channels. The counter counts events exactly.
4. **The calibration working point (β=0.5, c=10)**: the fixed guard must
   let the BULK of the stationary distribution of e through, otherwise its (narrow,
   sub-exponential) tail dominates the T response: c=1 — ⟨E⟩≈0.6kT, the tail
   does not reach E_diss=3kT AT ALL (0 events at any K_T); c=3 —
   the slope is ×5 steeper than the target; c=6 — ×2 with the K_T field. Consistent with §8
   ("c=0 kills thermal activation") — the thermal channel needs a heat-capacious substance.
5. **Fit = an argmin scan of the slope + K_P by the geometric mean** of the two
   points (a symmetric split of the remainder), probe K_P=0.05 (linear regime —
   a large K_P burns out the tail faster than the exchange replenishes it).

### Progress

**DONE** (`SimTests.exe fissioncal`, PASS; outside smoke — manual/nightly,
~3 min):

- Reference: C(24)→P(10)+Q(14), E_diss = 3kT₁ = 143.75 (kT is measured from
  the dumps), the points — thermostat targets 2.0/2.3/2.6 (kT of the windows ≈ 38-48/42/48-81).
- Legacy impact: r(T1)=4.59e-3, r(Tm)=4.91e-3, r(T2)=1.14e-2 —
  the target ln slope 0.913.
- Scan K_T ∈ {0.5,1,2,3,5,8}: thermal slope 2.66/2.59/2.44/2.25/**1.94**/2.55
  (K_T=8 — the statistics degrade). **STRUCTURAL FINDING: the thermal response
  in T is steeper than the impact response at ANY K_T** — (а) the buffer temperature
  ⟨E_int⟩ grows with kT superlinearly (the equilibrium share itself grows with
  energy), (б) the channels burn out the hot tails differently (impact
  evaporatively cools KINETICS, thermal drains the tail of the BUFFER).
  An exact two-point match with two global constants is unattainable in this
  reference — precisely that "approximate" case which §8
  hands to the owner for acceptance.
- **FIT: K_T = 5.0, K_P = 0.516** (baked into the energy_config defaults).
  On/off verification: **T1 ×0.216, T_mid ×1.218, T2 ×1.426** (T1 sagged
  below the geometric symmetry — a nonlinearity in K_P at the tail burn-out;
  reports in the scenario). The PASS gates of the scenario: the machinery works
  (rates > 0, monotonic in T, the middle point within ×2.5 of the coincidence line);
  **the EQUIVALENCE tolerance is up to the owner** (§8).

---

## Tails / questions for the owner

1. **Acceptance of fissioncal (§8)**: deviations ×0.22/×1.22/×1.43 at the three
   T points at the best achievable slope — accept as "approximately
   reproduces" or design another functional form of the channel
   (for example, per-rule parameters or a rate ∝ (e − E_diss) of a power form)?
   The data for the decision — the scan in the fissioncal output.
   *The architect's recommendation (2026-07-10): accept, do not chase legacy —
   a steep slope is more physical (Arrhenius in the buffer temperature; legacy impact
   was itself a proxy); revisit the form only on the data of the first scenes.*
2. The calibration working point (β=0.5, c=10) is baked into the K_T/K_P defaults; scenes
   with a different (β, c) require recalibration (the debug knob exists). If the ICE
   scenes live at c≈3-6 — recalibrate at their point.
3. The merge-at-distance λ/V pump (~250-360 units/event in a dense gas) is
   the dominant source of heat in the reaction scenes (E3-D); account for it when
   recalibrating the combustion catalogs.
4. The thermometric systematic +7..10% above the ideal c/(2+c) — the E3-B table
   instead of the formula for scene calibration.
5. **Unity rebuild** with the new SharedDefs (.sdef grew EnergySettings) —
   at the next Editor run.
6. The architect's recommendation on E2: a seam leg in energyledger (a hot pair
   straddling the domain boundary, assert bit-identity of the δ of both sides) +
   a contract comment at the IEEE grouping of the axis (a load-bearing line of
   constitution §6 phase_contracts).
