# Worklog: energy buffers E3–E5 (autonomous run 2026-07-10)

Executor: Claude (autonomous mode under the owner's mandate).
Format: done / decisions taken with rationale / numbers / tails.
Preceded by: E0 accepted, E1 (deposit, `ae52717`) and E2 (exchange X1/X2 + buffer-
inclusive gate, `b5ef473`) — in master, all gates green.

---

## E3 — the `energyledger` scenario

### Decisions taken (before implementation)

1. **The substance for measurements is a dedicated single-site catalogue** (one
   molecule "G", mass 10, moi=0): R ≡ 0 removes the rotational term from the
   ledger, the buffer fraction in the ideal case = c/(2+c) (two translational modes + the buffer).
   Rationale: the LMOL dump does not carry moi; single-site makes Σ(T+E)
   computable on the test side without catalogue parsing.
2. **The ledger-exact leg is LJ OFF** (`SimAPI_DebugSetLJInteraction(0)`):
   in an LJ gas Σ(T+R+E_int) is not conserved (there is a potential V, which
   oscillates) — an honest exact ledger only without forces. Pairing/exchange
   work without LJ too (the Verlet notes are always built) — proven by scene s9.
   The legs with LJ ON are measuring ones (thermometer/τ), gated softly.
3. **τ of relaxation — a global seeding instead of a half-domain one** (§7 item 3 of the doc
   says "in a half-domain"): the half-domain variant measures the TRANSPORT of heat
   (diffusion), the global one — the rate of the exchange itself, buffer↔kinetics, which is
   the calibration quantity for E4/E5. A transport measurement is a separate
   work item if scenes need it.
4. **β_eff (match fraction) — from the τ fit, without new counters**: the per-update
   relaxation factor k(β,c) is fitted from the Σe(t) curve; k/β = the effective share of an
   event per molecule (including the matched fraction) — exactly what is needed
   for recomputing β_eff. Instrumenting X1 with counters turned out to be unnecessary.
5. **Analysis over INTERIOR domains only** (not touching the boundary of the active
   set): the frozen skin holds seeded buffers forever (the exchange filters
   it out) and pollutes the fractions/τ. For the exact ledger — the sum over the WHOLE
   set (the skin holds both T and E constant — the sum is closed).

### Course of work

**DONE** (scenario `SimTests.exe energyledger`, 4 legs, all gates PASS):

- **A. Exact ledger** (LJ off, seeding, 300 updates, 12495 molecules):
  the drift of Σ(T+E) = **8.27e-09** relative at an exchange traffic of 42 348
  units (T 56050→98398, E 500367→458019). The integer ledger works;
  the only noise is the float writes of velocities. Also proven: the frozen
  skin preserves the velocity values (otherwise there would be a leak of T).
  **PASS criterion (register question №3): drift < 1e-4 relative**
  (a margin of ×10⁴ over the measured) + exact conservation of the molecule count.
- **B. Thermometer** (LJ on, steady state, an interior of 4×4 domains):

  | c | fraction E/(T+E) @1200 upd | ideal c/(2+c) |
  |---|---|---|
  | 0.5 | 0.2135 | 0.2000 |
  | 1.0 | 0.3685 | 0.3333 |
  | 3.0 | 0.6495 | 0.6000 |

  A systematic +7..10% above the ideal (pairing/sign rule/caps — expected,
  §6 of the doc: calibrate by the table). Gates: fraction > 0.01 and monotonic in c.
- **C. τ of relaxation** (LJ on, hot seeding ×50, a log-linear fit):

  | β | c | k /upd | τ, upd | k/β |
  |---|---|---|---|---|
  | 0.25 | 1 | 0.0156 | 64 | 0.0623 |
  | 0.25 | 3 | 0.0097 | 103 | 0.0387 |
  | 1.00 | 1 | 0.0306 | 33 | 0.0306 |
  | 1.00 | 3 | 0.0169 | 59 | 0.0169 |

  k/β = the effective share of a relaxing event per molecule (a β_eff proxy,
  decision №4 above): SUBlinear in β — at large β the sign rule more often
  saturates the half-cycles. Gates: k > 0 everywhere, k monotonic in β.
- **D. Reaction scene (INFO, not gated per §7.5)**: A+A→C, ΔE=50,
  P=0.05, 300 updates, ~3950 events, dropped=0. λ/V pump: gate OFF
  247.7 units/event (pre-existing physics: a merge-at-distance product
  lands on neighbours, the λ ramp injects the overlap potential), gate ON
  357.1 units/event. **The difference ~109 units/event = the eliminated inelastic
  sink**: the rel-KE of a pair, which with off silently vanished in the merge, is now
  banked into the buffers (this is the declared feature of §1, not a leak). Σe grew to
  638k — the deposits work in a dense scene, E_INT_SATURATED did not fire.

A remark for scene calibration: the λ/V pump (250-360 units/event in a dense
gas with σ3/radius 4) DOMINATES over ΔE=50 — recalibrating the combustion catalogues
must measure it, rather than regard ΔE as the only source of heat.

---

## E4 — thermo-split

### Decisions taken

1. **The form of the thermo rate**: `p_fire = K_P · exp(−K_T · E_diss / E_int)` with
   the sufficiency guard `E_int ≥ E_diss` (below the cost the decay does not
   fire — §4.4/§8). K_T (threshold) and K_P (prefactor) are TWO GLOBAL
   dimensionless parameters of the channel; per-rule semantics rides via E_diss
   (regime semantics of dissociationEnergy, §8) — exactly two parameters for
   the fissioncal fit over two T points.
2. **Write-off of the cost — only for the thermo channel**: a new verdict kind
   THERMAL_FISSION; the children's pool = (E_C − E_diss) + ΔE + the ledger correction.
   The stochastic channel rate_per_step (radioactivity) does NOT pay the cost
   even in on mode — its energetics is expressed by the rule's ΔE; otherwise
   the semantics of the channels would be mixed.
3. **K_T/K_P — constexpr defaults in energy_config + a debug knob**
   `SimAPI_DebugSetThermalFission` (atomics, the pattern of
   SimAPI_DebugSetLJInteraction): fissioncal iterates over candidates without
   re-initialization; the production values are baked into the
   constexpr defaults after calibration. NOT persisted in the save (the channel's constants, like
   FISSION_PLACEMENT_OFFSET).

### Course of work

**DONE** (commit E4; scene 10 of the reactions test):

- The regime fork in K2 as designed; BUT the parametrization went through
  two revisions based on fissioncal data (see E5): the final form is
  **the guard is FIXED at E_diss** (sufficiency/bookkeeping, the write-off is always
  covered, cascades are structurally impossible), **the Arrhenius slope carries
  exp(−K_T·E_diss/e)** (the buffer as a temperature reservoir, E′ = K_T·E_diss
  from §8). The intermediate form "K_T scales the guard" was cancelled: it
  cannot MAKE the slope FLATTER than the tail one (K_T ≥ 1 is a floor), while the tail of a narrow
  distribution of e is always steeper than the impact slope.
- The write-off of E_diss — a new verdict kind FISSION_THERMAL; the rate_per_step
  channel (radioactivity) does not pay in both regimes (its energetics is the rule's ΔE).
- Scene 10: a single resting C with a hot buffer self-decays WITHOUT a
  partner (partnerless is the declared property of §8); the children's ledger =
  E_C − E_diss to within 0.001 of 22552.5; momentum 0; equal halves of
  the buffers; gate off — the same scene is inert (a velocity threshold, no partner).
- `SimAPI_DebugSetThermalFission(K_T, K_P)` — atomics (the
  SetLJInteraction pattern), not persisted.

---

## E5 — fissioncal

### Decisions taken (final — after 5 iterations of the protocol)

1. ~~Reference LJ OFF~~ **CANCELLED**: in a ballistic gas the thermal drift
   is ~0.001 Å/update — the set of pairs is STATIC: the threshold impact burns out in a single
   burst (not a rate), and the exchange without mixing of partners does not warm up
   the buffers. **Reference = LJ ON** — both channels live in genuine
   collisional dynamics.
2. **The F5 thermostat over the whole zone is mandatory** (as §8 prescribed): without it
   the λ pump of fission placements (~250 units/event, the E3-D measurement) accelerates the world
   to detonation (kT 21 → 3000 within the settle window).
3. **The rate — by the committed COUNTER, not by the population count**: the population
   ln(N0/N1) has a migration floor of ~1e-4 (the interior count breathes at the boundary
   of the analysis), masking slow channels. The counter counts events exactly.
4. **The calibration working point (β=0.5, c=10)**: the fixed guard must
   let the BULK of the stationary distribution of e through, otherwise its (narrow,
   sub-exponential) tail dominates the T response: c=1 — ⟨E⟩≈0.6kT, the tail
   does not reach E_diss=3kT AT ALL (0 events at any K_T); c=3 —
   the slope is ×5 steeper than the target; c=6 — ×2 at the K_T floor. Consistent with §8
   ("c=0 kills thermo-activation") — the thermo channel needs a heat-capacious substance.
5. **The fit = an argmin scan of the slope + K_P by the geometric mean** of the two
   points (a symmetric split of the residual), the probe K_P=0.05 (a linear regime —
   a large K_P burns out the tail faster than the exchange feeds it).

### Course of work

**DONE** (`SimTests.exe fissioncal`, PASS; outside the smoke — manual/nightly,
~3 min):

- Reference: C(24)→P(10)+Q(14), E_diss = 3kT₁ = 143.75 (kT is measured from
  the dumps), the points are thermostat targets 2.0/2.3/2.6 (kT of the windows ≈ 38-48/42/48-81).
- Legacy impact: r(T1)=4.59e-3, r(Tm)=4.91e-3, r(T2)=1.14e-2 —
  the target ln-slope 0.913.
- Scan K_T ∈ {0.5,1,2,3,5,8}: thermo slope 2.66/2.59/2.44/2.25/**1.94**/2.55
  (K_T=8 — the statistics degrade). **STRUCTURAL FINDING: the thermo response
  in T is steeper than the impact response at ANY K_T** — (а) the buffer temperature
  ⟨E_int⟩ grows with kT superlinearly (the equilibrium share itself grows with
  energy), (б) the channels burn out the hot tails differently (impact
  evaporatively cools the KINETICS, thermo drains the tail of the BUFFER).
  An exact two-point match with two global constants is unattainable in this
  reference — exactly the "approximate" case that §8
  hands to the owner for acceptance.
- **FIT: K_T = 5.0, K_P = 0.516** (baked into the energy_config defaults).
  on/off verification: **T1 ×0.216, T_mid ×1.218, T2 ×1.426** (T1 sagged
  below the geometric symmetry — a nonlinearity in K_P on the burn-out of the
  tail; reports are in the scenario). The scenario's PASS gates: the machinery works
  (rates > 0, monotonic in T, the middle point within ×2.5 of the match line);
  **the EQUIVALENCE tolerance is the owner's** (§8).

---

## Post-acceptance tail (owner, 2026-07-10) — EXECUTED

- **Seam leg of `energyledger` (E)**: a direct assert of bit-identity of the
  transaction on both sides of the seam — a mirror pair of one type with EQUAL
  seeded buffers (the uniform mode of the debug hook, salt bit 15) straddling the
  boundary x=0; after EVERY update `e_A == e_B` (integer quanta) is asserted
  and `v_A == −v_B` (an exact float mirror) — a single diverged truncation on
  either side of the seam splits the pair forever. Two sub-cases: a hot pair
  at rest (the release series) and a cold approaching one (the absorb series).
- **A load-bearing comment** at the axis grouping in exchange_phase.cuh with
  a reference to §6 of phase_contracts (the contract line in §6 has already been added by the
  architect).
- **`energyledger smoke` (legs A + E) added to SMOKE_SET** — permanent
  cheap tripwires of the integer ledger and of the IEEE contract of the seam; legs
  B/C/D and fissioncal remain manual/nightly.

---

## Sync-frame X1: productionization + recalibration (2026-07-13, by the owner's acceptance)

Input: the handoff `docs/exchange_sync_frame_handoff.md` (a diagnosis of the numerical
heating pump from half-step impulses × the sign rule; the prototype `eff293a` behind
a debug flag). The owner's decision: productionization + recalibration as one package.

**Productionization**: `exchange_sync_frame` — the default is **ON** (the unconditional part of
X1: this is an integrator-correctness fix, not scenario semantics; neither a field
in EnergySettings nor persistence — the world must not be able to load "with the pump"). The
debug knob is kept as an OFF SWITCH for A/B measurements (the
SetLJInteraction pattern: production on, debug off); betascan restores the
production default after a run. Cosmetics: the attribution of the gpu_log marker in the
decode of the partner's accumulators — its domain (it used to be mine with another's slot).

**betascan 4000** (the exact residual, a window ×6.7 of the handoff's):

| point | without sync, /hour | with sync (prod), /hour | suppression |
|---|---|---|---|
| off | −0.01 (noise) | — | — |
| β=0.25 | ×26.2 | +0.043 (+4.3%) | ×495 |
| β=0.50 | ×33.7 | +0.087 (+8.7%) | ×349 |
| β=1.00 | ×38.2 | +0.192 (+19%) | ×189 |

The residual is monotonic in β, at the working β=0.5 — **+8.7%/hour** on a dense c=3
scene. This is the new honest baseline of the hourly drift of the exchange (the ledger anchor of the
speed/scale doctrine).

**The attribution of the residual is CORRECTED (78c77dc, the architect's measurement; my early
note "an O(dt²) tail of stale accumulators" is REFUTED)**: remedy-1
(X1/X2 inside narrow iteration 0 with the exact a(x_t)) gives a residual identical to
the head placement to three digits — the staleness of the accumulator is not involved.
The residual is inherent in the impulsiveness of the event: A·β + B·β² with a dominant LINEAR
term (a cross "instantaneous impulse × trajectory curvature",
sign-surviving through the sign rule; A≈0.166, B≈0.026 /hour). Consequences:
sub-cycling for PURITY is almost useless (it divides only the B tail,
4–14%) — not to be confused with the deferred item of register §10 "exchange every
narrow step", which was about the PUMPING CEILING and in that role is alive.

**DECISION (task owner, 2026-07-13): the residual is ACCEPTED, the drag formulation
(the exchange writes acceleration via encode_accel instead of impulses) is NOT built** —
it destroys the instantaneous integer-exact pair transaction of §3.3
(the load-bearing construction of E2: the exact ledger, the compute/apply split, the seam contract)
for the sake of removing the +8.7%/hour ceiling of a pathological scene (~0.15%/min at the scales
of combustion scenes; the thermostat/open boundary are the nominal sinks).

**FINAL OF THE LADDER (the drag stand, 03b3c13/51ed16a — the direction is CLOSED
BY DATA against the pre-fixed bar of ×10+)**: drag_est (estimated
bookkeeping) detonates by self-excitation at β≥0.5 (overpayment into the buffers →
a larger target → a larger drag — the predicted blocker №1 in its pure form);
drag_trap (exact trapezoidal attribution of work) gives only parity
×0.79–1.09 with NON-equivalent physics (a steady-state fraction of 0.75–0.77 against
0.85, degenerate relaxation) — a "drop-in replacement of the exchange form" does not exist.
**The convergence of three experiments (sync survived → narrow refuted → drag
refuted): +8.7%/hour = the intrinsic floor of a sign-correlated exchange** —
any force that switches on by the sign rule in correlation with the collision phase
pumps equally, regardless of the form/time/place of the contribution. The ladder
of numerical forms is EXHAUSTED; the former triggers for opening drag now lead to the
THERMOSTAT (a nominal, accounted-for, local sink; betascan — an unblinded
auditor on top). Deeper — only a change of the physics of the sign rule; there are no grounds.

**Recalibration** (all runs with sync ON):

- **E3-B thermometer**: 0.218 / 0.384 / 0.639 (was 0.214/0.369/0.650).
  **VERDICT: the systematic +7–10% above c/(2+c) HAS NOT GONE** — the handoff's "candidate
  explanation" is refuted by measurement: the pump grew the TOTAL energy, while the shift of the buffer
  FRACTION in the steady state is a separate mechanism (pairing/sign
  rule/caps). My stitching "+11% per window ≈ the systematic" from the review of the handoff
  was an error (a growing T+E ≠ a shifted ratio). The table remains the
  calibration source, the ideal c/(2+c) — only intuition.
- **E3-C τ**: β=0.25: c=1 τ=68 (was 64), c=3 τ=107 (103);
  β=1.0: c=1 τ=40 (33), c=3 τ=70 (59). The pump sped up the visible relaxation
  (pumping up the kinetics) — the new τ are slightly longer, the k/β sublinearity
  persisted.
- **fissioncal**: K_T = 5.0 (unchanged), K_P = 0.5164 → **0.5212**
  (+0.9% — the pump hardly influenced it); deviations ×0.204 / ×1.316 / ×1.430 —
  within the accepted tolerance. The default THERMAL_FISSION_PREFACTOR updated 0.5 → 0.52.
- E3-A: 6.9e-9 (the baseline shifted slightly — the init settle updates are now with
  sync ON; the gate < 1e-4 with a margin). Leg E: mirrors HELD (with LJ off the
  accumulators are zero — the correction is identically 0, the contract is untouched).
- E3-D: the pump with gate ON 338.2 units/event (was 357.1; the exchange component of
  the drift is gone, λ/V merge-at-distance remained dominant).

Gates: smoke 16/16 (incl. energyledger smoke), golden d0_star bit-for-bit
(the plain pipeline is untouched), betascan/energyledger/fissioncal PASS.

---

## The FD-family branch and the final: removal of the sign rule (2026-07-13/14)

Context: after closing the drag ladder the owner recognised in E2 a reinvented
DPDE; the postscript of the handoff (dc98cc8) proposed the FD class (LA) on a
toy stand (×4–16 suppression of the pump). The owner decided to migrate. The result of the branch is
three measured cells of the matrix and an unexpected winner.

### Cell 1: Lowe–Andersen (p = the probability of a full redraw), REJECTED

Implemented fully (counter-hash draws — a pair-symmetric splitmix over the
bits of the positions of both molecules + update_index; Box–Muller; equal integer halves of
ΔK; skip on insufficiency; §3.3 preserved; leg E mirrors HELD; s9a the first event
is deterministic — 853 quanta at T_pair=0). betascan 4000 (the convention /(2c),
see below — the numbers are approximate):

| p | LA %/hour | impulse+sync (prod) |
|---|---|---|
| 0.05 | +40 | — |
| 0.10 | +70 | — |
| 0.25 | +134 | +4.3 |
| 0.50 | +336 | +8.7 |
| 1.00 | +779 | +19 |

A loss of ×25–40 at p=β and ×4.5–8 at force parity (p≈0.05–0.1 ↔ β=0.5:
LA thermalizes ×5–10 harder per event — τ ~ units of updates versus 15).
The mechanism: a full redraw = large velocity jumps; the quadratic B class
of the impulse error is not averaged out by a random sign. The stand's ×4–16
was reproduced by the engine (×5–10) — but against the UNsynchronized impulse;
the sync frame is stronger than a change of class.

### Cell 2: OU mix (β = the fraction, a random direction of the noise), REJECTED

The owner's idea "the best of both": v' = √(1−β)·v_n + √β·ξ·√(kT_pair/μ) —
a partial LA: β restores the semantics of a fraction, the noise ξ carries a random direction,
the steady state is an exact Maxwellian. On the way a convention bug was found and fixed
(T_pair = ΣE/(2c) from the stand puts the redraw at kT/2 — twice as cold as the kinetics;
the correct one is kT_pair = ΣE/c). Numbers with the corrected convention (betascan 4000):

| β | OU %/hour |
|---|---|
| 0.05 | +15 |
| 0.10 | +41 |
| 0.25 | +91 |
| 0.50 | +203 |
| 1.00 | +678 (≈LA limit) |

Plus **a class defect of the FD family, revealed by the thermometer**: fractions
0.52/0.54/0.64 against the ideal 0.20/0.33/0.60 — the exchange measures the temperature over
CONTACT pairs, while the radial mode of a contact pair in an LJ liquid is hotter than
the bulk by the depth of the well (ε=40 ~ kT) → the buffers equilibrate against it and
overflow ×2–4. The toy (a rarefied hot gas, well ≪ kT) did not
see this. The "thermometer on contacts" is a property of any redraw-at-temperature
scheme on top of a force network. In addition k(β) saturates by β=0.25 (the global
sink is limited by the pumping of the radial mode into the others via LJ).

### Cell 3: impulse WITHOUT the sign rule — the WINNER, prod

The final idea from the discussion: keep the β-step toward a self-referential target
(small steps, the correct steady state), remove only the forced binding of the
direction of the transfer to the collision phase. The direction toward the target is
phase-even by itself (driven by K_n = v_n², blind to the sign of v_n) — the source of the A·β term
was precisely the rule. betascan 4000:

| β | without sync (diagnostics) | WITH SYNC (PROD) | old prod (with the rule) |
|---|---|---|---|
| 0.25 | −127%/hour | **+0.22%/hour** | +4.3% |
| 0.50 | −202% | **+0.52%/hour** | +8.7% |
| 1.00 | −250% | **+1.03%/hour** | +19% |

- The residual is ×17 below the old production, at the level of the off noise (±1%/hour).
- Diagnostics nosync: a bare impulse without the rule pumps IN THE NEGATIVE direction (the cooling
  correlation of mixed time; the sign rule OVERPOWERED it with a heating one,
  +3370%/hour). The sync frame kills both — a clean small residual remains.
- Thermometer: 0.227/0.367/0.580 vs the ideal 0.200/0.333/0.600 — no worse than the old
  (0.218/0.384/0.639); the self-referential target is free of the contact disease.
- Gates: leg A 7.1e-6 (traffic ×3 — the rule no longer blocks half-cycles),
  seam mirrors HELD, s9a — the same exact 284 quanta, momentum/ledger exact.
  The inter-buffer channel of the pair opened: asymmetric buffers (389k/875k)
  equalize to a common target (421335/421396) — earlier it was choked by the rule.
- τ: k(β=0.25,c1) = 0.033 against 0.015 — relaxation ×2 faster; toward β=1 the curve
  sags (0.027) — the monotonicity of k(β) is no longer a property of the scheme.

**DECISION (owner, 2026-07-14): production = impulse + sync frame + WITHOUT the
sign rule.** The insurance against "release on approach deepens overlaps"
moves to v_cap/ε_max (the dense scenes of betascan/thermometer are steady,
no detonations). The edit of §4.2 of the design doc is up to the architect/owner.

Productionization EXECUTED (68c6990): the sign-rule block is removed, s9b1 = the gate of
inter-buffer equalization (a gap of 486000→61 quanta, the ledger is bit-clean),
the C gate is only k>0, contract comments in X1; smoke 16/16, golden bit-for-bit,
leg A 7.1e-6, seam HELD, s9a 284 unchanged. §4.2 of the design doc is edited
(the sign rule = struck through with a rationale; a line in register §10).

### FINAL RECALIBRATION (2026-07-14, at the owner's instruction; prod =
### impulse + sync frame + no sign rule)

**Thermometer E3-B** (the steady-state fraction E/(T+E), interior, @1200 upd):

| c | fraction | ideal c/(2+c) | was (with the rule) |
|---|---|---|---|
| 0.5 | 0.2274 | 0.2000 | 0.218 |
| 1.0 | 0.3673 | 0.3333 | 0.384 |
| 3.0 | 0.5802 | 0.6000 | 0.639 |

**The τ table E3-C** (k/upd; sampling cadence 10):

| β | c | k | τ, upd | was (with the rule) |
|---|---|---|---|---|
| 0.25 | 1 | 0.0334 | 30 | 0.0148 / 68 |
| 0.25 | 3 | 0.0167 | 60 | — |
| 1.00 | 1 | 0.0273 | 37 | 0.0251 / 40 |
| 1.00 | 3 | 0.0125 | 80 | — |

Relaxation ×2 faster at small β (half-cycles are no longer blocked);
the monotonicity of k(β) is not a property of the new scheme (large steps hammer against the
bottleneck of inter-mode transport).

**fissioncal**: K_T = 5.0 (did not move), **K_P = 0.6088** (default 0.61;
was 0.52 — the equilibrium ⟨E⟩@T1 at c=10 shifted 108.9 → 90.0 without
the rule). on/off deviations: **×0.175 / ×0.577 / ×1.085** at T1/Tm/T2 —
within the tolerance accepted by the owner. PASS.

---

## Tails / questions for the owner

1. **Acceptance of fissioncal (§8): ACCEPTED BY THE OWNER 2026-07-10.** The deviations
   ×0.216/×1.218/×1.426 are accepted as "approximately reproduces"; we do not chase
   a legacy match — the steep temperature slope of the thermo channel is
   MORE PHYSICAL (an honest Arrhenius in the buffer temperature; the impact slope itself
   was a proxy crutch). K_T=5.0/K_P=0.516 stay in the constexpr defaults.
   **The trigger for revisiting the functional form: only the data of the first combustion
   scenes, not earlier.**
2. The calibration working point (β=0.5, c=10) is baked into the K_T/K_P defaults; scenes
   with another (β, c) require recalibration (the debug knob exists). If the ICE scenes
   live at c≈3-6 — recalibrate at their point.
3. The λ/V pump of merge-at-distance (~250-360 units/event in a dense gas) is
   the dominant source of heat in reaction scenes (E3-D); account for it when
   recalibrating the combustion catalogues.
4. The thermometric systematic +7..10% above the ideal c/(2+c) — the E3-B table
   instead of the formula for scene calibration.
