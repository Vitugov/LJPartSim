# Handoff: sync frame in X1/X2 — a numerical-heating pump found and killed

Addressee: the task owner of the energy-buffer package E0–E5 (X1/X2 exchange, thermometer,
fissioncal). Below is everything needed for decisions on productionization and
recalibration. Status: prototype in master behind a debug flag, default OFF,
the legacy path is untouched bit for bit. Commits: `f614eb0` (betascan scenario),
`eff293a` (sync frame).

---

## 1. The essence of the problem

In leapfrog kick-drift, velocities live at the half-step: at the moment of the head of the update
(where X1/X2 executes) velocities stand at t−½, while positions stand at t. The exchange
reads this time-mixed pair and applies impulses to the half-step
velocities. The transactions themselves are **exact** (leg A energyledger: drift
8.3e-9; the seam mirrors hold) — there is no leak in the bookkeeping.

The harm is **dynamic**: each impulse knocks the trajectory phase off relative to the
shadow Hamiltonian of the leapfrog by an O(dt) amount, and **the sign rule makes
these knocks systematic** — absorption is always on approach (the pair moves
into the well/wall), release is always on separation (it moves out). The correlation of the impulse with
the contact force does not let the knocks self-average → linear numerical heating
proportional to the exchange traffic. This is a candidate explanation of the known
thermometer systematic +7–10% above the ideal c/(2+c) from E3-B.

## 2. Experiments

**Python toy** (`tools/bond_calib/bond_calib.py`, a full mini-implementation
of the exchange with an exact ledger): the mechanism was reproduced and cured by the "sync frame"
(half-kick → events → half-kick) — the drift fell from 44 units/300 upd to the noise level.
It also showed: the pure collisional channel does NOT accumulate (a bounded
oscillation even at 0.8·cap), while the event machinery drifts ~35–65 times
stronger — the pump dominates the integrator.

**Engine measurement** (`SimTests.exe betascan [updates]`, f614eb0; not in
the smoke): the slope of the full ledger Σ(T + V + E_int) on a self-balanced
single-site LJ-ON scene (12 495 molecules, c = 3, one seed for all points;
V — a host mirror of the pair law: shifted 12-6 with a 2.5σ cut plus a linear
continuation under a 0.3σ clamp; the sum over the entire active set including
the skin). Protocol: 800 upd settle → samples every 20 upd → LSQ slope.
The curves are persisted in `test_out/betascan_*.csv`.

Results (600-upd window; rel = slope/T0; hour = ×360 000 upd):

| point | rel-slope, /upd | per hour |
|---|---|---|
| off (exchange off) | +1.8e-7 | +6% — below the window noise |
| β = 0.25 | +7.1e-5 | ×25 |
| β = 0.50 (working) | +9.2e-5 | ×33 |
| β = 1.00 | +1.0e-4 | ×37.5 |

The shape in β is **saturating** (0.25→1.0 only ×1.5; consistent with the
sublinearity k/β from E3-C — the sign rule saturates the half-cycles). Consequence:
reducing β is not a cure; the mechanism has to be cured.

## 3. What was added to X1 (eff293a)

The sync frame is implemented **analytically inside X1**, with no new kernels and
no global half-kicks: the radial velocity of the pair is corrected to the integer
moment of time

```
v_n += (dt/2) · (a_n − a_my) · n̂
```

where a is `clamp_acceleration(decode_accel(...))` from the **surviving
D2 accumulators** (the zeroing was moved to the start of the narrow-phase iteration for the sake of the head tunnel weigh; the accumulators are a payload, `copy_from` carries them through
chunk-sort and transfer, i.e. at the head of the update they are valid and aligned with
the slots; they carry the a of the previous substep → a first-order correction with
an O(dt²) residual). Everything further (k_n, the sign rule, caps, integer
buffer deltas, dk_exact, dp) is computed from the synchronized v_n; the impulse
dp is applied to the raw velocities — the velocity delta is frame-independent,
an exact equivalent of "half-kick → events → half-kick".

Properties of the construction:
- **gravity cancels** in the acceleration difference by itself;
- **non-participants are untouched** (zero ulp noise on the world);
- **seam bit-identity is preserved**: both differences are exactly negated on
  swapping sides, the axis flips — the correction is the same on both sides of the
  seam (the same carrying grouping template as dr0/off; the tripwire of leg E
  was run — mirrors HELD);
- **the legacy path is bit for bit**: the addition is additive and under `if (tick.sync_frame)`.

Plumbing: the field `sync_frame` in `ExchangeTickInput` (assembled by the controller from an
atomic flag once per update), the knob `SimAPI_DebugSetExchangeSyncFrame(int)`
(the SetLJInteraction pattern), default OFF, not persisted.

## 4. Before/after result (betascan, 7 points, 4000-upd window — final)

| β | without sync, /upd (per hour) | with sync, /upd (per hour) | suppression |
|---|---|---|---|
| 0.25 | +7.4e-5 (×26.7) | +8.5e-8 (+3%) | ×660 |
| 0.50 | +9.2e-5 (×33.2) | +2.6e-7 (+9%) | ×323 |
| 1.00 | +9.9e-5 (×35.7) | +5.2e-7 (+19%) | ×180 |

The baseline (off) over the long window resolved to zero: −2.7e-8/upd. The residual after
synchronization is resolved above the noise and monotonic in β — this is the expected
SECOND-order term (stale accumulator); at the working β = 0.5 it costs 9%/hour in an
extremely dense, continuously exchanging scene (real scenes are lower).
RMS diagnostics: the unsynchronized points have an oscillation growing with β
(145→534 — a trace of the heating curvature), the synchronized ones have the baseline
one (40–55): the scenes are stationary throughout the run. S0 of the sync points ≈ S0 of the off point —
the scene does not heat already at settle. Gates: `energyledger smoke` is green (the exact
ledger 8.273e-9 bit for bit the historical one, both seam mirrors HELD).

## 5. Decisions that need to be made (your ground)

1. **Productionization**: default ON / a field in EnergySettings (with persistence by
   pattern) / keep as a debug knob? Notes: the exchange already waives the determinism guarantee
   (a gated feature); the save format is not touched by the current implementation;
   the cost is two extra accumulator reads per matched pair (≈ zero).
2. **Recalibration afterwards** (all three quantities were measured WITH the pump):
   the thermometer table E3-B (the +7–10% systematic may go away → scene
   calibration tables), the τ table E3-C (k/β), the fissioncal working point
   (K_T = 5, K_P = 0.516). If they shift — it is a shift toward clean physics.
3. **Bounds of the fix**: the sync frame covers ONLY X1/X2. The other
   velocity-touching events of the same class are not covered and not measured:
   the axial kicks of the E1 deposit (reaction products), the F5 thermostat, cap clippings.
   betascan was run without reactions and the thermostat — if desired, the same scenario
   is extended with their points.
4. For exact residuals — a full run of `betascan 4000` (the 600-upd window
   runs into the noise of ±1e-6/upd).

Context and full data: memory `project_speed_scale_law`, curves in
`test_out/betascan_*.csv`, toy stands in `tools/bond_calib/`.

---

## Addendum (78c77dc): the hypothesis "residual = stale accumulator" REFUTED

After your productionization (d2048fc) we tested remedy-1: X1/X2 moved
inside narrow-phase iteration 0 — after all acceleration writers, where the accumulators
hold the **exact a(x_t)** instead of one stale by a substep (the knob
`SimAPI_DebugSetExchangeNarrowPlacement`, mode `betascan <upd> narrow`,
single-layer only, the K2 contract was not resolved by the prototype — a measurement without a catalog).

**Result: the residual is IDENTICAL to the head placement to three digits**
(+0.043 / +0.087 / +0.192 rel/hour at β = 0.25 / 0.5 / 1.0 — versus your own
+0.043 / +0.087 / +0.190). The exact a(x_t) does not improve the picture; the staleness of
the accumulator does not participate in the residual at all. Production stays on the head
placement (the K2 contract is intact); the narrow knob is kept as a measuring
instrument.

**Structure of the residual** (decomposition over the three β): residual(β) ≈ A·β + B·β²,
A ≈ 0.166/hour, B ≈ 0.026/hour. The LINEAR term dominates — the cross
O(dt²)·Δv¹ ("instantaneous impulse × trajectory curvature at the step scale");
by itself it is sign-alternating, but the sign rule correlates the sign of Δv with
the collision phase, and the mean survives. Hence the invariance to
placement (it is an ensemble average over the collision statistics). Consequence:
**sub-cycling is almost useless** — splitting the impulse Σ(Δv/N)×N does not
change the linear term, it divides only the B tail (4–14% of the residual).

**The only direction to dig further** (if +8.7%/hour at the
working point ever becomes too much): **abandoning impulsiveness as such**
— the exchange does not push velocities but writes a contribution-acceleration (a drag toward
equipartition 1:c:c) into the same accumulators as all the forces, via
`encode_accel`. The integrator handles it symplectically — all three
floors of the impulse error vanish by construction. The cost: the integer-exact
pair bookkeeping of §3.3 ceases to be an instantaneous transaction (the work of the
drag over a step requires a different quantization scheme for the buffer deltas) — this is
a redesign of the E2 contract, a decision of your level. Our recommendation — accept the
current residual (the ceiling of a pathological scene; real ones are lower, the thermostat
exists) and keep the drag formulation as a documented end
of the ladder.

---

## Final (03b3c13): the drag direction is CLOSED by data — the ladder is exhausted

The drag stand on the toy (tools/bond_calib, `stand_dragexchange`; the plan in
drag_stand_plan.md; hot gas, 9 runs × 2500 upd):

| scheme | β=0.25 | β=0.5 | β=1.0 |
|---|---|---|---|
| impulse (production) | +1.38e-5/upd | +3.50e-5 | +6.34e-5 |
| drag_est | ×158 worse | DETONATION (1e69) | DETONATION (1e94) |
| drag_trap | ×1.05 | ×0.79 | ×1.09 |

- **drag_est** (writing off F·v·dt at decision time): a self-exciting leak —
  the overpayment into buffers grows the target and the drag until detonation. A real blocker.
- **drag_trap** (exact trapezoidal attribution of the kick work — ΔKE
  decomposes over forces additively): the ledger is closed, but the drift is at PARITY with
  the impulse scheme (the bar was ×10+), with non-equivalent physics
  (stationary fraction 0.75–0.77 versus 0.85, degenerate relaxation).
- **The converging conclusion of three experiments** (sync survived → narrow refuted →
  drag refuted): the linear term A·β is a property of the sign-correlated
  exchange ITSELF (a force/impulse switched on by the sign rule in correlation with the
  collision phase pumps equally in any form and at any place of the pipeline).
  **+8.7%/hour at the working point is the fundamental floor of the scheme with the sign
  rule.** Digging further would require changing the sign rule itself
  (= the physics of the scheme), not the numerical implementation.
- Practice: accept the residual; hot scenes are thermostatted anyway
  (the fissioncal protocol) — the thermostat removes it routinely and accountably; betascan
  remains the auditor. The question is closed.

---

## Postscript (dc98cc8): the floor is broken — but by changing the CLASS of the scheme (FD)

The owner recognized in E2 a reinvented DPDE (energy-conserving DPD) and
asked about ready-made scientific solutions. The key difference of the literature from our
scheme: there the release channel goes through a RANDOM force (fluctuation-dissipation),
rather than a directed push of a separating pair — the sign is random by
construction, there is no correlation with the phase, there is no pump.

A short class test on the toy (`stand_laexchange`, Lowe–Andersen,
adapted to buffers: with probability β the radial velocity of the pair
is redrawn from a Maxwellian at the buffer temperature, the kinetics delta
is booked into e_int instantly and exactly): **pump suppression ×4–16** on the same
scene (residual 2e-6..1e-5/upd = short-window noise), the stationary fraction
0.83–0.84 versus 0.85–0.86 for the impulse one — almost drop-in (drag gave 0.75).
LA thermalizes more strongly per event (τ ~ a few updates versus 15) →
an equivalent strength requires p ≪ β → the suppression is conservative.

**Full results of the LA test** (`stand_laexchange`, the same scene/seed as all
measurements; window 1200 upd — short, the verdict is on the class):

| β | LA slope, /upd | impulse (reference) | suppression | fraction E/(T+E) | skips |
|---|---|---|---|---|---|
| 0.25 | +3.2e-6 | +1.38e-5 | ×4.3 | 0.841 (imp 0.845) | 45 |
| 0.50 | +2.2e-6 | +3.50e-5 | ×16 | 0.835 (imp 0.862) | 91 |
| 1.00 | +1.0e-5 | +6.34e-5 | ×6 | 0.825 (imp 0.845) | 178 |

The residuals are non-monotonic in β = the noise signature of a short window. The LA scheme in
the toy, verbatim: with probability p = β, on a mutually-nearest contact
pair — a redraw of the radial relative velocity from N(0, √(T_pair/μ)),
T_pair = (E_i+E_j)/(2c); the kinetics delta is booked into the buffers instantly
(±dK/2, the event is skipped on insufficiency — the skips column); the sign of the draw is random
by construction. The τ finding: LA thermalizes MUCH more aggressively than the β step
(τ ~ a few updates versus 15) → an equivalent strength requires p ≪ β →
the suppression ×4–16 is conservative (rarer events = even less drift).

**Engine items of the migration** (if you decide to go):
1. Counter-hash draws: hash(canonicalized position bits of the pair +
   update counter + salt) — the D1 pattern of reaction draws; no
   RNG state.
2. Seam bit-identity: the hash input is pair-symmetric (position bits in
   the canonical min/max order) → both sides of the seam get ONE draw;
   further the same integer plumbing as now (the transaction is instantaneous,
   deltas are quantized, clamps per buffer — §3.3 is kept as is).
3. Filters (skin/maturity/mech bit A) — unchanged; the order
   K1 → X → K2 — unchanged (the buffer-inclusive gate K2 is compatible).
4. The sign rule is removed; its FD protections are not needed (the redraw is thermal:
   the new velocity is bounded by the buffer temperature — it does not deepen overlaps and
   does not create stickiness). v_cap is worth keeping as insurance against
   red-hot buffers.
5. Calibration: a map p ↔ β by τ (a rerun of E3-C), then the thermometer E3-B and
   fissioncal (K_T/K_P) — everything will shift, this is the price of changing the semantics.
   The semantics of the field EnergySettings.exchangeBeta changes (persist!) —
   the migration decision is yours.
6. The rollout gate: the betascan point `la` before/after (the tool is ready).

**The choice of family member** is yours: Lowe–Andersen (the simplest, our test is about
it) or DPDE with Shardlow splitting (canonical, smoother, but more
machinery). The architect's recommendation: the direction is alive and confirmed by a
cheap test; if +8.7%/hour ever becomes a nuisance — migrate to
LA; until then one can live on the current scheme with the thermostat.
