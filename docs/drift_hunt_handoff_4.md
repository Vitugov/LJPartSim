# Handoff No. 4: hunt for the residual drift — TWO pumps identified, the arithmetic fully cleared

Date: 2026-08-05. Previous: docs/drift_hunt_handoff_3.md. The owner's task
for the session: (1) the β-dependence of the positive drift (floor), (2) the extreme
drift at ε ~ 64–96k (ceiling). There is one production edit, by the owner's order:
HONEST β=0 (validator [0,1] + launch gate of X1/X2 at β>0 — at zero
there are zero launches, the influence is exactly 0; smoke 24/24). The probe expm1f+__fsqrt_rn was
refuted and rolled back within the same hour.

## 0. ADDENDUM (same session): the owner's challenge on β and an honest β=0

The owner disputed the conclusion "worse without the exchanger": β=1e-4 ≠ an honest zero, and
the comparison with β=0.5 is confounded by temperature (at 0.5 the kick goes into the
buffers — the body in the window is cold; at ~0 all the energy is kinetic). ACCEPTED.
Variant А (honest β=0) was executed. Results (window 10000):

| leg | β=0 honest (Δe_buf ≡ 0.00) | β=1e-4 | β=0.5 |
|---|---|---|---|
| pair 2×1 d16k | **+0.58 u** | +1.7 | +981/+122 |
| 16k 24×24 | +428 | +414 | 53±12 |
| a10 24×24 | +2756/+2102 | +3261/+3493 | 303±7 |
| d16k 24×24 | +21731 | +20629 | 1131±25 |

Statuses after this:
- **P_lattice exists without the exchanger — UNCONDITIONALLY** (X1/X2 were never
  launched; cross-check b0 ≈ z within the seed scatter).
- **P_pair requires the exchanger — UNCONDITIONALLY** (+0.58 at zero; and
  the T-confound works AGAINST the observed effect here: at β=0.5 the pair is
  colder, yet it pumps ×1000).
- **"The exchanger = a damper of P_lattice" — WITHDRAWN PENDING THE T-CONTROL**: the comparison
  of β=0 (2756, hot body) against β=0.5 (303, cold) does not separate
  "damps the exchange" from "just colder". Design of the T-control (variant Б,
  not executed): (i) β=0 with a lowered v0 until the meter kinetics match
  the β=0.5 twin (estimate v0 ≈ 2/√21); (ii) β=0.5 with v0 ≈ 2√21;
  (iii) a v0 sweep at β=0 — the drift(T) law, to normalize any
  β comparisons.

## 0.5. RESOLUTION (same session, evening): the ε-tail is KILLED — it was the ε_B wall

**The mechanism of the right tail was found, reproduced and eliminated.** The chain:

1. The scalars builder baked in `sqrt_w = sqrt(has_bond ? eps_B : eps)` — the WCA wall
   of the bond pair (and the world wall of a bonded atom) numerically sat at ε_B.
   The compressive stiffness of the pair = (57+2ᾱ²)·ε_B/σ².
2. The retype f7ffba8 equalized the wall channels (correctly), but rewrote the validator
   budget to (2ᾱ²ε_B + 57·ε_M) under the FALSE premise "ε_wall = eps_M" —
   the validator stopped seeing 57·ε_B and let through substances with a real
   ω·dt up to 0.33. The "×1.79 margin" recorded in the retype commit as a gain is
   exactly the size of the error (at ᾱ=1 an undercount of ×26).
3. The ENTIRE ε-tail = ordinary secular drift of the leapfrog on under-resolved
   stiffness. Proof: the offline f64 model with the ε_B wall lands on the
   engine at five points of the map (ze16k/32k/64k, zs64k, za10_64k: model
   17/317/2498/101/89 versus engine 59/299/2434/133/44); with the wall at 40 — the
   floor. The arithmetic has nothing to do with it (engine probes: accumulator 27→32 bits and
   expm1f+__fsqrt_rn — zeros; offline full f32 emulation = f64).
4. The meter is cleared by an independent second measurer (f64 over the raw LMOL/LBND
   dumps: ratio to the meter 0.98–1.06 on nine legs >50).
5. **The fix (owner's verdict): ε_wall = EPS_WALL = 40 — a universal
   constant** (bond_wca_config.h), the builder bakes in sqrt(EPS_WALL) for all
   atoms. The validator formula became true as written. After the fix:
   ze32k 299→12±9, ze64k 2434→11±16, zs64k 133→6±10, za10_64k 44→0±7 —
   the entire tail is on the honest floor. Smoke 24/24 (the playpause fail of the first run
   = competition for the GPU with parallel stands, alone it PASSes).
   The price of the design: the excluded volume of an UNbonded solid is softer (the world wall
   of bonded atoms is no longer ε_B) — the hardness is carried by the bond, not by the wall.

Post factum, all the puzzles of the hunt were explained: the engine/model gap ×430
(wall-40 in my model), the "εᾱ/σ² threshold" (in fact (ω_eff·dt)² ≈ 0.004),
the immunity of the pair (1D-integrable, a symplectic integrator does not heat), the cleanliness of v0=0
(nobody enters r<r_e), the damping by the exchanger (cooling = fewer
entries into the wall), the ×37 "at equal budget" (the budget was false).

## 1. Main result (pre-lunch part): there are TWO pumps, and they are of different kinds

**P_pair — "exchanger × leapfrog" (stroboscope).** A kicked PAIR (2×1, one
bond, d16k class) at β=0.5 pumps +981/+122 u over 10k upd (two seeds; ×20
of its own kick; ×370 per bond against the 24×24 lattice!). At β=0.05 → −9.6,
at β=0.001 → +1.7 (no transactions — silence). The offline model of the pair without
the exchanger is quiet (±0.0001 u/upd). Mechanism: X1/X2 hits the SINGLE mode
of the pair exactly once per update (once per 10 substeps) — a phase-coherent
pumping; the booking of each transaction is exact, but its APPLICATION to a coherent
oscillation does un-booked work (a shift of the shadow Hamiltonian).
The wild seed dependence (981 versus 122) = a resonant character. In lattices
the modes dephase → dilution by 2+ orders of magnitude per bond.

**P_lattice — machinery of the force/integration path, to which the exchanger is a
DAMPER.** An honest switch-off of the exchanger (β=1e-4: trunc(β·gap) < 1 quantum of
e_int ⇒ the branch d_my==0&&d_n==0 skips the transaction entirely; verified
Δe_buf = 0.03–15 u) BLOWS UP the lattice drift:

| leg 24×24, v0=2 | β=0.5 | β=0.001 | β=1e-4 (OFF) |
|---|---|---|---|
| a10 (ε=72k, ᾱ1) | 303±7 | 659 | **655/678** (repeat with the probe: 850/911 — non-stationary, accelerating) |
| d16k (ε=96k, ᾱ2.5) | 1131±25 | — | **+5015/+5378** (h2>h1, accelerating) |
| eb16700 (ᾱ6) | 53±12 | 50±25 | 108–126 |

β=0.001 is NOT a switch-off: in the kicked lattice the transactions are quantum-gated
on the K_n spikes (xka10 pumped +5020 u of e_buf) — hence the "flat U" and the whole
β paradox of handoff No. 3.

## 2. What was CLOSED this session (do not reopen)

1. **liq/latch (suspect No. 1 of handoff No. 3) — FALSE LEAD** (the owner
   confirmed independently). Probe No. 1 executed: a census of the liq plane over
   ALL 76 legs (LBND v2, start and final) — identically zero everywhere.
   Tool: tools/liq_census.py.
2. **Window seams — cleared for the KICKED ceiling as well** (the hole of probe "г"
   is closed): single-domain kicked twins k1d 16×16 (zero inter-window
   pairs) give the same specific pumping: a10 355/357, d16k 1042/1211,
   eb16700 53/27 %kick/360k — as in 24×24.
3. **The exchanger for the ceiling is cleared** (kl_z above: without it it is ×2–4 worse).
4. **ALL the emulated arithmetic is cleared.** An offline model (an extension of necropsy v2,
   kicked ablations — they were NOT run before this session: the old
   KICK run was f64 only): f32 positions, the f32 force path (including
   the 1−e cancellation), the i32 grid 2⁻²⁴, **f32 STATE x/v (in the model it was always
   f64 — new fstate modes)**, the accumulator quantum q_a=61000/2²⁷
   (fstate_qa), the full combo (full) — ALL on the floor ±20 %kick/360k against
   the engine's 355/1042. Scripts: scratchpad necropsy_kicked/fstate/pair.py
   (portable to tools if desired).
5. **The fast-math sawtooth (__expf/rsqrtf) — refuted by an engine probe**:
   expm1f + __fsqrt_rn in the bond kernel (working tree, rolled back) shifted
   the ladder by −10..15% (k1d_a10 355→277/328, k1d_d16k 1042/1211→903/936,
   kb2x1 did not change, 972 ✓). The hypothesis "a rough central field from
   intrinsics" with the pretty closure ×36=(εᾱ)² — a coincidence. The old
   expm1 verdict "≤2%" (f999c0d, withdrawn as obsolete because of the dirty
   instrument of that time) is essentially CONFIRMED on the clean instrument.
6. **σ-strain for the kicked — not a factor** (kq_a10 269 ≈ a10 303); snap-σ
   cures only the stationary floors (vq_a10 = −2.65 ≈ 0 even at ε=72k).
7. **The pump is smooth in time**: per-window (10 upd) closed drift kl_d16k_z:
   mean +20.7 u, sd 214, outliers 3/999 (a Gaussian tail) — a continuous
   per-substep pumping, NOT prep events.

## 3. Answers to the owner's two questions

**β floor.** The U-curve = a superposition of two roles of the exchanger: its own
pair pump (arm ∝β, diluted in the lattice: +33 %kick/360k at 16.7k from
0.05→0.5, +58 at 72k) and its damping of P_lattice (arm ↑ as β→0).
Minimum at β≈0.01–0.05: 16.7k → ~20 (honest floor 6.8), 72k → ~245 (β=0.05,
ba05 legs) against 303 (β=0.5). Below 0.05 there is no gain — the under-damped
P_lattice begins (655+ at full OFF). That is, the "2–3× from lowering β" is a real,
but limited resource; it hardly touches the ε ceiling (−20% at 72k).

**ε ceiling.** This is P_lattice: it requires kinetics (vq=0 is clean), it is collective
(the pair is mute without the exchanger — a central 1D field is always a gradient;
it pumps from chains upward), it is ε-superlinear at a fixed budget (×37),
it lives inside a single domain, it survives switching the exchanger off (and gets stronger).
BUT: the offline model with FULL emulation of the engine arithmetic on the same
equations lies on the floor — **the engine/model gap ×400 (kl_d16k_z +5015
against the model's +13) remains unidentified**. This is no longer the arithmetic
of representations — something structural in the real path that is absent from my
inventory (checked: lists/packs — symmetric and complete, warp
aggregation, encode/decode, clamps (2 orders of magnitude away from activation), Zero/ring
order, phantoms, skin, torques at I=0, GUARD).

## 4. The next tool (not built): REPLAY

A dump series of the engine state → an offline integrator with the same arithmetic:
- target leg: a single-domain chain/small patch at d16k at β=1e-4
  (first re-run the kb ladder at β=1e-4 — find the MINIMAL system
  that pumps without the exchanger; kb at β=0.5 already pumps from 3×1: +106);
- LMOL dumps every N upd (add a dump-series mode to bonddrift);
- offline: the engine's H(t) from the dumps against the H(t) of the model starting from the SAME
  dump (f32-exact) — where and how the pumpings diverge; trajectory
  divergence is useless (chaos), compare the PUMPING.
Plus a cheap control: the kb ladder at β=1e-4 will separate "P_lattice begins
at 3×1" from "a 2D lattice is needed".

## 5. Session tooling (committed)

- bonddrift: +26 legs (k1d kicked single-domain, ba05, kb kicked
  bisection, kp β-ladder of the pair, kl_z effective β=0; kp_b0/kl_b0 with
  β=0.0 fail at init — validation does not let them through, use β=1e-4).
- tools/liq_census.py — census of liq from LBND dumps.
- tools/bd_report.py — offline analysis of bd_*_meter.txt: closed drift,
  %kick/360k, slopes of the halves, per-column breakdown (kin/e_buf/u_lj).
- All raw meters: x64/Release/test_out/bd_*_meter.txt (preserve during cleanups!).

## 6. The owner's rules (unchanged)

The residual is NOT accepted until the honest floor ~7; β=0.05 as production is the
owner's decision; pipeline reorderings — only with the owner; seed replicas and
the window 10000 are mandatory below ±50.

## 0.6. EPILOGUE: the β ladder on the new wall — a flat zero; tails 1а/1в CUT OUT

A stable substance (σ=4.488, ᾱ=1, ε=16384, c=10, m=12), 24×24, v0=2,
window 10000, ×3 seeds, %kick/360k:

| β        | 0    | 0.001 | 0.005 | 0.05 | 0.1  | 0.5  |
|----------|------|-------|-------|------|------|------|
| А (1а N=2 + 1в ON) | −3.0±1.6 | −2.1±1.2 | −1.3±1.5 | −1.1±0.3 | +0.2±1.7 | −0.4±0.6 |
| Б (clean code)     | −3.0±1.6 | −2.3±0.8 | −1.7±2.1 | +0.7±0.2 | −0.6±1.6 | −0.5±0.3 |

The β=0 control matched BIT-FOR-BIT (the exchanger does not launch — a double check of
the cleanness of the cut-out). On the repaired wall (EPS_WALL=40, §0.5) the entire
β-dependence of the drift vanished for the stable substance — including the production β=0.5.
The old β arms (U-curve 16.7k/σ3/ᾱ6, the pair stroboscope pump +981) were
wall-dependent: the exchanger's hits drove pairs into the stiff ε_B zone
r<r_e. The tails 1а (cadence dithering) and 1в (soft trunc gate) give NOTHING on the new
wall → cut out entirely (flags, tick fields, the gate and floor
in X1, API exports, knobs and stand legs; smoke PASS). If the β problem
ever returns on other substances — the mechanics can be restored from history
(commits f7a96ca / 1в restart).

Only the passport of the new space remains open: the ladder was run on ONE
substance; stiff bonds (ᾱ 4–6, ε 16k+) on the new wall have not yet been
measured over β (the validator bar now honestly limits them).
