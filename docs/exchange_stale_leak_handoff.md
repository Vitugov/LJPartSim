# Handoff: exchange X1/X2 leak (stale-sync) — continuing the hunt

Date: 2026-08-01/04 (Friday session "bond strength"). Status: the mechanism
is CAUGHT and confirmed by discriminators; the fix is NOT started. The owner FORBADE
moving X1/X2 inside the narrow-phase loop (pipeline dependencies; avoid by all means)
— all candidates below live in the current position of X (Stage).

## 1. Context: what has already been done (15 commits f7ffba8..28549e1, NOT pushed)

The bond-strength package: retyping of the kernel wall ε_B→ε_wall (f7ffba8, ×1.79
budget), 2.5σ cutoff + taper [2.1σ,2.5σ] + floor ᾱ→1.0 (5ce7c93, f1298a4),
float2 staging of bond-kernel positions (7bba7ca) — the quantum pump of the int16 grid is
KILLED (mechanism: a piecewise-constant force field is non-conservative for bonded
DOF; dissection tools/bond_pump_necropsy.py; anti-pump tripwire in
bondstorage-B). After this, the NVE drift of bond worlds at 98–99% = the X1/X2 leak
(β-twins: β 0.5→0.001 suppresses the ladder ×62–164). The honest floor (integrator +
lists) = 2.5–68 %kick/360k.

## 2. Diagnosis of the leak (confirmed, no need to change it — check against it)

**Location**: `Sim/physics/energy/exchange_phase.cuh`, sync frame (~lines
183–216). The correction of the radial velocity to the integer time
v_n += (dt/2)·(Δa)·n̂ takes accelerations from the D2 accumulators, which are "stale by
one substep — an O(dt²) residual" (the author's comment): the accumulators carry
a(x(t−dt)) from the last narrow-phase iteration of the previous update, positions have since
advanced by one drift. THE BOOKING IS FLAWLESS and need not be touched: buffer
deltas are integer, the kinetics gets exactly −(d_my+d_n)·quantum,
v_n_new is restored so that ½μ(v_n_new²−v_n²) = dk_exact identically.
The leak = the discrepancy between the booked ΔKE and the actual full-step one
caused by the reconstruction error of v_n.

**Three signatures (all measured, bonddrift)**:
1. The healing power of the sync frame degrades with stiffness: sync ON/OFF = ×12.0
   on eb2000_cold (411 vs 4928 %/360k) and only ×1.28 on eb16700_cold (4166
   vs 5314) — residual/raw ~ ω·dt ✓ staleness.
2. β-decomposition of the residual on eb16700_cold: **B·β + C·β²**, B ≈ 2900,
   C ≈ 10600 (%kick/360k). The curve: β 0.001/0.01/0.05/0.10/0.25/0.50 →
   67.6/180/269/478/1454/4166. At the production β=0.5 the quadratic term is already ~65% (correlation
   of consecutive transactions).
3. The linear term ∝ budget^1.0 = (ω·dt)²; the relative drift is T-independent
   (cold≈hot) — everything is consistent with μ·δv_stale·Δv_β per transaction.

The raw mixed-time term (sync OFF) HEATS on bond lattices; on the
LJ liquid betascan it COOLED (−202%/hour) — the sign of the correlation is
system-dependent, which is expected (archive E3–E5).

## 3. Fix candidates (in order of bets; X stays in Stage)

**(а) ONE-LINER — anchor backward, to t−dt.** Observation: the stored
accumulators a(x(t−dt)) correspond EXACTLY to time t−dt, and the stored
velocities to time t−dt/2. Hence v(t−dt) = v(t−dt/2) − (dt/2)·a(t−dt) —
an EXACT reconstruction of the previous integer velocity from the available data
(versus the inexact v(t) = v(t−dt/2) + (dt/2)·a_stale). The fix is the sign in
`v_n += (0.5f·dt)·(Δa·n̂)` to minus. The transaction then relaxes the
kinetics of the previous step (a lag of dt is harmless), the axis n̂ from x(t) is slightly
newer than the velocity (axis error = slow rotation of the pair, second order).
Prediction: the linear term B dies or drops by an order of magnitude.
The FIRST experiment of the new session: flip the sign → rerun bonddrift →
look at eb2000_cold/eb16700_cold and the sync-OFF legs. WATCH the
consistency: the impulse is applied to the stored v(t−dt/2) as a frame-independent delta —
this remains correct; the cap v_cap is checked on v_n(t−dt) — acceptable.
If it works — also check betascan (the soft world must not flinch).

**(б) An extra force pass in Stage before X**: Zero→Accumulate (without
Consume) before X1 gives honest a(t). Cost ~+10% of narrow-phase work. Questions:
not to break the force-hand/field ledger (their contributions to the accumulators are booked),
determinism OK (int sums). A fallback, if (а) does not finish it off.

**(в) β-throttle of stiff pairs**: β_pair = β/(1+γ·(ω_pair·dt)²), ω_pair²
= k_pair·inv_mu, k_pair = 2ᾱ²ε_B/σ² is assembled from LJBondScalars directly in
X1. A mitigation (treats the symptom), physically justified as a slow
phonon-buffer coupling of stiff materials. Compatible with (а).

**(г) Production β 0.25**: cuts C·β² ×4 and B·β ×2 (~×3 cleaner) at the cost of ×2
slower thermalization (τ(β) is calibrated, E3-C). A gameplay decision without
code — if it is needed fast.

**(д) Do NOT do**: moving X into the narrow-phase loop (owner's ban); editing the
booking (it is exact); bringing back the sign rule (archive E3–E5: it was a pump
+8.7%/hour).

## 4. Tools (all live, command SimTests.exe from x64/Release)

- **bonddrift [updates=2500]** — 47 legs, per-leg knobs in the Leg structure:
  eps_b, mass_scale, v0 (0 = floor), sigma, abar, beta, cols/rows (2×1=pair,
  3×1=minimal swinging, 16×16=one domain, 24×24=standard), sync
  (SimAPI_DebugSetExchangeSyncFrame per-leg). The column %kick/360k = a conditional
  hour (360000 updates). Raw meters: test_out/bd_<leg>_meter.txt.
- **betascan 4000** — the soft LJ-world reference (ε_M=40, no bonds), production points
  β=0.25/0.5/1.0 → +0.20/+0.47/+1.06 %/hour (reproduced 2026-08-04).
- **tools/bond_pump_necropsy.py** — offline float64 model of 3×1/3×3 (a template
  for quick hypothesis checks without a GPU).
- Gate set: smoke 24/24 (incl. the anti-pump tripwire bondstorage-B),
  goldens d0_star/mech_tunnel/react_energy (plain — bit-exact, do NOT touch),
  NVE closures bondformation/energymeter/fissioncal.

## 5. Anchor numbers for cross-checking (pure physics, 2500 upd, %kick/360k)

The ᾱ=6 cold ladder: 480→130, 2000→411, 4186→831, 10000→2119, 16700→4166
(hot: 154/462/913/2112/3911 — cold≈hot). Budget diagonal 0.00271:
ᾱ 6/2.5/1.5/1.0 → 411/973/2259/4828 (the tax ≈ linear in F_max — the path is
indifferent at ᾱ≥2.5). β→0 floor: 2.5 (eb2000) / 67.6 (eb16700).
v0 floors (residual ulp pump): 0.0018/0.141/0.46 u/upd. The goal of the fix:
kicked cold → to the β→0 floor (~68 on eb16700).

## 6. Gates of the fix package

bonddrift (goal above) + betascan (production points ±noise) + smoke 24/24 + goldens
bit-exact + NVE closures; when the SHAPE of the exchange changes — re-take the
calibrations τ/K_T/K_P (E3-C/fissioncal) and the goldens by the regeneration rule
(explanation in the commit). A bitwise change of any sync-frame edit breaks
bond trajectories — check the bondformation/bondlatch anchors.

## 6a. RESULT: candidate (а) FALSIFIED (2026-08-04)

The sign flip (`v_n -=`, anchor backward to t−dt) was run through bonddrift 2500:
the leak became ~3 TIMES WORSE THAN with sync OFF (%kick/360k):
eb2000_cold 411→13094 (OFF 4928), eb16700_cold 4166→17725 (OFF 5314);
the bc curve β=0.01/0.05/0.10/0.25 → 712/623/1105/4487 (was
180/269/478/1454). The sync-OFF legs matched the baseline bit for bit — the stand
is sound, exactly the sync-ON legs changed. The edit was REVERTED (production `+=`
restored; a tombstone comment is left in the sync frame).

**Interpretation**: the harm grows with the LAG |t_velocity − t_axis|, not with
the inexactness of the reconstruction: backward-exact (lag dt) ≈ ×3.3 worse than OFF (lag
dt/2), forward-with-stale-a (residual O(dt²)) — the best of the three. The ratio
~(dt/(dt/2))² ≈ 4 is consistent with a quadratic dependence on the lag.
This STRENGTHENS the motive for candidate (б): a fresh Accumulate in Stage gives
honest a(t) → the forward reconstruction becomes exact (zero lag AND
zero staleness) — predictably suppresses the residual on stiff lattices too,
where a(t−dt) is decorrelated (ω·dt ≳ 1, healing power ×1.28).
The questions of (б) are as before: double booking of the force hand/fields, +10% cost.

## 6b. RESULT: candidate (е) "half-step anchor" FALSIFIED (2026-08-05)

The idea (е): the half-step velocity is exact anyway — move not it, but the AXIS:
x(t−dt/2) = x(t) − (dt/2)·v(t−dt/2) (the drift is linear — the exact midpoint
of the segment), cut the sync block with accumulators out. A bonddrift 2500 run:
(е) ≡ sync OFF up to noise — eb2000_cold 4931 (OFF 4928, production 411),
eb16700_cold 5316 (OFF 5314, production 4166); eb480_cold −3193 (cools,
like the raw mixed term on the soft one). The so-legs are bit for bit with the baseline ✓.
The edit was REVERTED (the production scheme restored).

**Interpretation**: the axis rotates by only O(dt²) per substep — the OFF mode
IS ALREADY a half-step frame up to a negligible rotation of n̂.
"Consistency of the moment" alone cures nothing. The healing power
of the production sync lies in sampling the radial KINETICS at the integer moment:
the half-step K_n = ½μv_n²(t−dt/2) is shifted by O((ω·dt)²) relative to the
integer one, the β-relaxation on the shifted K_n drives a stationary current
buffer↔kinetics — this is the linear term B·β.

**Summary ladder of the three experiments** (eb16700_cold, %kick/360k):
v at t−dt (flip, §6a) = 17725 ≫ v at t−dt/2 (OFF ≡ (е)) = ~5315 >
v≈t via stale-a (production) = 4166; on the soft eb2000 production = 411 (a is almost
fresh → ×12). The only way to kill B on this axis — an honest v(t)
with FRESH a(t) = candidate (б) (an extra Zero→Accumulate in Stage before X;
questions as before: double booking of the force hand/fields, +10% cost).
Mitigations (в)/(г) remain as orthogonal ones.

## 6c. FIX: candidate (ж) — narrow-phase loop rotation (2026-08-05)

The owner's idea: the loop `[Zero→Accumulate→Couple→Consume]×10` is rotated into
`[Couple→Consume→Zero→Accumulate]×10` (LOOP_GROUPS in
world_simulation_manager.cu) — the update ends with a force pass over the
final x(t), the boundary accumulators = the EXACT a(x(t)), the sync frame X1/X2
becomes exact FOR FREE (the same work, no double booking — unlike (б)). The
sequence of physical operations does not change — the cut of the update is shifted. The plan and analyses: docs/loop_rotation_plan.md
(accumulator persistence confirmed from the code; GUARD computed for 10 drifts,
owner's confirmation; priming is not needed — the a=0 convention + intro-λ;
Couple executes every iteration, no relocation needed; the tunnel weigh
excludes payloads — the mix/raw at the boundary is invisible).

**RESULT (2026-08-05): THE LEAK IS KILLED, THE HUNT IS CLOSED.** bonddrift:
eb2000_cold 411→8.3, eb16700_cold 4166→54.9 %kick/360k (at the β→0 floor),
hot ladder ≤23, ctrl_m1 32619→61, the β-curve is FLAT (both B and C·β²
are dead); diag16k 51417→1111 — a second-order residual at extreme
stiffness. betascan: production points +0.086/+0.133/+0.041 %/hour (cleaner than the baseline).
The v0/x0/d1 floors also got cleaner (exact sync there too). All other gates
green (smoke 24/24, goldens regenerated, saveloadeq bit-exact,
NVE bars within the limits). Details: docs/loop_rotation_plan.md.

## 7. Other open tails (outside this task)

ncu performance of the bond kernel (float2 = +12.3 KB shared, 2 blocks/SM instead of 3);
the stretch-rupture stand (ridge zone ᾱ<2.5, the ridge-strength estimate
~×6.5 per drift — not verified); step 2-full (the liq channel of destruction of displaced
bonds — mandatory before production passports ᾱ<2.5); the Editor run; pushing
the 15 commits.
