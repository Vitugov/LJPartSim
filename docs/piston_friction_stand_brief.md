# Piston Friction / Seizing Stand — Brief (one task)

*Hand-off for the executor session that measures sliding friction of a long
piston in a narrow channel for three pitch ratios. Written 2026-11-02 by the
producer session; the owner launches it and comes back to the result.*

---

## 0. Scope — read this twice

One question: **which piston-to-housing pitch ratio can be used for NARROW
channels (piston 3–5 columns) and LONG pistons without seizing under side
thrust?** The candidates are 8:9 (today's rule), 2:3 (the narrow-channel
candidate) and 1:1 (the owner's question; expected worst). The answer decides
the geometry rule before the owner rebuilds parts. NOT in scope: bond parameter
choice (`ice_materials_experiment_brief.md`), thermal expansion, a full ICE.

## 1. Background (the producer's numbers — verify, do not trust)

Geometry convention (`docs/ice_engine_worklog.md`): hex lattices with
close-packed rows ALONG the stroke; row pitch a = 2^(1/6)·σ; columns across the
stroke at a·√3/2; the piston–wall gap is a full r_min = (a_P + a_H)/2. Cold
clearance per side for N piston columns in a bore of M−1 free housing columns:
`G = (M·s·a_H − (N−1)·s·a_P)/2 − r_min`, s = √3/2. σ is quantized (σ/2 int8,
`sigma_half_t`, step ≈ 0.00758 in σ) — use DECODED σ everywhere.

Piston atom in every leg: `S89`, σ 4.450902 (code 122), mass 12, ᾱ 2.5,
ε_B 128 000 (already in `Sim/substances.json`). Housing atoms (mass 48, ᾱ 2.5,
ε_B 500 000, ε 40):

| ratio | housing σ (code) | good fits (N / bore → G, Å) | wall corrugation seen by a piston row |
|---|---|---|---|
| 8:9 | 3.958227 (57) = `P89` | 5/6 → +0.094 · 13/15 → +0.102 (3/4 → +0.573, loose) | ~0.007 Å, 9 phases (cancels) |
| 2:3 | 2.965300 (−74) | 3/5 → +0.159 · 5/8 → +0.16 · 7/11 → +0.15 | ~0.08 Å, 2 phases (partial) |
| 1:1 | 4.450902 (122) | none: always +1.494 or −0.67 | ~0.59 Å, 1 phase (coherent) |

The hypothesis to test: under WCA (cold bodies) the force is zero while the
clearance is positive, so friction exists only under side thrust; then the
barrier to sliding sums over the piston's rows COHERENTLY for 1:1 (∝ length →
seizing of long pistons), partially for 2:3, and cancels for 8:9.
**Measure; do not argue.** If the hypothesis is wrong, say so.

The 2:3 and 1:1 housing atoms are NEW and live ONLY in the stand's own catalog
(built in code, as `engine_test.cu` does). Do NOT edit `Sim/substances.json`;
the owner applies the result. Check every stand catalog with the validator
(`catalog validate` or `SimAPI_ValidateSubstances`) before running.

## 2. The stand

A vertical channel (stroke along Y) cut in a nailed housing slab; a bonded
piston of N columns × L rows inside; a mech body with its payload inside the
piston drives it along Y with `SimAPI_SetMechDrive(id, dof=Y, target, gain)`
(`F = gain·(target − v)` — the drive IS the dynamometer: the steady-state force
it delivers is the friction). Side thrust = scene gravity across the stroke
(`SimAPI_SetGravity(gx, 0)`); the housing is nailed, so only the piston is
pressed against one wall. Normal force N_side = M_piston·gx (state the units).

Reuse what exists: `engine_test.cu` (housing/bore builders, `measure_piston`,
nailing, zone activation, the stand's own catalog), `gears_measure.cuh` /
`gears dyno` (drive-based force/torque passports, ramp handling), the mech
payload pattern of the ICE assembly (a pin cell inside a moving body). New
command `SimTests.exe friction …` in its own scenario file; NOT in smoke.

Legs (one stand catalog per ratio):
- **Ratio** × width: 8:9 N5/bore6, 2:3 N3/bore5 and N5/bore8, 1:1 N5/bore6 (+1.494,
  loose — under side thrust only one wall touches, so the large clearance does
  not invalidate the comparison; note it in the report).
- **Length ladder** L = 4, 12, 32 rows (the law F(L) is THE result: ∝ L =
  coherent, flat or ∝ √L = cancelling). Channel length = L + travel; travel ≥ 10
  housing rows. If 32 rows do not fit the 4×4 zone's skin-free rectangle, use a
  larger zone, do not shorten.
- **Side thrust ladder**: gx = 0 (reference), then three decades up to ≥ 3× the
  ICE's side thrust. Estimate the ICE's side thrust from `ice_assembly.json`
  (crank radius / rod length → max rod angle) and the gas force recorded in
  `docs/ice_engine_worklog.md`; if no number can be found, cover the decades
  and say so.
- **Speed**: the ICE's mean piston speed (2·stroke·revolutions per time unit,
  from the worklog timing) and ¼ of it (slow sliding shows stick-slip best).
- **Registration phase**: 3 initial piston offsets along Y (0, ⅓, ⅔ of a_H) —
  for a coherent pair the friction depends on phase; this is the "seeds".
- Temperature: cold (tiny kick). One warm leg (the hottest ratio/length that
  did not seize, at a part temperature of a running engine; zone targets are
  SPEEDS, `v = 2·√(T/m)`) only if time remains.

Readouts per leg (time series persisted): piston Y and v_y, drive force,
piston lateral position (pressed against which wall), piston kinetic +
buffer temperature (friction heats it), bond ruptures, `w_mech` from the
energymeter (the drive work — cross-check: ∫F·v dt).

Per leg report: mean friction force F̄, friction coefficient F̄/N_side, force
ripple (std, max), stick-slip yes/no (velocity reversals or plateaus), seizing
yes/no, heating rate of the piston.

## 3. Gates and definitions

- **Stand check first** (owner rule — the stand is an instrument): t0 frame
  image; gx = 0 leg = the floor (friction must be ≈ 0 for every ratio — if not,
  the stand is wrong, not the physics); the piston pre-relaxed in the channel
  before the drive starts; lattice registration of piston vs housing verified
  against §1 (measured cold clearance per side matches G within 0.02 Å).
- **Seized** = mean v over the last 25% of the leg < 0.5·target, OR no net
  travel over one housing row pitch for ≥ 1000 updates while driven.
- **Drive gain**: below the API's stability ceiling; choose it so the
  steady-state sag under the expected friction is ≤ 10% of target, and report
  it. If a soft gain is needed to see stick-slip, run it as an extra leg.

## 4. Deliverable

`docs/piston_friction_report.md`:
1. Stand passport (catalogs with decoded σ and validator budgets, measured
   clearances, floor legs).
2. One table: ratio × N × L × gx × speed → F̄, F̄/N, ripple, stick-slip, seized,
   heating (phase-averaged; phase spread as a column).
3. Plots: F̄ vs L per ratio (log–log, at the ICE side thrust) — THE plot;
   F̄ vs gx; a force trace per ratio at L = 32.
4. **The recommendation**: which ratio for narrow channels / long pistons, with
   the length limit (if any) at the ICE side thrust ×3.
5. Raw arrays under `test_out/piston_friction/` (csv or npz), all of them —
   full tables and plots to the owner, not three numbers.

## 5. Rules

- Questions first: before any work, ask the owner every question that changes
  the scope or the method, in one message; then work to the end without asking.
  Stuck → several honest attempts, then skip or work around, and record it.
- An anomaly is first a stand defect (owner rule).
- Progress file `docs/piston_friction_progress.md` after every leg group
  (compactions are automatic and normal; after one, re-read this brief and the
  progress file — never resume from memory).
- Build: VS2022 MSBuild on the `.sln` (NOT VS18 / vswhere), incremental; touch
  the instantiating `.cu` after any `.cuh` edit (CLAUDE.md). One build or GPU
  job at a time. Never kill processes you did not start.
- SimTests only: no Sim.dll changes, no edits to `Sim/substances.json`, the
  ParticleCraft client or its catalog; existing tests stay untouched and green.
  New scenario files registered in `SimTests` project files. Commit per leg
  group, plain messages, no attribution trailers, no push.
