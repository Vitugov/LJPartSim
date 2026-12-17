# ICE Materials — Experiment Brief (one task)

*Hand-off for the executor session that picks the bond parameters of the two ICE
structural materials. Written 2026-10-27 by the producer session; the owner
launches it and comes back to the result.*

---

## 0. Scope — read this twice

The ONLY goal: an ICE that completes **100 revolutions** without breaking,
seizing or self-heating, so the owner can record a video. We are NOT calibrating
"steel", NOT designing materials that live in the game forever, NOT caring
whether the material melts. Every measurement below exists to answer one
question: **which (ᾱ, ε_B) for the piston and housing materials keeps the ICE
alive for 100 revolutions?** Anything beyond that is out of scope.

## 1. What is already decided (do not reopen)

- **Geometry rule 8:9, variant A** (σ quantization accounted for): piston atom
  `S` σ = **4.450902** (σ/2 int8 code 122), housing atom `P` σ = **3.958227**
  (code 57). Pistons of 5 / 13 / 21 / 29 columns sit in bores of 6 / 15 / 24 / 33
  free housing columns with a cold clearance of 0.094 / 0.103 / 0.111 / 0.119 Å
  per side (pitches: a = 2^(1/6)·σ; columns across the stroke at a·√3/2).
  Write the decoded σ values verbatim.
- **Both materials get the SAME ᾱ and the SAME ε_B** (equal thermal expansion at
  equal temperature). Masses stay: `S` = 12, `P` = 48.
- The validator's stiffness budget (`PAIR_STIFFNESS_BUDGET`, (2ᾱ²·ε_B +
  57·ε_M)·dt²/(μ·σ_AB²) ≤ 0.04, all bondable pairs) stays as it is; every
  candidate below passes it. No engine (Sim.dll) changes in this task.

## 2. The doubt to settle

The producer argued for ᾱ ≥ 2.5: below that the taper on [2.1σ, 2.5σ] still
meets ~61% of the well depth at ᾱ = 1 (ridge up to ~4×F_max), so rupture is shaped
by the smoothstep, not by Morse; and pre-2026-08-05 data claimed more drift at
low ᾱ for equal budget (data taken BEFORE the wall fix `0242361`, possibly
obsolete; post-fix legs zf128k…zf2m at ᾱ = 1, m = 12 sat on the floor). The owner
sees no problem with ᾱ = 1. **Measure; do not argue.**

## 3. Candidates

Same (ᾱ, ε_B) for both atoms. Budgets are for the piston pair S–S (the binding
one; S–P and P–P are lower):

| id | ᾱ | ε_B | budget S–S | S–P | P–P | ε_B·ᾱ (∝ F_max) |
|---|---|---|---|---|---|---|
| base | 6 / 6 | 8 000 (S) / 16 000 (P) | 0.0049 | — | 0.0031 | 48 000 |
| a1-lo | 1 | 1 100 000 | ≈0.019 | ≈0.013 | ≈0.006 | 1.1 M |
| a1-hi | 1 | 2 000 000 | ≈0.034 | ≈0.024 | ≈0.011 | 2.0 M |
| a25-lo | 2.5 | 190 000 | 0.020 | 0.014 | 0.006 | 475 000 |
| a25-hi | 2.5 | 330 000 | ≈0.035 | ≈0.024 | ≈0.011 | 825 000 |

(`base` = today's materials, the reference. Recompute the budgets with the
validator itself — `SimTests catalog validate` or equivalent — before running.)

## 4. Experiments

**E1 — self-heating / drift (the main one).** Bonded slabs of each material at
the engine masses and σ (piston material and housing material separately, e.g.
the `bonddrift` 24×24 body or a 13×4 piston slab), production β = 0.5, cold
(tiny kick) and hot (kick giving the body temperature of a running engine — take
the order of magnitude from E4's base run or from the stand passport), 3 seeds.
Run length ≥ **the equivalent of 100 revolutions** (≈10⁴ steps per revolution per
`docs/ice_engine_worklog.md` timing; convert to updates). Report the drift in the
bonddrift units (%kick/360k) AND as "temperature rise of the part over 100
revolutions". Reuse `SimTests/scenarios/bonddrift_test.cu` legs where they fit.

**E2 — thermal expansion.** For each candidate: a free slab per material,
thermostat zone at a temperature ladder (cold → a few points → up to the order of
the burnt-gas temperature; zone targets are SPEEDS, `v = 2·√(T/m)` per CLAUDE.md
"two temperature scales"), equilibrate, mean lattice pitch along both axes.
Report strain(T) per material, the piston–housing difference at equal T, and the
clearance it eats for pistons 13 and 29 — both at equal temperatures AND with the
piston hotter than the housing by the ΔT seen in E4.

**E3 — integrated check.** Rebuild the `engine piston` stand (or a minimal one)
on the 8:9 geometry: piston 13 columns in bore 15, the decided σ values. Run the
candidates that survive E1–E2 plus `base`: cold stroke (motor-driven), then
stroke with hot gas. Gates: no seizing (the piston keeps moving at the commanded
rate), blow-by ≈ 0, no bond ruptures, part temperatures, clearance over time.

**E4 — optional, last, only if time remains.** Rupture under tension for
`a1-hi` vs `a25-hi`: the measured breaking force and elongation vs the Morse
passport (F_max = ε_B·ᾱ/2σ, ln2/ᾱ). Purpose: show whether the ridge at ᾱ = 1
does anything bad for an ICE (e.g. parts stretching far before breaking under a
combustion shock). Not a material calibration.

## 5. Deliverable

`docs/ice_materials_report.md`:
1. One table: candidate × {E1 drift, E1 ΔT over 100 rev, E2 strain at operating
   T, clearance eaten (13 / 29), E3 seize / blow-by / ruptures}.
2. **The recommendation** for the ICE (ᾱ, ε_B), with the catalog snippet for
   atoms `S` and `P` (σ, mass, bond block) — the owner applies it.
3. Raw arrays persisted (csv or npz under `test_out/ice_materials/`) and one plot
   per experiment (the owner's rule: full tables and plots, not three numbers).

## 6. Rules

- Questions first: before any work, ask the owner every question that changes
  the scope or the method, in one message; then work to the end without asking.
  Stuck → several honest attempts, then skip or work around, and record it.
- Stand discipline (owner rule): a stand is an instrument and is checked BEFORE
  the experiment — t0 frame, a reference run without load, body unloaded,
  lattice registration. An anomaly is first a stand defect.
- Progress file `docs/ice_materials_progress.md` after every experiment
  (compactions are automatic and normal; after one, re-read this brief and the
  progress file — never resume from memory). Findings go to the report as they
  appear.
- Build: VS2022 MSBuild on the `.sln`, incremental; touch the instantiating
  `.cu` after any `.cuh` edit (CLAUDE.md). One build or GPU job at a time.
  Never kill processes you did not start.
- SimTests only; no Sim.dll changes; no edits to the ParticleCraft client or its
  catalog (the owner applies the recommendation). Commit per experiment, plain
  messages, no attribution trailers, no push.
