# Architecture-line handoff (2026-07-10)

Purpose: a quick way into the context for a new task that continues the
architecture work. Two main documents are handed over separately:
the **constitution** `docs/phase_contracts.md` (v2.3 — the state machine
with Prepared, caches, protocols, rules, glossary §0a) and the **spec of the
next package** `docs/phase_restructure_plan.md` (v3, AGREED with the owner
2026-07-14: core 4A + add-on 4B). This document is everything else: the map,
statuses, loose ends, process.

---

## 1. Roadmap and statuses

The original problem (2026-07-07): after a series of features (chemistry, fields, Coulomb, mech,
determinism) the code had grown implicit cross-feature contracts; the owner felt
a loss of control. The answer is four condensation packages:

| # | Package | Status | Spec / report |
|---|---|---|---|
| 1 | Tracked molecules (MolType 15+1 bit A, tracked_id + a table from scatter, RegistryRefresh instead of Rebind/PoseCapture/BuildProtected, tunnel into the head, DORMANT classification) | **DONE** | `tracked_molecules_design.md` |
| 2 | Collision pipeline v2 (chemistry on Verlet contacts, notes K0/K1/K2, decision in the head / commit in the tail E2′/E3, minus preparation phase #1b and the whole reaction spatial) | **DONE** (5 commits e2c103d..c0db32b) | `collision_pipeline_plan.md` |
| 3 | Energy buffers E0–E5 (deposit instead of R7, exchange X1/X2 in the head, buffer-inclusive gate, thermo-split instead of impact when gate on, fissioncal) | **DONE** (133d659, ae52717, b5ef473, 9af8ed3, 0500c21, 27b8fcd) | spec `energy_buffers_design.md`; full report `energy_e0_e5_worklog.md` |
| 4 | Phase restructuring: core **4A** (a ring of transitions Transition/groups with the Prepared state, begin/complete bracket + pause invariant, lifetimes of wiring/lookups/activity, PairList dictionary, carry-overs of thermostat/λ/tunnel) | **DONE** (2026-07-14, steps 0–9, final c648926; constitution v2.4 = code) | spec `phase_restructure_plan.md`; worklog `phase_restructure_4a_worklog.md` |
| 4B | Add-on: AccelAccum, permute gate, promotion of cap markers | **NOT STARTED** — waiting for three owner decisions (spec §4: friend list; composition of the permute legs vs Phase F; recount of caps) | `phase_restructure_plan.md` §4 |

## 2. Document map (what is authoritative, what is history)

**Authoritative (living):**
- `phase_contracts.md` — constitution v2.3 (v2.3 = the 4A canon: Prepared,
  snapshot at Prepared, ring without Head; the code is catching up — §4 with a banner).
  When it disagrees with the code — find out who is right.
- `spatial_system_reference.md` — spatial reference: domains, chunks,
  windows H0/H1/H2, the PairList family, the principle "windows for detection —
  references for work", the notes pattern, a checklist for new features, a visibility
  cheat sheet. Mandatory reading for any executor.
- `phase_restructure_plan.md` — spec of package 4 v3 (4A agreed and ready
  for the executor; 4B — after the core, with the parked questions).

**Package specs of completed work** (current as a reference for decisions;
the bit formats, invariants and "considered-and-rejected" items in them remain in force):
`tracked_molecules_design.md`, `collision_pipeline_plan.md`,
`energy_buffers_design.md` (+ the decision registry §10 — the most valuable part).

**Worklogs**: `energy_e0_e5_worklog.md` (consolidated, full),
`energy_e3_e5_worklog.md` (incorporated into the consolidated one, can be deleted).

**Superseded trap**: amendment §10 of `collision_pipeline_plan.md`
("exchange in the tail") is struck out — the final is in `energy_buffers_design.md`
§5.1/§10 (exchange in the HEAD, X1/X2). The note is in the plan itself.

## 3. Loose ends (who owes what)

**Owner:**
- Push: the commits of packages 2–4A in master are not pushed (4A ladder:
  63f8d2d…c648926 + the architectural doc commits).
- The go-ahead for package 4B (three parked questions — spec §4).
- Unity rebuild with the new SharedDefs (.sdef grew EnergySettings) —
  at the next Editor run.
- The fissioncal tolerance is ACCEPTED (×0.216/×1.218/×1.426; do not chase legacy —
  recorded in the worklog).

**Energy tail — CLOSED (check by the 4A executor, 2026-07-14): all
items had already been done by the energy executor BEFORE the reassignment —
the tail in this doc was out of date:**
- the contract comment at the IEEE grouping of the axis — IS in place in
  exchange_phase.cuh ("LOAD-BEARING GROUPING (phase contracts §6)" at
  the dr0/off expression itself + canonical templates in the kernel header;
  commit `68c6990`);
- the energyledger seam leg — EXISTS and runs (leg "E: seam
  bit-identity (X1 axis grouping)", commit `789369a`), and it is part of
  `energyledger smoke`, which is already in SMOKE_SET;
- the fissioncal acceptance mark — in the same `789369a`.
Checked before entering steps 6–7 of the ladder (the condition "the load-bearing line is
protected before the file starts being moved" is met).

## 4. Process developed on this line (to be observed)

- **The architect leads, the owner decides, executors are separate tasks.**
  Executors' questions come through the owner; answer them with a
  verdict and put the outcome into the relevant doc IMMEDIATELY (docs are the only
  synchronization channel between several threads; doc desync has already been caught twice).
- **Prove before machinery** (constitution §0.6): run a hypothetical race
  through the fixed invariants BEFORE building protective code.
  Paid for by incidents in both directions: underestimation (the arrival-order list
  of events — caught by the executor), overestimation (the phantom race of the E1 snapshot —
  caught by the architect; a real transfer hole in a counter-proposal — caught by the
  executor). Review symmetry works — keep it.
- **Gates**: a pure structure = bit-for-bit without regenerating goldens
  (a mismatch = a missed edge, STOP); deliberate semantics =
  regeneration with an explanatory commit. Kernel measurements — only ncu Duration
  ≥4 runs (the owner's rule).
- **A deviation from the letter of the plan — flag immediately**, with a justification
  (the model: the E3 decisions in the worklog).
- **Do not replace a strong contract with a weak one for the sake of microseconds** (the case of
  leave flags); writer-owns-init — only for persistent fields.
- The owner prefers explanations in human terms (without "argmin/hop"
  jargon); questions to the owner — in full, with context and a recommendation.

## 5. Triggers of the future (recorded "later", do NOT do in advance)

- **Typestate tokens**: trigger — the first new step phase after package 4
  (spec §8).
- **Chemistry on twins + thermal mech** (mirroring e_int
  by the synchronizer): trigger — a scene needs heat exchange via a mechanism
  (energy doc §8b).
- **Exchange every narrow step ×10**: triggers in the registry of the energy doc §10.
- **K-list of notes / gate-aware re-selection**: trigger — the counter
  "candidate went stale" shows noticeable losses.
- **Recalibration of K_T/K_P**: at the first ICE scene at its operating point
  (β, c); defaults are baked in at (0.5, 10).
- **λ/V-pump merge-at-distance** (~250–360 units/event) — the dominant
  heater of reaction scenes: take it into account when calibrating combustion
  catalogs (E3-D worklog).
- **Endo pool < 0 in the tail**: default fmax(0,POOL)+log; revisit (cancelling
  the event) — if the E3 ledger shows a leak (energy doc, open #5).
- **The "one-chunk scan" idea is DEAD** together with the scan (a grid artifact);
  do not resurrect it.
- The only physically sound claim for the future: the K1 fold ≈ 0.45
  of the force pass — an optimization reserve (project memory).

## 6. Practice

- Build/tests/smoke/goldens/determinism — rules in `.claude/CLAUDE.md`
  (critical: touch the instantiating `.cu` on any `.cuh` edit; VS2022
  MSBuild, not VS18). Smoke: `SimTests.exe smoke` from x64\Release.
- New files — vcxproj + filters (rule in `.claude/rules/`).
- Test scenarios: `SimTests/scenarios/`, energy — `energyledger`,
  `fissioncal` (manual/nightly, ~3 min, outside smoke).
