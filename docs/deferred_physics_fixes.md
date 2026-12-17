# Deferred behavioral physics fixes

> ## ⚠️ DO NOT DELETE UNTIL FIXED
> Owner decision 2026-07-03: both issues below are real, analyzed, and
> **deliberately left unfixed**. This document is the single source of truth
> for the analysis, the approved fix shapes, and the conditions that should
> reopen the work. Keep it until BOTH sections are resolved and verified.

Related plan items: `docs/refactoring_plan.md` Block 7 (7a step 2, 7c).
Telemetry for §1 is LIVE in production code and must stay (commit `a1bf0ab`).

---

## 1. L6 — frozen-skin diagonal hole (silent molecule loss at concave corners)

### Mechanism
- Molecule transfer is **receiver-driven**: `TransferMoleculesOperation`
  (`4_transfer_molecules_operation.cuh`) iterates receivers and PULLS each
  neighbor's outgoing batch. A leaving batch aimed at a direction with **no
  receiver domain** is pulled by nobody; the subsequent chunk sort compacts
  the leaving molecules out of the sender → **silent world-content loss**.
- The frozen skin (`LeapfrogIntegrationOperation::is_frozen`,
  `1_molecules_integration_operation.cuh`) freezes only the **cardinal**
  bands: W/E/S/N from `hn[3]/hn[5]/hn[1]/hn[7]`. Directions are the 3×3 grid
  0..8, SELF=4; diagonals are 0=SW, 2=SE, 6=NW, 8=NE.

### Where it can and cannot happen (measured 2026-07-03)
- **Convex corners are already safe**: at an outer corner both cardinal skin
  bands are frozen and they overlap in the corner chunks; a molecule cannot
  cross the ≥(R_mol+cutoff)-wide frozen band in one drift step.
  Measured: **0 hits** of the telemetry marker across the full smoke set AND
  a 120 s max-density diagonal-flow corner stress (`SimTests.exe corner 30 120`).
- **The hole is concave corners only**: an L-shaped active set (union of the
  camera rect and constant-active zones). There all four cardinals are
  present → `skin == 0`, molecules fully live — while a **diagonal** neighbor
  is missing. A molecule drifting across the inner corner exits diagonally
  and is lost.

### Telemetry (LIVE — keep)
`MOL_LEAVE_NO_RECEIVER = 76` (`gpu_log_entry.h`), pushed by
`BuildTransferDataOperation` thread 0 (`3_build_transfer_data_operation.cuh`):
`a = domain_idx, b = direction (0..8), c = lost molecule count,
d = has_neighbor bitmask (bit per direction)`.
Every occurrence in `simulation.log` = a real batch of molecules destroyed.

### Approved fix shape (deferred)
Extend the skin mask and `is_frozen` — **one kernel affected**
(`LeapfrogIntegrationOperation`; note: it runs inside the narrow loop,
×NARROW_PHASE_ITERATIONS per update — NOT a cold kernel):

```cpp
// mask build (thread 0, same single uint32; hn[] is already loaded):
        | (!hn[0] << 4)   // SW      | (!hn[2] << 5)   // SE
        | (!hn[6] << 6)   // NW      | (!hn[8] << 7)   // NE

// is_frozen additions (corner pockets FROZEN_SKIN_CHUNKS × FROZEN_SKIN_CHUNKS):
    || ((skin & SKIN_SW) && cx <= SKIN_LO   && cy <= SKIN_LO)
    || ((skin & SKIN_SE) && cx >= SKIN_HI_X && cy <= SKIN_LO)
    || ((skin & SKIN_NW) && cx <= SKIN_LO   && cy >= SKIN_HI_Y)
    || ((skin & SKIN_NE) && cx >= SKIN_HI_X && cy >= SKIN_HI_Y);
```

Cost: shared memory unchanged (same one uint32), data flow unchanged
(`hn` already read), +4 predicates per molecule per integration in a
warm kernel; interior domains keep `skin == 0` → warp-uniform branch.
Side effect: slightly larger frozen pocket at concave corners
(owner: acceptable).

### Reopen when
- `MOL_LEAVE_NO_RECEIVER` shows up in `simulation.log` during real use
  (Unity worlds using constant-active zones / concave active sets), or
- content gameplay starts depending on strict no-loss (closed-world energy
  bookkeeping), or
- 7b (content edits vs frozen skin) is picked up — same subsystem, shares
  the `frozen_skin.cuh` extraction prereq (plan item 5l).

---

## 2. L8 — angular-velocity dead-band (slow spinners freeze forever)

### Mechanism
`AngleU16::rotate_by_velocity(omega, dt)` (`angleU16.h`):
`delta_steps = round(omega * dt * STEPS_PER_RADIAN)` each tick, remainder
discarded. θ is uint16 (65536 steps/rev → step = 2π/65536 ≈ 9.59e-5 rad;
STEPS_PER_RADIAN ≈ 10430).

Dead band: `|omega| < 0.5 / (TIME_STEP * STEPS_PER_RADIAN)`
= 0.5 / (0.001 × 10430) ≈ **0.048 rad/s** — such molecules NEVER rotate.
This is a systematic bias (torque below the band is permanently swallowed),
not noise. Discovered relevance grows with the temperature-calibration work
(small thermal ω becomes physically meaningful).

### Options analyzed (2026-07-03)

Baseline: the molecules-integration kernel moves ~34 B read + ~32 B write
per live molecule per integration; orientation is NOT staged in shared
memory anywhere (all consumers read it straight from global).

| | A. residual byte | B. float θ | C. stochastic rounding |
|---|---|---|---|
| Shared memory | unchanged | unchanged | unchanged |
| Integrator traffic | +2 B/mol/step (read+write residual) ≈ +3% of this kernel | +4 B/mol/step | **0** |
| Prep kernels ×3 (Histograms/Scatter/UpdateLJPositions) | 0 | +2 B per orientation read | 0 |
| **Fused LJ kernel** (67% wall-clock, at measured floor) | 0 | **+2 B per orientation read in the torque path** — forbidden territory | 0 |
| ALU | ~0 | float `cos_sin` costlier than quantized | ~10 int ops (hash+threshold) per mol per integration |
| Layout / saves | +1 SoA array → transfer copies, spawn, fillers (~5-6 files); save break (spp version bump) | worse (all orientation readers); save break | **no changes anywhere** |
| Physics | exact accumulation, deterministic | ideal (dead band gone entirely) | unbiased mean; random walk ~1 step (9.6e-5 rad) w.p. frac/tick — far below thermal; ω=0 → exactly 0 (no rest jitter); deterministic via hash(tick, domain_idx, mol_idx) |

**B is REJECTED outright**: it inflates the global read in the fused LJ
kernel, which is at its measured floor (`project_lj_interaction_floor`) and
under a standing "do not touch" verdict.

**Variant D — fp16 θ (proposed and analyzed 2026-07-03, REJECTED).** Same
2 bytes as uint16, but strictly worse for an angle:
1. The dead band does not go away — it becomes θ-dependent and up to ~20×
   WORSE: the freeze threshold is half a storage ulp, and fp16's ulp grows
   with magnitude. Near θ≈0 it is tiny, but near θ≈±π (magnitude 2..4) the
   ulp is 2⁻⁹ ≈ 1.95e-3 rad → dead band ≈ **0.98 rad/s** (vs today's
   uniform 0.048). A slow spinner rotates away from 0 and stalls as it
   approaches ±π — the classic small-into-large float accumulation problem.
2. Non-uniform resolution → anisotropic force noise: LJ site position error
   ≈ R_mol·Δθ ≈ 6e-3 units near ±π, several × the lj_pos_t quantum, and it
   depends on which way the molecule happens to point.
3. uint16 wraps 2π→0 for free via integer overflow; float θ needs explicit
   ±π normalization per update.
uint16 IS the information-optimal 2-byte angle encoding (uniform grid +
free wrap); fp16 wastes precision near zero and pays for it at large |θ| —
the same reason positions are fixed-point, not half.

Between A and C, the analysis favored **C** on the owner's criteria
(data flow, kernel time); **A** is the physically exact canonical fix and
becomes cheap to schedule whenever a save-format break is already planned
(e.g., a molecule-layout change or the DomainStore migration).

### Reopen when
- slow rotation visibly freezes (spinners stall at |ω| < ~0.05 rad/s), or
- temperature calibration (`project_temperature_calibration`) makes
  sub-band thermal angular velocities matter, or
- a save-format break is scheduled anyway → implement **A** (residual byte)
  as the rider: exact fix, and the layout/save cost is already being paid.

### Verification requirements when implemented (either option)
Own commit; full smoke set; self-variance (integrator touched → NOT
bit-exact for C by design — compare against a fixed-seed reference instead);
physics sanity run ≥1 min (`stress`/`corner`); ptxas: no new spills; fused
kernel untouched by construction (verify 40 regs).

---

## 3. Content-edit authoring gaps (spawn receipts, index width, skin margin, sweep cost)

Found 2026-07-28 while building the ICE stapler (`docs/ice_engine_worklog.md`
Э2.4), by a dedicated investigation task. All four are REAL and deliberately
left unfixed for now (owner decision 2026-07-28: "mark as work for the
future"). Item 3.2 is the only one that corrupts data; the rest cost time,
not correctness.

### 3.1 Owner-side spawn refusals are invisible to the caller

`Sim::spawn_molecules` (`Sim/orchestration/api/Sim.cu:471-486`) can only
validate synchronously what it owns — molecule type and the bond list. The
ACTIVE SET lives on the owner thread, so every refusal that depends on it
happens AFTER the API returned `SPAWN_OK`:
- frozen-skin / out-of-bounds rejection (`domain_content_editor.cu:102-135`);
- the S2 atomicity rule — one rejected molecule cancels a whole bonded batch
  (`domain_content_editor.cu:156-161`);
- the capacity pre-flight (`domain_content_editor.cu:291-307`).

The log records it (`simulation.log`), the caller does not. Cost measured:
an afternoon of debugging a vessel that had never spawned while the scene
reported it accepted — the geometry looked like "bonded batches wider than a
domain lose their bonds", which is not a thing.

**Fix shape**: the asynchronous receipt (ticket) already sketched in
`project_spawn_status_receipt` — one mechanism covering all three paths, not
three special cases. Until then, `domain_content_editor.cu` names the first
offender and the reason in the log (added by the same task).

**Reopen when**: a client (Unity editor, the engine stapler) needs to react
to a failed spawn programmatically rather than by reading a dump.

### 3.2 Explicit bond lists silently corrupt above 65535 molecules ⚠

`SPAWN_AUTO_BOND_BATCH_LIMIT` (4096) caps only the AUTO-bond path. An
explicit `SpawnBondRequest` list rides `count` up to
`SpawnBuffer::CAPACITY = 100000`, and `domain_content_editor.cu:213-222`
stores the molecule index into `SpawnBondRecord.v` as `uint16_t` → wraps
past 65535 and writes bond rows against the WRONG molecule. No diagnostic.

**Fix shape**: either cap `count` for bonded batches at 65535 with a loud
whole-call reject (cheap, matches the S2 "atomic + loud" contract), or widen
`v`. The cap is the smaller change and no real part needs 65k molecules in
one batch.

**Reopen when**: any authoring path can produce a bonded batch above ~65k —
prefab import, generated bodies, or a client-side fill tool.

### 3.3 The spawn rectangle is smaller than the active set, and nowhere says so

Every OPEN edge of the active zone pins its outer `FROZEN_SKIN_CHUNKS` = 3
chunks = **37.5 A**, where content edits are refused. A 3x3 active zone
therefore offers 150x150 A of authorable area out of 225x225. Neither
`sim_api.h` (SpawnMolecules / RemoveMolecules / AddBondZone) nor
`solid_authoring_design.md` mentions this margin.

**Fix shape**: documentation only — a sentence in the API contract plus a
note in the solid-authoring design. Optionally a query
(`SimAPI_GetAuthorableRect`) so a client can place bodies without knowing
the constant.

**Reopen when**: writing the Unity-side authoring tools (they will hit it
first), or when the ICE assembly starts placing parts programmatically.

### 3.4 Auto-bond sweep is O(count^2 * sites^2) on the caller's thread

`Sim.cu:404-417` derives the bond list by sweeping every site pair of the
batch. At the 4096 cap: 8.4 M pairs for single-site molecules (tolerable),
302 M for 6-site ones — seconds of blocking work on the API thread.

**Fix shape**: bucket the sweep by a coarse grid (the formation window is
~1.4 sigma, so a cell sweep is O(count * neighbours)), or move it off the
API thread behind the receipt of 3.1.

**Reopen when**: a scene spawns multi-site bonded batches at interactive
rates, or the stapler starts building bodies of thousands of molecules.
