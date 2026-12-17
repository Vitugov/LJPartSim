# Tunnel / Axis / Pin — inter-layer mechanical objects (task)

Status: TASK for the executor. All decisions are agreed with the owner
(planning session 2026-07-07); do NOT revisit the architecture.
Prerequisite: the two-layer simulation (docs/twolayer_task.md) is IMPLEMENTED
(commits up to `f89c53e`: back run, layer-aware API, D7 layer bit, twolayer test).
This task is built ON TOP of it and introduces the FIRST channel of communication between layers.

---

## Operating mode: AUTONOMOUS (more important than everything else)

- **The question window is only at the start.** After reading the task the executor
  may ask the owner any questions. After the owner's command **"Go" («Поехали»)**
  the executor switches to autonomous mode: there is NO possibility to clarify or ask
  a question.
- **If it does not work per the task — revise it yourself.** If the real code does not
  fit decisions M1–M10, or an approach is not implementable, the executor is entitled to
  revise the requirements on their own — with mandatory recording in the report:
  what did not fit (files/lines), which options were considered, what was chosen and why.
- **Does not block — postpone.** If the unimplementable part does NOT affect
  subsequent steps — postpone it and do it at the end (mark it in the report as
  postponed, return to it after the main volume).
- **Live report** — see the section "Executor report": it is kept FROM THE START of the work and
  maintained up to date as work progresses, not written at the end.
- Micro-details (names, field order, private helpers) — decide yourself, note in the report.

## Goal

Three objects linking the front (layer 0) and back (layer 1) layers of a two-layer world:

1. **Tunnel (tunnel)** — a rectangular zone (≤ domain size, placed
   anywhere, ignores domain boundaries, covers ≤ 4 domains 2×2). Molecules in
   the zone probabilistically jump to the same (x,y) of the other layer, carrying away the full
   state. The probability depends on the acceleration modulus (see M6). Emergently
   equalizes the "pressure" between the layers like two connected volumes.
2. **Axis (axis)** — a molecule of a user-selected type (ring of 6–8 sites),
   present IN BOTH layers at once (a pair of twins in an identical pose).
   The centre is fixed at the installation point, it rotates under the total torque
   of BOTH layers.
3. **Pin (pin)** — the same, but with full degrees of freedom: moves and rotates
   under the total forces of both layers, migrates between domains.

Axis/pin are ordinary catalog molecules: LJ, pair Coulomb, fields, action reactions
work on them as designed. A chemical reaction of a twin = decay of the object (M5).

## Key decisions (M1..M10; a conflict with the reality of the code → independent
revision with justification in the report — see "Operating mode")

### M1. Interleaved narrow cycle of the two-layer drive

The current two-layer order `prep(f) → prep(b) → snapshot → complete(f) →
complete(b)` does not allow body coupling (a body needs the forces of both layers BEFORE
the integration of either). The new order ONLY for two_layers:

```
prep(front) → prep(back) → snapshot →
lj-prep(front) → lj-prep(back) → verlet(front) → verlet(back) →
narrow ×N {
    forces(front)  = UpdateLJPositions → LJInteraction → [ForceHand] → [FieldsApply]
    forces(back)   = same for back
    [AccelExchange]           # M2, gate: the body registry is non-empty
    [TunnelWeighAndPropose]   # M7 T1, ONLY on the last iteration, gate: tunnels
    integrate(front)          # molecules::IntegrationPhase
    integrate(back)
}
→ [TunnelCommit (T2)] →
trailing prep(front) { Cleaning → [ApplyRemovals(front)] → …transfer → sort → IW } →
trailing prep(back)  { Cleaning → [ApplyRemovals(back)]  → … } →
end_update (counters once per update — D2 semantics does not change)
```

- **The single-layer path is structurally NOT touched** (bit-for-bit gate).
- Implementation: the WSM gets an iteration-granular API for the two-layer path
  (preferably `run_completion_interleaved(front, back, mech_tick)` next to the
  untouched `run_completion`; the loop body is a host loop of phase calls).
  Choose the exact slicing after actually reading `world_simulation_manager.cu` /
  `simulation_controller.cu`; record the choice and its motivation in the report.
- The interleave without objects is bit-equivalent to the sequential one (the layers are independent,
  the same kernels in the same stream) — but still run the gate (twolayer scene).

### M2. Axis/pin = a pair of twin molecules + AccelExchange (pre-add)

An object = two ordinary molecules of the same type, one in each layer, in an
identical pose. Each twin interacts with ITS OWN layer as designed.
The coupling is a tiny kernel **AccelExchange** in the gap of the narrow iteration (all forces
are already accumulated, the integration has not yet consumed accel — the integrator zeroes accel
on consumption, see the comment in `molecules_cleaning_operation.cuh`):

- one thread per object: reads `a_f`, `a_b` (linear + angular) of both twins
  by handles, computes `a_sum = a_f + a_b` ONCE, writes it to BOTH twins;
- **axis**: zero the linear part of `a_sum` AND keep the linear velocity of the twins
  at zero (v=0 at spawn + accel=0 every sub-step ⇒ leapfrog does not
  move the centre); angular — summed, the rotation is free;
- **pin**: both parts are summed;
- then the UNTOUCHED regular integrator integrates both twins with the full
  force → `v* = v + a_sum·dt`, `x* = x + v*·dt` — a coupled body, the twins are
  bit-identical automatically. No rollback/correction.
  (Derivation of the math: memory `twolayer_coupling_integration_math.md`.)
- The kernel writes the current pose (position bits + orientation) into the object's GPU registry —
  the anchor for rebind (M4).
- Mass/inertia — from the molecule type; NO additional body parameters (owner's decision).

### M3. World registry (owner-side MechController)

A new controller following the Tools/Fields/Reactions pattern (`tools_state.h` POD,
raw-launch, `prepare_tick` → nullable input, host-gated dormancy):

- **Host registry**: bodies `{id, kind(axis|pin), type_id, UniPos of the domain, state}`,
  tunnels `{id, rect}`; `next_object_id`. There are dozens of objects:
  `MECH_MAX_BODIES = 64`, `MECH_MAX_TUNNELS = 32` (constexpr, `mech_config.h`).
- **GPU registry** (preallocation in init ONLY with two_layers — the invariant of zero
  runtime allocations): per body `{state, kind, type_id, pose bits,
  handle_front(domain,slot), handle_back(domain,slot)}`.
- **Residency**: the host resolves UniPos → active idx every tick (≤64 objects);
  an object in a non-resident domain = dormant (exchange/rebind skip it) — its
  matter is nevertheless frozen in storage. On a rebuild of the active set (camera
  pan) — re-resolve of all objects and tunnel footprints (subscription to
  deltas, DomainSetController pattern). The host mirror of the GPU registry — an async
  readback once per update (non-blocking, thermo readback pattern); staleness of
  1 update is acceptable: rebind itself corrects through neighbor indices.
- **The API of these objects has NO layer parameter** — they are shared by definition.
  A single-layer world → a loud reject (sticky GetLastError), like layer=1.

### M4. Rebind by position bits (no tracking of references)

Slots are unstable (atomicAdd in the scatter — the final slot is assigned exactly
there). We do NOT track references through the pipeline; after EACH prep pass of a layer
we re-find the twins:

- **Rebind kernel**: a warp per twin (an object×layer pair), ≤128 warps for the whole
  registry. From the registry pose the canonical domain is computed (within bounds — the same
  active idx; outside — a neighbour via `domains_neighbors`; no neighbour → DYING,
  open boundary policy) and the chunk — **by the same device function**
  `ChunkCoordValidator::define_chunk_index_validated` (+ the same
  `offset_position`/`clamp_position` on a cross-domain move). The warp
  scans by stride ONLY this chunk (`chunks[i].start/length` from the workspace,
  ~40–100 molecules): an exact match of position bits AND type_id.
- `__ballot_sync`: 1 bit → the lane writes the slot into the handle; 0 bits → `state = DYING`
  (the universal detector of ALL losses: reacted / dropped on
  capacity-drop / flew beyond the open boundary); >1 bits → the minimal slot +
  a loud gpu_log (bit collision, physically almost excluded).
- Launch: after each prep (prep#1, prep#2 if there were reactions, trailing) —
  the handle is valid for the whole narrow cycle (there are no re-sorts inside the cycle).
  The same rebind — on load and on page-in of a domain with an object: one mechanism.
- The existing prep kernels are NOT touched at all.

### M5. Decay and death of an object

- A reaction that actually transformed a twin (the type changed) →
  rebind detects it (the type match failed) → DYING.
- **Safety net against a double reaction**: the preps of the layers are sequential; the front twin
  reacted → rebind after front-prep#2 sets DYING BEFORE the reaction phase of
  back → before it a tiny kernel collects a per-domain list of protected slots
  (twins of DYING objects; usually empty), the reaction executor skips them
  (a point edit of the executor). Priority goes to front (a micro-decision accepted by the owner:
  a symmetric draw is not worth the complexity).
- At the update boundary the owner drains DYING: the registry is cleaned, **the surviving twin
  is REMOVED** (owner's decision: the object is one, there are no "halves";
  the reaction products stay as designed). Removal — through the deferred-removal buffer (M7):
  a record `(domain, slot)` at end_update, applied in prep#1 of the next update
  after Cleaning (slots between the trailing prep and the next prep#1 do not move).
- A spawn failure of one twin on creation (capacity) → the very first rebind
  will not find it → DYING → cleanup. A single path.

### M6. Tunnel physics v1: p(|a|), a swappable weight

- Weight: `w = |a|` of the molecule (the modulus of the full acceleration, taken in the gap of the last
  narrow iteration — there accel is alive and includes LJ + pair Coulomb + fields + hand).
- `p = 1 − exp(−MECH_TUNNEL_K · w · dt_update)`,
  `dt_update = TIME_STEP × NARROW_PHASE_ITERATIONS`;
  `MECH_TUNNEL_K` — a global static constexpr in `mech_config.h`
  (choose the starting value by eye, calibration — the owner's feel test).
- Draw: hash(position bits, update_index, salt = tunnel id) — the reactions
  pattern; intersection of tunnels is allowed, the minimal id salts.
- **Deliberate "feature" properties** (accepted by the owner, document in code):
  field accelerations give a chance of a jump (a freely falling one may jump;
  different field patterns of the layers shift the equilibrium); attraction counts as
  interaction (a droplet slowly "seeps through"); `|ΣF|` instead of `Σ|F|`
  (an ideal lattice at T→0 does not jump).
- Make the weight a **swappable device function** `mech::tunnel_weight(...)`:
  the virial weight (Σ r·F over Verlet partners, signed, clamp ≥0) and
  the slab buffer — documented future drop-in replacements (discussed and
  agreed; do NOT implement now).

### M7. Tunnel kernels and the removal machinery

- **T1 WeighAndPropose** (the gap of the last narrow iteration, both layers): molecules
  of the footprint: COM in the rect; NOT a twin (handle list); NOT frozen skin →
  `p(|a|)` → hash → winners into the proposal buffer (atomicAdd).
- **T2 CommitJumps** (after the narrow cycle, positions are final): one thread per
  pair of domains front↔back (both directions of one index — do not run two
  `molecules_count`); sorts its proposals by src slot and commits
  SERIALLY (in-process bit determinism at the capacity ceiling): a slot reservation in
  the pool of the same domain idx of the other layer, overflow → the jump is cancelled
  (backpressure) + gpu_log; a full copy of the slot (position as is, velocities,
  orientation, angular, type, λ — the whole molecule); src → the layer's removal buffer.
- **T3 ApplyRemovals** (inside the prep of EACH layer, after Cleaning): sets
  `leave_flags[src] = true` from the removal buffer of its layer and clears the buffer.
  Reason for existing: Cleaning zeroes the WHOLE leave_flags array at the start of
  prep (`molecules_cleaning_operation.cuh:51`) — flags set before prep
  are erased. Marked ones do not get into leave_ids → the regular transfer will not
  carry them off; histogram/scatter silently drop them. Those arrived at the pool tails
  (molecules_count already increased) are sorted as designed.
- Removal buffers: controller global d_arrays
  `(domain_idx, slot)` × layer, cap `MECH_MAX_JUMPS_PER_UPDATE = 1024`
  (overflow → log + cancel the excess). TWO sets: tunnel removals
  (filled by T2, applied by the trailing prep) and object removals (filled at
  end_update from M5, applied by prep#1 of the next update). Deliberately NOT in
  DomainWorkspace — do not touch the layout of the igw slot block.

### M8. API and inbox

Through CommandInbox (FIFO, ThermoZoneCommand pattern), validation on the owner side:

- `SimAPI_AddTunnel(x1, y1, x2, y2)` → id (>0) | 0 + sticky error.
  Reject: not two_layers; the rect is larger than a domain on any side; outside the active area.
- `SimAPI_AddAxis(cx, cy, typeId)` → id; `SimAPI_AddPin(cx, cy, typeId)` → id.
  Reject: not two_layers; invalid typeId; outside the active area; registry full.
  Body creation: a registry entry + spawn of the twins through the EXISTING
  content editor (deterministic CPU-ordinal slots) into BOTH layers in the
  exact pose; leave the intro-λ (the body softly "appears" — accepted);
  the first rebind picks up the handles.
- `SimAPI_RemoveMechObject(id)` → 1|0 — a single id space of all three kinds
  (body → both twins into the removal buffer; tunnel → from the registry).
- Statuses are optimistic (precedent: spawn receipt: an asynchronous receipt —
  the owner's deferred decision); an object may die without notifying Unity —
  the query API is deferred, document in sim_api.h.
- Document in sim_api.h: objects are layer-agnostic, two-layer-only,
  reject semantics.

### M9. Persistence

A new save section **MechObjects** next to settings/reactions (bump the
format version):

- header `{count_tunnels, count_bodies, next_object_id}`;
- tunnels `{id, rect}`; bodies `{id, kind, type_id, pose bits}` — the dynamics is NOT
  duplicated: it is in the twins (domain content), the pose — from the host mirror of the
  GPU registry (a small readback in the save path).
- Load: the registry is restored → the same rebind finds the twins in the loaded
  content. Slot references are NOT written to the file.
- Save of a two-layer world without objects — the section is empty, the round trip is as before.

### M10. Dormancy and invariants

- Single-layer world: mech objects are rejected by the API; the drive path is structurally
  untouched; bit-for-bit self-variance is mandatory.
- Two-layer without objects/tunnels: the GPU registry is empty → AccelExchange, T1, T2,
  T3, rebind, protected-list are NOT launched (host gates); the interleave order is the
  only difference (bit-equivalent).
- gpu_log: new event codes (TUNNEL_JUMP_CAP, MECH_OBJ_DIED,
  MECH_BIT_COLLISION, MECH_SPAWN_FAIL); domain_idx — with the layer bit (D7).

## Order of steps (= order of commits; each step leaves the tree green)

0. **Read the code** (not a commit): `simulation_controller.cu` +
   `world_simulation_manager.cu/h` (drive, narrow cycle, phase points);
   `molecules_preparation_phase.cuh` + cleaning/collect/transfer/scatter
   (VERIFICATION: CollectLeaving SETS the flags, does not reassign them —
   otherwise move T3 after collect; histogram skips leave_flags);
   the reaction executor (how it removes the consumed; the point for the protected-list);
   `domain_content_editor.cu` (spawn at an exact position, intro-λ);
   `tools_controller.*` + `tools_state.h` (the pattern); `fields_controller.*`
   (planes, rebuild subscription); inbox; save sections (how settings/reactions
   are persisted); `Molecules` (completeness of the slot copy); `frozen_skin.cuh`;
   the twolayer test. As a result — start the report (see "Executor report"),
   record the mismatches with M1–M10 and the accepted revisions; ask the owner the remaining
   questions HERE — after "Go" the window is closed.
1. **Interleave drive (M1)** without mech content: `run_completion_interleaved`,
   the single-layer path untouched. Gate: the full smoke set + single-layer
   in-process self-variance bit for bit + the twolayer scene (physical asserts).
   A milestone in the report (diff summary + gate results).
2. **MechController + registry + API + inbox + save section (M3, M8, M9)** —
   objects are created/removed/persisted, but there is no physics yet (bodies do not
   spawn twins — only the registry; tunnels are inactive). Gate: build,
   reject semantics, save/load round trip of the section, smoke.
3. **Twins + rebind (M2 spawn, M4)**: spawn of the pair on AddAxis/AddPin,
   the rebind kernel after each prep, residency/rebuild resolve. Bodies are not yet
   COUPLED (inert ordinary molecules) — an intermediate state is legal.
   Gate: smoke + twolayer + rebind holds the handles through camera pan and
   save/load (log asserts).
4. **AccelExchange (M2)**: coupling in the gap of the narrow iteration; axis pinning.
   Gate: SimTests `mech` axis/pin scenes (below). A milestone in the report.
5. **Decay (M5)**: DYING from rebind, the protected-list before the back reactions,
   drain + removal of the survivor. Gate: the decay reaction scene.
6. **Tunnel (M6, M7)**: T1/T2/T3 + removal buffers + footprint resolve.
   Gate: tunnel scenes + dormancy.
7. **ParticleCraft companion**: DllImport wrappers of the 4 exports (without layer),
   a mirror of the error codes; C# compilation. The structures do not change — regeneration
   is not needed, a new Sim.dll is mandatory.
8. **Final verification** (below) + return to the postponed + finalization
   of the report.

## Verification

- **Smoke set** (from `x64\Release`): `shmem | saveload | playpause |
  constactive | genhook | rebuildproto | memcheck 6 300 | substances |
  f10accept | reactval | reactions | openworld | fieldcore | coulomb |
  twolayer` — after steps 1, 4, 6, 8.
- **Single-layer world — nothing has changed**: in-process self-variance
  (`DebugPrepareLJ` → two `DebugRunLJAndDump` → `cmp` in one process)
  bit for bit after steps 1 and 6.
- **⚠️ NO cross-process bit comparisons** (slots are unstable — atomicAdd
  chunk-sort; see CLAUDE.md Testing). Scene asserts are physical invariants.
- **New test `SimTests.exe mech`** — in a SEPARATE file `mech_test.cu`
  (kernel.cu has only the dispatcher; registration in SimTests.vcxproj + filters):
  - tunnel: dense front / empty back → the counts converge to ~equality,
    the sum front+back is invariant (transfer, not creation); the hot side
    flows faster than the cold; receiver overflow does not lose molecules
    (the sum!) and logs;
  - axis: asymmetric bombardment spins it up; heating ONLY the back layer
    changes the rotation (the coupling of both layers is proven); the centre does not drift;
  - pin: the front flow moves the pin in back synchronously (the twins' poses
    are bit-identical — read by dump); moving across a domain boundary
    survives (handle restored); flying beyond the open boundary → the object died, log;
  - decay: a reaction rule on the pin type → a reaction in one layer →
    the object is dead, the second twin is removed, the products are in place, exactly once;
  - persistence: save → load → objects alive, the tunnel works, the axis spins
    from the saved pose;
  - dormancy: two_layers without objects → zero mech launches
    (by profile/log); single-layer — reject of all APIs;
  - soak ≥ 1 minute wall-clock with a dozen objects + tunnels +
    compute-sanitizer over the scene.
- **Known pre-existing flakes** `selfgrav`/`combust` — do NOT fix,
  do NOT rerun until green (see twolayer_task.md).
- **Perf**: a two-layer scene with 10 bodies + 2 tunnels vs without — wall-clock on
  a free card, record in the report (ncu is not required: the hot kernels
  do not change).

## Files (creation = registration in .vcxproj + .filters, a mirror of the directories)

```
Sim/core/configs/mech_config.h            # caps, MECH_TUNNEL_K, static_assert's
Sim/physics/mech/mech_state.h             # POD: registry entries, tick inputs (tools_state.h pattern)
Sim/physics/mech/accel_exchange_operation.cuh
Sim/physics/mech/rebind_operation.cuh     # + protected-list build
Sim/physics/mech/tunnel_weigh_operation.cuh   # T1 + swappable tunnel_weight()
Sim/physics/mech/tunnel_commit_operation.cuh  # T2
Sim/physics/mech/apply_removals_operation.cuh # T3 (+ object-removals)
Sim/orchestration/controllers/mech_controller.h/.cu
SimTests/mech_test.cu
```
Edits: WSM (+interleaved path), simulation_controller, inbox, sim_api.h/.cpp,
the reaction executor (protected-list guard), the save format (+section, version),
shared_structures.h is NOT touched (there are no interop structures — only scalar
exports).

## ⚠️ Build — firmly confirmed pitfalls of the project

- **Stale kernels**: ANY edit of a `.cuh`/header → touch the instantiating `.cu`
  (`Sim/physics/world_simulation_manager.cu` + `SimTests/kernel.cu` /
  `mech_test.cu`) BEFORE `/t:Build`; verify by `ptxas -v` in the log.
  A full Rebuild — only if KernelDataSet/global constants are touched.
- MSBuild strictly VS2022:
  `"C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release /p:Platform=x64`
  (NOT vswhere — it will return VS18). `/m` is already in `Directory.Build.rsp`.
- Smokes with substances.json — from `x64\Release`.
- Remove-Item separately from Program-Files paths; do not kill other people's processes.

## Micro-decisions made in the session (do not revisit without need;
a forced revision — only with justification in the report)

- Tunnel v1 — a rectangle only; we do not make a circle.
- `p(|a|)` — field/cohesive shifts = "not a bug but a feature" (the owner's words);
  the virial weight and the slab buffer (a thermal z-buffer per molecule) — agreed
  future extensions, the weight is a swappable function.
- Frozen-skin molecules are excluded from jumps; twins are excluded.
- Intersection of tunnels is allowed (salt = min id).
- Decay: front priority; the survivor is REMOVED (not disenchanted).
- A pin beyond the open boundary disappears = the object is dead.
- Leave the intro-λ on the spawn of twins.
- Rebind bit collision: min slot + a loud log.
- No additional body parameters (mass/inertia from the type); axis — the ring is set by the
  user through the molecule type, the engine does not check the shape.

## Executor report (mandatory, kept as work progresses)

File `docs/mech_objects_report.md`. Started at step 0 and maintained in an
UP-TO-DATE state throughout the whole work (not written retroactively at the end) —
this is the main document for the acceptor. Contents:

- a chronology by steps: what was done, by which commit, gate results
  (outputs of smokes/tests — actual, without embellishment; what failed — as is);
- **all forks and revisions**: where the real code diverged from the task
  (files/lines), which options were considered, what was chosen and why;
  each deviation from M1–M10 and from the micro-decisions — a separate entry;
- **postponed**: what was postponed "to the end" (see "Operating mode"), why it does not
  block, status at the time of writing; by the final — either done, or honestly
  marked as not done with the reason;
- micro-details decided independently (names, slicing of the WSM API, etc.);
- the final block: status by steps; self-variance after 1/6; dormancy;
  the perf measurement (with a note about the state of the card); the list of commits; everything
  the acceptor needs to check by hand — in a single list.

## Commits

- Straight to master, by steps, short messages following the pattern of the history, WITHOUT
  Co-Authored-By and attribution trailers. Do not push without the owner's command.
