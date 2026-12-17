# Executor's report — tunnel / axis / pin (mech objects)

Task: `docs/mech_objects_task.md`. Kept from step 0, maintained as it goes.

## Status by steps

| Step | Status |
|-----|--------|
| 0. Code reading | DONE (2026-07-07) — findings below; questions asked to the owner, waiting for "Go" («Поехали») |
| 1. Interleave drive (M1) | DONE (all gates green, commit below) |
| 2. MechController + registry + API + save (M3/M8/M9) | DONE (mech test 29/29, smoke green) |
| 3. Twins + rebind (M2-spawn, M4) | DONE (mech 41/41, smoke green) |
| 4. AccelExchange (M2) | DONE (axis/pin scenes OK, full smoke green) |
| 5. Decay (M5) | DONE (mech 73/73, the reaction decay scene green) |
| 6. Tunnel (M6/M7) | DONE (mech 90 OK, full smoke + self-variance green) |
| 7. ParticleCraft companion | DONE (wrappers + C# compilation, commit 9f516e2 in ParticleCraft) |
| 8. Final verification | DONE (see the final block) |

## Step 0 — code reading: findings and revisions

### Verifications from the task

- **CollectLeaving REASSIGNS the flags, it does not set them**:
  `0_collect_leaving_molecules_operation.cuh:49` — `leave_flags[particle_idx] = is_outside;`
  unconditionally for every molecule. The "otherwise" branch of the task fired →
  **T3 is moved AFTER the Transfer pipeline** (between Transfer and ChunkSort):
  prep order = Cleaning → Transfer(Collect→BuildTransferData→Transfer) →
  **[T3 here]** → ChunkSort → IWBuild. The flags set by T3 are honestly skipped by the histogram/
  scatter (`0_build_molecules_chunk_histogram_operation.cuh:52-55`,
  `1_scatter_molecules_by_chunks_operation.cuh:65-70`) — a silent drop, as
  intended.
- **Histogram/scatter skip leave_flags** — confirmed (references above).
- **Cleaning zeroes the entire leave_flags AND all three accel arrays**
  (`molecules_cleaning_operation.cuh:35,50-55`).
- **Slots do not move outside prep** — integration/LJ are in-place; BUT the reaction
  executor does move them: swap-with-last compaction + rewrite of `molecules_count`
  (`reaction_execute.cuh:317-331`). Rebind after prep#2 covers this (per the plan).

### Mismatch No. 1: axis pinning vs global F6 gravity (revision of M2)

The integrator adds the global gravity vector AFTER reading the accel arrays:
`molecules_integration_operation.cuh:108-118` — `acc = clamp(accel arrays)`,
then `acc.x += g.x; acc.y += g.y`. So "accel=0 on every substep" does NOT hold the
axis center under nonzero F6 gravity: v gains g·dt on each substep.

**Adopted decision**: for an axis AccelExchange writes `-g` (the current vector from
the physics constants lookup) into the linear accel arrays of both twins instead of zero —
`clamp(-g) + g = 0` bit-exactly (the magnitudes of g are far below the clamp), v stays 0,
the center is motionless. Field/LJ/Coulomb contributions go through the accel arrays and are
overwritten as before. Pin is not affected (there the full sum is used, gravity is added to the
twins identically in both layers — the poses remain bit-identical).

### Mismatch No. 2: tunnel jump × leaving the domain in the same update (addition to M7)

T2 commits by the FINAL positions (after narrow), the removal is applied in the
trailing prep. If within an update a molecule both got into the tunnel rect and left the
domain bounds — CollectLeaving will put it into the transfer list (a copy will go to the
neighbor), while T2 has already copied it into the other layer = duplication.

**Adopted decision**: T2 skips the jump if the final COM is outside the bounds of the
src domain (the molecule will jump in the next update from the new domain). Cheap,
deterministic. For object removals (M5) there is no problem: the record is made at end_update by
positions canonicalized by the trailing prep (the leavers have already been dragged away), by prep#1
of the next update the positions do not change.

### Revision of M5: protected-list in the propose stage, not in the executor

The real entry is cheaper in propose: the eligibility gate
`reaction_propose.cuh:145-153` already combines RWF_VALID/MATURE/FROZEN/
PARTICIPATES — RWF_PROTECTED is added following the RWF_FROZEN pattern (staged from a
per-domain list of protected slots). The effect is the same (a protected twin takes part
neither as initiator nor as partner — mutual-argmin will not select it),
the edit is more local than in the serial executor.

Order for the "safety net": prep(front) with reactions → rebind(front) → DYING
detected → back prep#1 → rebind(back) (fresh back slots) → build
protected-list (back twins of DYING objects) → back reactions with the gate.
⇒ the prep path of the two-layer mode also gets mech hooks (between prep#1 and the reaction
phase), the single-layer run_preparation is not touched.

### Slicing of WSM (M1, micro-decision)

- lj-prep stays INSIDE run_preparation (before the snapshot), as now — the M1
  diagram at this point is treated as descriptive; the snapshot only reads the
  molecular arrays, the physics does not change.
- Interleave — only in completion: the new
  `run_completion_interleaved(front_ctx, back_ctx, mech_tick)`:
  verlet(f) → verlet(b) → narrow ×N { forces(f) → forces(b) → [AccelExchange] →
  [T1 on the last] → integrate(f) → integrate(b) } → [T2] →
  trailing prep(f) → trailing prep(b). A host loop of already existing phase
  calls (run_completion today calls them separately anyway —
  `world_simulation_manager.cu:188-223`), the single-layer `run_completion` is untouched.
- end_update() as now — once per world update.

### Useful facts for the implementation

- **A full molecule slot = 9 arrays** (`domain.h:7-40`): position, velocity,
  accel_x, accel_y, orientation, angular_velocity, angular_acceleration,
  molecule_type_id, lambda; there is a helper `copy_from()`. T2 copies everything
  (accel can be zeroed — the trailing prep will zero it anyway).
- **Spawn** (`domain_content_editor.cu:35-190`): the layer parameter already exists, the exact
  pose (position/velocity/orientation/angular_velocity/type), CPU-ordinal
  slots, intro-λ is set in the spawn kernel; executes immediately on the owner thread (not
  via FIFO). A GPU-side capacity fail is silent → the first rebind will not find →
  DYING (a single path, as in M5).
- **Frozen skin**: `frozen_skin::is_frozen_position(skin, pos)`
  (`frozen_skin.cuh:59-72`), the mask from `build_side_mask(neighbors, open_boundary)`.
- **Reaction tick** — the nullable POD pattern: `ReactionsTickInput`
  (`reactions_state.h:54-67`), `prepare_tick` (`reactions_controller.cu:83-99`);
  threading the protected-list through — extra fields in the same tick.
- **Async readback pattern** — triple-buffer + cudaEvent
  (`tools_controller.cu:235-258`) — to be copied for the host mirror of the GPU registry.
- **Inbox** — FIFO variants `command_inbox.h:80-82`, atomic `drain_all`;
  mech commands are added to the variant (Add/Remove with a promise result, the
  ThermoZoneCommand pattern).
- **Save** = a directory: substances.json + reactions.json (conditional) +
  settings.json + .spp pages (`Sim.cu:71-115`). The "MechObjects section" will be
  a file `mech.json` in the save directory (the reactions.json pattern), with its own
  version field; SPP_VERSION (the page format) is not touched. The clarification
  "bump the format version" is reflected by the version inside mech.json.
- **Rebuild resolve**: MainController after `poll_and_apply()` calls
  `on_rebuild_applied()` of tools (`main_controller.cu:405-417`) — the mech controller
  hooks in the same place; fields does a lazy rebind in prepare_tick — for mech
  the tools pattern (an explicit callback) was chosen.
- **Tests**: the dispatcher — a string match of argv[1] in `SimTests/kernel.cu`;
  twolayer scenes (`twolayer_test.cu`) — a model for `mech_test.cu`.

## Step 1 — interleave drive (M1)

Implementation (micro-decisions):

- A new method `WorldSimulationManager::run_completion_interleaved(dt, N,
  front, back, neighbors, domains_count, offsets)`; the per-layer input — a
  nested struct `LayerCompletionInput{accessor, workspace, hand_input,
  fields_input, layer}` (mech_tick will be added as a parameter at step 4).
- Order: verlet(f) → verlet(b) → narrow ×N { forces(f)=LJ+[hand]+[fields] →
  forces(b) → [the mech coupling gap, commented out] → integrate(f) →
  integrate(b) } → trailing prep(f) → trailing prep(b). A host loop of the same
  phase calls as the untouched `run_completion`.
- `SimulationController::update()`: back_pass → the interleave call; the single-layer
  path — the former `run_completion` unchanged. `refresh()` is untouched
  (prep-only). lj-prep stayed in `run_preparation` (before the snapshot) — revision
  No. 5 from step 0.

Gates (2026-07-07, all green; actual outputs):

- Smoke set: shmem, rebuildproto, substances (103 checks / 0 failures),
  reactval, playpause, constactive, genhook, saveload, f10accept (worst
  recreate 0.54 s / budget 3 s), reactions, openworld, fieldcore, coulomb —
  all exit=0 / PASS.
- twolayer: scenes A (reject matrix), B (temperature independence), C
  (back-layer reaction), D (gravity), E (save/load), G (60 s soak), H (perf) —
  RESULT: PASS. The soak and perf scenes already ran ON the interleave.
- memcheck 6 300: PASSED, final_visible=16660, cuda=no error.
- Single-layer self-variance (an argument-less run): Water max_rel=0.000e+00
  (bit-for-bit), Benzene max_rel=8.851e-07, over_tol(1e-5)=0 → PASS. The nonzero
  variation of Benzene is the regular behavior of this test (the warp-aggregation order of the
  moment), the single-layer code path was structurally not changed.
- Note: the worktree was built from scratch; `git submodule update
  --init` was required (external/nlohmann_json is a submodule, the worktree does not pull it
  in automatically).

## Step 2 — MechController + registry + API + inbox + save (M3/M8/M9)

Composition (micro-decisions):

- `core/configs/mech_config.h`: MAX_BODIES=64, MAX_TUNNELS=32,
  MAX_JUMPS_PER_UPDATE=1024, TUNNEL_K=0.005 (a starting "by eye": thermal
  |a|~1e2..1e3 → p~0.005..0.05 per update; at the clamp 61000 → p≈0.95),
  TUNNEL_DT_UPDATE = TIME_STEP×NARROW_PHASE_ITERATIONS.
- `physics/mech/mech_state.h`: MechKind/MechBodyState, host structs
  (MechBodyHost/MechTunnelHost), the GPU registry MechBodyGpu (pose anchor: position
  bits + domain + orientation; handle_front/back). The GPU registry is allocated
  in the ctor ONLY when two_layers (zero runtime allocations).
- `orchestration/controllers/mech_controller.h/.cu`: host registry (slots,
  a single id space, ids are not reused), add_tunnel/add_body/
  remove_object (owner thread, via MechCommand in the inbox — the ThermoZoneCommand
  pattern with a promise result), residency validation through
  `domain_index` (all covered domains are resident), on_rebuild_applied.
- **Persistence = mech.json** in the save directory (the reactions.json pattern:
  the controller writes to the cache on every mutation, Sim::save copies, SimAPI_Load
  restores after load_worlds; a broken section does NOT fail the load —
  the matter is intact, objects are dropped with a loud log). JSON input/output is moved out
  into `mech_persistence.cpp` (.cpp!) — the project has a hard rule "no nlohmann
  in nvcc TU" (comment in strategy_factory.h). Schema version = 1 inside the
  file; binary formats (.spp) untouched.
- API: SimAPI_AddTunnel/AddAxis/AddPin/RemoveMechObject (without a layer parameter;
  a single-layer world = a loud reject with a sticky error; oversize-rect and finite —
  on the API surface; residency/type/capacity — owner-side, at 0 the API
  appends a generic sticky). Documented in sim_api.h, including the
  optimism of the statuses (a query-API is deferred — the spawn receipt precedent).
- MainController: +MechController* (5th ctor argument), MechCommand in the
  variant + dispatch + failPendingCommands(0) + on_rebuild_applied.
- SimTests `mech` (mech_test.cu, a separate file, the dispatcher in kernel.cu):
  scene A reject matrix (19 asserts, including filling the body registry up to
  64 and overflow), scene B save/load round-trip of mech.json (9 asserts;
  "the object exists" is checked via Remove by a known id — there is no query-API
  by the owner's decision).

Gates (2026-07-07): clean build; `mech` 29/29 OK; smoke shmem/saveload/
playpause/twolayer — PASS. Bodies are registry-only so far (twins — step 3),
tunnels are inactive — an intermediate state is legal per the task.

## Step 3 — twins + rebind (M2-spawn, M4)

**Revision No. 7 (important): the pose is NOT written in AccelExchange.** M2 prescribed
"the [AccelExchange] kernel writes the current pose into the GPU registry".
AccelExchange stands BEFORE the integrator — the pose written there becomes stale by one
drift step of the last iteration, and the exact bit match of rebind would never
fire. A separate tiny kernel **PoseCapture** was introduced after the LAST
molecules::IntegrationPhase of the narrow loop (positions are final, handles are still valid — inside the loop
there are no re-sorts), before the trailing preps. It is the anchor for all rebinds of the
following prep passes.

**Micro-decision: pose per-twin** (`MechTwinGpu` ×2 in `MechBodyGpu`), rather than one
per object: in the coupled state the twins are bit-identical and the poses coincide, but the
uncoupled intermediate state of step 3 (and any future divergence)
remains correctly tracked.

Implementation:

- **Twin spawn** (`MechController::spawn_twins`): one
  `SpawnMoleculeRequest` into each layer through the existing content editor
  (deterministic CPU ordinals, intro-λ preserved). Host-side reject
  (skin/bounds) → there is no object at all (the id is burned); GPU-side capacity-drop
  is silent by design → the first rebind will not find → DYING (a single path).
  The pose anchor replicates the editor's conversion bit for bit: GlobalPosition +
  float cast of local coordinates.
- **Rebind kernel** (`physics/mech/rebind_operation.cuh`): a warp per
  (object×layer). Two-stage domain resolve: (1) host staleness ≤1 domain
  (the mirror lags by an update) — a step over neighbors from the host-resolved idx;
  (2) pose drift across domain bounds — THE SAME transform as in the transfer
  (`offset_position(pos, opposite(dir))` + `clamp_position`), reproduces the
  arrived bits exactly. Chunk — `define_chunk_index_validated<DomOps::Grid>`;
  a warp scan of `chunks[ci].start/length` for an exact match of position bits AND
  type_id; a `__shfl_down_sync` reduction (min slot + counter). 0 matches →
  DYING + MECH_OBJ_DIED; >1 → min slot + MECH_BIT_COLLISION. On success the pose
  is re-anchored in the canonical frame.
- **Launches**: after prep#1 and prep#1b of each layer (inside run_preparation,
  mech_input nullable), PoseCapture after the narrow loop, rebind after each
  trailing prep (inside run_completion_interleaved). The single-layer path — all
  defaults nullptr, not a single launch.
- **Residency/tick** (`MechController::prepare_tick`, the tools pattern):
  one common mech tick per update (objects are layer-agnostic); the host resolves the
  mirror pose of each live body → active idx (a non-resident = dormant),
  a compact list ≤64 → H2D. `enqueue_readback` — an async D2H of the registry
  (2-slot ping-pong + events), publish in the next prepare_tick.
- **Save pose (M9)**: mech.json is written by the owner thread INSIDE the SaveCommand barrier
  (`save_to`: a small synchronous readback of the registry → a fresh pose → a file in
  save_dir and the cache). The copy from the cache in Sim::save was removed (it would have been stale).
- **Load**: the registry from mech.json → GPU fill of the anchors from world coordinates
  (a double round-trip is exact at |world| ≪ 2^29) → the first rebind finds
  the twins in the loaded content. The same mechanism covers page-in
  (non-resident bodies are dormant, when the domain returns rebind finds them).
- New log codes: MECH_OBJ_DIED, MECH_BIT_COLLISION, MECH_SPAWN_FAIL
  (reserved), TUNNEL_JUMP_CAP (for step 6).
- **Known intermediate state**: RemoveMechObject of a body so far
  leaves the twins in the world as ordinary molecules (the object-removals buffer —
  step 5); bodies are not coupled — divergence of the twins under different layer
  forces is possible and is cured by step 4 (there are no forces in the test scenes of step 3).

Gates (2026-07-07): clean build; `mech` 41/41 OK (scene C: the twins
are bit-identical between layers after 20 updates, a camera pan there and back
(page-out → dormant → page-in → rebind) and save/load); twolayer, saveload,
playpause, reactions — PASS.

## Step 4 — AccelExchange (M2) + axis pinning

- `physics/mech/accel_exchange_operation.cuh`: one thread per object in the gap of
  EACH narrow iteration (after the forces of both layers, before the integration of
  either): `a_sum = a_f + a_b` (linear + angular) is written to BOTH twins;
  the untouched integrator integrates both with the full force → the twins are
  bit-identical automatically (confirmed by tests: poses and spin match
  bit for bit after 100+ updates of bombardment).
- **Axis pinning = the -g compensation** (revision No. 2, confirmed by the owner):
  the linear part is written as `-gravity` from the physics constants lookup
  (runtime F6) — `clamp(-g) + g == 0` bit-exactly, v stays 0 forever;
  the angular — the sum of the layers, rotation is free. Pin — both parts by the sum.
- An unresolved handle of either twin (spawn not yet rebound / DYING) →
  skip, there is no half-coupling.
- Test scenes (`mech` D/E): rotor R (2 sites ±2, MOI 160) — asymmetric
  bombardment of front spins it up (|ω| > 1e-3); the center does not drift
  (a bit-exact comparison with the spawn pose); the center's v == (0,0) exactly;
  bombardment of back ONLY spins up the FRONT twin (the coupling is proven),
  the spin is bit-identical. Pin: the front flow moves the pin, the pin crosses the
  domain boundary (world_x 72 → ≥75, the handle restored by rebind),
  the back twin moves synchronously bit for bit.

Gates (2026-07-07): mech full (A/B/C/D/E) PASS; the full smoke set PASS +
memcheck 6 300 PASSED. **A note on the environment**: in one batch run
f10accept/openworld/twolayer failed with empty logs (exit 1, window
04:34–04:40) — at that moment somebody else's process was hanging on the card (the owner
had warned about parallel GPU tasks); all three on a repeat stably
PASS (twolayer — all scenes, openworld — both phases, f10accept — twice
in a row). Interpreted as an environment transient, not a regression.

## Step 5 — decay (M5): DYING → drain → removal of the survivor

The architecture is fully device-side (a revision relative to M5, where the drain was
assumed to be by the owner thread "at the update boundary"; the host mirror with its 1-update
staleness is unsuitable for slot references — slots die with every re-sort):

- **Rebind tracks DYING**: a body with state=DYING continues to be rebound and
  pose-captured (the surviving twin moves uncoupled) — the handle is always
  fresh by the time of the drain. The MECH_OBJ_DIED log — only on the ALIVE→DYING transition.
- **CollectDying** (end of update, after the trailing rebinds): resident
  DYING bodies put the valid handles of both twins into per-layer buffers of
  object-removals and free the GPU slot (state=EMPTY; object_id remains
  for the mirror's generation-guard). Non-resident DYING ones wait for page-in.
- **ApplyRemovals (T3)** (`apply_removals_operation.cuh`): consumes the buffer
  INSIDE molecules prep — after the Transfer pipeline (CollectLeaving
  reassigns all flags — verified in step 0), before ChunkSort;
  self-cleaning. The injection point — a template overload
  `PreparationPhase::execute(..., post_transfer_hook)` (the prep kernels are untouched,
  the phase does not know about mech).
- **Drain-only tick**: if there are no residents but the buffers may be non-empty
  (the last body has just been drained), prepare_tick issues a tick with
  resident_count=0 — otherwise ApplyRemovals will not run and the slot references
  will go stale (caught by test G: a lone body, the twins were not removed).
- **Mirror generation-guard**: MechBodyGpu.object_id; publish_mirror trusts
  a mirror slot only when the id matches (a readback that flew across add/remove
  would otherwise bring the state of the slot's previous occupant).
- **Protected-list (safety net)**: `mech_build_protected_kernel` (per-layer,
  before EACH reaction phase; for front it is usually empty — front priority)
  collects the handles of the surviving twins of DYING bodies; the reaction executor got a
  pointwise guard `slot_is_protected` (revision No. 4: in the executor, but at
  the level of the EVENT — the event is cancelled entirely, both reagents live; the owner
  is resolved via the neighbor table identically in all domains — the seam contract
  is preserved; the same check in the fission pass). The pointers are threaded through
  ReactionsTickInput (nullable).
- **RemoveMechObject of a live body** is now asynchronous: condemn (DYING on the
  GPU, host dying flag, exclusion from mech.json) → the regular drain removes both
  twins; the registry slot is freed after confirmation by the mirror
  (a repeated Remove of the same id → 0 immediately).
- **Known limitation (documented)**: the debug harness
  (DebugPrepareLJ) re-sorts slots without consuming the removal buffers —
  the combination "object death → debug prep before the next update" can
  apply the removal to a foreign slot. A debug-only path, impossible in the production drive
  (refresh() and update() are both mech-aware).

Gates (2026-07-08): mech 73/73 PASS — scene F: a reaction on the pin's type in front
(front: exactly one C, the reagents consumed), the protected back twin did NOT
react (back: A survived, no C), the drain removed the back twin, the registry slot
cleared; scene G: Remove of a live axis removes both twins within ≤3 updates.
Smoke: reactions, reactval, twolayer, saveload — PASS. The two bugs caught during
debugging (the drain-only tick; λ-maturity in scene F) are described above/in the test.

## Step 6 — tunnel (M6/M7): T1/T2/T3

- **T1 WeighAndPropose** (`tunnel_weigh_operation.cuh`): the gap of the LAST
  narrow iteration, both layers; a block per (tunnel×domain) cell. The weight —
  a **swappable device function `tunnel_weight()`** (v1 = |a| of the full
  accumulated acceleration; the virial weight and the slab buffer are documented
  in the code as agreed future drop-ins). p = 1−exp(−K·w·dt_update); the draw
  hash(position bits, update_index, salt=tunnel_id) — the reactions
  pattern (the mixers are duplicated locally, mech does not include the reaction
  pipeline). Exclusions: frozen skin, twins (the check AFTER the win —
  winners are rare); intersecting tunnels — the draw is owned by the minimal
  covering id. Proposal-buffer overflow → TUNNEL_JUMP_CAP + cancel.
- **T2 CommitJumps** (`tunnel_commit_operation.cuh`): after the narrow loop
  (positions are final), a thread per domain-pair index, BOTH directions serially
  in increasing src slot (bit determinism at the capacity ceiling; the thread is the
  only writer of the receiver pool). A full slot copy via
  `Molecules::copy_from` (position as is, velocities, orientation, angular,
  type, λ). Receiver overflow → jump cancelled + TUNNEL_JUMP_CAP (the sum is
  invariant). Skip of those leaving the domain (revision No. 3). The proposals counters
  are zeroed by memset after T2 (stream-ordered).
- **T3**: the same removal buffers through the same ApplyRemovals — the trailing preps
  of THE SAME update consume the tunnel-removals (unlike object-removals,
  which live until the next prep#1); the hook is inserted in both trailing preps.
- Footprint resolve: prepare_tick builds ≤32×4 (tunnel×domain) cells with
  local rects; non-resident cells are dormant. update_index in the tick.
- **Test calibration** (2 iterations): (а) equilibrium at the default K=0.005
  over 600 updates reaches ~15% — the gate was relaxed to "progress + sum
  invariant" (equality is a question of the owner's feel test of K); (б) hot/cold:
  a "cold lattice" does not work as a control (a square LJ packing
  is unstable, the cohesive collapse gives jumps — exactly the documented
  "feature" p(|a|)); the working contrast — isolated molecules beyond the cut radius
  (|a|≡0 → 0 jumps guaranteed) vs the same rarefied gas at v=4
  (hot=2 > cold=0).
- Scene H: dense front → empty back: the sum front+back == 196 is invariant over
  all 600 updates, the flow is monotonic (3→25..32), after the tunnel is removed
  the jumps stop (dormancy of the jump path).

Gates (2026-07-08): mech 90 OK / RESULT PASS; the full smoke set (14) PASS;
memcheck 6 300 PASSED; self-variance: Water 0.0 (bit-for-bit), Benzene
8.9e-07 < 1e-5 (warp-aggregation order, as in step 1) — PASS.

**Deferred (by the rule "does not block — to the end")**: the receiver-overflow scene
(fill a domain up to MOLECULES_LIMIT and show the preservation of the sum under
cancellations) — the path is covered by code and by the TUNNEL_JUMP_CAP log, but an honest scene
requires packing thousands of molecules with the risk of a physical blow-up of the test; moved
to the final milestone for a decision on the remaining time. The pin's flight beyond the open
boundary — covered by the mechanics (rebind: no neighbor → DYING → drain), an explicit
scene — there too.

## Forks/revisions (summary)

1. T3 after the Transfer pipeline (the verification from the task fired) — above.
2. Axis: `-g` compensation instead of zero in the linear accel (F6 gravity in
   the integrator) — above.
3. T2: skip of a jump when the COM is outside the bounds of the src domain (anti-duplication) — above.
4. Protected-list: FINAL — the `slot_is_protected` guard in the executor at the level of the
   event (the event is cancelled entirely, both reagents live); the early idea of
   RWF_PROTECTED in propose (step 0) was revised in step 5. [The entry was
   corrected during integration on 2026-07-08 — the previous text of the summary contradicted
   the code.]
5. lj-prep stays before the snapshot; interleave only in completion — above.
6. MechObjects = mech.json in the save directory — above.
7. The object pose is written by a separate PoseCapture kernel AFTER the last
   integration, not in AccelExchange (M2) — otherwise the anchor lags by one
   drift and the rebind bit match does not fire (step 3).
8. Pose per-twin in the GPU registry (robustness of the uncoupled state) — step 3.
9. mech.json is written by the owner thread in the SaveCommand barrier with a fresh readback
   (M9 "a small readback in the save path"), the copy from the cache removed — step 3.

## Step 7 — ParticleCraft companion

- `Assets/Scripts/Plugins/SimPlugin.cs`: DllImport wrappers SimAPI_AddTunnel /
  AddAxis / AddPin / RemoveMechObject (without a layer parameter, doc comments:
  two-layer-only, a single id space, optimistic statuses). There are no new
  interop structs — regenerating .sdef is not needed; mech adds no error codes
  (sticky GetLastError, as everywhere).
- C# compilation: csc (VS2022 Roslyn) against Unity 6000.0.26f1
  (mono unityjit profile + UnityEngine.CoreModule) — SimPlugin.cs + all
  Generated/*.gen.cs build without errors.
- Commit `9f516e2` in the master of ParticleCraft (not pushed). The fresh Sim.dll
  is laid out by the post-build automatically; the final dll build
  was committed separately after the final verification.

## Step 8 — final verification

- **mech full (60 s soak)**: RESULT PASS; soak 29700 updates / 60.1 s,
  no CUDA errors, all 8 bodies alive, the gas sum is invariant across jumps.
- **compute-sanitizer** (`mechsoak`, a dozen objects + 2 tunnels + gas):
  ERROR SUMMARY: 0 errors.
- **Perf** (task: a two-layer scene with 10 bodies + 2 tunnels vs without):
  2.006 vs 1.634 ms/upd (×1.23) on an almost empty world (160 gas molecules) —
  overhead = ~25 fixed small kernel launches per update (rebind×4-6,
  AccelExchange×10, T1×2, T2, capture, collect, hooks); on a real dense
  world (where an update costs ~10+ ms) the same addition ≈ 3-4%. ⚠️ The measurement was made on
  a card that was being used in parallel by the owner's other tasks (see
  "A note on perf measurements"); in one of the batch runs this gave
  transient test failures (window 04:34-04:40, empty logs) — all
  reproducibly green on repeat.
- **Deferred — outcome**:
  - The scene of a pin's death beyond the open boundary — DONE in the final (scene E2:
    the pin is pushed out beyond the open boundary, both twins disappear
    synchronously, the registry is cleared).
  - The tunnel receiver overflow scene — NOT implemented (honestly):
    requires packing thousands of molecules up to MOLECULES_LIMIT with the risk of a flaky
    physical blow-up of the test; the path is covered by code (T2 cancels the jump +
    TUNNEL_JUMP_CAP), the preservation of the sum under cancellations is asserted by logic and by
    the sum invariant of scenes H/J. A candidate for manual verification by the acceptance reviewer.
  - Known debug limitation (step 5): DebugPrepareLJ between an object's death
    and the next update can apply the removal to a re-sorted
    slot — debug-only, impossible in the production drive.

## Deferred

Everything deferred is closed or honestly marked — see "Step 8 → Deferred — outcome".

## Questions to the owner (step 0 window) — CLOSED

Asked and answered in chat 2026-07-07, "Go" («Поехали») received:

1. Commits — into the worktree branch `claude/hopeful-sanderson-91c7a6` (NOT into master).
2. Revisions No. 2 (the `-g` compensation for axis) and No. 3 (skip of a jump when COM is outside the
   src domain) — confirmed by the owner.

## Final block (for the acceptance reviewer)

Status: **all 8 steps closed**. Branch: `claude/hopeful-sanderson-91c7a6`
(LJPartSim; by the owner's decision — NOT master), not pushed. ParticleCraft:
master, not pushed.

Commits (LJPartSim):

| Commit | Contents |
|--------|-----------|
| 020ed61 | step 1: interleave of the two-layer completion (M1) + report |
| dc04b54 | step 2: MechController + API + inbox + mech.json (M3/M8/M9) |
| 12aa886 | step 3: twin spawn + rebind by pose bits + PoseCapture (M2/M4) |
| 2e8c379 | step 4: AccelExchange + axis pinning −g (M2) |
| 82c77ad | step 5: decay — device-side drain + protected-list (M5) |
| 614ae86 | step 6: tunnel T1/T2/T3 (M6/M7) |
| 3b09889 | step 8: scenes E2/J (open-boundary death, soak+perf), mechsoak, report |

ParticleCraft: 9f516e2 (wrappers) + c008268 (final Sim.dll).

Verification (summary): mech test ~100 asserts PASS (scenes A..J);
the full smoke set ×3 (after steps 1, 4/6, 8) PASS; single-layer self-variance
after steps 1, 6, 8 — Water bit-for-bit (max_rel = 0.0), Benzene ≤ 8.9e-07
(warp-aggregation order, regular); memcheck 6 300 PASS ×4;
compute-sanitizer over the mech soak: 0 errors. Dormancy: the single-layer
path is structurally untouched (all mech calls behind `mech_input != nullptr`,
the single-layer drive does not build a mech tick at all); two-layer without objects —
prepare_tick returns nullptr → zero launches by construction.

What to check by hand (one list):
1. Feel test of `MECH_TUNNEL_K` (= 0.005 initially, `mech_config.h`) — the seepage
   rate by eye; the equilibrium in the test scene reaches ~15% in 600
   updates.
2. A Unity editor run with the new wrappers (SimPlugin.cs) and a fresh Sim.dll.
3. Tunnel receiver overflow (the only path not covered by a scene —
   TUNNEL_JUMP_CAP with a clogged pool; code review of the path: `tunnel_commit_operation.cuh`).
4. A perf measurement on a free card, if ×1.23 on an empty world raises questions
   (the card was busy with parallel tasks).
5. The contested revisions are listed in "Forks/revisions (summary)" —
   especially No. 7 (PoseCapture instead of writing the pose in AccelExchange) and No. 4
   (protected-list at the event level in the executor).

## A note on perf measurements

The owner warned: other GPU tasks are running in parallel — wall-clock
measurements may be noisy; the final perf measurement of step 8 is accompanied by a note on the
state of the card (and, when possible, is repeated on a free one).

---

# Integration into master (2026-07-08)

Task: `docs/mech_master_integration_task.md`. Context: the mech branch
was based on `f89c53e` — BEFORE the master determinism block (P0 restructuring of
SimTests, D1 canonical layout, D2 **int32 fixed-point acceleration
accumulators**, D3 determinism gates in smoke, G1/G2 goldens).

## Step 1 — merge + D2 adaptation (commit db9ffec)

- `git merge master`: 4 of the 6 expected conflicts merged automatically
  (the Sim vcxprojs, `reaction_execute.cuh` — the sides' edits in different places,
  `world_simulation_manager.cu` — the master edit = D2 decode in the debug dump +
  `0.0f → 0` in the debug zero kernel). By hand: `SimTests/SimTests.vcxproj`
  (master structure + registration of mech_test in scenarios) and
  `SimTests/kernel.cu` (the master deletion accepted; the mech dispatch ported
  to main.cpp).
- **D2 adaptation** (`accel_accum_t` instead of float):
  - `AccelExchange`: the inter-layer sum is INTEGER (`q_f + q_b`), exact and
    associative; the bit-identity of the twins is now by construction, without a
    caveat about fp order. Encode/decode on the pin path are not needed at all.
  - **Axis pinning rebuilt**: `decode(encode(−g)) ≠ −g` under fixed-point
    (quantization) — the old trick "−g cancels g bit-exactly" died. The new scheme =
    STATE RE-PIN: each gap AccelExchange writes to both twins v=0 and
    position=anchor (+ linear accel = encode(−g) to minimize the transient);
    PoseCapture after the last integration for a LIVE axis does not capture
    the position but restores it from the anchor and zeroes v — the anchor is authoritative
    forever, the boundary invariants of scene D (bit-exact center, v==(0,0))
    are preserved exactly. The residual ε-kick is locked in a single substep
    (ε·dt² ≪ ULP of the coordinate — rounds to zero).
  - `T1 TunnelWeigh`: decode of the accumulators before the physical weight.
- **Audit of silent int→float conversions** (the main quiet risk): grep of all
  references to `acceleration_x|_y|angular_acceleration` on the mech side —
  the only points: `accel_exchange_operation.cuh` (int arithmetic ✓),
  `tunnel_weigh_operation.cuh:109` (decode ✓); the controller/persist/tests do not touch
  the accumulators (tests read dumps — WSM decodes into float on the
  host, the format did not change). Clean.

## Step 2 — port of mech_test into the new SimTests (same commit)

- `SimTests/mech_test.cu/.h` → `SimTests/scenarios/` (git mv, history
  preserved); includes → `common/…`; vcxproj + filters (a mirror of the directories).
- Harness: the `expect` lambda additionally writes to `harness::check` (accounting),
  the return — `ok && harness::summary()==0`; ALL artifacts (`mech_*.bin`,
  save directories) are routed through `harness::out_path` INSIDE
  the dump helpers — the call sites did not change (P0.4: git status is clean after a run).
- `main.cpp`: `cmd_mech [soakSecs=60]` + `cmd_mechsoak` in the Command table.
- **`mech 5` added to SMOKE_SET** (owner's decision 2026-07-08; the full
  60 s soak remains the manual/nightly default `mech`).

## Step 3 — gates (2026-07-08, sequential runs from the branch's x64\Release)

- **`SimTests.exe smoke`** (13 entries of the master set + `mech 5`): SMOKE RESULT
  PASS — shmem/saveload/playpause/constactive/genhook/rebuildproto/
  memcheck 6 300/**determinism 0 layout + 50 + cross-process dump×2+cmp**/
  mech 5 (96 asserts / 0 fail, 20.8 s) — all exit=0.
- **Feature smokes**: substances, f10accept, reactval, reactions, coulomb,
  openworld 30, twolayer 30 (ratio 1.97×) — PASS.
- **⚠️ `fieldcore` — FAIL, PRE-EXISTING on master**: the asserts
  "v = N·dt·G·E (<0.1% rel)" (gpu=1.454353e-04 vs want=1.436939e-04, ~1.2%).
  Proof that the merge is not responsible: clean master `4dfc886` fails with
  BIT-IDENTICAL numbers. Diagnosis: D2 quantization of the field kick
  (encode_accel in fields-apply; half a quantum on a small accel ≈ 1.2%) broke the
  0.1% tolerance; fieldcore was not in the gate set of the D block. The field E itself
  converges to the host reference (<0.2% OK). A separate task was opened for the owner
  (relax the tolerance / raise ACCEL_FIXED_SCALE / an exclusion of the field path).
- **`golden check d0_star`**: BIT-EXACT/PASS — the plain physics is untouched by the merge.
- **`saveloadeq`**: BIT-EXACT/PASS.
- **Self-variance (`ljfuse`)**: Water max_rel = 0.000e+00 AND Benzene
  max_rel = 0.000e+00 — **bit-for-bit BOTH substances** (the post-D2 expectation
  is met; the historical 8.9e-07 of Benzene vanished together with the fp order of the
  warp aggregation).
- **`mech` full (60 s soak)**: RESULT PASS, 96/0; perf block: with mech
  1.879 vs without 1.528 ms/upd (×1.23, a small world — a fixed overhead of
  launches; measured on a shared card, see "A note on perf measurements").
- **compute-sanitizer memcheck over `mechsoak 30`**: ERROR SUMMARY:
  0 errors, RESULT PASS (8/0). Launched DIRECTLY
  `CUDA/v13.1/compute-sanitizer/compute-sanitizer.exe` (not .bat).

## Miscellaneous

- Entry No. 4 of the revision summary was corrected (it contradicted the code — final:
  the guard at the event level in the executor, not RWF_PROTECTED in propose).
- `docs/qa_determinism_plan.md` Phase F: a Mech row was added (designed
  near-deterministic; an audit of atomic-cursor consumers — a future module).
- CLAUDE.md (the main checkout, not tracked): the interleave paragraph of the pipeline,
  the mech module, exports, `mech 5` in the smoke list, mech in the determinism SCOPE.
