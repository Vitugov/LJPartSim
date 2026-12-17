# Mech v2 — implementation plan (assignment)

Status: an ASSIGNMENT for the executor. The concept is agreed and recorded in
`docs/mech_v2_design.md` (2026-07-27) — this plan IMPLEMENTS it, the architecture
is not to be revisited. The plan was written with an eye on the real code (cross-checked
2026-07-27: mech_controller, the registry_refresh / accel_exchange / tunnel_*
kernels, WSM insertions, the API chain, mech_persistence, the spawn path, the ledger door
of the thermostat).

The owner's Q&A is closed (2026-07-27):
- mech.json v2 → v3 WITHOUT migration (a loud reject, the precedent of v1→v2);
- the exports `SimAPI_AddAxis/AddPin/AddTunnel` are REMOVED (the Editor run did not
  take place; the ParticleCraft wrappers are rewritten onto AddMechBody);
- the drive is PERSISTED in mech.json;
- a new flow slot in Domain (w_mech) = a layout change = a save-version bump
  (the precedent of w_thermostat) — agreed;
- **О9 (mech is rejected on bond worlds) — OUT OF SCOPE of this package**: lifting
  О9 = the NEXT package (the engine needs bond links for solids;
  the wiring per bond_links_design §4d).

---

## Working mode

- **The question window is at the start.** After reading the assignment the executor asks
  the owner questions; after the command "Go" («Поехали») — autonomous mode.
- **Does not fit the code — revise it yourself**, recording it in the report
  (what did not match, files/lines, options, the choice, why).
- **Does not block — defer it** (mark it, come back at the end).
- **A living report** `docs/mech_v2_report.md` — from step 0, maintained along the way.
- Micro-details (names, field order, private helpers) — decide yourself, note them.

## Goal

Generalize mech to the v2 model (`docs/mech_v2_design.md`):

```
mech body = anchor mask {X,Y,Θ} × payload-per-layer (type|empty)
          × [drive-regulator on one free DOF] × [aperture-circle ⌀d]
```

The axis/pin/tunnel become points of this space; the separate
tunnel class disappears. Plus the client/library boundary: a bulk snapshot
`GetMechObjects`, commands by id only.

## Key engineering decisions (cross-checked with the code; a conflict → revision with
a rationale in the report)

### V1. Registry v3 and the semantics of the payload mask

- `MechBodyHost`: `kind` → `anchor_mask` (bits X|Y|THETA), `type_id` →
  `type_id[2]` (sentinel `MECH_NO_PAYLOAD = -1`), `orientation_raw` = the honest
  theta0 (set at creation), + the drive `{drive_dof, drive_target,
  drive_gain}` (drive_dof: NONE|THETA|X|Y), + `aperture_d` (0 = none).
- `MechBodyGpu`: the type moves into `twin[L]` (per-layer), + the mask, + the drive, +
  the aperture. `MechTunnelHost` DIES — tunnels become bodies
  (the id space is already unified; `remove_object` loses the tunnel branch).
- **Classification of Refresh/Collect by the payload mask**: "fresh_f != fresh_b =
  loss" ([registry_refresh_operation.cuh:81](../Sim/physics/mech/registry_refresh_operation.cuh))
  is redefined: only EXISTING payloads participate; the loss of any
  existing one = DYING; all existing stale = DORMANT; an absent
  layer does not participate. `CollectDying`, `publish_mirror`, the orphan scrub —
  the same revision. A body "aperture without payloads" (`tracked_id == 0`,
  a full anchor): refresh/scrub/collect SKIP it (nothing to lose),
  the DORMANT semantics = the residency of cells (host, as with the v1 tunnel).
- mech.json v3: `{version:3, next_object_id, bodies:[{id, anchor_mask,
  type_front, type_back, x, y, orientation_raw, aperture_d, drive{dof,
  target, gain}, tracked_id}], tombstones:[...]}`. v2 = a loud reject.

### V2. BodyResolve (formerly AccelExchange)

- The file `accel_exchange_operation.cuh` → `body_resolve_operation.cuh`
  (+ .vcxproj/.filters; the branch `kind == AXIS`
  [accel_exchange_operation.cuh:83](../Sim/physics/mech/accel_exchange_operation.cuh)
  is replaced with mask-driven logic):
  - masked X/Y: the linear part = encode(−g) (gravity
    is added by the integrator AFTER — the existing trick) + a re-pin
    v=0 / position=anchor, PER COMPONENT by the mask (a rail {X}: only
    x is pinned, y is free);
  - masked Θ: ω=0 + orientation=anchor (`pose_orientation`
    becomes the authoritative field) — the same re-pin trick;
  - free DOFs: **Σ-weighted recombination**
    `a* = (m_A·a_A + m_B·a_B)/(m_A+m_B)`, `α* = (I_A·α_A + I_B·α_B)/(I_A+I_B)`;
    m, I — `lookups.molecule_inverse_mass` / `inverse_moment_of_inertia`
    (LookupTables is already a kernel parameter; the precedent of reading — rescale_and_book,
    [thermostat_apply.cuh:104](../Sim/physics/tools/thermostat_apply.cuh));
    the same-type path = the integer `(sum)>>1` (deterministic
    rounding; one thread computes once, writes to both — the bit-identity of
    the payloads is preserved);
  - a one-payload body: no exchange (its own acceleration stands), constraints
    and the drive apply.
- The `RegistryRefresh` v-restoration of the axis
  ([registry_refresh_operation.cuh:116](../Sim/physics/mech/registry_refresh_operation.cuh))
  is generalized by the mask: masked linear components of v → 0, masked Θ → ω=0.
- The kernel's header constitution is rewritten HONESTLY: the D2 note "a pure
  integer sum" holds only for the same-type path; the weighted path is
  determinism without int-exactness (one thread, one write).

### V3. Drive

- API: `SimAPI_SetMechDrive(id, dof, target, gain)` /
  `SimAPI_ClearMechDrive(id)` → `MainController::post_mech` → the new
  `MechCommand::Op::SetDrive/ClearDrive` → the controller's owner mutations →
  a point upload into the GPU slot (the model is `upload_body`, a null-stream memcpy).
- Validation on Set (a loud reject + a sticky error): the id exists and is not
  condemned; `dof ∉ anchor_mask`; the stability ceiling
  `gain·TIME_STEP·inv_I_body ≤ MECH_DRIVE_STABILITY_CAP` (constexpr in
  mech_config.h; inv_I_body from the Σ of masses/inertias of the payload types).
- BodyResolve: the regulator term `c·(target − current)/Σm` (or /ΣI)
  is added to a_sum BEFORE the write. The units of target = the units of molecule velocities/ω
  (the thermostat convention: targets = velocities).
- **The w_mech ledger**: the work per sub-step is computed analytically IN THE SAME
  kernel — `dE = F_ext·v_new·dt` (`v_new = v + a_sum·dt` is known on the spot;
  for Θ: `τ·ω_new·dt`), booked via `meter_book_flow` into a NEW slot
  `Domain.meter_w_mech` (next to `meter_w_thermostat`; the gate = the workspace
  field `measurement.flow_on`, as with the thermostat). Booking ONCE per
  body — into the domain of the front payload (for a one-payload body — of its layer); the closure of
  the meter = the sum of layers (the inter-layer energy transfer by mech is already marked
  WFLAG_MECH). The w_mech column in the W record + the `meter_file.h` decoder +
  a bump of the meter file version.
- The Domain layout changes (a new int64 slot) → **a save-version bump** per
  the precedent of w_thermostat (d58195f) — old saves break, agreed.
- Persistence: the drive fields in mech.json v3 (already in the V1 schema); load
  restores the drive into the GPU slot.

### V4. Creation API + telemetry

- `SimAPI_AddMechBody(cx, cy, theta0, anchorMask, typeFront, typeBack,
  apertureD)` → id | 0. Compositional validation (owner-side, order:
  structural first, then residency):
  - at least one payload OR (an aperture AND the full mask {X,Y,Θ});
  - two payloads ⇒ two_layers; an aperture ⇒ two_layers;
  - `0 < apertureD ≤ min(domains::WIDTH, HEIGHT)` (when present);
  - the types are valid; the point is in the active set; the registry cap.
  The old exports AddAxis/AddPin/AddTunnel are REMOVED (+ the sim_api.h doc,
  + rewrite the ParticleCraft wrappers).
- theta0: travels in `SpawnMoleculeRequest.orientation` (the field ALREADY exists,
  [SpawnStructures.sdef:7](../Sim/SharedDefs/SpawnStructures.sdef)) — currently the
  controller passes 0 ([mech_controller.cu:140](../Sim/orchestration/controllers/mech_controller.cu));
  and into `entry.twin[L].pose_orientation` (the Θ anchor).
- **PoseStamp** (telemetry): a micro-kernel in the trailing slot AFTER the
  finalize refresh (next to CollectDying) stamps into the registry the current pose
  of live bodies with payloads: position bits + domain grid + orientation + ω
  (by tracked entry). The mirror (`enqueue_readback`) already carries the registry —
  the rework is zero.
- `SimAPI_GetMechObjects(MechObjectInfo* buffer, int capacity) → count`:
  reads the host mirror (staleness of 1 update — document it); world
  coordinates = grid·(WIDTH,HEIGHT) + local (host math,
  the GlobalPosition inverse). `MechObjectInfo` — a new interop structure in
  SharedDefs (.sdef! → regeneration + a new Sim.dll is mandatory).
- NOTE: the snapshot call is NOT through the inbox (a read of the owner's host state —
  the precedent boundary is refined as found: if the host mirror lives on the
  owner thread, the export goes through the existing mechanism of synchronous
  reads; record the choice in the report).

### V5. Aperture (a circle, mobility)

- `MechTunnelEntry` → a coverage record `{domain_idx, cell_grid (int2),
  body_slot, body_id}`; the local rect GOES AWAY (an r² test on the device).
- Host resolution of the coverage (`refresh_runtime`, called on every inbox drain —
  the cadence is already once per update):
  - anchored apertures: as today — event-driven (`m_residency_dirty`),
    the bounding box of the circle from the anchor;
  - mobile: EVERY refresh — a conservative bounding box from the stale pose
    of the host mirror with a margin `d/2 + MECH_APERTURE_COVER_MARGIN` (constexpr:
    ≥ VELOCITY_LIMIT·TUNNEL_DT_UPDATE·2 — two "epochs" of the mirror's staleness);
    no mobile apertures → a cheap skip.
  - **THE DETERMINISM INVARIANT (load-bearing, write it into the header of the resolution): the coverage is
    only a GATE for launching the scans; the physics of the jump depends EXCLUSIVELY on the
    device state.** Conservativeness (extra cells) does not change the physics;
    depending on the async mirror is FORBIDDEN for anything except the composition of cells.
- T1 ([tunnel_weigh_operation.cuh](../Sim/physics/mech/tunnel_weigh_operation.cuh)):
  `rect_contains` → an r² test from the **device-fresh centre**: the body by
  `body_slot` → the payload of this layer (tracked entry → domain_idx, slot →
  `molecules.position`) or the anchor (an aperture without payloads); translation into the
  frame of the cell — a shift `(grid_of_carrier − cell_grid)·(WIDTH,HEIGHT)`.
  ⚠️ A device-accessible grid position of a domain by domain_idx is needed — STEP-0
  CHECK: whether it exists in the bridge/accessor (`active_domains_bridge.h`,
  CurrentDomainsData); if not — extend the coverage record (the host knows the grid
  of both sides only for anchored ones; for mobile ones the carrier's grid MUST
  be a device fact — otherwise via neighbors transitions; record the choice in the report).
- The intersection rule: min body_id (it was min tunnel_id — the same line);
  the carrier exclusion: `tracked_id != 0` (already present,
  [tunnel_weigh_operation.cuh:132](../Sim/physics/mech/tunnel_weigh_operation.cuh)).
  The draw salt: body_id (formerly tunnel_id — the same role).
- T2/T3, the buffers, backpressure — NOT TOUCHED.

### V6. Energy and determinism gates (cross-cutting)

- Determinism: all mech kernels — one thread per body/coverage record,
  canonical order; new writes into the accumulators only through the
  encode helpers; the determinism smoke is green after EVERY step.
- Energy: the w_mech closure modelled on the thermostat's NVT gate (a comparable
  bar, ~units of %/scene; do NOT fit the bar to noise — first
  soften the scene, a feedback rule).

### V7. Single-layer worlds — the LAST step (owner's decision)

- The registry and the buffers are always allocated
  ([mech_controller.cu:45](../Sim/orchestration/controllers/mech_controller.cu) —
  lifting the invariant "only two_layers"; the bytes are negligible, note in the report);
- `reject_one_layer_mech` DIES ([sim_api.cpp:402](../Sim/orchestration/api/sim_api.cpp)) —
  replaced by the per-layer validation of V4 (two-payload/aperture ⇒
  two_layers, one-payload ⇒ the layer exists);
- load of mech.json into a single-layer world: bodies with a payload of a nonexistent layer —
  a loud drop (the existing branch is generalized);
- WSM: the mech drive branches must live in the single-layer path too (today mech
  is tied to the two-layer interleave — check the `c.mech_on` gates in
  the single-layer drive; BodyResolve in a single-layer world = constraints
  and drive only).

## Order of steps (= the order of commits; the tree is green after each)

0. **Reading the code — DONE 2026-07-27 by the planning session** (the owner's
   decision: do not leave it to the executor). The results are in
   `docs/mech_v2_report.md` §step-0. The outcomes of the checks: (а) the device map
   domain_idx→grid EXISTS (`m_wiring.offsets`, the precedent of the energy meter);
   (б) GetMechObjects = a synchronous inbox command `MechCommand::Op::Query`
   with an out buffer (the precedents post_mech + DebugCommand); (в) the save version =
   `save_config.h::DOMAIN_CONTENT_VERSION` 1→2 + a History line.
   No questions for the owner arose; the question window is CLOSED by the report.
   The executor MUST re-read the report §step-0 before step 1 (also there:
   the theta0 path, a replica of the clamp for booking w_mech, the coverage capacity 256 +
   the validation d ≤ min(W,H) − 2·MARGIN, the extension of MechCommand,
   the reusable mech_test helpers).
1. **Registry v3 (V1)** — data and classification, BEHAVIOUR DOES NOT CHANGE:
   the legacy mapping (axis = {X,Y}+twins of one type, pin = ∅+twins,
   tunnel = {X,Y,Θ}+aperture+no payloads), BodyResolve for now = the old
   AccelExchange (the branch by the mask "{X,Y} and twins" == the old AXIS path).
   mech.json v3. GATE: **bit-for-bit** two-layer scenes (a dump comparison before/
   after the commit), smoke, mech 5, a save/load v3 round trip, a reject of a v2 file.
2. **BodyResolve (V2)**: the mask + Σ-weighting + Θ re-pin. Recalibration of the
   bars of the mech test (the response of twins ×½ — EXPECTED, the Σ convention).
   GATE: mech scenes, the determinism triple, smoke, single-layer self-variance
   bit-for-bit (mech is dormant — zero influence).
3. **Drive (V3)**: Set/Clear + the regulator + the w_mech slot/column/decoder +
   the save-version bump + drive persistence. GATE: a drive scene (acceleration ~I/c,
   a dynamometer τ=c·ω), the w_mech closure of the meter, determinism ×2, smoke,
   saveload with a live drive (it spins after load).
4. **API + telemetry (V4)**: AddMechBody + removal of the old exports +
   theta0 + PoseStamp + GetMechObjects + MechObjectInfo.sdef + ParticleCraft wrappers.
   GATE: smoke, C# compilation, a telemetry scene (the pin's pose is tracked,
   a dead one vanishes from the snapshot), the validation reject matrix.
5. **Aperture (V5)**: a circle + coverage merging + mobility. GATE:
   tunnel invariants on circles (the sum of molecules is invariant, the hot
   side flows faster, backpressure logs), a mobile portal scene
   (a portal on a pin: jumps only inside the circle, the carrier does not jump, decay =
   collapse), determinism ×2, smoke.
6. **Generalized scenes + finalization (V6)**: a mixed-type body (weighted
   resolve — the centre of masses/inertias is honest), a one-payload crank in a
   two-layer world (layer B is empty — it does not hinder the pusher), the θ0 phase, CLAUDE.md
   (the ring: AccelExchange→BodyResolve, the smoke set, the API list), the ParticleCraft final,
   a return to the deferred.
7. **Single-layer worlds (V7)**. GATE: anchor/rail/drive in a single-layer world,
   the reject matrix, the full smoke, single-layer self-variance with a DORMANT
   mech bit-for-bit.

## Verification

- **Smoke set** (from `x64\Release`, the current SMOKE_SET) — after steps 1, 3,
  5, 7. Extending SMOKE_SET with new scenes — the owner's decision
  at finalization (propose in the report).
- **Determinism**: the determinism triple after each step with physics (2, 3,
  5); single-layer self-variance after 2 and 7.
- **Goldens**: `golden check` of all names after steps 2, 3, 5 — mech is
  dormant in them, a delta = a regression. The save-version bump (step 3) may break
  `saveloadeq` — if the format is incompatible, regeneration ONLY with
  an explanation in the commit message (the goldens rule).
- **Perf**: wall-clock of a two-layer scene of 10 bodies + 2 apertures vs without — on
  a free card, into the report (ncu is not required — micro-kernels; the disabled delta
  must be zero: the `mech_on`/latch gates are untouched).
- **Soak**: ≥ 1 min wall-clock with a dozen bodies (drives + mobile
  apertures) + compute-sanitizer on top (the mechsoak target).

## Files

```
Create/rename (= registration in .vcxproj + .filters, mirroring the directories):
Sim/physics/mech/body_resolve_operation.cuh   # ← accel_exchange_operation.cuh
Sim/physics/mech/pose_stamp_operation.cuh     # V4 (or in registry_refresh — to be decided)
Sim/SharedDefs/MechStructures.sdef            # MechObjectInfo (V4)
docs/mech_v2_report.md                        # the living report

Edits:
Sim/core/configs/mech_config.h                # masks, sentinels, DRIVE_STABILITY_CAP, COVER_MARGIN
Sim/physics/mech/mech_state.h                 # V1 PODs
Sim/physics/mech/registry_refresh_operation.cuh  # payload mask, Θ-restore
Sim/physics/mech/tunnel_weigh_operation.cuh   # r² test, device centre
Sim/orchestration/controllers/mech_controller.h/.cu  # V1/V3/V4/V5
Sim/orchestration/controllers/mech_persistence.h/.cpp  # v3
Sim/orchestration/controllers/command_inbox.h # SetDrive/ClearDrive ops
Sim/orchestration/controllers/main_controller.h/.cu  # dispatch
Sim/orchestration/api/sim_api.h/.cpp, Sim.h/.cu      # V4 (add/remove of exports)
Sim/physics/world_simulation_manager.cu       # BodyResolve/PoseStamp calls
Sim/data_set/structures/domain.h              # meter_w_mech slot (V3)
Sim/physics/measurement/*                     # the w_mech column, Finalize
SimTests/common/meter_file.h                  # decoder
SimTests/scenarios/mech_test.cu               # all new scenes
shared_structures.h                           # composition of the new .sdef
ParticleCraft (companion)                     # wrappers AddMechBody/Drive/Get
```

## ⚠️ Build — firmly confirmed pitfalls

- **Stale kernels**: ANY edit of a `.cuh`/header → touch the instantiating `.cu`
  (`Sim/physics/world_simulation_manager.cu` + `SimTests/kernel.cu` /
  `mech_test.cu`) BEFORE `/t:Build`; verify by `ptxas -v`. An edit of
  `domain.h` / `.sdef` / the KernelDataSet class → a full Rebuild.
- MSBuild strictly VS2022 (NOT vswhere/VS18):
  `"C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release /p:Platform=x64`
- Smokes — from `x64\Release`. Remove-Item separately from Program-Files paths;
  do not kill other people's processes.

## The executor's report (mandatory, kept along the way)

`docs/mech_v2_report.md`: a chronology by step (commit, the actual outputs
of the gates — what failed as it is); ALL forks/revisions against V1–V7 and against
the design doc (files/lines, options, the choice); the step-0 checks (а)–(в) with
the results; the deferred; micro-details; a final block — the status of the steps,
the perf measurement, the list of commits, the acceptor's checklist.

## Commits

Straight into master, by steps, short messages modelled on the history
(`mech: v2 step N — ...`), WITHOUT Co-Authored-By and attribution trailers.
Do not push without the owner's command.
