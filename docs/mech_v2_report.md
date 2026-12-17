# Mech v2 — live executor report

Plan: `docs/mech_v2_plan.md`; concept: `docs/mech_v2_design.md`.

---

## Step 0 — DONE 2026-07-27 (by the planning session, the owner's decision
"do not leave it to the executor")

Read: mech_controller.h/.cu, mech_state.h, mech_config.h,
the registry_refresh / accel_exchange / tunnel_weigh / tunnel_commit kernels,
the WSM mech points, command_inbox (MechCommand + drain_all), main_controller
(post_mech, drain), the sim_api mech section, mech_persistence.h,
SpawnStructures.sdef, domain_content_editor (spawn path), thermostat_apply
(rescale_and_book), domain.h (meter slots), save_config.h,
molecules_integration_operation (clamps), infinite_gpu_world.h
(RawActiveView), domain_offset.h, active_domains_bridge.h, the skeleton of
mech_test.cu.

### Check (а): device map domain_idx→grid — EXISTS, zero new infrastructure

`igw::DomainOffsets` ("Domain position in the world grid", domain_offset.h)
is available on the device via `RawActiveView.offsets`, ALREADY passed into the WSM
wiring (`m_wiring.offsets`, world_simulation_manager.h:32) and ALREADY
consumed by kernels — precedent: the energy meter,
`offsets[domain_idx]->domain_offset` (energymeter_phase.cuh:121).
For the r² test of the mobile aperture T1 simply receives `offsets` as a parameter
(like the energy meter): the centre in the frame of the cell = the carrier's local position +
`(offsets[carrier_dom] − offsets[cell])·(WIDTH,HEIGHT)`.

### Check (б): the GetMechObjects channel — a synchronous inbox command (a ready precedent)

All mech mutations are ALREADY synchronous via promise/future:
`MainController::post_mech` posts a `MechCommand` and blocks on
`done.get()` (main_controller.cu:167-176) — the owner drains on every
iteration, on pause it wakes up from the post (`wait_for_activity`). For reading
there is a second precedent — `DebugCommand` with an out pointer (`void* out`,
command_inbox.h:71). DECISION: `MechCommand::Op::Query {out, capacity}` →
the owner fills the buffer from the host mirror + the host registry on its own thread,
the promise returns count. Latency = one drain (ms class) — enough for
UI polling; a separate published channel under a mutex is NOT needed
(64 records).

### Check (в): save-version bump — save_config.h, mechanism confirmed

`core::config::save::DOMAIN_CONTENT_VERSION` (= 1) — "the ONE place the
domain content schema version is bumped"; it is stamped into
`WorldDesc.content_version` (simulation_initializer.cu:405) → every
.spp page; Load rejects a mismatch LOUDLY, without migration (the owner's decision
in the file header). Plan step 3: bump 1 → 2 + a line in History
("2 — mech v2: Domain gains meter_w_mech flow slot"). Goldens are not
affected (state dumps, not .spp; the physics of plain scenes does not change);
`saveloadeq` is self-consistent (save+load by one binary).

### Additional findings

- **theta0 — the path is confirmed to the bottom**: `SpawnMoleculeRequest.orientation`
  exists (SpawnStructures.sdef:7) and the editor carries it to the spawn buffer
  (domain_content_editor.cu:116, :139). Right now mech passes 0
  (mech_controller.cu:140-142) — the fix = substitute theta0.
- **Integrator clamps and the honesty of the w_mech booking**: the integrator clamps
  the full sum of accelerations (`clamp_acceleration`), then the velocity
  (VELOCITY_LIMIT) and ω (molecules_integration_operation.cuh:109-151).
  The booking in the resolve kernel computes `v_new` with a REPLICA of `clamp_acceleration`
  (helpers in acceleration_helpers.cuh, a pure function); the velocity-clamp
  mode remains a documented caveat (the gate scenes keep
  the clamps disengaged — the precedent of treating caps in u_lj).
- **T2/T3 confirmed untouched**: T2 does not know rects (input =
  `jump_proposals (domain, slot)`), serial order by ascending
  slots, skip of those that left beyond the domain boundary, backpressure with a log —
  all of it lives without edits for any zone shape.
- **Coverage capacity**: right now `MAX_TUNNELS*4 = 128` records; in v2
  the aperture may be carried by ≤ MAX_BODIES = 64 bodies → 256 records GIVEN validation
  `d ≤ min(WIDTH, HEIGHT) − 2·MECH_APERTURE_COVER_MARGIN` (guarantees that the
  bbox of the mobile aperture ≤ the domain size ⇒ footprint ≤ 2×2 ⇒ 4 cells
  per body). MICRO-DEVIATION from the design doc ("d ≤ domain size"):
  minus ~a few units out of 75 — accepted here, not entered into §7 of the doc.
- **MechCommand**: extension `Op::{AddBody, SetDrive, ClearDrive,
  Query}` + fields (theta0, mask, types×2, aperture_d, drive, out/capacity);
  the old Op::{AddTunnel, AddAxis, AddPin} die together with the exports.
- **mech_test.cu**: the helpers are reusable for all new scenes
  (init_world, spawn_gas/spawn_stream, probe_body, layers_bit_identical,
  settle_active); the scene catalog already contains a two-site rotor TYPE_R —
  a ready torque receiver for drive scenes.

### Questions to the owner

NONE AROSE: all three step-0 checks were closed by the existing
infrastructure (offsets in wiring, the inbox promise channel, save_config.h);
the reading revealed no complex forks. The executor starts from step 1;
the question window of step 0 is considered closed by this report.

---

## Step 1 — DONE (registry v3; behaviour unchanged, bit-for-bit gate green)

Commit: `mech: v2 step 1 — generalized registry (anchor mask, payload per layer, aperture as a body, mech.json v3)`.

### What was done

- `mech_state.h`: `MechKind` DIED → bits `MECH_ANCHOR_{X,Y,THETA}`
  (+ `LINEAR`/`ALL`); `MECH_NO_PAYLOAD = -1`; the drive POD
  `MechDrive{dof,target,gain}` + `MechDriveDof`; `MechBodyHost` = mask +
  `type_id[2]` + aperture + drive; `MechTwinGpu.pad` → `int type_id`;
  `MechBodyGpu` = state/mask/object_id/tracked_id/aperture_d/drive/twin[2]
  (aperture and drive — zero until steps 5/3); `MechTunnelHost` REMOVED;
  `MechTunnelEntry.tunnel_id` → `body_id`; helper `mech_has_payload`.
- `mech_config.h`: `MAX_TUNNELS` DIED; `MAX_APERTURE_CELLS = MAX_BODIES*4 =
  256` (coverage capacity from §step-0).
- `registry_refresh_operation.cuh`: classification by the payload mask —
  only existing ones vote (`all_fresh` → ALIVE; `any_fresh` in the
  presence of a stale one → DYING; all stale → DORMANT); a body without payloads is
  skipped by refresh/scrub/collect; `CollectDying` collects only the
  existing sides; re-pin of the axis velocity → by `mask & LINEAR`.
- `accel_exchange_operation.cuh`: branch `kind==AXIS` → `mask & LINEAR`,
  bodies without BOTH payloads are skipped (step 2 = BodyResolve); the header
  is marked as transitional.
- `mech_controller.h/.cu`: the tunnel registry is merged into the bodies — a single
  `create_body(mask, cx, cy, type_f, type_b, aperture_rect)`; the v1 entry points
  remained as presets (`add_aperture`, `add_body(mask,…)`); `spawn_twins` →
  `spawn_payloads` (a loop over existing payloads, a tombstone only if
  something has already been born); `compose_entry` (common to creation and loading);
  `remove_object` — the branch "a body without payloads" = immediate release of the
  slot (the v1 tunnel semantics); the coverage in `refresh_runtime` is built from
  bodies with an aperture (+ cap 256); counters `body_count` /
  `payload_body_count` / `aperture_count`.
- `mech_persistence.*`: mech.json v3 — ONE list of bodies (`anchor_mask`,
  `type_front`/`type_back`, `aperture`, `drive`), v2 = a loud reject.
- `main_controller.cu`: the old Ops (AddTunnel/AddAxis/AddPin) are mapped to
  presets (masks `ALL`/`LINEAR`/`0`), the API surface is untouched (step 4).

### Gates (actual outputs)

| Gate | Result |
|---|---|
| Bit-for-bit two-layer scene (before/after) | **PASS** — new fixture `mech fixture <tag>`: layer 0 digest `6f78489690c3c931` (2919 B), layer 1 `aa32289c71f58868` (2325 B) before and after; `fc /b` — "no differences" on both files |
| Reproducibility of the fixture itself (2 processes on the base binary) | PASS (the same digests) |
| `mech 5` | **PASS**, 109 checks / 0 (was 101/1: the only fail — a capacity expectation, see below); the tunnel flow is byte for byte the same (`mid f=191 b=5, end f=160 b=36`) |
| save/load v3 round-trip + schema | PASS (new tripwires: `"version": 3`, no `"tunnels"`, `aperture` present, `type_front`/`type_back` present) |
| reject of a v2 file | PASS (the world loads, the registry is empty) |
| Full smoke (21 entries) | **PASS** |

Perf from scene J (informational, the card is not free): 1.87 ms/upd soak;
with mech 1.94 vs without 1.50 (×1.29) — within the earlier observations.

### Forks and revisions against the plan

1. **THE APERTURE OF STEP 1 = A TRANSITIONAL RECT, not `aperture_d`** (a deviation from
   the V1 scheme of mech.json). Reason: the gate of step 1 is bit for bit, while replacing
   a rectangle with a circle CHANGES the set of molecules in the zone (scenes H/I/J
   drive real rectangles, including 8..67 and a non-square
   50,10..120,70). Storing the centre+half-sizes is impossible: `cx − w/2` in double does not
   reproduce `x1` bit for bit, and the local rect goes to the device as
   float — a risk of flipping membership at the boundary. Therefore
   `MechBodyHost` carries `has_aperture + ap_x1..ap_y2`, the coverage resolve is
   the previous code LETTER FOR LETTER. Cost: at step 5 (circle ⌀d + mobility) the schema of
   mech.json is bumped a SECOND time (v3 → v4, also a loud reject without
   migration). For the owner: two bumps inside the package, both are a dev format, it never
   went outside.
2. **Single-payload bodies: loss ≡ paging** (a clarification of the V1 semantics).
   The plan: "loss of any existing one = DYING; all existing stale =
   DORMANT". For a body with ONE payload these two conditions coincide, and
   "the molecule died" cannot be distinguished from "the domain was unloaded" by the freshness of the table.
   The conservative branch is chosen: such a body is parked as DORMANT
   (never drained "just in case" — the matter may lie
   on disk), cured by `RemoveMechObject` — exactly the open-boundary precedent
   of v1. Recorded in the header of `registry_refresh_operation.cuh`.
   **A TAIL FOR STEP 5**: a mobile portal = 1 payload + aperture; a DORMANT
   zombie with host coverage will keep pulling jumps from the stale pose —
   the aperture coverage must skip bodies in the DORMANT/DYING state
   (the host already has the `dormant`/`dying` flags). Without this the "collapse of the
   portal on decay" from design §7 is not fulfilled.
3. **The mask bits live in `mech_state.h`, not in `mech_config.h`** (the V1 plan
   mentioned config). Rationale: this is the state vocabulary next to
   `MechBodyState`/`MECH_NO_PAYLOAD`, while `mech_config.h` holds capacities and
   physical constants; `mech_state.h` includes config anyway. The constants
   of step 3/5 (`DRIVE_STABILITY_CAP`, `COVER_MARGIN`) will go to config.
4. **The launch gate — by payload bodies**: `m_tick.body_count =
   payload_body_count()`, `has_content()` — also. Otherwise an aperture body outside the
   active set (0 coverage cells) would for the first time in history raise the
   mech latch and launch refresh/scrub "idle": bit for bit this is
   safe, but it breaks the invariant "dormant = zero launches". Thus v1 dormancy
   is preserved verbatim.
5. **The `tunnel_*` names in `MechTickInput` are left** (`tunnel_entries`,
   `tunnel_entry_count`, `tunnel_removals`): the renaming to `aperture_*`
   will go with step 5 together with the change of the coverage record itself — so that the diffs
   of the steps stay readable. Inside the record only
   `tunnel_id → body_id` is renamed (there the VALUE changed — it is a body id).

### Micro-details

- `MechBodyGpu` = 88 B (state/mask/object_id/tracked_id/aperture_d/drive/
  pad[2] + two `MechTwinGpu` of 24 B each); the host mirror and D2H did not change.
- The order of validation in `create_body` — as in v1 (capacity → types → residency),
  the reject matrix of the test did not shift.
- The aperture body is assigned the CENTRE of the rectangle as its "installation point"
  (a pose anchor is needed for step 5); residency is still checked over the
  whole rectangle.

### New test surface

- **`SimTests.exe mech fixture <tag>`** — one fixed two-layer
  scene (axis TYPE_R + pin TYPE_B + aperture 8..67 + gas in both layers,
  200 updates) → dumps `test_out/<tag>_{0,1}.bin` + an FNV digest in stdout.
  Physics advances ONLY via `SimAPI_Update` (the active set's polls do not
  step), so the dumps are reproducible cross-process — this is the
  bit gate of the refactoring steps. A proposal to the owner: keep it permanently
  (do not drag it into SMOKE_SET — it checks no assertions, only bytes).
- `mech`: the capacity expectation `MAX_BODIES − 1` → `− 2` (in the single registry the slot
  is also occupied by the aperture body t1 — a change of semantics BY DESIGN, not fitting);
  Scene B received 4 tripwires of the v3 schema and a leg "downgrade to v2 →
  registry empty".

---

## Step 2 — DONE (BodyResolve: mask per component + Σ-weighting + Θ-re-pin)

Commit: `mech: v2 step 2 — BodyResolve (Σ-convention, per-component anchors, Θ-re-pin); golden mech_tunnel overwritten`.

### What was done

- `accel_exchange_operation.cuh` → **`body_resolve_operation.cuh`**
  (+ `Sim.vcxproj`/`.filters`, WSM: include, `rec_accel_exchange` →
  `rec_body_resolve`, the phase record `mech.body_resolve`,
  `AccelExchangeLaunch` → `BodyResolveLaunch`).
- **Σ-recombination of free DOFs** through INVERSE weights:
  `x* = (inv_B·x_A + inv_A·x_B)/(inv_A + inv_B)` (helper `mech_sigma_mix`).
  The form is chosen deliberately: no division by `inv` is needed, and a zero inverse
  inertia (`inv_I = 0` — how the catalog writes "the molecule does not rotate")
  stays finite and gives a physically correct answer (a composite body with
  a non-rotatable payload does not spin). The same-type path is the INTEGER
  `(q_A + q_B) >> 1` (exact, order-independent; D2 purity of v1 is preserved),
  the different-type path — float weights + re-encode (determinism comes from "one thread —
  one value — a write to all payloads", not from precision).
- **Per-component anchors**: `mask&X` / `mask&Y` → the accumulator component
  = `encode(−g)`, `v.<c> = 0`, `pos.<c> = anchor.<c>`; `mask&THETA` →
  `qw = 0`, `ω = 0`, `orientation := pose_orientation` (the field became
  AUTHORITATIVE). A single-payload body: nothing to mix — its own dynamics,
  the constraints are applied.
- **Why the local anchor need not be translated between domains**
  (recorded in the kernel header): local frames differ by
  `(grid.x·WIDTH, grid.y·HEIGHT)`, i.e. the local value of a COMPONENT
  changes only if its grid index changed — and that requires
  motion along it, which a masked component does not have. A rail
  {X} moving along Y is pinned exactly; `offsets` are not needed in the kernel.
- `RegistryRefresh`: restoring the zero — per component + `ω = 0` for
  the masked Θ.
- The kernel header is rewritten HONESTLY (a V2 requirement): D2 precision is claimed
  only for the same-type path.

### Gates (actual outputs)

| Gate | Result |
|---|---|
| **Σ-convention quantitatively** (new scene K) | **PASS**: an isolated body under a force hand in ONE layer — the twin `vx = 1.138904`, a single molecule of the same type `vx = 2.280628`, **ratio 0.4994** (theory 0.5; deviation 0.06% = the hand profile at a slightly different offset). In v1 the ratio would have been 1.0 |
| `mech` (all scenes) | **PASS** 103/0 without soak, 109/0 with soak — the thresholds D/E/F/G survived the ×½ response without softening (the pin still crosses the domain boundary in 300 upd) |
| Determinism triple (`0 layout`, `50`, cross-process dump+cmp) | PASS (in smoke) |
| Single-layer self-variance with dormant mech | PASS (the same smoke records — plain pipeline bit for bit) |
| Fixture ×2 (2 processes) | PASS, new digests: layer 0 `3d836706dfbae59f` (2688 B), layer 1 `33c1195563a89c57` (2556 B) — CHANGED relative to step 1 (proof that the new physics is really in the binary, and not stale kernels) |
| Full smoke (21) | **PASS** |
| Goldens `d0_star`, `react_energy` | **BIT-EXACT/PASS** (mech is dormant in them — no delta, as required) |
| Golden `mech_tunnel` | **FAILED → OVERWRITTEN** (see below) |

### Golden `mech_tunnel` — overwrite with an explanation

The golden's scene contains an AXIS (rotor R) and a PIN (B) in a chaotic gas, 320
updates. The Σ-convention halves the response of both two-payload bodies →
their collisions with the gas diverge → by the 320th update the whole
layout diverges (24 mismatched elements, domain counters "21 vs 20", "16 vs
18", etc. — chaotic smearing, not a local breakage).

This is EXACTLY the case where the golden rule permits regeneration:
the physics was changed deliberately and agreed with the owner (Σ-convention,
design §4). The confirmation that the cause is the convention and not a defect is
the analytic scene K (ratio 0.4994 against a theoretical 0.5) and
the unchanged state of both mech-independent goldens. The golden is overwritten,
the reason is duplicated in the commit message; after the overwrite `check`
BIT-EXACT/PASS. The validity of the scene is preserved (`back gas 109/232`, both
twins alive).

### Forks

None: V2 is implemented to the letter. The only substantive detail that
was not in the plan is the form of Σ-mixing through inverse weights (see above):
the direct form `(m_A a_A + m_B a_B)/(m_A+m_B)` would require `m = 1/inv_m`
and would divide by zero on non-rotatable types (`inv_I = 0` — the regular value
of single-site molecules of the catalog).

### Tail

- The drive (step 3) is added as ONE term into `qx/qy/qw` before the write —
  the place is prepared (item 2 of the kernel), the w_mech booking will sit there too.

---

## Step 3 — DONE (drive: regulator, API, w_mech ledger, persistence)

Commit: `mech: v2 step 3 — drive (regulator on a free DOF, w_mech in the ledger, persistence)`.

### What was done

- **Kernel** (`body_resolve_operation.cuh`, item 1b): one regulator per body,
  `F = c·(target − v)` / `τ = c·(target − ω)`; the body's acceleration = force/Σm
  (Σ over existing payloads) — every payload gets the same
  increment, the composite accelerates as one body of mass Σm. Gate: `dof` is not
  masked (defense-in-depth for the validation on Set).
- **w_mech ledger**: a new slot `Domain.meter_w_mech`, a door
  `meter_book_flow`, the gate `workspaces.…measurement.flow_on` (as for the
  thermostat), booking ONCE per body — into the domain of the first payload;
  summation in `meter_finalize_kernel` (new kind 12 → `W_W_MECH`).
- **API**: `SimAPI_SetMechDrive(id, dof, target, gain)` /
  `SimAPI_ClearMechDrive(id)` → `MechCommand::Op::{SetDrive,ClearDrive}` →
  `MechController::set_drive/clear_drive`. Validation on Set: the id exists and
  is not condemned; `dof ∉ anchor_mask`; `gain > 0`, arguments finite; the body
  IS CAPABLE of this DOF (Σm/ΣI > 0 — a pin of a single-site type gets
  a loud reject on Θ); the ceiling `gain·dt/Σ ≤ DRIVE_STABILITY_CAP = 0.25`
  (a quarter of the divergence point of the explicit relaxation).
- **Persistence**: the drive fields were already in the v3 schema; `compose_entry` restores them
  on load.

### Gates (actual outputs)

| Gate | Result |
|---|---|
| Spin-up by the I/c law (scene L) | **PASS, hit the theory to the 4th digit**: ω(τ) = 1.2646 (theory 1.2642), ω(3τ) = 1.9006 (theory 1.9004) at Σ_I = 320, c = 320 (τ = 100 upd) |
| Dynamometer/brake (target = 0) | PASS: ω = 0.09448 over 3τ (theory 0.09465) |
| Releasing the drive | PASS: ω freezes BIT FOR BIT (isolated body, zero torque) |
| Bit identity of the payloads under the drive | PASS (`angvel_raw` matches) |
| Drive reject matrix | PASS: unknown id, an ANCHORED dof (axis×X), dof outside 1..3, gain ≤ 0, gain above the ceiling — all 0 + sticky |
| **Closure of the w_mech ledger** (scene M, meter, isolated rotor) | **PASS: dE_total 614.4073 vs w_mech 614.8939, residual −0.4866 = −0.079%** (threshold 1%) |
| Drive persistence (scene L2) | PASS: `"drive"` in mech.json; after load the rotor continues spinning up (ω 0.7872 → 1.8360 over 200 upd) |
| Determinism with a LIVE drive (fixture `mech fixture <tag> drive`, 2 processes) | **PASS**: `ea51951b84741743` / `b7b4d86a091864a6` twice |
| Dormant fixture (without the drive) | **PASS, the digests of step 2 did not shift** (`3d836706dfbae59f`/`33c1195563a89c57`) — the drive did not leak into the dormant path |
| Goldens (all three) | **BIT-EXACT/PASS** (including `mech_tunnel`, overwritten at step 2) |
| `mech` | PASS 135/0 |
| Full smoke (21) | **PASS** |

### Forks and revisions against the plan

1. **A save-version bump was NOT REQUIRED** (plan V3: "a new flow slot in Domain
   = a layout change = a save-version bump"). In fact: `Domain` holds a
   pinned `static_assert(sizeof(Domain) == 92288)` — the new int64 sat in the
   tail 128-byte alignment block, the size of the content block did NOT
   change (exactly the scenario for which this static_assert exists:
   "adding one must NOT change the content block size"). Since the page format
   did not change, there is no reason to break other people's saves — `DOMAIN_CONTENT_VERSION`
   is left = 1. The caveat is the same as for `meter_w_thermostat`: a page
   brought up from an OLD metric session carries a stale flow — the gates
   live on const-active zones, which are not paged.
2. **A bump of the meter file version was NOT REQUIRED**: the `w_mech` column already
   existed in schema 2 (`W_W_MECH`, "v2 slots — zeros until
   instrumented") and was already read by the `meter_file.h` decoder (it is part of
   `de_sources()`). The work came down to populating the existing
   column. Not a single line in the decoder was required.
3. **The booking form — THE MIDDLE OF THE STEP, not `v_new`** (plan V3 prescribed
   `dE = F·v_new·dt`). Reason: for leapfrog the exact identity is
   `ΔKE = ½m(v₁²−v₀²) = F_total·(v₀+v₁)/2·dt`, so the share of EACH force
   is separated exactly precisely at the midpoint velocity; the form `F·v_new·dt`
   systematically overestimates every step by `F²dt²/2m`, and on the acceleration plateau
   this error accumulates in one direction. The midpoint form is taken (cost —
   one addition), the measured closure residual is −0.079%. The caveat is kept:
   the integrator's velocity clamps are not reproduced in the replica (the gate scenes
   do not touch them).
4. **The write of the drive into the GPU slot is POINT-WISE** (`upload_drive` via
   `offsetof`, the `remove_object` precedent), and not a full `upload_body`:
   a full write carries `state = ALIVE` and WOULD HAVE RESURRECTED a dormant or
   condemned body. Found while writing the code, before the first run.
5. A micro-detail: `MechController` got host copies of mass and moment of
   inertia per type (from the catalog at init) — the ceiling validator needs the Σ
   of the body on the host.

---

## Step 4 — DONE (AddMechBody, theta0, aperture circle, PoseStamp + GetMechObjects)

Commit: `mech: v2 step 4 — AddMechBody + telemetry (theta0, aperture circle, PoseStamp, GetMechObjects); golden mech_tunnel overwritten`.

### What was done

- **`SimAPI_AddMechBody(cx, cy, theta0, anchorMask, typeFront, typeBack,
  apertureD)`** — the ONLY creation path; `SimAPI_AddTunnel/AddAxis/AddPin`
  REMOVED. Validation: on the surface — finiteness, mask 0..7, `0 ≤ d ≤ 75`,
  two-layeredness, О9; on the owner's side — composition ("at least one payload OR
  an aperture with the full mask"), types, residency (for the aperture — the whole bbox
  of the circle), capacity.
- **theta0 carried to the bottom**: `orientation_raw = AngleU32(theta0)` in the registry
  (the Θ anchor) AND in `SpawnMoleculeRequest.orientation` — both sides are verified
  by scene N (telemetry returns 1.0000 at theta0 = 1.0).
- **The aperture became a CIRCLE** (`MechApertureEntry{domain_idx, body_id, center,
  r2}`, the test `dx²+dy² ≤ r²` in T1); the transitional rect of step 1 is removed,
  mech.json v3 → **v4** (`aperture_d`).
- **PoseStamp** — a micro-kernel in the trailing gap as a SEPARATE ring record
  (`mech.pose_stamp`, group REC_COLLECT, BEFORE `collect_dying`): it stamps the
  pose of the first live payload (position + domain grid via `m_wiring.offsets`
  + orientation + ω) into the block `MechBodyGpu.telemetry`. Physics does not read it.
- **`SimAPI_GetMechObjects(buffer, capacity)`** — a synchronous inbox command
  `Op::Query` (the step-0 decision); the owner formats from the host cache, which
  `publish_mirror` fills from the same registry mirror (zero
  additional GPU traffic, staleness = 1 update).
- **`MechStructures.sdef`** (`MechObjectInfo`: id, mask, types, world pose,
  θ, ω, aperture, state, drive) + `shared_structures.h` + .vcxproj/.filters.
- **ParticleCraft**: `SimPlugin.cs` rewritten (AddMechBody / SetMechDrive /
  ClearMechDrive / GetMechObjects + the constants of masks/DOF/states),
  `MechStructures.gen.cs` written in the EXACT format of the generator
  (`Assets/Editor/SharedStructGenerator.cs` regenerates it in the Editor;
  the .sdef itself is already copied there by the post-build).

### Gates (actual outputs)

| Gate | Result |
|---|---|
| `mech` (all scenes, including the new N/N2) | **PASS 164/0** |
| Telemetry follows a moving payload | PASS: dump (51.382, 30.000) vs snapshot (51.340, 30.000) — the discrepancy = exactly one update of staleness |
| theta0 through the whole path | PASS: `orientation` in the snapshot is 1.0000 at theta0 = 1.0 |
| A dead one disappears from the snapshot | PASS (after `RemoveMechObject` + 3 upd the snapshot returns 2 records instead of 3); the drive is visible in the snapshot; capacity is observed; null/0 = a loud reject |
| AddMechBody reject matrix (scene N2) | PASS: without payloads and without an aperture; an aperture without a full anchor; d > domain; mask 8; NaN pose; type 99 |
| Legal compositions §3 | PASS: a SINGLE-PAYLOAD body (crank), a rail {X,Θ} with one payload, a DIFFERENT-TYPE two-payload body — all live |
| Fixture ×2 (2 processes) | PASS: `0f5832c835eb9990` / `be02c0ebf1e04436` |
| Goldens `d0_star`, `react_energy` | BIT-EXACT/PASS |
| Golden `mech_tunnel` | failed → **OVERWRITTEN** (the zone became a circle ⌀59 instead of a 59×59 square — area ×π/4; the scene traffic 109 → 101 with the same live twin) |
| Full smoke (21) | **PASS** |

### Forks and revisions against the plan

1. **THE APERTURE CIRCLE MOVED FROM STEP 5 TO STEP 4** (the main deviation
   of the package). Reason: the signature `AddMechBody(..., apertureD)` from V4 is already
   a circle; keeping a rectangle inside would mean either lying about the shape
   (a square with side d), or changing behaviour twice. Therefore step 4 =
   "shape + API", step 5 = "motion and its determinism" (conservative
   coverage by the stale pose + a device-fresh centre + margin). A side effect,
   predicted at step 1: mech.json was bumped a SECOND time (v3 → v4), and
   the `mech_tunnel` golden was overwritten a second time — both per the rule (explanation
   in the commit).
2. **A host CACHE of telemetry instead of reading the mirror at the moment of the query**: the plan
   said "GetMechObjects reads the host mirror". But the mirror is consumed by
   `publish_mirror` (the slot is freed, `m_mirror_inflight = -1`), so
   a query at an arbitrary moment could land in "no published
   mirror". Decision: `publish_mirror` lays the pose out into the host registry
   (world coordinates are computed there too), and Query is pure formatting.
   Zero additional synchronization, the same staleness.
3. **PoseStamp — its own ring record, not an add-on to `collect_dying`**
   (the plan allowed both). This way the phase name is honest, the gate (`gate_mech`) is shared, and
   the order "stamp → drain" guarantees that a dying body manages to hand
   the client its last pose.
4. **`MechPoseStamp.valid`** — an explicit flag "the pose was stamped": the zero block
   of a freshly created body is indistinguishable from an honest pose in domain (0,0), and
   a matterless aperture is never stamped — both answer with the ANCHOR.
5. A micro-detail: the tests got local wrappers `add_axis/add_pin/
   add_portal` — the old scene vocabulary is preserved on top of the new API, the scene
   diffs stayed readable.

### Tail for the owner

- **C# compilation is NOT CHECKED** (the Unity Editor is unavailable in this session):
  `SimPlugin.cs` rewritten, `MechStructures.gen.cs` written by hand in the format of the
  generator. Check = "Tools/Regenerate Shared Structs" + compilation in the
  Editor. The ParticleCraft edits are committed separately, not pushed.

---

## Step 5 — DONE (mobile aperture: conservative coverage + device-fresh centre)

Commit: `mech: v2 step 5 — mobile aperture (coverage = gate, centre and ownership — device facts)`.

### What was done

- **Coverage record** `MechApertureEntry{domain_idx, body_id, body_slot,
  cell_grid, r2}` — the local centre WENT AWAY; on the device it is resolved anew:
  `mech_aperture_center()` takes the pose of the CARRIER (tracked entry → domain →
  `molecules.position`, translation into the cell frame via
  `offsets[dom] − cell_grid`), and for a matterless aperture — the anchor. A body that is not
  ALIVE (dormant/dying) → there is NO aperture (decay is inherited, design §7:
  a dead carrier takes the portal with it — closes the tail marked at step 1).
- **Host resolve of the coverage** (`refresh_runtime`): anchored ones — event-driven
  (dirty flag, as before); MOBILE ones — EVERY refresh, bbox from the stale pose
  of the mirror + `APERTURE_COVER_MARGIN = VELOCITY_LIMIT·TUNNEL_DT_UPDATE·2`
  (≈1.28 units); no mobile ones — a cheap skip by the previous branch.
- **OWNERSHIP OF INTERSECTIONS MOVED TO THE REGISTRY** (more important than it sounds; see
  fork 1): the T1 block once at start lays out into shared the centres and r²
  of ALL aperture bodies in the frame of its cell, and the owner of a molecule = the MINIMAL
  id among the BODIES containing it. The previous edition compared the coverage CELLS.
- The kernel header got a load-bearing determinism invariant: coverage is only
  a launch gate of the scans; the centre, the membership test, ownership, weight and draw
  are read EXCLUSIVELY from device state.

### Gates (actual outputs)

| Gate | Result |
|---|---|
| **Determinism of the mobile portal ×2 (2 processes)** | **PASS**: `6388b2e756ef22f4` / `d16cd521bc46dbf8` twice (`mech fixture <tag> portal`: a carrier on a rail with a drive + an aperture ⌀24 in a shared scene) |
| Dormant/static fixture | PASS, the digests of step 4 did not shift (`0f5832c835eb9990` / `be02c0ebf1e04436`) |
| **Scene O (mobile portal)** | **PASS**: a portal on a rail {Y,Θ} with one payload and ⌀20 — the gas INSIDE the circle jumps (2 in 300 upd), a fresh far cluster with the portal at x=30 does not jump (0), after the move (x = 30 → 54.2) the far cluster started flowing (4), the carrier NEVER jumped, after `RemoveMechObject` the jumps stopped |
| Tunnel invariants on circles (scenes H/I) | PASS (the sum is invariant, the hot side flows faster) |
| `mech` as a whole | **PASS 186/0** |
| Goldens (all three) | BIT-EXACT/PASS |
| Full smoke (21) | **PASS** |

### Forks and revisions against the plan

1. **OWNERSHIP OF INTERSECTIONS — BY THE REGISTRY, NOT BY THE COVERAGE** (a defect
   found on paper BEFORE the run, the rule "prove before machinery").
   The plan kept the v1 rule "min id among the COVERING CELLS". But for a
   mobile aperture the composition of the coverage depends on the asynchronous mirror, i.e.
   on the wall clock: if in run A the cell of body 5 in domain D exists, and in
   run B it does not (the stale pose was farther away), then a molecule in the intersection
   goes to body 5 in one run and to body 9 in the other → A DIFFERENT SALT →
   a different draw. This is exactly the race that design §7 forbids.
   Cure: the owner is computed by the REGISTRY (device state), the coverage
   decides only where to launch the scans. As a side effect it also became cheaper: the centres
   lie in shared, while the previous loop went to global memory for every
   molecule.
2. **The circle moved to step 4** (see the fork of step 4) — this step was left
   with exactly the mobility, as planned in essence.
3. The validation `d ≤ min(W,H) − 2·MARGIN` from §step-0 was at first REMOVED with
   a wrong justification — **fixed by the acceptance, see the section "Acceptance"
   below**. The threshold is restored.

### Tail

- A soak ≥ 1 min with drives and mobile apertures + compute-sanitizer
  (`mechsoak`) — at finalization (step 6/7), together with the perf measurement.

---

## Step 6 — DONE (generalized scenes, soak/sanitizer, constitution)

Commit: `mech: v2 step 6 — generalized scenes (different-type body, single-payload crank) + soak with drives and a portal; CLAUDE.md for v2`.

### What was done

- **Scene P — a different-type body**: A (mass 10) + B (mass 20) under one and
  the same force hand against a SINGLE molecule A. The ratio of responses is
  **0.3323 against the theory m_A/(m_A+m_B) = 0.3333** — the Σ-convention gives an honest
  sum of masses, and not "two molecules in two layers".
  Angular half: a rotor R (I = 160), glued to a single-site B
  ("infinite inertia" by the catalog convention), under a tangential flow
  gives **ω ≡ 0** — a non-rotating payload locks the rotation of the body.
- **Scene Q — a single-payload body in a TWO-LAYER world** (the defect from §1
  of the design, with which v2 began): matter only in the front; the empty layer
  receives the molecule EXACTLY at the body's point and it lives; bombardment of the EMPTY
  layer does not spin the body (`angvel_raw` bit for bit), while bombardment of its own
  does. A crank no longer blocks the piston's layer.
- **The theta0 phase** was verified by the end-to-end path back at step 4 (scene N:
  telemetry reads the orientation of the MOLECULE and returns 1.0000 at theta0 = 1.0),
  a separate scene was not required.
- **Scene J (soak) switched to the v2 population**: 4 axes (two — MOTORS
  under a drive) + 4 pins + a static aperture + a MOBILE portal on a
  driven rail + gas in both layers.
- **CLAUDE.md** brought to v2: the ring (`mech::BodyResolve` in the gap,
  `mech::PoseStamp` in the trailing part), the mech section rewritten for the body model
  (mask × payloads × drive × aperture, Σ-convention, the coverage gate invariant,
  w_mech), the list of API exports.

### Gates (actual outputs)

| Gate | Result |
|---|---|
| `mech 65` (full set + soak) | **PASS 197/0** |
| **Soak 65 s** (8 bodies + 2 motors + a mobile portal + 2 apertures + gas) | **PASS**: 34000 updates in 65.0 s (**1.913 ms/upd**), no CUDA errors, all rotors/pins alive, the portal carrier did not jump once, the gas sum is invariant |
| **compute-sanitizer memcheck** over `mechsoak 10` | **ERROR SUMMARY: 0 errors** |
| Perf (scene J, informational — the card is not free) | with mech 2.083 ms/upd vs without 1.501 (×1.39) on 10 mech objects, 3 of them with a drive/aperture; the dormant delta = zero by construction (the `mech_on`/latch gates are untouched, the dormant digests and goldens bit for bit through all steps) |

### Forks

None. Nothing postponed remains over steps 1–6, except the run in the Unity Editor
(the tail of step 4, the owner's).

---

## Step 7 — DONE (single-layer worlds)

Commit: `mech: v2 step 7 — mech in single-layer worlds (global reject removed, per-layer validation)`.

### What was done

- **The registry and buffers are allocated ALWAYS** (the invariant "two-layer
  only" is removed): ~60 KB of device memory in a world that may not
  use them. The invariant that this gate actually protected —
  "zero RUNTIME allocations" — is not touched.
- **`reject_one_layer_mech` DIED** → `reject_missing_layer(name, type_back,
  aperture_d)`: two-layeredness is needed by exactly TWO things — the second payload
  (coupling) and the aperture (nowhere to jump). Everything else — anchors, rails,
  the drive, telemetry, removal — lives in a single-layer world.
- **`wiring.mech` is passed into the WSM always** (dormancy = the content latch,
  as it was).
- **load into a single-layer world**: bodies with a back payload / aperture
  are LOUDLY dropped one by one, the others are loaded (before — the whole file
  was rejected).
- **The parity of bit A is fixed for single-payload bodies**: the E4 parity
  exists so that a PAIR of twins does not react twice per update;
  for a lone payload it cut the reaction rate in half for no reason. Now
  `twin_blocked(..., both_payloads)` — the phantom of the old axiom "a body is always
  a pair" is removed (two-payload bodies are not affected).

### Gates (actual outputs)

| Gate | Result |
|---|---|
| **Scene R (single-layer world)** | **PASS**: the anchor holds the centre BIT FOR BIT and takes the torque; a rail {Y,Θ} under a drive moves along X (50.000 → 59.005) with Y stationary (30.000 → 30.000); the telemetry snapshot responds; removal works |
| Single-layer reject matrix | PASS: a back payload, an aperture, "back layer only" — all 0 + sticky; two-payload axis/pin are still rejected |
| `mech` as a whole | **PASS 202/0** |
| **Single-layer self-variance with a DORMANT mech** | PASS (determinism triple in smoke: mech is now WIRED in a single-layer world too, but with an empty registry it gives zero launches — the bytes did not shift) |
| Goldens (all three) | **BIT-EXACT/PASS** — a direct proof of a zero dormant delta after wiring mech into single-layer scenes |
| Fixtures (ordinary and portal) | the digests of steps 4/5 did not shift |
| Full smoke (21) | **PASS** |

### Forks

1. **Parity of bit A** (see above) — the edit was not listed in the plan; it is
   a consequence of the appearance of single-payload bodies, found while analysing the
   single-layer path. Without it a lone payload would react every other time.
2. The validation `d ≤ min(W,H) − 2·MARGIN` — see the fork of step 5 (not introduced,
   the justification is there).

---

## PACKAGE FINAL

### Status of steps

| Step | Status | Commit |
|---|---|---|
| 0. Code reading | done by the planning session | — |
| 1. Registry v3 | ✅ CLOSED (bit-for-bit gate) | `a7fbaaa` |
| 2. BodyResolve (Σ, mask, Θ) | ✅ CLOSED | `bcbecfc` |
| 3. Drive + w_mech | ✅ CLOSED | `3305cbb` |
| 4. AddMechBody + telemetry | ✅ CLOSED | `0bab948` |
| 5. Mobile aperture | ✅ CLOSED | `f600a00` |
| 6. Generalized scenes + soak | ✅ CLOSED | `a51884b` |
| 7. Single-layer worlds | ✅ CLOSED | (this commit) |

All commits are in master, **NOT PUSHED** (the push is the owner's). The companion
repository ParticleCraft: one commit with the wrappers, also not pushed.

### Key measurements of the package

| Quantity | Value |
|---|---|
| Σ-convention (twin vs a single molecule) | 0.4994 (theory 0.5) |
| Σ-convention on a DIFFERENT-TYPE body A+B | 0.3323 (theory m_A/(m_A+m_B) = 0.3333) |
| Drive spin-up ω(τ) / ω(3τ) | 1.2646 / 1.9006 (theory 1.2642 / 1.9004) |
| Brake ω over 3τ | 0.09448 (theory 0.09465) |
| **Closure of the w_mech ledger** | dE_total 614.4073 vs w_mech 614.8939 → **−0.079 %** |
| Telemetry vs dump (a moving payload) | discrepancy = exactly 1 update of staleness |
| Soak | 34000 upd / 65.0 s = **1.913 ms/upd**, 0 errors |
| compute-sanitizer (`mechsoak 10`) | **0 errors** |
| Perf with mech vs without (10 objects, the card is busy) | 2.083 vs 1.501 ms/upd (×1.39); dormant delta = 0 |
| `mech` | **205 checks / 0** (after the acceptance fix) |

## ACCEPTANCE — a fix after the owner's review

The acceptance review is recognized as CORRECT on all three points; fixed in the commit
`mech: v2 — acceptance: restoring the mobile-aperture threshold, loud clip of the coverage, an honest formulation of the invariant`.

### 1. The arithmetic of fork 5.3 was wrong

My justification "75 + 2.56 < 2×75 ⇒ at most 2×2" is incorrect: the number
of covered cells per axis = `floor((a+L)/75) − floor(a/75) + 1`, and it is ≤ 2 for
ANY position if and only if **L ≤ 75**, not L < 150.
At d = 75 the mobile bbox = 77.56 and, for example, at a = 74.9 it covers
cells 0,1,2 — 3 per axis, 9 in total. The threshold `d ≤ min(W,H) − 2·MARGIN`
(= 72.44) is exactly the condition "bbox ≤ the domain size", and it must not
have been removed.

**Restored**: the constant `mech_cfg::MAX_MOBILE_APERTURE_D`, a check on the
API surface (message + sticky) AND on the owner's side in `add_body`
(defense-in-depth), plus a loud one-by-one drop on load (the file could have been
written with a different margin or edited by hand). A matterless
(anchored) aperture gets no margin, so it is still allowed
the full domain size — the threshold is targeted, not global.

### 2. A silent clip of the coverage — against the "no silent caps" rule

`break` without a log is replaced by a counter + `LOG_ERROR` with the number of dropped
cells and an explicit statement of the consequence. With the restored threshold the budget of
4 cells per body is EXACT (not optimistic), so the clip is now unreachable —
it became a tripwire, not a mode.

### 3. The invariant was formulated incorrectly — and this is the most important

My comment "under-coverage would only lose a jump — neither can change
a physical outcome" is wrong. Determinism rests not on the harmlessness of
under-coverage, but on the fact that **the coverage is a guaranteed SUPERSET of the true
circle in ANY run**: a molecule inside the true circle in an uncovered
cell will never be proposed, and "which cell got lost" in a clip
depends on the stale mirror, i.e. on the wall clock. Both headers
(`mech_controller.cu` resolve and `tunnel_weigh_operation.cuh`) are rewritten to
this formulation — the invariant is now of two halves: (а) the coverage only
gates the launch, (б) coverage ⊇ the true footprint always.

### Gates of the fix

| Gate | Result |
|---|---|
| New threshold checks (scene N2) | PASS: an aperture ⌀75 on a CARRIER is rejected, the same ⌀75 on an ANCHORED body is accepted, ⌀71 on a carrier is accepted |
| `mech` | **PASS 205/0** |
| Full smoke (21) | **PASS** |
| Goldens (all three) | BIT-EXACT/PASS |
| compute-sanitizer (`mechsoak 10`) | 0 errors |

### ACCOMPANYING FINDING: the gates of step 7 were run on STALE KERNELS

While verifying the fix the digest of the portal fixture shifted, and a byte-level analysis
showed: EXACTLY ONE byte differs, `0x80 → 0x00` — the high byte of the type
word, i.e. bit 15 (REACTION_BLOCKED). Positions, velocities and ω — byte for byte.
This is the step-7 parity edit (a single-payload body is no longer blocked
every other update), which ONLY NOW GOT INTO THE BINARY: at the step-7 build I
edited `registry_refresh_operation.cuh` (a header), but did not touch
`world_simulation_manager.cu` before `/t:Build` — exactly the stale-kernels
trap that CLAUDE.md warns about. Consequence: the gates of step 7
(mech 202/0, smoke, goldens) passed on a binary WITHOUT this edit.

**All gates were rerun on a correctly built binary** (see the table
above) — green. The new baseline of the portal fixture:
layer 0 `d262f33f08db5e74`, layer 1 `d16cd521bc46dbf8` (stable across 5
processes in a row); the ordinary fixture and all goldens did not shift, which is
expected — the edit touches ONLY single-payload bodies.

A lesson for the record: an edit of a `.cuh` without touching the instantiating `.cu` does not break
the build and does not break the tests — it makes the gates be ABOUT THE WRONG CODE. Verify by
`ptxas -v` in the log, not by "the build succeeded".

---

## POST-PACKAGE: lifting О9 (bonds × mech)

Commit: `mech+bond: lifting О9 — the aperture refuses bonded ones, the jump carries tag+liq, a welded removal is marked`.

The owner's task: allow bond and mech at the same time, and in tunnelling
check that the molecule has no bond links, and not transfer such a one.

### What was done

1. **The gate in T1** — `bond::molecule_is_bonded()` (a new common predicate
   `physics/bond/bond_degree.cuh`: `Σ partner_count` over the site rows from
   `mol_to_sites`; in a bond-less world a short circuit by `m_bond_off`).
   A bonded molecule does not jump — exactly §4d, stage 0.
2. **Transfer of the bond payload in T2** (this was not in the task, but without it
   the gate is incomplete): the receiving slot is zeroed by the scatter invariant, so
   the arrived molecule would read `tag = 0` (it would never again be welded —
   the workaround "tunnel as dust and weld anew" dies) and
   `liq = 0` against its own HOT `e_int` — a phantom melting credit
   on the first bake. Now T2 copies `bond_tag` and `liq`;
   the jump ceased to count as a BIRTH and became a TRANSFER — by the same
   assertion that the cross-domain `BondTransfer` already makes. The call
   of `bond_birth_guard` in T2 is removed (it would have fired on every legal
   jump); its header and spec §7.3 are updated — this is the required
   "revision of the lazy rule".
3. **Leak marker** `MECH_BONDED_REMOVAL` in `ApplyRemovals` (the common
   death point of both removal paths): a welded molecule removed by mech
   carries the energy of the wells away unpaid. The owner's decision — accept, but not
   silently. At the same time this is a tripwire on the T1 gate: the tunnel path
   cannot get into this branch.
4. **О9 lifted** at both points (the Add surface and the load path).

### Gates

| Gate | Result |
|---|---|
| **Scene S1** (a bonded lattice ⌀50 aperture, 200 upd) | **PASS**: 1512 molecules, 8154 records, the layer counters are FROZEN (1512→1512, 0→0) — bonded matter does not tunnel |
| mech body in a bond world | PASS: the aperture and the body are accepted (О9 lifted), the payload materializes, is removed, the lattice is untouched |
| **Scene S2** (tagged gas without records) | **PASS**: jumps happen (front 1512→1490, back 0→22), the sum is invariant; the back layer starts EMPTY, so all 22 are arrivals: all have tag ≠ 0 (`39368042`) and liq ≠ 0 (`65535`) → the payload moved over |
| `mech` as a whole | PASS 217/0 |
| `bondstorage` (the О9 check rewritten to per-layer) | PASS 64/0 |
| Full smoke (21) | **PASS** |
| Goldens (three) + both fixtures | bit for bit, did not shift |

### Finding: welding a mech payload is NOT possible today

While analysing the owner's scenario ("a molecule formed a bond with a mech molecule")
I ran into the tag rule: formation requires `bond_tag != 0` on BOTH sides
([1_bond_formation_notes_operation.cuh:35](../Sim/physics/bond/resolve/1_bond_formation_notes_operation.cuh)),
while mech payloads are born through content spawn, which does NOT set tags
(tags are set only by the lattice filler). This means:

- welding a payload to a lattice is impossible today BY CONSTRUCTION;
- the promised §4d "a pin can be WELDED into a crank" requires a separate
  decision — whether to issue tags to spawn-born molecules;
- the accepted removal leak and its marker are for now a pure tripwire: it
  waits for the day when tags on spawn appear.

This is NOT a blocker for the ICE (LJ geometry holds the joints even now), but it is
a prerequisite worth knowing before designing the assembly.

---

### Acceptor checklist

1. `x64\Release\SimTests.exe smoke` → SMOKE RESULT: PASS (21 entries).
2. `SimTests.exe mech 65` → 205/0, soak ≥ 60 s, a perf line in the output.
3. `SimTests.exe golden check d0_star|mech_tunnel|react_energy` → all
   BIT-EXACT/PASS. (`mech_tunnel` was overwritten TWICE: step 2 — the Σ-convention,
   step 4 — the aperture circle; the reasons are in the commit messages.)
4. `SimTests.exe mech fixture A` and `... fixture B` (and with `drive` / `portal`)
   → the digests match pairwise.
5. compute-sanitizer over `mechsoak 10` → 0 errors.
6. **The owner's part**: a run in the Unity Editor —
   "Tools/Regenerate Shared Structs" + compilation of ParticleCraft (the wrappers are rewritten,
   `MechStructures.gen.cs` was put in by hand in the generator's format);
   a feel test of drives and mobile portals; the decision on SMOKE_SET.

### Proposals to the owner (decisions not made — waiting for them)

1. **SMOKE_SET**: `mech 5` already covers all the new scenes (registry, drive,
   ledger, telemetry, mobile portal, single-layer, different-type body) —
   no records need to be added. I do NOT propose dragging the bit fixture (`mech fixture`) into smoke:
   it asserts nothing, it compares bytes between
   TWO runs — its place is in the manual gates of refactoring.
2. **`mech.json` was bumped twice** (v3 at step 1, v4 at step 4). If the
   package goes outside in one piece — the version is simply "4", without traces.
3. **The caveat of the w_mech booking**: the integrator's velocity clamps are not
   reproduced in the replica; a scene where a payload runs into VELOCITY_LIMIT will overstate
   the column. The gate scenes do not touch the clamps; when "persistent" scenes
   appear it is cured by a replica of the full clamp.
4. **A single-payload body on loss of matter is parked DORMANT, not
   DYING** ("died" and "unloaded" cannot be distinguished by the freshness of the table) —
   cured by `RemoveMechObject`, like the open-boundary zombies of v1. If an automatic
   drain is needed for the ICE, a separate flag will be required
   (e.g. the residency of the body's domain on the host).
5. **О9 (mech on bond worlds)** — still out of scope, the next package.
