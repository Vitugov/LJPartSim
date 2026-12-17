# Decouple sim/render — Architecture (class map)

Status: **structure agreed; names may still change.** This is the coherence
anchor for the implementation — per-step requirements (`docs/decouple_impl/<step>.md`)
hang off it. Rationale for each choice lives in `../decouple_sim_render_decisions.md`;
the resolved behaviour in `../decouple_sim_render_design.md`.

## Ownership tree

```
Sim  (g_sim, API-facing)
└── SimulationInitializer            (builds & wires everything; owns the sim stream)
    ├── MainController  ◄── owner thread; THIN connector          [D1b: SHIPPED]
    │   ├── CommandInbox             (transport: settings registers + event FIFO)
    │   ├── DomainSetController      (domain set existence + content; = DomainSetManager)
    │   └── SimulationController     (= the planned SimulationEngine; name kept)
    │       ├── TempoController (+ RenderHealthSignal)            [D5, future]
    │       ├── WorldSimulationManager     (pure step pipeline)
    │       └── SnapshotPublisher  ──→ writes SnapshotBuffer
    ├── SnapshotBuffer    ◄── shared, lock-free
    └── UnityBufferFiller ◄── RENDER thread; reads SnapshotBuffer (= RenderController role)
```

(As shipped, `MainController` holds non-owning pointers to `DomainSetController` /
`SimulationController` — the initializer owns everything and injects; ownership
NESTING above is logical, not `unique_ptr` nesting. The sim stream stays with the
initializer — Q8 decision in `D1b_owner_thread.md`.)

Producer (owner thread) and consumer (render thread) meet ONLY through
`SnapshotBuffer` — no direct owner↔render acquaintance.

MainController loop (the connector exposes the pipeline):

```
if state==PauseHard: wait(); continue
cmds = inbox.drain()
domains.pollAndApply()                       // finish deferred rebuild
if cmds.cameraTarget: domains.requestRebuild(target)
for ev in cmds.events: dispatch(ev)          // spawn/remove/save → DomainSetManager
engine.tick(domains, state, mode)            // pace → step(phases per state) → publish
```

**Shared sim stream:** all sim-side GPU work (rebuild swaps, spawn/remove kernels,
the step, the snapshot fill) runs on ONE stream owned at MainController level and
handed to `DomainSetManager` + `SimulationEngine`, so it stays ordered.

## New classes

| Class | Filter | Responsibility | Owns / key deps |
|---|---|---|---|
| `MainController` | 2_Orchestration | owner thread; thin connector (drain → rebuild → mutate → tick); holds shared `SimState` + sim stream | CommandInbox, DomainSetManager, SimulationEngine |
| `CommandInbox` | 2_Orchestration | pure transport (post-side API, drain-side owner); settings registers + event FIFO; **no dispatch** | — |
| `DomainSetManager` | 3_DomainsManagement | domain set *existence* (rebuild / paging / deferred-load poll / async-sync) **and** *content* (spawn/remove) | ActiveDomainsIndex, StorageController, DomainsUpdateCalculator ×2, SpawnBufferStorage, content kernels |
| `SimulationEngine` | 2_Orchestration | the paced tick = pace → step(phases per `SimState`) → publish | TempoController, WorldSimulationManager, SnapshotPublisher |
| `TempoController` (+ `RenderHealthSignal`) | 2_Orchestration | render-protected auto-pacing | — |
| `SnapshotPublisher` | 4_Visualization | Viewed selection + fill + bake `prefix/total` + stamp `set_camera` → publish | writes SnapshotBuffer; reads `DomainSetManager.current()` |
| `SnapshotBuffer` | 4_Visualization | N-buffered snapshot (1 in B, 3 in D1) + atomic publish index; `publish()` / `acquireLatest()` / `latestCount()` | SnapshotSlot |
| `SnapshotSlot` | 4_Visualization | per-slot layout (mode, set_camera, render_margin, viewed_count, per-domain arrays, particle SoA, ready_event) | — |
| `RenderController` | 4_Visualization | RENDER-thread consumer: `acquireLatest()` → map D3D → launch the trivial Unity-buffer fill kernel (camera transform → write `RawParticle`) → unmap; **single unified particle buffer + a `_SnapshotMeta` side buffer (`[mode, count, …]`) written in the same pass**, so the shader reads `mode` and selects between both bound lookup sets (display mode is snapshot-authoritative); holds `registerGraphicsBuffer` + the `ID3D11Multithread` interop fix | reads SnapshotBuffer |
| `PopulateSnapshotOperation` | 6_PhysicsEngine | molecules fill kernel (atoms = relocated `PopulateVisualDataOperation`) | KernelDataSet, SnapshotSlot |
| `lj::VerletBuildPhase` (`verlet_build_phase.cuh`) + `VerletBuildPipeline` (`0_verlet_build_pipeline.cuh`) | `6_PhysicsEngine\3_Lj\VerletBuildPhase` (+ `\0_Pipelines`) | extracted `BuildVerletList` phase — **DONE (step A)**; op re-homed to `lj::verlet_build` | BuildVerletListOperation |
| `DomainTopology` (`domain_topology.h`) | `3_DomainsManagement\3_Storage` | **DONE (step M)** — runtime two-layer/one-layer policy (`two_layers` / `layer_count()`); single source value-passed from `SimSettings`; `DomainSlotLayout.has_back` derives from it | — |
| spawn/remove kernels | 3_DomainsManagement/ContentEdit | domain-content edit kernels re-homed from `physics_engine` (namespace `domains_management::content`) | data_set, config |

## Changed classes

| Class | Change |
|---|---|
| `VisualCommonDataPreparer` | removed / absorbed (index-upload + count machinery deleted) |
| `StorageController` / `SpatialPageManager` | non-blocking load-done poll — **DONE (D3)**: `load_done` flag + `load_done_event`, residency check, deferred eviction-save protocol |
| `DomainWorkingSet` / `NeighborsManager` | `sync_to_gpu` → async + pinned + guard-event — **DONE (D2)**; guard owned by `ActiveDomainsIndex` |
| `world_simulation_manager.cu::update()` | insert `verlet.build`; gate phases on `SimState`; **sheds `spawnMolecules`/`removeMolecules`** → pure step |
| `sim_api.cpp` | route to MainController/Inbox; + `SimAPI_Pause/Resume`; `UpdateCamera` returns `SnapshotBuffer.latestCount()` |
| `Sim` / `SimulationInitializer` | build `MainController` + `SnapshotBuffer` |

(The rows above are the FUTURE D-step target. The concrete changes already shipped
in step M are listed in the next section — they don't conflict: M is behaviour-
preserving infra under the current monolithic `CameraController`.)

## Step M — implemented (runtime back-domain toggle + runtime caps)

Shipped (committed `9f8a8c9`); spec `M_back_domains_toggle.md`. Concrete changes:

| Class / struct | Change (step M) |
|---|---|
| `DomainSlotLayout` | + `has_back`; `front/offsets_offset`, `slot_size`, `template_size`, `resolve`, `broadcast_base` derive from it (one source of the per-slot geometry) |
| `DomainWorkingSet` | ctor `(capacity, has_back)`; `d_back_auxilary_data` allocated only in two-layer mode (back pointer array kept — 64 KB, negligible) |
| `ActiveDomainsIndex` | ctor `(max_domains, has_back)` → forwards |
| `StorageController` / `SpatialPageManager` / `DomainInitializer` | thread `has_back` + runtime `staging_capacity`; `DomainInitializer` staging is now a heap buffer (was a fixed stack array) |
| `current_domains_data.h` / `world_simulation_manager.cu::update()` | back `!= nullptr` requirement **removed** (back is never read by the step) |
| `VisualPipeline` / `CameraController` / `VisualCommonDataPreparer` | render back layer gated on `two_layers`; runtime `viewedDomainsMaxCount`; `additional_simulating_layers` renamed `invisible_halo_domains_margin` |
| `VisualCommonData` | + `activeDomainsCapacity` (runtime bound for the render slot-index guard, replacing the `ACTIVE_DOMAINS_MAX_COUNT` constexpr) |
| `SppPageMetadata` / `SpatialPage` / `CacheManager` | + `domain_count`; load rejects a topology mismatch |
| `SimSettings` (`.sdef`) / `settings_catalog` | reorg: `SimGeneralSettings{ invisibleHaloDomainsMargin, simulateTwoLayers, activeDomainsMaxCount }`; `SimVisualSettings` + `viewedDomainsMaxCount`; flat-JSON codec |
| `SimulationInitializer` | builds `DomainTopology` from settings; threads `two_layers` / `active_max` / `viewed_max` / halo margin |

`data_manager_config.h` `ACTIVE_/VIEWED_DOMAINS_MAX_COUNT` are now **defaults** (returned by `GetLibraryConstants`), not hard caps.

## Step B (B1/B2) — implemented (snapshot build)

Shipped; spec `B_snapshot.md`. Verified (build clean; SimTests runs the split step
with a camera — no crash; A/B golden PASS). B3 (render flip) pending.

| Class / file | Filter | Note |
|---|---|---|
| `snapshot.h` (`DomainVisualSnapshot`, `SnapshotLayer`, `SnapshotMeta`, `Snapshot`, `RectPod`, `MAX_LAYERS`) | `4_Visualization\4_Snapshot` | POD data contract; per-domain fixed slots (≈ `LjVisualData`); positions `vis_pos_t`-quantized; two events per slot (`ready`+`free`) |
| `SnapshotBuffer` (`snapshot_buffer.{h,cu}`) | `4_Visualization\4_Snapshot` | lock-free triple buffer (3 slots, 1 atomic); owns arrays via `d_array` RAII; pinned meta; `producerSlot/publish/acquireLatest/latestCount` |
| `SnapshotPublisher` (`snapshot_publisher.{h,cu}`) | `4_Visualization\4_Snapshot\Publisher` | host orchestration: rect from camera → gather per layer → prefix → D2H total → events → publish |
| `gatherSnapshotKernel<Source>` + `MoleculesSource`/`AtomsSource` (`snapshot_gather_operation.cuh`) | `4_Visualization\4_Snapshot\Publisher` | per-active-domain, rect-slot; reads the ORIGINAL source (atoms `win_spatial` zero-copy; molecules quantized) |
| `vis_pos_t` / `VIS_PER_DOMAIN_LIMIT` | `base_types_declaration.h` / `base_types_alliases.h` | vis position type (`== lj_pos_t`, asserted) / unified per-domain cap `max(MOL,LJ)` |
| `WorldSimulationManager` | 6_PhysicsEngine | `update()` **split** into `runPreparation` (mol.prep+lj.prep) + `runCompletion` (verlet+integration+trailing); stays pure physics |
| `SimulationController` | 2_Orchestration | `update()` orchestrates prep → `publisher.buildAndPublish` → completion; holds `SnapshotPublisher*` + `CameraController*`; `setDisplayMode` forwards to publisher |
| `SimulationInitializer` | 2_Orchestration | creates the shared `SnapshotBuffer` + `SnapshotPublisher`, wires them into the controller |

Deviations from the earlier sketch (adopted during implementation): rect replaces
`viewed_indices` + `domain_offset`; snapshot built INSIDE the step (between prep and
integration — the only consistent point); gather is Publisher-local (not
`6_PhysicsEngine`); publisher gets the camera (not a pre-computed rect); triple
buffer from the start. `SnapshotSlot` (the earlier name) = `Snapshot`.

## Step B3 — implemented (render flip + old-system removal)

Shipped; spec `B3_render_flip.md`. Render reads the published snapshot; the old
render-prep path is gone. **This closes step B.** Verified (Rebuild clean; SimTests
A/B PASS; snapshot path no crash; Unity renders both modes).

| Class / file | Filter | Note |
|---|---|---|
| `UnityBufferFiller` (`unity_buffer_filler.{h,cu}`) | `4_Visualization\3_UnityBufferFiller` | **the** single render-side consumer (NOT a `RenderController` + filler split — see the decision). Owns the CUDA-D3D11 interop (single particle buffer + `_SnapshotMeta`), `render_stream1`, `ID3D11Multithread`; holds a non-owning `SnapshotBuffer*`. `render()` = `acquireLatest` → wait `ready_event` → fill + meta → record `free_event`. `latestCount()` (clamped) feeds the API count. Display mode is snapshot-authoritative. |
| `unityBufferFillKernel` / `writeSnapshotMetaKernel` (`unity_buffer_fill_operation.cuh`) | `4_Visualization\3_UnityBufferFiller` | de-templated fill: per viewed slot → rect→world, `vis_pos_t` decode, `set_camera` transform, per-layer prefix/total packing; a 1-thread meta write (`mode` atomic with the particles, D4 i) |
| `RawParticle` (`raw_particle.h`) | `4_Visualization\3_UnityBufferFiller` | lifted out of `visual_pipeline.h` (shared) |
| `CameraController` | (unchanged filter) | shrunk to rebuild + camera state; render pieces removed; `updateCamera` returns `bool` (count via `SnapshotBuffer.latestCount()` in `Sim::updateCamera`) |
| `UnityRenderSettings` (`.sdef`) | SharedDefs | single `particleBuffer` + `snapshotMetaBuffer` (was molecule + atom) — paired ParticleCraft change (one buffer/material, both lookups bound, shader reads `mode`) |
| `SimVisualSettings` (`.sdef`) | SharedDefs | + `renderMargin` (was constant `1`); threaded to the publisher; settings.json codec round-trips it |

**Deleted (old render prep, dead after the flip):** `visual_pipeline.{h,cu}`,
`visual_common_data_preparer.{h,cu}`, `visual_data.h`, `lj_visual_data.h`,
`unity_matrix_4x4.h`, `4_populate_visual_data_operation.cuh`; `PopulateVisualData`
dropped from `lj.prep`; `LJWorkspace.visual` field removed (`DomainWorkspace` layout
shrank); `display_mode.h` reduced to `DisplayModeId`.

**Decision — one class, named for its job.** A `RenderController` universal layer
over swappable backend fillers earns its keep only with a 2nd backend (Vulkan) or
the render thread (D1); in B3 (single backend, single-threaded) it would be a hollow
delegator (`acquireLatest` / hold `SnapshotBuffer*` / passthrough `latestCount` are
all trivial or snapshot-derivable). Collapsing to one `UnityBufferFiller` re-aligns
with this doc's original "RenderController owns the fill, VisualPipeline dissolves."
The backend seam is deferred (extract a filler member when a 2nd backend appears).

## Pre-D — implemented (DomainSetController + DomainContentEditor)

Shipped; spec `domain_set_controller.md`. A pre-D refactor that lands the domain-set
owner early and pulls molecule content edits out of the physics engine. Verified
(build clean; A/B PASS; full-Update no crash; Unity spawn OK).

| Class / file | Filter | Note |
|---|---|---|
| `DomainSetController` (`domain_set_controller.{h,cu}`) | `2_Orchestration\3_Controllers\DomainSetController` | renamed from `CameraController` (already the existence core after B3): rebuild/paging/calculators + applied `set_camera_info` (was `current_camera_info`; `getSetCameraInfo()`). Now also owns-delegates content: holds a `DomainContentEditor*`, forwards `spawnMolecules`/`removeMolecules`. Still synchronous (`updateCamera(x,y,w,h)`); D1 fronts it with CommandInbox → `requestRebuild(target)` + moves it under the owner thread. Name stays `orchestration` (a controller), not `domains_management`. |
| `DomainContentEditor` (`domain_content_editor.{h,cu}`) | `3_DomainsManagement\4_ContentEdit` | the single top-level content-edit interface: owns `SpawnBufferStorage`, resolves world→domain via `ActiveDomainsIndex`, inlines the kernel launches. Synchronous (`cudaDeviceSynchronize` per op) — D1 replaces with the owner-loop content slot. |
| content kernels (`spawn_molecules_kernel.cuh` / `remove_molecules_kernel.cuh`) | `3_DomainsManagement\4_ContentEdit` | re-namespaced `physics_engine::spawn`/`removal` → `domains_management::content`. |
| `content_import.h` | `3_DomainsManagement\4_ContentEdit` | namespace-import for the content namespace (Domain/DomainOffsets/ActiveDomainAccessor/SpawnBuffer + DomOps/offset), mirroring `sim_*_import.h`. Keeps layering clean (content → core + data_set, NOT physics_engine). |

**Shed:** `WorldSimulationManager` drops `spawnMolecules`/`removeMolecules` (pure physics);
`SimulationController` drops them + `SpawnBufferStorage` (keeps `update` + spacing + debug);
`Sim` routes spawn/remove to `DomainSetController`. `SimSettings`/API surface unchanged
(Unity gets only an updated `Sim.dll`).

**Camera state note (resolves the "where does current_camera_info go" question):** the
field is TWO concepts that coincide synchronously — (a) latest-INPUT camera → `CommandInbox`
in D1, (b) applied SET-camera → `DomainSetController` (its rightful state, the publisher's
`set_camera` stamp). No Inbox needed pre-D; `updateCamera` is the synchronous
`requestRebuild`, D1 adds the Inbox front-end.

## D — in progress

- **D1a — DONE** (`c6008b4`; spec `D1a_sim_stream.md`). Dedicated **blocking** sim
  stream created by `SimulationInitializer`, injected into WSM (all phases) +
  `DomainContentEditor` (spawn/remove) + `SnapshotPublisher` (gather). Sim work moved
  off the legacy null stream; the B3 `ready_event`/`free_event` handshake now spans
  sim→render for real. Behaviour-preserving (still single-threaded; blocking stream
  barriers like null). `sync_to_gpu` deliberately left synchronous (→ D2).
  (The "stream ownership moves to MainController in D1b" note was REVERSED during the
  D1b lock: the stream stays owned by the initializer — see below.)
- **D1b — DONE** (spec `D1b_owner_thread.md`; C++ verified, Unity pending). The
  concurrency flip: sim runs on the **owner thread** (`MainController`), the API is a
  command producer, render keeps reading the snapshot. Instead of "Update → no-op" the
  API was REDEFINED (locked with the user): **Play / Pause / make_step** — initial
  state Paused; `SimAPI_Update` = one owner-thread tick (blocking future), so SimTests
  stays deterministic and old per-frame Unity callers keep working; Paused is
  event-driven (owner sleeps on the inbox; camera/spawn/remove/display-mode trigger a
  one-shot `refresh()` = prep + publish, 0% GPU idle). Also in D1b: bounded in-flight
  (K=2 event ring in SimulationController), render stream → non-blocking + HIGH
  priority / sim stream LOW (the overlap enabler), count-path fix (true prev-publish
  sampling; 1-late steady, ~K+1-late transiently), spawn/remove per-op
  `cudaDeviceSynchronize` dropped, Save = owner barrier command, debug APIs gated
  Paused-only, shutdown = stop+join → device drain BEFORE frees. **Stream ownership
  stays with `SimulationInitializer`** (moving it to MainController would only add
  construction-order coupling — Q8 decision).
- **D2 — DONE** (2026-07-02; spec `D2_async_sync_to_gpu.md` incl. resolved open
  items): `sync_to_gpu` (working_set + neighbors) → `cudaMemcpyAsync` on the sim
  stream; `h_sync_block` + `cpu_neighbors` pinned; ONE `guard_event` owned by
  `ActiveDomainsIndex` — recorded after both copies, synchronized at the top of
  `apply_deltas` BEFORE the table mutations (the point of reuse). The rebuild no
  longer stalls the owner on a null-stream device-wide barrier. Sim stream STAYS
  BLOCKING (the D1b content-editor contract depends on it; flip = D3+ decision).
- **D3 — DONE** (2026-07-02; spec `D3_deferred_rebuild.md`): deferred-load rebuild.
  `DomainSetController` = a state machine (`requestRebuild` latest-wins target +
  `pollAndApply` driven every owner iteration): normal pan takes the zero-lag
  FAST PATH (active adds resident from the prefetch ring → swap immediately,
  prefetch load runs in background); teleport/fast pan DEFERS the swap until the
  load thread completes (non-blocking poll; sim steps the OLD set — never waits
  on disk). The rebuild's `storage.sync()` PRE/POST and the teleport
  double-sync branch are GONE. Swap GPU-orders its table upload after the load
  (`cudaStreamWaitEvent(sim, load_done_event)`). Eviction protocol implements
  swap→evict(save)→free literally (also fixes a LATENT torn-save bug live since
  D1a: eviction D2H vs in-flight ticks — the save stream now waits the swap's
  guard event); `sync()` flushes pending eviction batches cold-path (Save/
  shutdown). `set_camera_info` stamps on successful swap only.
- **D4 — DONE** (2026-07-02; spec `D4_camera_hybrid.md`): camera hybrid at render,
  with the user's fresh/**clamp**/hold policy (richer than the design's binary
  fresh/hold): the transform camera = the latest VIEW camera when within the
  render_margin ring; clamped per-axis to the ring when within half the coverage
  (follows the pan to the edge); held at `set_camera` beyond (teleport
  freeze→cut). Trigger: D3's swap-only stamping made pan jerk by whole domains
  (the B3 interim transformed directly by the stamp). `UnityBufferFiller` stores
  the latest view camera (`setViewCamera` from `Sim::updateCamera`, both under
  `g_api_mutex`); the policy resolves HOST-side and substitutes into the by-value
  meta copy — the fill kernel unchanged. Pan smoothness is now RENDER-fps (was
  publish-rate), paused pan smooth without republish. "Widen Viewed" was already
  in place since B2 → D4 closed.
- **D5 — DONE (reduced scope)** (2026-07-02; spec `D5_tempo.md`): simulation
  tempo = manual speed-limit cap + rate readout; the render-health signal + AIMD
  auto-pacing DEFERRED as a contingency (user decision: measure free-run first —
  short kernels preempt well, K=2 bounds the backlog, no degradation observed).
  `TempoController` (header-only, schedule math + sliding-1s rate window with an
  atomic readout) is a member of `SimulationController`; `update()` stays unpaced
  (make_step/SimTests untouched) — the Running loop asks `timeUntilNextTick()`
  and does a **bounded inbox cv-wait** to the deadline (commands responsive under
  any cap). API: `SimAPI_SetSimulationSpeedLimit(double)` (1.0 = 100 updates/s;
  default maxDouble = free-run; ≤0 ignored) + `SimAPI_GetSimulationSpeed()`
  (raw updates/s, last-second window). In-flight K stays 2 (= the minimal
  no-idle value; K=1 would add a per-tick submission bubble).
- **D6 — CLOSED, subsumed by D1b** (user + assistant review, 2026-07-02): the
  event-driven Paused state IS both modes — with frozen physics nothing mutates
  the world without a user command, so refresh-on-command ≡ continuous PauseLive,
  and the idle cv-sleep ≡ PauseHard (0% GPU/CPU); commands additionally apply
  immediately instead of queuing to resume. The enabler (Verlet phase extraction)
  was step A. No separate D6 work remains.
- **Option B decoupling: ALL STAGED STEPS DONE** (A, M, B1–B3, pre-D, D1a, D1b,
  D2, D3, D4, D5-reduced, D6-subsumed). Deferred follow-ups: velocity-color
  (additive, own task); auto-pacing D5b (contingency); non-blocking sim-stream
  flip + editor async upload; real async spawn/remove result contract.

### D1b — implemented (owner thread + CommandInbox + play/pause/step API)

| Class / file | Filter | Note |
|---|---|---|
| `MainController` (`main_controller.{h,cu}`) | `2_Orchestration\3_Controllers\MainController` | owner thread + router; owns `CommandInbox` (by value) + `std::thread` + `alive`/`running_requested` atomics + owner-local run state; deps `DomainSetController*`, `SimulationController*`. Loop: paused-sleep → registers (run-state, display-mode, camera→inline rebuild) → event FIFO (spawn/remove/save/step) → tick (Running) or one-shot refresh (Paused + visual_dirty). Post side: `postCamera/postDisplayMode/play/pause/makeStep(blocking)/spawn/remove/save(blocking)`. |
| `CommandInbox` (`command_inbox.h`, header-only) | `2_Orchestration\5_CommandInbox` | pure transport: 3 latest-wins registers (camera / display mode / run state) + event FIFO (`SpawnCommand/RemoveCommand/SaveCommand{promise}/StepCommand{promise}`); one mutex + cv; activity flag consumed by `waitForActivity` (no lost wakeups); `wake()` for shutdown. |
| `SimulationController` | (unchanged filter) | REWORKED into the engine role (the planned `SimulationEngine` — the user kept the old name): `update()` (full tick) + NEW `refresh()` (prep + publish, the PauseLive body) + bounded in-flight ring (K=2 `cudaEvent`, wait at entry / record on the sim stream at end; shared by ticks and refreshes); ctor takes the sim stream; SHEDS the spacing table (`m_substances_data`, `molecule_spacing[]`, `getMoleculeSpacing/getMaxFillDensity`). Debug passthroughs stay. |
| `Sim` | — | holds a `SubstancesData` view (catalog outlives Sim): spacing/density computed on demand via `packing::`; spawn type-validation API-side (fills `results[]`, enqueues valid); routes update→makeStep, camera→post+`latestCount`, display-mode→register, spawn/remove→enqueue, save→file copies + owner barrier; NEW `play()/pause()`; debug gate `debugAllowed` (Paused only). |
| `sim_api` | — | NEW exports `SimAPI_Play` / `SimAPI_Pause`; `SimAPI_Update` = make_step (doc'd); threading comment rewritten (owner runs OUTSIDE `g_api_mutex`; blocking calls wait on owner futures while holding it — safe, owner never takes it). |
| `SimulationInitializer` | — | builds `MainController` last + `start()`s it (Paused); shutdown: `stop()` (signal+wake+join) → `cudaDeviceSynchronize` (drain BEFORE frees) → resets; sim stream now LOW priority (still blocking until D2). |
| `UnityBufferFiller` | — | render stream → `cudaStreamCreateWithPriority(cudaStreamNonBlocking, greatest)`: escapes null-stream barriers (rebuild's sync `sync_to_gpu` no longer stalls render) + fill preempts sim kernels. |
| `SnapshotBuffer` | — | count-path fix: `publish()` samples the PREVIOUSLY published slot's totals (`m_last_published_idx`) — 1-late steady state, ~K+1-late transiently (see spec). |
| `DomainSetController` | — | + `saveWorlds(dir)` (blocking page flush; the owner's Save barrier body). |
| `DomainContentEditor` | — | per-op `cudaDeviceSynchronize` dropped (owner-loop hot path; relies on blocking sim stream + sync spawn upload — revisit in D2). |
| SimTests | — | + `playpause` smoke scenario (`SimTests.exe playpause`). |

## Dissolved classes

**`SimulationController`** — no coherent single responsibility; each piece re-homes:
- `update()` → `SimulationEngine`.
- `spawnMolecules` / `removeMolecules` + `SpawnBufferStorage` → `DomainSetManager` (content).
- `buildMoleculeSpacingTable` / `getMoleculeSpacing` / `getMaxFillDensity` →
  catalog-side helper (or computed in the API from `g_catalog` via `packing::`).
- `debugPrepareLJ` / `debugRunLJAndDump` / `debugTimeLJ` → debug facade /
  direct WSM access from SimTests (dev tooling, not the live loop).

**`CameraController`** — splits four ways:

| Piece | New home |
|---|---|
| `update_camera_active_domains` (whole rebuild) | `DomainSetManager` |
| `active_calculator`, `storage_calculator` (stateful) | `DomainSetManager` |
| refs: `active_domains_index`, `storage_controller`, `constant_active_registry` | `DomainSetManager` |
| `additional_simulating_layers`, `storage_margin`, `current_world_index`, `setWorldIndex` | `DomainSetManager` |
| viewed selection (`GridRect(cam,0)` → `get_domain_indexes`) | `SnapshotPublisher` (now `+ render_margin`) |
| `prepareCommonData`, `common_preparer`, `d_domain_indices`, `commonData` | `SnapshotPublisher` (index-upload + count machinery deleted) |
| `current_camera_info` (latest input) | `CommandInbox` (CameraRegister) |
| `updateCamera(...)` | dissolves: API posts camera→Inbox; rebuild→DomainSetManager; viewed/prepare→SnapshotPublisher; count from SnapshotBuffer |
| `molecules_pipeline`, `atoms_pipeline`, `registerGraphicsBuffer`, `renderVisualData` | `RenderController` (render side) |

**`VisualPipeline<Mode>`** — dissolves. Its **preparation** essence (prefix sums,
extractors, populate) → `SnapshotPublisher`, now **unified** across molecules and
atoms: the snapshot output is uniform (`{local_pos, type}` + mode tag), so the
selection / prefix / publish wrapper is shared and only the inner gather is
mode-parameterized (`molecules.position` vs `lj_data.visual`). Any future split
stays *inside* `SnapshotPublisher`. The final Unity-buffer fill (camera transform
→ write `RawParticle`) is a **trivial kernel in `RenderController`** (it owns the
mapped D3D buffer) — not a port of the prep-heavy pipeline. So `VisualPipeline` as
a class goes away; it is NOT a home for `RenderController`.

Debug coexistence note: standalone debug runs cannot share the live threaded
loop; pattern is "pause → debug" or test-only direct WSM access. Impl detail, TBD.

## Command organization

- **Settings** (latest-wins atomics/registers, read each tick): `camera`,
  `SimState`, `DisplayMode`, desired-`tempo`. **Host-control** values (drive CPU
  rebuild/phase/pace decisions); NOT GPU-mirrored — the only kernel-needed value
  (camera) already rides the snapshot's `set_camera` to the GPU.
- **Events** (FIFO, ordered one-shot): `Spawn`, `Remove`, `Save`.
- `CommandInbox` = pure transport; `MainController` = router.

| Command | Type | Routed to |
|---|---|---|
| Camera | setting | `DomainSetManager.requestRebuild` (+ `pollAndApply` per tick) |
| Spawn / Remove | event | `DomainSetManager.applySpawn` / `applyRemove` (validation in API/helper) |
| Save | event | `DomainSetManager.save` + MainController skips ticks during the blocking phase |
| Pause / Resume | setting | `SimState` (MainController loop-halt for `PauseHard`; SimulationEngine phase-gating for `PauseLive`) |
| DisplayMode | setting | `SimulationEngine.tick(mode)` → publisher fills + stamps; render reads `snapshot.mode` |
| Tempo | setting | `TempoController` |

API returns: `UpdateCamera` → latest published count; `Spawn`/`Remove` → `1`
(iter1); `Save` → blocks until complete.

## Design principles applied (why this shape)

- **Single-writer:** `DomainSetManager` is the sole writer of domain state.
- **Mechanism vs policy:** `WorldSimulationManager` stays a pure render-agnostic,
  Active-only physics service; pacing/pause policy lives in `SimulationEngine`
  (orchestration), not in the physics service.
- **Paced unit = the tick (step + publish):** so `SimulationEngine` owns both the
  step and the publish — pacing covers the whole tick.
- **Thin connector exposes the pipeline:** `MainController` sequences cohesive
  subsystems; it hides nothing of the top-level dataflow.
- **Encapsulation that earns it:** `DomainSetManager` hides the riskiest logic
  (deferred-load, swap/evict ordering, async-sync); cosmetic nesting avoided.
