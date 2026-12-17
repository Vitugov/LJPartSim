# Step D1b — owner thread (MainController + CommandInbox + play/pause/step API)

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). Second sub-step of D1;
predecessor `D1a_sim_stream.md` (dedicated blocking sim stream, DONE). This is the
concurrency flip: the simulation moves onto its own **owner thread**; the API
becomes a command producer; render keeps reading the snapshot channel.

> **STATUS: IMPLEMENTED (2026-07-02) — C++ verified; Unity verified by the user
> (old per-frame-Update scheme works on the new DLL).** Implemented as specced, no
> structural deviations. Verified: VS2022
> build clean; SimTests A/B golden PASS (every `Update` = make_step through the
> owner thread); `time 5` = 11.79 ms/Update (pre-D1b 11.71 — handoff within
> noise); new `SimTests.exe playpause` smoke PASS (Play/Pause/make_step +
> paused-camera refresh; the make_step-while-Running warning fires as designed);
> `simulation.log` clean. One spec correction (count staleness) noted inline below.

## The API contract (the locked resolution of "Update vs SimTests")

Instead of a dual-path runtime flag, the API is **redefined** so one interface
serves both Unity (self-driven) and SimTests (deterministic stepping):

| API | New semantics |
|---|---|
| `SimAPI_Initialize` / `SimAPI_Load` | unchanged; the owner thread starts eagerly at the end of init, **Paused** |
| `SimAPI_Play` (NEW) | start self-driven stepping (owner loop ticks continuously) |
| `SimAPI_Pause` (NEW) | stop stepping; camera/paging/spawn/remove/render stay fully alive |
| `SimAPI_Update` | **make_step**: exactly one tick, executed on the owner thread, the API thread blocks until the step's host-side work completes (future). Legal only while Paused; while Running it is a no-op + warning log. = the old semantics ("one step per call") |
| `SimAPI_UpdateCamera` | post an absolute camera target (latest-wins register) + return `latestCount()` (published count). No longer returns −1 on capacity overflow (async; error logged by the owner) |
| `SimAPI_SpawnMolecules` | CPU type-validation on the API side (fills `results[]`: `invalid_type` / optimistic OK), valid requests enqueued (FIFO), returns the valid count. World→domain resolve happens owner-side (silent no-op out of active bounds) |
| `SimAPI_RemoveMolecules` | enqueue (FIFO) + return 1 |
| `SimAPI_Save` | session-file copies stay on the API thread (no domain state); the page flush (`save_worlds` + `wait_for_save`) runs as a FIFO **barrier command** on the owner; the API thread blocks on its future |
| `SimAPI_SetDisplayMode` | latest-wins register (was a cross-thread write into the publisher — a race once threaded) |
| `SimAPI_UpdateUnityBuffer` | unchanged (render-side snapshot consumer) |
| `SimAPI_Debug*` (LJ harness) | legal only while Paused (gate + log); they run on the API thread against a quiescent owner (SimTests usage pattern) |
| `SimAPI_Shutdown` | guard → stop+join the owner → **device drain BEFORE frees** → frees → reset |

- **Compatibility bonus:** ParticleCraft keeps working unchanged on the old
  scheme (per-frame `SimAPI_Update` = per-frame make_step while Paused). Switching
  Unity to Play/Pause is a later, optional client change (new DLL only).
- **SimTests keeps its determinism**: `UpdateCamera(); Update();` patterns behave
  as before (ordering guarantee below). Timing tests measure the real step through
  the future wait (handoff ≈ µs).

### Pause semantics (event-driven; pulls the PauseLive *body* forward from D6)

While Paused the owner loop **sleeps on a condition variable**; any post wakes it.
Commands that change what render should show (camera applied, spawn, remove,
display-mode) trigger a one-shot **`refresh()` = runPreparation + publish** (no
completion) so the snapshot covers the new state — "moving works" with
**0% GPU when idle** (vs a continuous PauseLive loop at ~20%). `make_step` runs a
full tick and clears the pending refresh (a tick publishes anyway).

**Determinism note (accepted):** paused-state refreshes insert extra `mol.prep`
runs; chunk-sort is atomic-ordered, so molecule indices reshuffle and FP summation
order shifts → trajectories are **not bit-identical to pre-D1b runs**. Our
verification is unaffected: A/B golden compares fused-vs-unfused within one run;
count checks are order-invariant. No recorded-trajectory baselines exist.

## Architecture (locked)

```
Sim (API; owns SubstancesData copy for spacing + spawn type-validation)
└── SimulationInitializer            (owns everything, injects raw; OWNS the sim stream — Q8: ownership does NOT move)
    ├── m_sim_stream                 (now created with LOW priority; still BLOCKING until D2)
    ├── WSM / ActiveDomainsIndex / StorageController / DomainContentEditor  (as today)
    ├── DomainSetController          (+ saveWorlds(dir); called ONLY from the owner thread after start)
    ├── SnapshotBuffer / SnapshotPublisher                     (count-path fix below)
    ├── UnityBufferFiller            (render stream → NON-BLOCKING + HIGH priority)
    ├── SimulationController         (REWORKED: the engine role — tick(update)/refresh + bounded in-flight; sheds spacing)
    └── MainController  ◄── NEW: owner thread; owns CommandInbox + thread + state
          uses: DomainSetController*, SimulationController*
```

Decisions folded in (from the lock round): **no `SimulationEngine` class** — the
engine role keeps the name `SimulationController` (files/filter unchanged);
`CommandInbox` filter is `2_Orchestration\5_CommandInbox` (4_ is taken by
Initialization); the sim stream **stays owned by `SimulationInitializer`**
(moving it to MainController would only add construction-order coupling; "the
owner thread owns the stream" is satisfied by usage discipline).

### `CommandInbox` — `command_inbox.h` (header-only), `2_Orchestration\5_CommandInbox`, ns `orchestration`

Pure transport (post-side API / drain-side owner), **no dispatch**. One mutex +
condition variable; every post sets an activity flag + notifies.

```cpp
struct CameraTarget { double world_x, world_y, viewport_w, viewport_h; };
struct SpawnCommand  { std::vector<core::shared::SpawnMoleculeRequest> requests; };
struct RemoveCommand { double x1, y1, x2, y2; };
struct SaveCommand   { std::filesystem::path dir; std::promise<bool> done; };
struct StepCommand   { std::promise<void> done; };
using Command = std::variant<SpawnCommand, RemoveCommand, SaveCommand, StepCommand>;

class CommandInbox {
public:  // post side (API threads; brief lock)
    void postCamera(const CameraTarget&);            // latest-wins register
    void postDisplayMode(visual::DisplayModeId);     // latest-wins register
    void postRunState(bool running);                 // latest-wins register (Play/Pause)
    void postEvent(Command&&);                       // FIFO
    void wake();                                     // shutdown: wake a paused owner
         // drain side (owner thread)
    bool takeCamera(CameraTarget&);                  // true if dirty
    bool takeDisplayMode(visual::DisplayModeId&);
    bool takeRunState(bool&);
    void drainEvents(std::deque<Command>&);
    void waitForActivity();                          // block until any post since last drain
};
```

Activity-flag discipline: the flag is cleared at the **start** of a drain; a post
landing after the drain re-sets it → `waitForActivity` returns immediately (no
lost wakeups).

### `MainController` — `main_controller.{h,cu}`, `2_Orchestration\3_Controllers\MainController`, ns `orchestration`

Owner thread + router. Owns `CommandInbox` (by value), `std::thread`,
`std::atomic<bool> m_alive`, `std::atomic<bool> m_running_requested` (the
requested Play/Pause state — read by the debug-API gate), and the owner-local
`RunState m_state` (Paused | Running; touched only by the owner after drain).
Deps (injected, non-owning): `DomainSetController*`, `SimulationController*`.

```cpp
void start();   // spawn the owner thread (initial state Paused)
void stop();    // alive=false → inbox.wake() → join (idempotent; called first in shutdown)

// API post side (thin, called by Sim under g_api_mutex)
void postCamera(double x, double y, double w, double h);
void postDisplayMode(visual::DisplayModeId mode);
void play();  void pause();                      // + m_running_requested mirror
void makeStep();                                 // post StepCommand + wait on its future
void spawn(std::vector<SpawnMoleculeRequest>&&); // pre-validated by Sim
void remove(double x1, double y1, double x2, double y2);
bool save(const std::filesystem::path& dir);     // post SaveCommand + wait on its future
bool isPausedRequested() const;                  // debug-API gate
```

**Owner loop** (`run()`):

```
while (m_alive):
    if m_state == Paused: inbox.waitForActivity()        // 0% CPU/GPU idle
    if !m_alive: break

    bool visual_dirty = false
    // -- settings registers (latest-wins; drained BEFORE the FIFO) --
    if inbox.takeRunState(rs):     m_state = rs
    if inbox.takeDisplayMode(dm):  sim->setDisplayMode(dm);      visual_dirty = true
    if inbox.takeCamera(cam):
        domain_set->updateCamera(cam...)                 // INLINE rebuild (D1: sim pauses on load; deferred-load = D3)
        visual_dirty = true
    // -- event FIFO (strict order) --
    inbox.drainEvents(events)
    for cmd in events:
        Spawn  → domain_set->spawnMolecules(...scratch results...); visual_dirty = true
        Remove → domain_set->removeMolecules(...);                  visual_dirty = true
        Save   → ok = domain_set->saveWorlds(dir); promise.set(ok)  // barrier: sim paused during flush
        Step   → if Paused: sim->update(); visual_dirty = false     // full tick publishes
                 else: log warning (no-op)
                 promise.set()
    // -- step / refresh --
    if m_state == Running:  sim->update()                // continuous ticks
    else if visual_dirty:   sim->refresh()               // prep + publish only (PauseLive body)
```

Ordering guarantee (SimTests relies on it): registers drain before events →
a camera posted before a `make_step` is always applied before that step. A spawn
posted after a `make_step` lands after it (FIFO) and re-sets `visual_dirty` →
final refresh.

### `SimulationController` — reworked (engine role; name/files/filter kept)

- **Sheds** the spacing machinery: `m_substances_data`, `molecule_spacing[]`,
  `molecule_types_count`, `buildMoleculeSpacingTable`, `getMoleculeSpacing`,
  `getMaxFillDensity`. (Home: `Sim` computes on demand via `packing::` — the calls
  are rare UI queries; the cache table dies.)
- **Keeps** `update()` (the full tick: prep → publish → completion) and the debug
  passthroughs (paused-only, gated in `Sim`).
- **Gains:**
  - `refresh()` — runPreparation + `buildAndPublish` only (no completion). The
    paused-state visual refresh; guards identical to `update()`.
  - **Bounded in-flight** (design D1 item): a ring of `K = 2` `cudaEvent_t`
    (DisableTiming). At the entry of `update()`/`refresh()`:
    `cudaEventSynchronize(ring[i-K])`; at the end: `cudaEventRecord(ring[i], sim_stream)`.
    Bounds how far the owner host runs ahead of the GPU (latency + command-buffer
    growth); shared by ticks and refreshes (a pan storm while paused is also bounded).
  - ctor param `cudaStream_t sim_stream` (for the ring records).

### `Sim` / `sim_api` — API-side changes

- `Sim` stores a `SubstancesData` copy (built once in `initialize` from the
  catalog + gravity): spawn **type-validation** (`0 ≤ type < molecule_types_count`,
  plus the `count ≤ SpawnBuffer::CAPACITY` guard) and `getMoleculeSpacing` /
  `getMaxFillDensity` via `packing::` directly.
- Routing: `update()` → `mc->makeStep()`; `updateCamera` → `mc->postCamera` +
  return `unity_buffer_filler->latestCount()`; `spawnMolecules` → validate → fill
  `results[]` → `mc->spawn(valid)`; `removeMolecules` → `mc->remove`;
  `setDisplayMode` → `mc->postDisplayMode`; `save` → file copies + `mc->save`;
  NEW `play()` / `pause()`.
- `sim_api.cpp`: NEW exports `SimAPI_Play` / `SimAPI_Pause`; debug entries gated on
  `mc->isPausedRequested()`; the threading comment block rewritten (the owner
  thread runs OUTSIDE `g_api_mutex`; the guard covers API entries only).
- Contract notes: spawn's returned count = type-valid count (out-of-bounds no
  longer subtracted); `UpdateCamera` count is the published-snapshot count
  (1-frame-late, see fix below), 0 until the first publish.

### `SimulationInitializer`

- Creates `MainController` **after** `SimulationController` (deps ready); wires
  `DomainSetController*` + `SimulationController*`; `mainController->start()` as
  the **last** line of `initialize()` (after `persistSessionFiles`). An idle
  Paused owner is inert → `SimAPI_Load`'s `load_worlds` (storage-only, API thread)
  cannot conflict.
- `shutdown()`: **first** `mainController->stop()` (signal + wake + join), then an
  explicit `cudaDeviceSynchronize()` (the design's device drain BEFORE frees — the
  dtor-order drains remain as backstop), then the existing reset order, stream
  destroy at its current place.
- Sim stream: `cudaStreamCreateWithPriority(&s, cudaStreamDefault /*BLOCKING*/,
  low)` — blocking is still REQUIRED until D2 (orders the synchronous null-stream
  `sync_to_gpu` against the step). Priority via
  `cudaDeviceGetStreamPriorityRange` (low = least).

### `UnityBufferFiller` — render stream flip (the D1b overlap enabler)

`cudaStreamCreate` → `cudaStreamCreateWithPriority(&m_stream,
cudaStreamNonBlocking, greatest)`. Non-blocking: the render fill no longer
serializes at null-stream ops (the rebuild's still-synchronous `sync_to_gpu`
barriers sim, but not render — safe: render reads only snapshot arrays + the
interop buffer, disjoint from the working-set tables). High priority: the fill
jumps ahead of queued sim kernels (CUDA-only, per the design's tempo section).

### `SnapshotBuffer` — count-path fix (owner publishes total; true 1-frame-late)

Found during the D1b survey: `publish()` sums `meta.total[]` **immediately after
the async D2H was enqueued** — it reads the pinned value left from the *previous*
gather into the same slot (≈ 3 publishes stale with 3-slot rotation), not the
intended 1-frame-late value. Benign (guards clamp) but wrong by contract. Fix
(producer-side only, SPSC intact): remember `m_last_published_idx`; at
`publish()` sum the totals of the **previously published** slot into
`m_published_count`, then swap and update `m_last_published_idx`. First publish
leaves count 0.

**Precision (implementation finding):** "landed a full publish earlier" holds in
steady state but NOT under host run-ahead — with back-to-back publishes (first
steps after init; bounded in-flight allows K=2 ticks ahead) the previous slot's
D2H may still be in flight, so the sampled value can be that slot's older content
(down to the initial 0). Net contract: **count = 1 publish late in steady state,
up to ~K+1 publishes late transiently; converges immediately once the GPU keeps
up.** Visually negligible (Unity polls per frame; the fill kernel uses device
totals); deterministic tests settle the device before the final step (see the
`playpause` smoke).

### `DomainContentEditor` — drop the per-op `cudaDeviceSynchronize`

The per-op device-wide sync (spawn/remove) becomes an owner-loop hot-path barrier
(it would also drain the render stream). Ops now run on the owner thread,
stream-FIFO-ordered before the next tick; results are returned optimistically at
post time, so nothing host-side needs the kernel's completion. The host staging
(`SpawnBufferStorage.host_buffer`) is safe to reuse iff `upload()` is a
synchronous H2D — **verify at impl**; if it is async anywhere, fall back to
`cudaStreamSynchronize(m_sim_stream)` (own stream only, not device-wide). The
editor keeps its full validation (the API-side type check is a cheap duplicate
for `results[]`); the owner passes a scratch `SpawnResult` array.

## Correctness (delta to the design's argument)

- **Single writer preserved:** domain state is written only by the owner thread
  (rebuild, spawn/remove, step) after `start()`. `load_worlds` (API thread)
  touches storage only, against an idle owner. Debug APIs run against a
  **quiescent** owner (Paused + no pending commands; SimTests' sequential usage) —
  serialized by quiescence, gated + documented.
- **Wait-for graph stays acyclic:** T1(API)→owner (futures: step/save);
  owner→own-GPU only (`cudaEventSynchronize` on the in-flight ring, inline rebuild
  storage sync); owner never waits on T1; T3(render)→Unity present. The owner's cv
  wait is woken by any post and by `stop()`.
- **No new GPU bridges:** still exactly `ready_event` / `free_event`
  (sim↔render, D1a) + the in-flight ring (owner↔own stream). `sync_to_gpu` stays
  synchronous (D2); storage streams stay barriered by the inline rebuild (D3).
- **Interop fix / sync optimization untouched:** `UnityBufferFiller::render()`
  path unchanged except the stream-creation flags; no host sync added anywhere on
  the render path.

## Wiring (files touched)

- **New:** `main_controller.{h,cu}` (filter `2_Orchestration\3_Controllers\MainController`),
  `command_inbox.h` (filter `2_Orchestration\5_CommandInbox`) → `Sim.vcxproj` + `.filters`.
- `simulation_controller.{h,cu}` — shed spacing; + `refresh()` + in-flight ring + stream param.
- `sim.{h,cu}` — MainController routing; SubstancesData copy; spawn validation;
  play/pause; spacing via `packing::`.
- `sim_api.{h,cpp}` — `SimAPI_Play`/`SimAPI_Pause` exports; debug gates; comment rewrite.
- `simulation_initializer.{h,cu}` — build/start/stop MainController; stream priority;
  shutdown order (drain before frees).
- `unity_buffer_filler.cu` — stream flags/priority.
- `snapshot_buffer.{h,cu}` — count-path fix.
- `domain_content_editor.cu` — drop per-op device sync.
- `domain_set_controller.{h,cu}` — + `saveWorlds(dir)` (storage flush body for the Save command).
- ParticleCraft: **no required change** (old scheme keeps working); optional Play/Pause adoption later.

## Sequencing (small steps, each built + verified)

1. **Prep fixes (behaviour-preserving):** SnapshotBuffer count fix; UnityBufferFiller
   non-blocking+priority stream; sim-stream priority. Build + SimTests A/B.
2. **SimulationController rework:** shed spacing (Sim takes it via `packing::`),
   add `refresh()` + in-flight ring. Build + SimTests A/B (update path unchanged).
3. **CommandInbox + MainController + routing flip:** new classes; initializer
   builds/starts; `Sim`/`sim_api` reroute (Update→makeStep, camera→post, spawn/
   remove→enqueue, save→barrier, display-mode→register, play/pause, debug gates);
   editor sync drop; shutdown order. Build + full SimTests + play/pause smoke.
4. **Docs reconcile** (architecture.md D-section, design Status, decisions staging,
   D1a "ownership moves" note — corrected: stream stays with the initializer) + memory.

## Verification

- VS2022 Rebuild clean (Release x64). ✓
- SimTests: A/B golden PASS (Update = deterministic make_step through the owner);
  `time 5` = 11.79 ms/Update (pre-D1b 11.71, handoff within noise);
  `simulation.log` clean (owner-thread spdlog OK). ✓
- New `SimTests.exe playpause` smoke (added to kernel.cu): make_steps → Play 3 s →
  make_step-while-Running (warning, no hang) → Pause → make_step → paused pan
  (owner refresh) — PASS, no CUDA errors. Note: the published count trails the GPU
  (see the count-path precision above), so the smoke settles the device before the
  deterministic count read. ✓
- Unity (user, PENDING): old scheme works as before (per-frame Update); pan while
  paused refreshes the picture; spawn while paused appears; Play mode runs
  self-driven; both display modes; interop stable at high FPS (ID3D11Multithread
  fix intact).
