# Decoupling Simulation and Render into Separate Threads (Option B)

## Status

> **AS-BUILT NOTE (2026-07-02):** the "Correctness argument" section below
> describes the D1 *sketch*. The final implementation was re-audited against it
> in `decouple_impl/thread_safety_audit.md` — the as-built resource table
> (R1–R13), FIVE event bridges (not two), the deferred-rebuild machine, tempo,
> and the shutdown order live there; that audit supersedes this section as the
> reference. Two findings (single-threaded log sinks; unguarded API getters) are
> tracked there.

**Steps A, M, B (B1→B2→B3), pre-D, and D1 (D1a + D1b) are IMPLEMENTED.** The snapshot
channel exists and render reads it (owner-baked snapshot over Viewed; single unified
Unity buffer + `_SnapshotMeta`; old live-render path deleted); sim runs on a dedicated
blocking stream (D1a) and, since D1b, on its OWN owner thread (`MainController` +
`CommandInbox`): the API is a command producer, the snapshot channel is truly
cross-thread (triple buffer + ready/free events + non-blocking high-priority render
stream). See `decouple_impl/` for the per-step specs (`D1b_owner_thread.md` is the
D1b contract) and `decouple_sim_render_decisions.md` for the staging.

**Deviation from the D1 sketch below (locked at the D1b review):** instead of
"`SimAPI_Update` → no-op", the API was redefined as **Play / Pause / make_step** —
initial state Paused; `SimAPI_Update` = exactly one owner-thread tick (blocking), so
SimTests keeps deterministic stepping and per-frame Unity callers keep working; the
Paused state is event-driven (owner sleeps; camera/spawn/remove/display-mode trigger
a one-shot prep+publish refresh — the PauseLive body from the Pause section, pulled
forward). Also: the rebuild is still INLINE in D1 (deferred-load poll = D3), and
`sync_to_gpu` is still synchronous (async = D2). Remaining D sections below (deferred
load, camera hybrid, tempo/auto-pacing, the full pause modes, spawn/remove result
contract) are future D2–D6 targets.

## Goal

1. Decouple the render loop and the simulation loop into **separate host
   threads** running at independent rates. A heavy render frame must not stall
   the simulation, and a heavy simulation step must not stall render. No
   interpolation — render shows the *latest published snapshot*.
2. Lay groundwork for a **velocity-color** visualization mode: the simulation
   must hand the renderer the speed of every particle (molecule and atom).

## Why this is hard (grounded in the current code)

The naive expectation was "build a snapshot, run sim on its own stream, done."
Reading the code changed the picture in three load-bearing ways:

1. **There is no molecule snapshot today.** `MoleculesMode::Extractor` reads
   **live** domain memory directly inside the render kernel:
   `domain->molecules.position[idx]`, `molecule_type_id[idx]`, `molecules_count`
   (`display_mode.h`). Render already reads the very arrays the simulation
   mutates — today a single `g_api_mutex` keeps them from overlapping. The
   moment sim runs concurrently, the render kernel reads torn
   `molecules.position` mid-integration. **A snapshot is therefore mandatory for
   decoupling, not a velocity-color nicety.**
2. **The atom snapshot already exists but lives inside sim-mutated memory.**
   `AtomsMode` reads `lj_data.visual` (`LjVisualData`), populated by
   `PopulateVisualData` during LJ prep. But `lj_data.visual` sits **inside
   `DomainWorkspace`**, which sim overwrites every step — so even the "ready"
   atom snapshot is not isolated from a concurrent sim.
3. **`prepare()` already runs on the main thread, `render()` on the render
   thread** (`camera_controller.cu` vs `Sim.cu`), and `prepare()` reads **live**
   `molecules_count` for its prefix sums.

**Conclusion forced by the code:** the snapshot must be **lifted out of domain
memory** into a buffer owned by the sim→render channel, filled by sim at
end-of-step and read-only for render. Velocity-color rides along as a third
field in that buffer.

## Three pillars

The system reduces to three concurrent "pillars" that touch domain state:

- **R — Render (Unity buffer fill):** maps the D3D11 resource, runs the write
  kernel, unmaps. **Reader only** once it reads a snapshot → always parallel,
  blocks no one.
- **D — Active-set rebuild** (formerly "paging"): recompute the active domain
  set, **load domains from disk**, repoint the active table. The expensive,
  frequent, variable-latency operation.
- **S — Simulation:** the kernel pipeline that mutates molecule arrays.

**Invariant (scheme-independent):** R only *reads* the snapshot → always
parallel. D and S both *write* domain state → **mutually exclusive always**: you
cannot integrate a domain set that is being rebuilt/loaded. The coordination
scheme only decides *how* D and S exclude each other and *which thread runs D*.

## Ownership model: command-queue + single super-controller

Chosen scheme: **command-queue with a single owner** (`MainController`).

- **`MainController` (new) — the single writer/owner.** Owns the simulation
  thread, the command queue, the domain state (`ActiveDomainsIndex`,
  `StorageController`), the snapshot buffers, the sim stream, and **both**
  stateful delta calculators (`active_calculator` + `storage_calculator`). Its
  loop: *drain commands → step physics → publish snapshot*. The only writer of
  domain state.
- **`WorldSimulationManager` — pure physics service.** Unchanged in spirit:
  "run `update` over the data handed to it." No ownership, no threads.
- **Main side (ex-`CameraController`) — thin command producer.** Computes a
  camera target, posts commands. The visual `prepare` moves to the render side.
- **Render — separate snapshot reader.** Holds no one.

This is the clean realization of "do not communicate by sharing memory; share
memory by communicating": one owner-writer, producers of commands (main), and
readers of snapshots (render).

### Why the rebuild is nearly free for sim under this scheme

The rebuild is **already split** into three cost layers (traced to disk):

| Layer | What | Cost | Touches active set? |
|-------|------|------|---------------------|
| **1. Load / evict** | disk I/O + H2D + init-kernel on `m_load_stream`/`m_save_stream`, background `std::thread`s | heavy, variable | **No** — separate slots/streams |
| **2. `sync()`** | join threads + `streamSync` — a barrier waiting on layer 1 | = layer 1 (just waiting) | No |
| **3. `apply_deltas` + `sync_to_gpu`** | pointer-table shuffle + small H2D | **tiny** | **Yes** — only this |

The heavy layer 1 already runs off-thread on its own streams, loading into
**new storage pages** that are not yet in the active set. Only the microscopic
layer 3 mutates what sim iterates. The command-queue lets layer 1 fully overlap
sim while sim keeps stepping the **old** set, and applies the cheap layer-3 swap
between steps when the load completes (non-blocking poll). Sim never waits on
disk; even teleport keeps sim running the old set until the new region swaps in
a few steps later (edge inaccuracy on teleport is accepted).

### Two ordering invariants that must be preserved

1. **load → (poll done) → resolve → swap.** `get_domain_pointers` /
   `resolve_slot` and `apply_deltas` must see the page already resident and
   initialized. In the queue: sim applies the swap **only after** the poll
   reports load-done.
2. **swap → evict → free.** A removed domain must first leave the active table
   (`apply_deltas`), and only then may its page be saved and freed (the page is
   freed on the next `sync()` via `pending_evictions.clear()`). Never free a
   page sim still references.

### The `sync_to_gpu` micro-copies must become async (required, not optional)

`working_set.sync_to_gpu` and `neighbors.sync_to_gpu` are **synchronous
`cudaMemcpy` on the legacy null stream** from pageable host memory
(`domain_working_set.cu`, `neighbors_manager.cu`, `cuda_utils.h`). A sync memcpy
on the null stream is a **device-wide barrier**: the host blocks and all
blocking streams serialize at that point.

- **Today:** harmless — everything is on one stream anyway.
- **Decoupled:** poison — on **every rebuild** this tiny copy stalls the sim,
  render, and storage streams together. Periodic hitches synced to pan
  frequency.

**Fix:** `cudaMemcpyAsync` on the **sim stream** + **pinned** host blocks
(async from pageable degrades back to synchronous). The lever is the *stream*,
not the *thread* — moving the blocking copy to another host thread still issues
on the null stream = still a device-wide barrier. Stream FIFO guarantees the
table updates before the next step reads it.

**Reuse hazard, solved without a double buffer:** the host must not overwrite
the host pointer block while a previous async H2D is still in flight. Guard with
a single `cudaEvent`: record it after the copies on the sim stream, and
`cudaEventSynchronize` it at the **start of the next rebuild command**, before
mutating the host block. Because many sim steps elapse between rebuilds, the
event is virtually always already signaled → the wait is a no-op in the common
case, and it never serializes other streams (it is not a null-stream sync).
General pattern for the refactor: **guard a reused host-staging buffer with a
completion event and synchronize at the point of reuse, not at production.**

**Generalization:** in a multi-stream world *any* blocking CUDA call on the hot
path becomes a global barrier. Audit list: `cudaDeviceSynchronize` in
spawn/remove (`world_simulation_manager.cu`), the synchronous `exactCount` D2H
(`visual_pipeline.cu`), the `storage.sync` barriers. Principle: **every blocking
CUDA call either leaves the hot path or becomes async-on-its-own-stream.**

## Where the camera rect is turned into deltas (decision)

The command carries an **absolute camera target** (`CameraInfo` / rect);
`MainController` owns the delta calculators and computes deltas on the sim
thread. This is **forced by coalescing**, not a matter of taste:

- `calculateUpdate` is **stateful and incremental** — it diffs `current_rect`
  vs `prev_rect` and advances `prev_rect` (`domains_update_calculator.cu`).
- If main pre-computed incremental deltas and we coalesced (dropped
  intermediate rects), the surviving delta would assume an intermediate state
  that was never applied → corrupt active set. Incremental deltas form a
  dependent chain and **cannot** be coalesced.
- With absolute rects, the owner coalesces to the **last** rect and computes the
  delta against the **actual** applied state in one shot. Coalescing works
  because the rect is an absolute target.

Concrete trace of how far the rect leaks downstream: the only real downstream
consumer is the **eviction guard** in `collect_eviction_requests`
(`!active_pages.contains(region)`); `add_domains` ignores its rect param,
everything else works off domain-position lists. In this scheme the rect lives
**entirely inside the owner** — only the absolute target crosses the thread
boundary.

## Command-queue structure

Only **Rebuild** must be asynchronous (frequent, hot path). Spawn/Remove/Save
are rare interactive ops — main may wait on their result without harm. Hence a
**hybrid of three channels**, not one queue:

| Channel | Commands | Semantics | Transport |
|---------|----------|-----------|-----------|
| **CamReg** — latest-wins register | `CameraTarget(CameraInfo)` | coalesce: keep only the last target + `dirty` | `mutex`/seqlock, **not a queue** |
| **CmdQ** — FIFO | Spawn, Remove, Save | strict order, no coalesce | `mutex` + `deque` |
| **Control** — lifecycle | Stop/Shutdown, Load | flag + thread join | `atomic<bool>` |

- **Rebuild → register, not queue.** Coalescing: main overwrites `CamReg`, the
  owner takes the last. Absolute target → delta against real state.
- **Spawn/Remove → enqueue + return 1 (iteration 1).** Main posts and returns
  immediately; the owner applies it between steps. We intentionally drop the
  result/validation for now: today `spawnMolecules` returns per-request status
  and `removeMolecules` a count — with "return 1" that feedback is gone, and the
  domain resolve (today main-side, reads the active index) moves to the owner
  (applied between steps, may silently no-op out of bounds). Fine for iter1; a
  real async result contract is deferred.
- **Save → barrier** (pauses sim fully until the background write finishes — see
  the command classes below).
- **Lifecycle does not run "in the loop"** — it stops the loop. Load = Shutdown
  + rebuild on main (full teardown + reconstruct of the `Sim` instance; the
  per-frame loop does not handle it).

Three command classes from the trace:
1. **Light per-step** (applied between steps, sim never waits on disk):
   Rebuild, Spawn, Remove.
2. **Barrier** (short consistent GPU phase, then background): Save — for the
   first cut, pause sim fully until the background write finishes (safest).
3. **Lifecycle** (stop/recreate the thread): Initialize, Load, Shutdown.

### Owner loop (`MainController::run`)

```
init: guard_event <- recorded as already-complete
while (!stop):
  -- ingest (under mutex, brief) --------------------------------
  cam  = CamReg.take()          // take + clear dirty
  cmds = move(CmdQ)             // drain the FIFO

  -- (B) finish a DEFERRED rebuild ------------------------------
  if rebuild_in_flight && cudaEventQuery(load_done)==success:
      join(load_thread)
      cudaEventSynchronize(guard_event)        // protect h_sync_block reuse
      get_domain_pointers(); apply_deltas()    // SWAP, async H2D on sim-stream
      cudaEventRecord(guard_event, sim_stream)
      release_evictions()                      // swap->evict->free (invariant 2)
      rebuild_in_flight = false

  -- (C) start a NEW rebuild ------------------------------------
  if cam.dirty && !rebuild_in_flight:
      deltas = calc.calculateUpdate(cam.rect)  // deltas on the owner
      if deltas.has_changes:
          update_storage(deltas)               // spawn load_thread, async
          record(load_done); rebuild_in_flight = true

  -- (D) spawn/remove/save against the CURRENT set --------------
  for c in cmds: apply(c); c.promise.set_value(result)   // Save = inline barrier

  -- (E) physics step -------------------------------------------
  world_sim.update(...)                        // sim-stream

  -- (F) publish snapshot ---------------------------------------
  fill_slot(); cudaEventRecord(ready_event); publish_idx.store(slot)
```

Properties that follow:
- **(E) runs every iteration**, even while a rebuild is in flight → sim steps the
  old set, never waits on disk. Teleport = a bigger load on the same path.
- **At most one rebuild in flight** (single `load_thread`): (C) starts only after
  (B) frees the slot — preserves "join previous before spawning next."
- **Fixed in-iteration order:** swap (B) → new rebuild (C) → spawn/remove (D) →
  step (E). Spawn applies to the freshly-swapped set against the latest camera —
  the most correct interpretation.

### Render side (separate thread)

```
snap = snapshot.acquire_latest()              // atomic load publish_idx
d3dLockEnter(); map();
cudaStreamWaitEvent(render_stream, snap.ready_event)   // GPU waits slot complete
writeRawParticles(snap.bundle, camera_latest) -> render-stream
unmap(); d3dLockLeave()
```

The existing `ID3D11Multithread` Enter/Leave around map/unmap (high-FPS interop
hang fix) is preserved unchanged.

## Thread diagram

```
        +----------------------------- MAIN (T1) producer -----------------------------+
        |  UpdateCamera -> CamReg.set(cam)                         [latest-wins, mutex] |
        |  Spawn/Remove -> CmdQ.push(cmd,promise) -> wait(future)  [FIFO, sync to Unity]|
        |  Save         -> CmdQ.push(save,promise) -> wait(future)                      |
        +-------+------------------------------------------+---------------------------+
            CamReg | (atomic)                          CmdQ | (mutex)
                   v                                        v
        +------------------- OWNER / MainController (T2)  -- SINGLE WRITER --------------+
        | ingest | (B)poll->swap (sim) | (C)calc->update_storage--+ | (D)apply | (E)step|
        |                                                         | spawn/join          |
        | (F) fill slot (sim) -> eventRecord(ready) -> idx.store  |                     |
        +---+-------------------------------------+---------------+---------------------+
       Snap |(triple buf + publish_idx + ready_event)             | writes active domains
            |                                      | reads        | (pages, working_set,
            v                                      | ONLY         v  molecule arrays)
   +-------------- RENDER (T3) reader ---------+   | snapshot  +--------------+ +----------+
   | acquire_latest                           |   |           | DOMAIN STATE |<| LOAD (T4)| load-stream
   | map -> streamWaitEvent(ready) (render)   |   +---------->| GPU source   | | SAVE (T5)| save-stream
   | writeRawParticles(snap, cam) -> unmap    |               | of truth     | |   disk   |
   +------------------------------------------+               +--------------+ +----------+
```

`CamReg`/`CmdQ` — CPU channels main→owner; `Snapshot` — owner→render
(triple-buffer + atomic index + CUDA event); LOAD/SAVE — transient background
threads writing into **new/evicted** pages, never the active set.

## Correctness argument (by construction)

Correctness = **no data races** + **no deadlock** + **liveness**, proven by the
single-writer discipline rather than by testing.

### No data races: one writer per mutable resource

| Resource | Writer(s) | Readers | Coordination | Verdict |
|----------|-----------|---------|--------------|---------|
| **R1 Active domain state** (working_set, pages, molecule arrays) | **T2 only** (step + apply_deltas + spawn/remove) | — | T3 does **not** read live domains (only the snapshot) | race-free: 1 writer, 0 cross-readers |
| **R2 New/evicted pages** | T4 (load into new), T5 (save from evicted) | T2 after swap | enter R1 only via apply_deltas (T2) after poll-ready (inv. 1); free only after swap (inv. 2) | T4/T5 and T2 never overlap on one page |
| **R3 Snapshot (triple)** | T2 (fills in-progress slot) | T3 (reads published slot) | triple-buffer + `atomic publish_idx`; `ready_event` (GPU happens-before) | writer and reader never on the same slot |
| **R4 CmdQ / CamReg** | T1 push | T2 drain | `mutex` (release→acquire = happens-before) | ok |
| **R5 h_sync_block / cpu_neighbors** | **T2 only** | GPU (async H2D) | `guard_event` synced before reuse | single CPU writer; CPU↔GPU reuse closed by event |
| **R6 Streams** sim/render/load/save | one owner per stream | — | no null-stream sync on the hot path | no device-wide barriers |

The one-line argument: **R1 (domains) has exactly one writer (T2) and zero
cross-thread readers**, because the snapshot moved render onto R3. Everything
else is a transfer channel with explicit happens-before (mutex / atomic+event).
Races are absent **by construction**.

Two distinct ordering domains exist — CPU happens-before (mutex, atomics) and
**GPU stream ordering**. The bridges between them are exactly two `cudaEvent`s:
`ready_event` (T2→T3, "slot finished on GPU") and `guard_event` (R5 reuse). No
other bridge is needed — that is the completeness of the synchronization list.

### No deadlock: the wait-for graph is acyclic

Blocking waits and the direction of the "waits-for" edge:
- T2 `cudaEventSynchronize(guard_event)` → waits on **its own** GPU work (sim
  stream always progresses, copy is tiny). Edge T2→GPU, not to a host thread.
- T2 `cudaEventQuery(load_done)` — **non-blocking** (no edge).
- T3 `d3dLockEnter` → waits on Unity Present (always progresses). T3→Unity.
- T3 `cudaStreamWaitEvent(ready)` — **GPU-side**, host does not block.
- T1 `wait(future)` for spawn/remove/save → waits on T2. Edge **T1→T2**.
- **T2 never waits on T1** (drain is non-blocking) — no back-edge T2→T1.

Host-thread wait graph: `T1→T2` and `T3→Unity` — no cycle. Deadlock impossible.

### Liveness

- T2's loop never blocks unboundedly (only its own small GPU work) → always
  progresses; (E) and (F) run every iteration.
- A rebuild is **always eventually applied**: the load is finite →
  `cudaEventQuery` eventually succeeds → (B) swaps.
- The snapshot is **always eventually published** → T3 always sees fresh data
  with bounded lag.
- T1's future **always eventually completes** (T2 drains every iteration).

### Design methodology used

- **Single-writer / ownership discipline** — the primary tool; data-race-freedom
  by construction (the table above).
- **Message-passing / CSP** — commands as messages with ownership transfer.
- **Happens-before reasoning** (Lamport, C++ memory model) — completeness of the
  cross-thread visibility edges.
- **Wait-for graph** — deadlock-freedom via acyclicity.
- **Lock-free SPSC + triple-buffering** — the snapshot channel (R3).
- Model checking (TLA+/SPIN) is deliberately **not** needed here: the
  architecture was chosen so correctness is hand-provable. It would be warranted
  only if we adopted a multi-writer protocol (e.g. shadow-set hot-swap for an
  open-world mode).

## Snapshot format (R3 bundle)

**Decision: the snapshot is prepared over the Viewed Domains set — a subset of
Active — and the owner bakes it.** "Viewed Domains" is an existing project
concept (`VIEWED_DOMAINS_MAX_COUNT` = "max domains to display" in
`data_manager_config.h`, selected by `get_domain_indexes` over the render rect);
we **reuse it** rather than invent a new set — only move what is needed.
Active ⊋ Viewed by design: Active also holds the sim guard halo **plus
constant-active / off-screen domains** that are simulated but **not** displayed
— an important present-and-future mechanic (most Active domains are expected to
be non-displayed). The snapshot must therefore be built over Viewed (small),
never over all of Active (potentially huge).

Owner vs render (the resolved fork — **V2**, owner bakes the Viewed set):

- **Render derives the set (V1, rejected):** relocates selection + prefix-sum +
  count readback onto the render thread inside the D3D-lock window; breaks the
  "UpdateCamera returns count" contract; can request a domain the snapshot does
  not contain. Only upside: zero set-lag.
- **Owner bakes the set (V2, chosen):** render is a true minimal reader ("copy
  `snapshot[i]` → D3D buffer"); count is published with the snapshot
  (1-frame-late contract intact); single source of truth; flat, self-contained
  snapshot (no live `DomainOffsets**` indirection). The owner reuses the existing
  `get_domain_indexes` (it owns the active-domain hash) to select Viewed — the
  established selection logic **relocated, not rewritten**. Set-lag vs the fresh
  camera is handled by the camera hybrid below.

Why over Viewed and not all-Active (the corrected trade): filling all of Active
then culling would launch the fill kernel over an arbitrarily large set
(off-screen + constant-active) and discard most of it, and would conflate
Viewed with Active — destroying the off-screen-active mechanic. Filling over
Viewed makes fill/draw cost scale with what is actually shown.

### Viewed vs Active, and where the concept lives

- **Active** — owner-owned, stepped by physics; includes the sim guard halo and
  constant-active / off-screen domains. Never enters the snapshot wholesale.
- **Viewed** (⊆ Active) — `Viewed = view(set_camera) + render_margin`. Selected
  by the owner via the existing `get_domain_indexes`. Only Viewed fills the
  snapshot and is drawn.
- **`render_margin` vs `sim_guard` are distinct** (both = 1 in prod, but
  unrelated). `render_margin` is the +1 ring added to the *display* set so a
  fresh camera that drifted `< 1 domain` since the publish stays covered;
  `sim_guard` (`additional_simulating_layers`) is the *physics* halo of the
  Active set. Today the render rect is `GridRect(camera, 0)` — no margin
  ([camera_controller.cu:124](Sim/camera_controller.cu)); we redefine it to
  `+ render_margin` and move the selection from `CameraController` (main) to the
  owner, keyed on `set_camera`.

Leak boundary: the Viewed concept reaches **only the owner / snapshot publish**
(which already bridges camera commands and snapshot). `WorldSimulationManager`
(pure physics) stays **Active-only** and never sees Viewed. The fill kernel
launches over `viewed_count` and **gathers** from the Active slots named by an
uploaded `viewed_indices[]` (small array, refreshed at rebuild rate, async on the
sim stream under the guard-event).

### Camera: stored as the snapshot's applicability stamp (hybrid)

The snapshot stores the **set camera** — the camera the Viewed set was built for
(the camera of the last applied rebuild), **not** the latest input camera. This
is the snapshot's *applicability stamp*: it defines the region the snapshot can
correctly serve (its baked Viewed set = `view(set_camera) + render_margin`).
Render decides per frame which camera to transform with:

```
disp = | fresh_center - snapshot.set_camera.center |   // in domain units
if disp <= render_margin:  use FRESH camera   // baked Viewed set still covers it
else:                      use snapshot.set_camera   // hold the coherent old frame
```

This takes the best of both worlds, and the displacement test naturally
separates the three motion cases:

- **Pan** (move through the world): tuned speed is `< 1 domain/frame` and
  `render_margin >= 1`, so `disp <= render_margin` always holds → **fresh camera
  → instant**, no glitch.
- **Zoom**: center does not move (`disp = 0`) → always fresh; zoom itself is
  Unity-side (projection), so this is **identical to the no-store variant**. A
  black ring on extreme zoom-out is a separate *set-coverage* matter (the set is
  centered correctly, just too small) — hold does not and should not touch it.
- **Teleport** (center jumps past coverage): `disp > render_margin` → **hold
  `set_camera`** = coherent old frame, no garbage, until the rebuild loads region
  B and publishes a snapshot whose `set_camera` is near the fresh center →
  `disp <= render_margin` → switch to fresh → cut to the new location.
  "Freeze → cut," delayed but glitch-free.

Coherence requirement: because the held frame transforms the Viewed set by
`set_camera`, the owner must stamp `set_camera` (matching the baked set), not the
latest input camera — otherwise `set = A` with `camera = B` would glitch during
the hold. So the owner tracks "current set camera" = camera of the last applied
rebuild and stamps it into every publish.

Camera independence of the geometry: the snapshot stores per-domain
`domain_offset` (world grid) + per-particle **local** position (matching today's
kernel); the camera (fresh or held) is applied only at the final transform.

Minor (not a normal-operation concern): if a rebuild lags badly and the fresh
center hovers exactly at the coverage edge, fresh↔hold could flicker — add a
small hysteresis on the threshold. Does not arise when the sim publishes fast.

Per display mode: only the current `DisplayModeId` is snapshotted (render shows
one mode at a time). The snapshot carries a `mode` tag. **Output is a single
unified Unity particle buffer** (not the legacy molecule+atom pair) — one mode per
frame makes a second buffer dead weight, and one buffer means one interop resource
and no buffer/material swap on a mode change. **The mode reaches the shader via a
C++-written `_SnapshotMeta` side buffer (`[mode, count, …]`), written in the SAME
interop pass as the particles** (atomically consistent); the shader binds BOTH
lookup sets and selects by `mode`. So the *displayed* mode is snapshot-authoritative;
a mode change is a COMMAND (Unity → owner) whose effect lags by the publish latency
but never tears. (See the decisions log "Render output buffer & display-mode".)

Structure (one triple-buffer slot) — **iteration 1, existing modes only**:

```
SnapshotSlot:
  int          mode;                 // Molecules | Atoms
  GlobalPos    set_camera;           // applicability stamp: camera the Viewed set was built for
  int          render_margin;        // +ring radius (domains) for the disp test
  int          viewed_count;         // Viewed domains in this slot  (Vn)
  int2         domain_offset[Vn];    // per Viewed domain, world grid
  int          count[Vn];            // per Viewed domain particle count
  int          prefix[Vn];           // baked by owner: base offset for v in the OUTPUT buffer
  int          total;                // sum of count[] = instance count (count contract)
  // per-Viewed-domain fixed-capacity slots (P = per-domain limit), camera-independent:
  float2       local_pos[Vn][P];
  uint16_t     type[Vn][P];
  cudaEvent_t  ready_event;          // GPU happens-before for render
```

**Layout decision: fixed per-domain slots** (not compact). This mirrors the
existing `LjVisualData` / `PopulateVisualData` pattern — the same per-domain
buffer, just lifted out of `DomainWorkspace` into the external triple buffer and
sized to `VIEWED_DOMAINS_MAX_COUNT`. Minimal new code, trivial fill, the render
kernel barely changes (`extractor` reads snapshot slots instead of live
domains). Compact packing (scatter at fill) is a later optimization; worst-case
allocation is identical (full capacity), so compact only saves transfer/cache,
not memory — not worth the fill complexity at this step. `prefix[]` and `total`
are baked by the owner so render stays a minimal packer and the 1-frame-late
count contract holds.

Filled by a `PopulateVisualData`-style kernel launched over `viewed_count`,
**gathering** each Viewed domain's particles from its Active slot (named by
`viewed_indices[]`) into the snapshot (molecules: new; atoms: relocate the
existing populate to the external buffer). Render: pick the transform camera via
the `disp` test above, then for each Viewed domain `v` write `count[v]`
particles from `local_pos[v][..]` into the output at `prefix[v]`, applying that
camera + `domain_offset[v]`.

**Velocity / velocity-color is explicitly OUT of iteration 1.** We build the
decoupling system on the existing data first. The format stays velocity-ready:
adding it later is purely additive — a `speed`/`velocity` stream in the slot, a
matching `RawParticle` field, and the atom `v_COM + ω×r` combine at fill — with
no architectural change. See "Deferred" below.

## Simulation tempo

The sim loop runs decoupled from render fps. Tempo has two layers; the second is
a **code-level toggle** (project idiom: a `constexpr` flag like
`NEWTON_LAW_ENABLED`, **not** client-exposed) so both variants can be A/B-tested
and the better one kept.

**Always on (shared by both variants):**

- **Desired sim speed** — a client knob: target steps/sec
  (`perceived speed = steps/sec × dt`). A *preference*, not a safety mechanism.
- **Bounded in-flight** — the owner caps how far it runs ahead of the GPU (queue
  depth K via a step-completion event): bounds latency spikes and keeps render
  work from queuing behind a large sim backlog.
- **Stream priority** — render-fill stream high, sim stream low; the fill kernel
  jumps ahead of queued sim kernels at the hardware scheduler. CUDA-only — does
  **not** affect the D3D graphics engine / Present.

**Toggle — render-protected auto-pacing** (gates *only* the feedback loop):

- *ON* — render fps is the controlled variable with a floor. The render thread
  publishes a health signal (frame counter / delivery interval, shared atomic);
  the owner auto-throttles (AIMD: speed up while render meets the floor, back off
  the instant it drops frames) by inserting inter-step host sleeps — which stops
  sim submission → frees the GPU → render recovers. Sim uses all the headroom
  render leaves and yields it automatically. The desired-speed knob becomes an
  upper bound enforced only up to the render floor.
- *OFF* — no feedback loop: sim runs up to the desired-speed cap regardless of
  render health (free-run = cap at max). Display protection then rests only on
  the cap + WDDM preemption — the variant we explicitly distrust, kept solely as
  the A/B baseline.

Why a toggle, not a fixed choice: "the manual cap protects the display" is a
hope, not a guarantee — at free-run it protects nothing. Auto-pacing makes the
protection **structural** (render is the controlled floor, sim takes the rest),
but it trades sim throughput for render fps by design (one GPU, shared SMs). The
toggle lets us **measure** whether that trade beats raw free-run on real scenes
before committing.

## Pause modes

A first-class MD need: freeze the physics while the rest stays usable. **Two
modes** (owner state enum `Running | PauseLive | PauseHard`), both entered at a
step boundary (the last completed step leaves domains canonical).

**`PauseLive` — physics frozen, world still explorable.** Camera/paging,
snapshots and render stay fully alive; only time stops. The owner step **drops
three phases**:

- `verlet.build` — Verlet partner search; feeds only the force kernel.
- the integration narrow loop (`lj.int` → `mol.int`) — the actual time advance.
- the **trailing** `mol.prep` — molecules prep runs twice per step today; with no
  integration nothing moved, so the trailing re-canonicalize is redundant.

It **keeps** the leading `mol.prep` + `lj.prep` (which now ends at
`PopulateVisualData`), so visual data stays populated for both render modes and a
paged-in domain / spawned molecule is picked up automatically next iteration — no
change detection. Cost ≈ **−80% GPU** (dropped Verlet + integration are the
dominant work); the remaining ~20% (prep-to-visual) keeps the snapshot correct as
you navigate.

**`PauseHard` — everything sim-side halts (~0% GPU).** The owner loop blocks on
the resume signal: no prep, no integration, no publish, no paging applied. Render
keeps showing the **last** snapshot (Unity is independent); the camera can look
around only within that snapshot's baked coverage — beyond it the hybrid holds
(frozen edges). Queued commands accumulate and drain on resume. This replaces an
auto-idle heuristic with an explicit user choice: when you want the GPU fully
freed, pick the hard pause.

**Enabler — extract `BuildVerletList` into its own phase.** It is currently the
tail of `lj::PreparationPhase`, right after `PopulateVisualData`, and feeds only
`LJInteractionFused`. Splitting it out is a clean separation regardless of pause
(spatial-index + visual vs neighbor-search) and makes `PauseLive` a pure
"disable phases" gate with no special-casing:

```
mol.prep → lj.prep(index + visual, no Verlet) → verlet.build → [lj.int → mol.int]×N → mol.prep(trailing)
                                                 └─────────── PauseLive drops these ──────────┘
```

**Resume** (either mode): re-enable the phases; the first step runs the full prep
(now including the separated `verlet.build`) before integration. No special
handling.

Touches: `lj_preparation_phase.cuh` (drop the trailing `BuildVerletList`), a new
`verlet_build_phase.cuh` (+ vcxproj/filters), `world_simulation_manager.cu::update()`
(insert `verlet.build`; gate phases on the pause state). Update the CLAUDE.md
pipeline description (Verlet → own phase).

## Lifecycle & shutdown safety

**Load = full library restart.** At the API level `Load` is `Shutdown` +
`Initialize` (the current behaviour — it tears down and recreates the instance),
so it inherits Shutdown's safety for free.

**Thread start:** eager at `Initialize` (after the domains are seeded). An empty
active set makes `update()` early-return, so the thread idles harmlessly until
the first camera command loads domains. `SimAPI_Update` (today "step once") loses
its meaning — the sim thread self-drives at its own tempo; `Update` becomes a
no-op (or is removed). The per-frame main work (post camera, return count) stays
in `UpdateCamera`.

**The lifecycle guard is the existing pattern, narrowed.** Today `g_api_mutex` +
`g_sim != nullptr` already mutually-exclude `Shutdown` and `UpdateUnityBuffer`.
We keep that for the **API entry points** (render, command posting, lifecycle)
plus an `alive` check, but the **sim thread's stepping runs OUTSIDE this guard**
(it is driven by the owner/queue, not an API call). So render↔shutdown and
API↔lifecycle stay guarded **without** reintroducing the sim↔render per-frame
serialization we removed. In steady state the guard is uncontended (shutdown is
rare).

**Three teardown layers — each closes a different gap:**

- **CPU guard** → host concurrency (render / command-posting vs shutdown).
- **join** → the sim thread + the storage background host threads (its final
  `storage.sync`).
- **`cudaDeviceSynchronize`** → all async GPU work that *outlives the host call*.

The third is the subtle one (and easy to miss): `render()` **launches** the fill
kernel on `render_stream1` and **returns without syncing**
([visual_pipeline.cu:378](Sim/visual_pipeline.cu) — "host runs ahead"). So a
`render()` that already returned (and released the guard) can leave a kernel
**still reading the snapshot on the GPU** when Shutdown begins — the CPU guard
does not cover this, only a GPU drain does. The same holds for the active domains
(sim stream) and storage (storage streams); one device-wide sync drains them all.

**Shutdown order (under the guard):**

```
1. take guard            // no new render / posting host code
2. alive = false         // late API calls no-op (today's null-check)
3. signal sim stop; join // sim thread + storage bg threads (final storage.sync)
4. cudaDeviceSynchronize  // DRAIN: lingering render kernel + sim + storage streams
5. free snapshot / domains / storage; unregister interop; release ID3D11Multithread
6. cudaDeviceReset
7. release guard
```

The drain at step 4 must come **before** the frees — today's `Shutdown` syncs
*after* `g_sim->shutdown()` ([sim_api.cpp:88](Sim/sim_api.cpp)); the new order
moves it ahead of every free.

## Open / next (implementation phase)

Conceptual design is complete. Remaining items belong to implementation:

- **Real async spawn/remove result contract** (iteration 1 uses enqueue +
  return 1; see the command queue section).
- **Tempo A/B**: measure render-protected auto-pacing vs free-run, pick the
  default for the `constexpr` toggle.

## Deferred (separate tasks, after the system lands)

velocity-color is its own task, intentionally kept out of iteration 1 to avoid
adding complexity at this critical step. The system is designed so these are
purely additive:

- **velocity field in the snapshot:** add a `speed` (scalar) or `velocity`
  (vector) stream to the slot; molecule = `|velocity|`; atom = `|v_COM + ω×r|`
  computed at fill.
- **`RawParticle` extension (velocity-color output):** grow the D3D buffer
  struct (`{float x,y; uint packed}`) by a speed/color field — a ParticleCraft
  change (SharedDefs + shader palette).
- **Palette / mapping:** speed→color range fixed vs auto-scale.

## Constraints / lessons carried in

- Preserve the `ID3D11Multithread` interop fix; do not regress the sync
  optimization (GPU idle 51%→~9%).
- `storage.sync` is delicate (self-marked "CANDIDATE for rework in step 3").
- MSBuild does not track `.cu`→header deps: when a layout/class changes, touch
  the instantiating `.cu` files. Build with the **VS2022** MSBuild (not VS18),
  the `.sln`, Release x64.
