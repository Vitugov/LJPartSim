# Decouple sim/render (Option B) — Decision Log & Context Capture

## Purpose

This is the **rollback point** for the Option-B decoupling effort: every agreement,
decision (with brief rationale + the alternative we rejected), pitfall, and the
workflow we agreed for building it. The companion `decouple_sim_render_design.md`
holds the resolved *design* (the "what"); this file holds the *reasoning trail*
(the "why / why-not / watch-outs / how we proceed"). If context is ever lost,
read this first.

Status: **conceptual design complete and agreed; not yet implemented.**

## Goal

1. Decouple render and simulation into **separate host threads** at independent
   rates. A heavy render frame must not stall sim; a heavy sim step must not
   stall render. No interpolation — render shows the **latest snapshot**.
2. Lay groundwork for a **velocity-color** mode (sim hands render per-particle
   speed). Explicitly deferred out of iteration 1, but the format stays
   velocity-extensible (additive).

## Decision log (decision — rationale — rejected alternative)

### Coordination & ownership

- **Command-queue with a single owner (`MainController`).** Main posts commands;
  the owner thread is the *sole writer* of domain state. Rationale: makes D (rebuild)
  and S (sim) serialize for free on one thread, so main never blocks and the
  hot-path sim↔render serialization is gone; correctness becomes provable by
  single-writer construction. *Rejected:* rw-lock / pause-sim-on-paging — it
  re-introduces main↔sim blocking on every rebuild (frequent on pan), partially
  undoing the ~2× we already won.

- **The rebuild is already split into 3 layers** (the key unlock). Heavy disk
  load + init runs on background threads + their own streams into *new* storage
  pages (does **not** touch the active set); only the tiny `apply_deltas` swap
  mutates what sim iterates. So the owner can let load overlap stepping and apply
  the cheap swap between steps via a non-blocking poll — sim never waits on disk,
  even on teleport (edge inaccuracy on teleport accepted). Rationale: the
  expensive part was already off-thread; we just stop forcing a synchronous
  `sync()` on the caller.

- **`WorldSimulationManager` stays pure physics, Active-only.** The owner
  (`MainController`) bridges camera/commands/snapshot; physics never learns about
  Viewed or the camera. Rationale: contains the coupling; keeps physics clean.

### GPU async / barriers

- **`sync_to_gpu` (working_set + neighbors) → `cudaMemcpyAsync` on the sim stream
  + pinned host blocks + a guard `cudaEvent`.** Rationale: a *synchronous*
  `cudaMemcpy` on the legacy null stream is a **device-wide barrier** (it
  implicitly syncs all blocking streams). Harmless today (one stream); poison in
  a multi-stream world — it would stall sim+render+storage on **every rebuild**.
  Async-on-sim-stream + pinned removes the barrier and the host stall; stream
  FIFO keeps the table updated before the next step reads it. *Rejected:* moving
  the blocking copy to another host thread — the lever is the *stream*, not the
  thread; it would still issue on the null stream = still a device barrier.

- **Guard reuse without a double buffer:** record one `cudaEvent` after the async
  copies; `cudaEventSynchronize` it at the **start of the next rebuild** before
  overwriting the host block. Virtually always already-signaled (many steps
  elapse between rebuilds), and it never serializes other streams. *Rejected:*
  double-buffering the host block (unneeded memory + complexity).

- **General principle:** in a multi-stream world *any* blocking CUDA call on the
  hot path becomes a global barrier. Each one must leave the hot path or become
  async-on-its-own-stream. (Audit list: spawn/remove `cudaDeviceSynchronize`,
  the visual `exactCount` D2H, `storage.sync`.)

### Snapshot

- **The snapshot must be lifted OUT of domain memory.** Rationale: today
  `MoleculesMode` render reads **live** `domain->molecules.*` directly inside the
  kernel; once sim runs concurrently it would read torn data mid-integration.
  Atoms' `lj_data.visual` exists but lives inside the sim-mutated
  `DomainWorkspace`. So an external, render-owned snapshot is **mandatory for
  decoupling**, not just a velocity-color nicety.

- **Snapshot is built over Viewed ⊆ Active, owner-baked (V2).** Rationale: render
  becomes a true minimal reader; count is published with the snapshot
  (1-frame-late contract intact); single source of truth; flat & self-contained
  (no live `DomainOffsets**` indirection); reuses the existing `get_domain_indexes`
  on the owner. *Rejected V1 (render derives the set):* relocates
  selection+prefix+count onto the render thread inside the D3D-lock window;
  breaks the count contract; can request a domain the snapshot lacks; duplicates
  visibility logic.

- **Over Viewed, NOT all-Active.** Rationale (the decisive correction): the
  Active/Viewed distinction is *designed-in* — Active holds constant-active /
  off-screen domains that are simulated but never displayed, and most Active
  domains are expected to be non-displayed. Baking all-Active would render
  arbitrary off-screen sets and destroy that mechanic; fill must scale with what
  is shown. *Rejected:* bake-all-active (earlier accepted, then reversed on this
  argument).

- **Layout: fixed per-domain slots** (not compact), sized to
  `VIEWED_DOMAINS_MAX_COUNT`. Rationale: mirrors the existing `LjVisualData` /
  `PopulateVisualData` pattern, trivial fill, render kernel barely changes; compact
  has identical worst-case allocation so it only saves transfer/cache, not memory
  — not worth the fill complexity at iter1.

- **Triple-buffered (3, not 2).** Rationale: wait-free SPSC across *independent*
  rates needs three roles at once — consumer-reading, producer-writing,
  latest-ready-spare. Double-buffer forces either a producer stall (sim waits on
  render — kills decoupling) or a torn frame. **Note:** triple-buffering belongs
  to the concurrency step (D1), NOT to the single-threaded snapshot work (B) —
  B uses a single buffer.

### Render output buffer & display-mode (locked for B)

- **Single unified Unity particle buffer**, not the current two (molecule + atom).
  Only one mode is displayed per frame and the snapshot is already one-mode, so a
  second output buffer is always idle/stale. One buffer = `max(mol_max, atom_max)`
  instances (atoms/sites usually the larger): less VRAM than two, one interop
  resource (one `map/unmap`, one `ID3D11Multithread`), and a mode switch needs no
  buffer/material swap. *Rejected:* two buffers — there is no simultaneous-mode
  feature, `RawParticle` is format-identical for both modes, and stale-reuse is
  worthless in a live sim.
- **Display mode is snapshot-authoritative, conveyed to the shader via a C++-written
  side buffer (Option A).** A tiny `_SnapshotMeta` `StructuredBuffer` (`[mode, count,
  …]`) is written by the render-fill in the SAME interop pass as the particles, so
  the mode and the particle data are atomically consistent. The shader binds
  `_SnapshotMeta` + BOTH lookup sets (molecule + atom color/size) and selects the set
  by `mode`. *Rejected:* Unity deciding the path from its own `displayMode` — the
  async snapshot is 1+ frame late, so Unity's mode could disagree with the buffer's
  data → torn frame ("will drift apart"). *Rejected:* a mode bit per `RawParticle` (wastes a
  bit, duplicates a per-buffer constant); stashing mode in the indirect-args buffer
  (hacky).
- **Command vs displayed:** a mode change is a COMMAND (Unity → owner, via Inbox like
  the camera); the DISPLAYED mode is the snapshot's `mode` tag — it lags the command
  by the publish latency but never tears.
- Touches: SharedDefs `UnityRenderSettings` (one `particleBuffer/Size` + the meta
  buffer, was molecule+atom pairs); `ParticleRenderer` (one buffer/material, both
  lookup sets bound, draw reads `mode` from meta); `RenderController` (one interop
  resource; fill writes particles + meta). Folds with the deferred velocity-color
  (same meta / `RawParticle` channel). Implemented in B3 + a paired ParticleCraft change.

### Camera

- **Store `set_camera` in the snapshot as an applicability stamp + a render-side
  hybrid.** Evolution of this decision (kept for context):
  1. First leaned *don't store* (render uses fresh camera) — assumed a separate
     fresh-camera channel.
  2. User clarified the **real Unity camera only zooms, never pans** — pan is
     entirely the CUDA camera-relative subtraction, and the camera reaches render
     only through the pipeline. So "fresh" vs "stored" are the same value at pan
     unless we build a separate channel → no pan advantage to not-storing; and at
     teleport, *stored* holds the last coherent frame while *fresh* goes black.
  3. Synthesis (**chosen**): store `set_camera`; render uses the **fresh** camera
     while `disp = |fresh_center − set_camera.center| ≤ render_margin`, else
     **holds** `set_camera`. Pan → instant (tuned speed `< 1 domain/frame`,
     `render_margin ≥ 1`); zoom → identical either way (center unchanged); teleport
     → "freeze → cut," glitch-free.
  - Coherence requirement: the owner stamps `set_camera` = camera the Viewed set
    was built for (last applied rebuild), **not** the latest input camera — else
    `set = A` with `camera = B` glitches during the hold.

- **`render_margin` vs `sim_guard` are distinct** (both = 1 in prod, unrelated).
  `render_margin` = the +1 ring on the *display* set covering sub-publish camera
  drift; `sim_guard` (`additional_simulating_layers`) = the *physics* halo of the
  Active set. Today the render rect is `GridRect(camera, 0)`.

- **Camera rect → deltas computed by the owner from an absolute rect.** Rationale:
  forced by coalescing — `calculateUpdate` is stateful/incremental, so
  pre-computed incremental deltas can't be coalesced (dropping intermediates
  corrupts the set); an absolute target lets the owner coalesce to the last rect
  and diff against real state. The stateful calculators move into `MainController`.

### Tempo

- **Render-protected auto-pacing, behind a code-level `constexpr` toggle.**
  Rationale: "a manual steps/sec cap protects the display" is a *hope*, not a
  guarantee — at free-run it protects nothing. Make render fps the controlled
  floor; the owner auto-throttles (AIMD on a render health signal) so sim takes
  only the headroom render leaves. The toggle (ON = auto-pace, OFF = free-run to
  cap) lets us A/B which actually feels better before committing.
  - Always-on regardless of toggle: client desired-speed knob, bounded in-flight
    (queue depth via event), stream priority (render-fill high / sim low).
  - **Stream priority is CUDA-only** — it orders our sim vs fill kernels, it does
    **not** protect the shaders/Present (graphics engine, WDDM-scheduled). The
    *cap / auto-pace* is what protects the display.

### Pause

- **Two pause modes**, enabled by **extracting `BuildVerletList` into its own
  phase** (a clean refactor regardless of pause — separates spatial-index+visual
  from neighbor-search; `PopulateVisualData` stays in `lj.prep`).
  - `PauseLive` (≈ −80% GPU): drop `verlet.build` + integration loop + the
    **trailing** `mol.prep` (redundant with no integration); keep leading
    `mol.prep` + `lj.prep`(to visual). Camera/paging/snapshot/render stay alive;
    new domains/molecules are picked up automatically next iteration. Verlet is
    dropped legitimately (no forces → no neighbor search needed).
  - `PauseHard` (≈ 0% GPU): owner loop fully halts; render shows the last
    snapshot (pan only within its coverage). Replaces an auto-idle heuristic with
    an explicit user choice. *Rejected:* idle-auto-gate (PauseHard covers it).

### Lifecycle / shutdown

- **Lifecycle guard = the existing `g_api_mutex` + null-check pattern, narrowed**
  to API entry points + an `alive` flag; the **sim thread's stepping runs OUTSIDE
  it** (driven by the owner, stopped by signal+join). So render↔shutdown stays
  guarded without re-creating sim↔render serialization.

- **Shutdown needs THREE layers** (each closes a different gap): CPU guard (host
  concurrency), join (sim thread + storage bg threads), and
  **`cudaDeviceSynchronize` BEFORE the frees**. The subtle one: `render()`
  launches the fill kernel async and **returns without syncing**, so a `render()`
  that already released the guard can leave a kernel **still reading the snapshot
  on the GPU** when Shutdown begins — a CPU guard cannot cover that, only a GPU
  drain does. (Today's `Shutdown` syncs *after* the free; we move it before.)
  Same drain covers the sim & storage streams.

- **Load = full library restart** (`Shutdown` + `Initialize`) — inherits
  Shutdown's safety. `SimAPI_Update` (today "step once") → no-op; the sim thread
  self-drives. Thread starts eagerly at `Initialize` (empty set → `update()`
  early-returns until domains load).

### spawn/remove

- **iter1: enqueue + return 1** (no validation/result); the domain resolve moves
  to the owner (may silently no-op out of bounds). Rationale: rare interactive
  ops, not on the hot path; a real async result contract is deferred. *Rejected
  for iter1:* synchronous future-wait (heavier than needed for now).

### Runtime two-layer (back-domain) topology + runtime caps (step M)

- **`include_back` is a RUNTIME init option, not a `constexpr`.** Back domains are
  kept as a future feature (a meaningful second layer / possible integrator double-
  buffer), so they must not be deleted; the user controls them per-init. *Rejected:*
  compile-time `constexpr` toggle — simpler, but bakes the choice into the build and
  cannot serve a session that wants the other mode without a recompile.
- **Carrier = a small `DomainTopology` POD, value-passed from `SimSettings`.** Single
  source of truth (`two_layers` / `layer_count()`); `DomainSlotLayout` derives from it
  and stores only the bare `has_back` for byte math (the layout is value-copied into a
  `__global__`, so it stays a flat POD). *Rejected:* template specialization
  (`DomainSlotLayout<HasBack>`) — runtime flag would force compiling both + dispatch,
  pushing the branch to every call site (viral) with zero perf gain (the difference is
  a couple of host-computed offsets, no hot branch); *rejected:* virtual `IDomainLayout`
  — vtable pointer is invalid on the device after the by-value H2D copy. The
  unification of any "two specializations" lands exactly on the runtime POD.
- **The single device consumer is the render slot-index guard**, fed by
  `VisualCommonData` (not `KernelDataSet`). So the runtime active capacity rides a
  `VisualCommonData.activeDomainsCapacity` field — no sim-constants lookup / constant-
  memory entity introduced (none would even reach the render kernel cleanly, and no
  sim kernel needs a runtime global today). Migrates naturally to the snapshot fill
  params later.
- **`SimSettings` reorg (forward-compatible):** `SimGeneralSettings{
  invisibleHaloDomainsMargin, simulateTwoLayers, activeDomainsMaxCount }` (sim/core),
  `SimVisualSettings{ particleSize, viewedDomainsMaxCount }` (pure render). This makes
  `SimVisualSettings` the natural "graphics bundle" that later detaches to buffer-
  registration time (decouple-D, when `RenderController` owns it). `invisibleDomainsLayers`
  was mis-categorized as visual — it is the sim halo (`additional_simulating_layers`,
  renamed `invisible_halo_domains_margin`).
- **`field name simulateTwoLayers` keeps positional aggregate-init explicit:** no
  zero-default-safe inversion — consistent with the existing contract that every
  `SimSettings` field must be populated (gravity etc. have no safe zero either). All
  in-repo callers (SimTests) set it; the lone external caller (ParticleCraft) is fixed
  in lockstep.
- **Save/load topology guard:** `SppPageMetadata.domain_count` (1/2) is validated on
  page restore; a cross-topology load is rejected (no byte mis-restore). The flag also
  round-trips through `settings.json`, so a normal load is consistent by construction.

### D1b decisions (locked 2026-07-02, implemented same day)

- **API redefined as Play / Pause / make_step instead of "Update → no-op".** The
  original plan killed SimTests' determinism (the whole suite drives the sim via
  `UpdateCamera` + `Update` × N). User's synthesis: initial state = Paused (thread
  starts eagerly but does not step); `SimAPI_Play`/`SimAPI_Pause` toggle self-driven
  stepping; `SimAPI_Update` = make_step — exactly one tick executed ON THE OWNER
  THREAD (single-writer intact), the API thread blocks on a future; while Running it
  is a no-op + warning. One interface serves Unity and SimTests; old per-frame Unity
  callers keep working unchanged. *Rejected:* a runtime dual-path flag (two code
  paths); rewriting SimTests onto internal classes (production path untested).
- **Paused is event-driven (pulls the PauseLive BODY forward from D6).** The owner
  sleeps on the inbox cv; commands that change what render shows (camera applied,
  spawn, remove, display mode) trigger a one-shot `refresh()` = runPreparation +
  publish (no integration) — the world is explorable/editable while frozen, 0% GPU
  idle. *Rejected:* continuous PauseLive loop (~20% GPU for nothing); no-refresh
  (holes on paused pan). ACCEPTED consequence: refreshes insert extra `mol.prep`s →
  chunk-sort reshuffles indices → trajectories not bit-identical to pre-D1b runs
  (A/B golden is same-run relative; count checks order-invariant — unaffected).
- **`SimulationEngine` shipped under the old name `SimulationController`** (user: the
  rename adds nothing) — the engine role: `update()` (tick) + `refresh()` + bounded
  in-flight; spacing shed to `Sim` via on-demand `packing::` (the cache table died).
- **Sim stream ownership STAYS with `SimulationInitializer`** (reverses the D1a note
  "moves to MainController in D1b") — all stream consumers are initializer-built;
  moving ownership only adds construction-order coupling. "The owner thread owns the
  stream" is satisfied by usage discipline. Priorities added: sim LOW, render
  (UnityBufferFiller, now non-blocking) HIGH.
- **Bounded in-flight = K=2 event ring in SimulationController**, shared by ticks and
  refreshes (a paused pan storm is bounded too): wait tick(i−K) at entry, record on
  the sim stream at the end.
- **spawn results:** cheap type-validation stays API-side (needs no domain state;
  fills `results[]`, optimistic OK); world→domain resolve owner-side, silent no-op
  out of bounds. **Save:** session-file copies API-side (no domain state); page flush
  = owner barrier command (promise/future), sim does not step during it.
- **Count-path fix (found in survey):** `publish()` used to read `meta.total` right
  after enqueuing its async D2H → the value from that slot's PREVIOUS use (~3
  publishes stale). Now samples the previously-published slot → 1-late steady state;
  transiently up to ~K+1-late under host run-ahead (benign, converges; deterministic
  tests settle the device first).
- **Per-op `cudaDeviceSynchronize` dropped from `DomainContentEditor`** (device-wide
  barrier on the owner loop): safe because the spawn upload is a sync H2D and the sim
  stream is BLOCKING — both assumptions must be revisited in D2.
- **Debug APIs gated Paused-only** (atomic requested-state mirror): they run on the
  API thread against a quiescent owner (the SimTests pattern); null-stream debug
  launches serialize after the blocking sim stream.

### D2 decisions (locked + implemented 2026-07-02)

- Open items resolved as pinned: guard home = `ActiveDomainsIndex` (one event, record
  after both copies in `sync_to_gpu`); stream via the index ctor; pinned audit found
  exactly the two blocks; sim stream stays BLOCKING (D1b editor contract), storage
  barriers untouched (D3).
- **Guard-wait placement (user challenged, resolved):** the wait must sit at the TOP
  of `apply_deltas`, BEFORE the table mutations — NOT "after the mutations, right
  before the next copy". The async copy is a *deferred read*: the host buffer is
  on loan to the GPU from enqueue until the copy actually executes. The hazard is
  MUTATING the buffer while the previous copy may still read it (it would deliver a
  half-mutated table to the steps queued between the two uploads — dangling domain
  pointers in the worst case). A wait just before the next copy fires after the
  mutations (too late) and only guards copy-vs-copy ordering, which stream FIFO
  already gives for free. Principle re-affirmed: *synchronize a reused host-staging
  buffer at the point of reuse — and the point of reuse is the first mutation.*

### Explicitly explored and dropped

- **GPU-resident domain map.** Explored for *code-complexity* reasons (the
  CPU-side `DomainsIndex` + working_set/neighbors mirrors + sync plumbing), not
  performance (perf is fine and stays fine). Options weighed: full GPU hash,
  dense-grid index (implicit neighbors), zero-copy/managed memory, delta-only
  sync, stable-slots+free-list. **Dropped by the user** — the proposed options
  weren't appealing and the current code works as-is. Recorded so we don't
  re-open it without new motivation.

- **Exact-in-frame GPU-driven instance count (eliminate the count D2H).** Tried
  three ways to write the `DrawMeshInstancedIndirect` instance count GPU-side with
  no CPU round-trip: (1) CUDA writes the IndirectArguments buffer directly →
  **driver crash** (not a valid interop resource); (2) CUDA→structured meta +
  compute copies to args → **impossible** (D3D11 forbids a UAV on an
  IndirectArguments buffer); (3) CUDA→meta + `Graphics.CopyBuffer` inside the
  RenderGraph pass → **correct but slideshow** (immediate copy flushes the
  pipeline). **Dropped:** the per-frame D2H stall was already removed by the sync
  optimization (count is async, 1-frame-late), and 1-frame staleness is visually
  negligible — exactness isn't worth a pipeline stall. Count rides the snapshot
  publish (CPU, 1-frame-late) in B/B3; the meta buffer carries only `mode`.
  **If you want to go this direction anyway, READ FIRST:**
  `decouple_impl/gpu_driven_count_experiments.md` (concrete dead ends + the only
  viable path: a graph-native RenderGraph compute/copy pass in `RenderController`,
  profiled — never an immediate call in a pass).

## Pitfalls / gotchas (the "underwater rocks")

1. Synchronous `cudaMemcpy` on the null stream = device-wide barrier (multi-stream
   poison). → async-on-stream + pinned.
2. Host call returning ≠ GPU work finished. `render()` runs ahead; shutdown needs
   a GPU drain, not just a CPU guard.
3. Incremental deltas can't be coalesced — pass an **absolute** camera rect to the
   owner.
4. Active ⊋ Viewed is load-bearing (off-screen / constant-active). Snapshot over
   Viewed, never all-Active.
5. Triple-buffer is a concurrency concern (D1), not a snapshot-format concern (B).
6. `render_margin` ≠ `sim_guard` — don't conflate the display ring with the
   physics halo.
7. MSBuild does not track `.cu` → header deps: when a layout/class changes, touch
   the instantiating `.cu` files; build the **.sln** with the **VS2022** MSBuild
   (NOT VS18), Release x64. New files → update `Sim.vcxproj` + `.filters`.
8. Preserve the `ID3D11Multithread` interop fix and the sync optimization (GPU
   idle 51%→~9%); the render-source switch must not regress them.
9. The count/prefix machinery has been bug-prone historically — but we are
   **relocating/reusing** the proven prep, not rewriting it (the user's "tested >
   new" stands; the earlier reliability argument for deleting it was dropped).

## Correctness approach (by construction)

Single-writer ownership (domains written only by the owner; render reads only the
snapshot) → data-race-free by construction. Two `cudaEvent` bridges between the
CPU happens-before domain and GPU stream-ordering: `ready_event` (owner→render,
"slot finished") and `guard_event` (host-block reuse). Wait-for graph among host
threads is acyclic (`T1→T2` posting, `T3→Unity` present; the owner never waits on
main) → deadlock-free. Liveness: the owner loop never blocks unboundedly. Model
checking (TLA+) deliberately not needed — the architecture was chosen to be
hand-provable.

## Implementation staging

`A → M → B1→B2→B3 → D1 → D2→D3→D4→D5 → (D6 = A + D1)`

- **A** — extract `BuildVerletList` into its own phase (pure refactor, behavior-
  preserving, testable with SimTests now). Independent. **DONE (committed `112862f`).**
- **M (DONE, committed `9f8a8c9`)** — runtime two-layer (back-domain) topology
  toggle + runtime domain caps. Inserted before B so the snapshot's per-slot layer
  count is a runtime fact. `SimSettings.generalSettings.simulateTwoLayers` drives a
  value-passed `DomainTopology` → `DomainSlotLayout.has_back`: one-layer drops the
  back domain block (halved page slot), the back `DomainWorkspace` array, and the
  back render layer, and relaxes the (unused) back sim-gate; two-layer = byte-
  identical. `activeDomainsMaxCount` / `viewedDomainsMaxCount` are now runtime init
  params; `invisibleDomainsLayers` renamed `invisibleHaloDomainsMargin` (it is the
  sim halo, not visual). Save/load page metadata carries `domain_count` (topology
  guard). Spec + full rationale: `decouple_impl/M_back_domains_toggle.md`.
- **B (single-threaded, behaviour-preserving; the design refined heavily during
  implementation — full spec/rationale in `decouple_impl/B_snapshot.md`):**
  - **B1 — DONE.** Snapshot data contract + `SnapshotBuffer`. Refinements vs the
    original sketch: **triple buffer from the start** (not single — no rework for
    D1), **two events per slot** (`ready`+`free`, cross-stream handshake),
    per-domain fixed slots mirroring `LjVisualData` (`count` a separate array),
    **`vis_pos_t`-quantized positions** (atoms zero-copy), unified `type_id` uint32,
    `VIS_PER_DOMAIN_LIMIT = max(MOL,LJ)`, meta host-authored **by value** (no device
    mirror; only `total` is device-primary + async D2H). Owner = `SnapshotBuffer`
    via `d_array` RAII; the structs are POD views.
  - **B2 — DONE (verified: build clean; SimTests runs the split step with a real
    camera, no crash/CUDA error; A/B golden PASS).** The snapshot is **built inside
    the step, between prep and integration** (only consistent+complete point) — via a
    **2-way WSM split** `runPreparation` / `runCompletion` (`WSM` stays pure; the
    orchestrator `SimulationController::update` sandwiches the gather; aligns with
    PauseLive). Gather + publisher are **Publisher-local (`4_Snapshot\Publisher`), not
    `6_PhysicsEngine`**. **Rect** replaces `viewed_indices` (arithmetic slot mapping;
    drops the list H2D **and** `domain_offset`). Gather reads the **ORIGINAL** source
    (atoms `win_spatial`/`dom_spatial` zero-copy; molecules quantized), `vis_pos_t`-
    native. Publisher gets the **camera** (last-applied) and computes the rect +
    `set_camera` itself. `renderMargin` distinct from `invisibleHaloDomainsMargin`.
  - **B3 — DONE** (core flip `LJPartSim 53074d0` / `ParticleCraft 01adc7d`; old-system
    removal + `renderMargin` follow up). Render reads the snapshot via **one class
    `UnityBufferFiller`** (NOT `RenderController` + filler — a universal layer is a hollow
    delegator with one backend / no render thread; deferred until a 2nd backend or D1).
    It owns the interop, fills the single unified Unity buffer + `_SnapshotMeta` (`mode`
    written on-device, D4 i), records the ready/free events. Camera = `snapshot.meta.set_camera`
    (the **camera-hybrid is D4**, not B3). Count reroute → `SnapshotBuffer.latestCount()`.
    CameraController shrank to rebuild + camera state. Old render prep DELETED
    (`VisualPipeline` / `VisualCommonDataPreparer` / `VisualData` / `PopulateVisualData` /
    `lj_data.visual` / `unity_matrix_4x4`). `renderMargin` moved to `SimVisualSettings`.
    Paired ParticleCraft: one buffer/material, both lookup sets bound, shader reads `mode`.
    **This closes step B.** Full spec: `decouple_impl/B3_render_flip.md`.
- **D (staged: correct core first, then one optimization each):**
  - D1 — correct concurrent core — **DONE, split D1a + D1b:**
    - **D1a (DONE, `c6008b4`)** — dedicated blocking sim stream (spec
      `decouple_impl/D1a_sim_stream.md`).
    - **D1b (DONE 2026-07-02; spec `decouple_impl/D1b_owner_thread.md`)** —
      `MainController` owner thread + `CommandInbox` (CamReg/CmdQ incl. **Save** as
      a barrier) + lifecycle & correct shutdown (alive→join→**device-drain before
      free**) + **inline** rebuild (sim pauses on load) + bounded-in-flight (K=2) +
      stream priority (+ render stream non-blocking) + count path + set_camera
      stamping (via DomainSetController, unchanged). API redefined as
      **Play/Pause/make_step** (see the D1b decisions section). C++ verified;
      Unity verification pending.
  - D2 — async `sync_to_gpu` + guard-event. **DONE 2026-07-02** (spec
    `decouple_impl/D2_async_sync_to_gpu.md` + the D2 decisions section above).
  - D3 — deferred-load rebuild. **DONE 2026-07-02** (spec
    `decouple_impl/D3_deferred_rebuild.md`): both invariants implemented
    (load→poll→resolve→swap; swap→evict(save)→free — the eviction save is now
    guard-ordered AFTER the removing swap, which also fixed a latent torn-save
    bug live since D1a and closed the evict-free vs K=2 window). Fast-path
    residency swap keeps pan at zero lag; teleport defers the swap (sim steps
    the old set). The rebuild's PRE/POST storage syncs are gone.
  - D4 — camera hybrid. **DONE 2026-07-02** (spec `decouple_impl/D4_camera_hybrid.md`):
    implemented at the render fill with the user's fresh/**clamp**/hold policy —
    an improvement over the binary fresh/hold sketched below (case 2 follows the
    pan to the coverage edge instead of freezing; cases 1↔2 are continuous —
    case 1 is the clamp's identity region; the hysteresis concern moves to the
    rarely-reachable 2↔3 boundary). The margin-based bound (shift ≤
    render_margin·domain per axis) replaced viewport-derived math — no zoom edge
    case. Widen-Viewed was already in place since B2. Trigger: D3's swap-only
    stamping made pan jerk by whole domains under the B3 interim (render
    transformed directly by the stamp).
  - D5 — render-protected auto-pacing + toggle. **DONE 2026-07-02 in REDUCED
    scope** (spec `decouple_impl/D5_tempo.md`): manual speed-limit cap
    (`SimAPI_SetSimulationSpeedLimit`, 1.0 = 100 updates/s, default free-run) +
    rate readout (`SimAPI_GetSimulationSpeed`); the health signal + AIMD deferred
    as contingency D5b (user decision — measure free-run first; rationale in the
    spec: short kernels preempt well under WDDM, K=2 bounds the backlog, no
    degradation observed on the dev machine). Pacing = bounded inbox cv-wait
    (commands responsive under the cap), never applied to make_step.
  - D6 (+A) — pause modes (owner state enum gating phases). **CLOSED 2026-07-02 —
    subsumed by D1b's event-driven Paused** (user + assistant review): with
    frozen physics nothing mutates the world without a command → refresh-on-
    command ≡ continuous PauseLive; idle cv-sleep ≡ PauseHard (0% GPU); commands
    apply immediately instead of queuing to resume. The enabler (Verlet phase
    extraction) was step A. No separate D6 work remains.

**With this, every staged step of the Option-B decoupling is implemented**
(A → M → B1–B3 → pre-D → D1a → D1b → D2 → D3 → D4 → D5-reduced; D6 subsumed).
Open follow-ups (deferred, unstaged): velocity-color; auto-pacing D5b
(contingency); non-blocking sim-stream flip + editor async upload; real async
spawn/remove result contract.

### Six items the plan wording must pin down (from the verification)

Save command placement (D1); count path (D1); `set_camera` stamping (D1);
`render_margin` widening is part of D4 not just the disp test; B1 struct stays
velocity-extensible; preserve the interop fix + sync optimization across B3/D1.

## Workflow (how we build it)

- **Architecture (form) vs implementation (fill) are separated.** Architecture =
  class list + responsibilities + public interfaces + dependency edges + names +
  filter placement. Implementation = algorithms, private members, internal names.
- **Architecture is decided WITH the user, here, up front** (full design context +
  house style). First a **coarse whole-feature class map** (major classes,
  ownership, dependencies, filters, names) as the coherence anchor, then per-step
  refinement.
- **Per-step requirements docs** under `docs/decouple_impl/<step>.md`, each with a
  *locked* Architecture section + an Implementation-guidance section + **explicit
  decision-points for the user**. The user reviews before the task launches.
- **A separate interactive task implements each step under the user's strict
  control** — it drafts the implementation (incl. variable names/algorithms), the
  user corrects; it must **ask** (plain text, no popups) before any structural
  choice and verify against the design doc.
- **`decouple_sim_render_design.md` stays the single source of truth;** after each
  implemented step we reconcile it here before spec'ing the next.
- **Start with A** (safest, behavior-preserving) to shake down the workflow before
  the risky D1.
- All decisions on structure/naming/dependencies/filters are the user's; the user
  approves everything, but architecture is human-led up front while implementation
  is task-drafted then user-corrected.

## Out of scope / deferred

- velocity-color (snapshot motion field, `RawParticle` extension, palette) — its
  own task after the system lands; format stays additive.
- Real async spawn/remove result contract.
- Tempo A/B outcome (the toggle default).
- GPU-resident domain map (dropped).
- Compact snapshot layout (later optimization).

## Pointers

- `docs/decouple_sim_render_design.md` — the resolved design (the "what").
- `docs/decouple_impl/gpu_driven_count_experiments.md` — why exact-in-frame GPU
  count was dropped (3 dead ends) + the only viable path if revisited.
- Key code: `sim_api.cpp`, `Sim.cu`, `camera_controller.cu`, `visual_pipeline.cu/.h`,
  `display_mode.h`, `world_simulation_manager.cu`, `active_domains_index.cu`,
  `domain_working_set.cu`, `spatial_page_manager.cu`, `storage_controller.cu`,
  `4_populate_visual_data_operation.cuh`, `data_manager_config.h`.
