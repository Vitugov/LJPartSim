# Thread-safety audit — Option B as built (final check)

Date: 2026-07-02, after D5 (`09841c8`). Purpose: re-verify the design's
"correctness by construction" argument (`../decouple_sim_render_design.md`,
R1–R6 table + wait-for graph) against the ACTUAL implementation, including every
resource added during D1–D5 that the original table did not know about.

## Threads (as built)

| T | Thread | Runs |
|---|---|---|
| T1 | Unity main (API) | all `SimAPI_*` posts, make_step/save future waits, debug APIs, Initialize/Shutdown/Load |
| T1' | Unity render (API) | `SimAPI_UpdateUnityBuffer` → `UnityBufferFiller::render`, `SimAPI_RegisterUnityRender` (both under `g_api_mutex`, so T1/T1' never overlap inside the API) |
| T2 | owner (`MainController::run`) | inbox drain, rebuild machine (`pollAndApply`: swap / `update_storage` / eviction launches), spawn/remove/save/step, tick/refresh, tempo |
| T4 | load thread (per world, transient) | disk read → H2D submit → slot alloc → init-kernel submit on `m_load_stream` |
| T5 | save thread (transient) | eviction D2H on `m_save_stream` → streamSync → compress/write |
| — | CUDA driver thread | `cudaLaunchHostFunc` pinned-pool release callbacks |

Streams: sim (blocking, LOW prio), render (non-blocking, HIGH), load/save
(blocking), null (spawn upload, debug launches).

## Resource table (as built; extends the design's R1–R6)

| # | Resource | Writer(s) | Readers | Coordination | Verdict |
|---|---|---|---|---|---|
| R1 | Active domain state (tables, pages content, molecule arrays) | **T2 only** (swap, spawn/remove, step) | — (T1' reads only the snapshot) | single writer | ✅ |
| R2 | New/loaded pages (`pages` map + page metadata) | T2 (`add_domains` inserts BEFORE thread launch), T4 (slot alloc of ITS batch) | T2 (residency check / resolve) | **single-flight**: C runs only after B joined the previous T4; residency/resolve read only with no T4 alive; `save_worlds` syncs first | ✅ |
| R2' | Evicted pages | T5 (D2H read) | — | batch containers owned by T2; moved to `m_saving_pages` before launch; freed only after join; D2H guard-ordered after the removing swap | ✅ |
| R3 | Snapshot triple buffer | T2 (producer slot) | T1' (consumer slot), T1 (`latestCount` atomic) | SPSC indices (acq_rel), slots always distinct; `ready`/`free` events; count = atomic | ✅ (torn-int read of a pinned `meta.total` under host run-ahead — benign, documented in D1b) |
| R4 | `CommandInbox` | T1 posts | T2 drains | one mutex + cv; activity flag consume-safe; `waitForActivityUntil` for the cap | ✅ |
| R5 | Pinned host tables (`h_sync_block`, `cpu_neighbors`) | T2 only | GPU (async H2D) | D2 `guard_event`, synced at the point of reuse (top of `apply_deltas`) | ✅ |
| R5' | Spawn staging (`SpawnBufferStorage`) | T2 only | GPU | upload = sync H2D (null stream) + BLOCKING sim stream orders it vs in-flight kernels (pinned by comment; revisit at the non-blocking flip) | ✅ |
| R6 | Streams | one owner each: sim=T2, render=T1', load=T4 (+T2 page-ctor allocs, single-flight-gated), save=T5 (+T2 enqueues the guard wait BEFORE launch, after previous join) | — | no null-stream sync on the hot path | ✅ |
| R7 | `TempoController` | T2 (setSpeedLimit via inbox, tickDone, schedule) | T1 (`integrationsPerSecond` atomics) | owner-local + 2 atomics | ✅ |
| R8 | `UnityBufferFiller` state (`m_view_camera`, interop resources, capacity) | T1 (`setViewCamera`, register) | T1' (`render`, `latestCount`) | **`g_api_mutex`** serializes all API entries — no atomics needed | ✅ |
| R9 | `MainController` flags | T1 (`alive`, `running_requested`) | T2 / T1 | atomics | ✅ |
| R10 | Load completion (`m_load_done` + `m_load_done_event`) | T4 (release-store as last action; event recorded before it) | T2 (acquire-load → join → use) | flag acquire/release + join happens-before; fast path uses the PREVIOUS (joined) flight's event instance | ✅ |
| R11 | `PinnedBufferPool` | T4, T5, driver callback | — | internal mutex + cv (verified) | ✅ |
| R12 | Substances/settings session files, `SubstancesData` views | written once at init (T1, before the owner starts) | T1 (spacing/validation), T2 (editor count) | immutable after init; `g_catalog` outlives `Sim` | ✅ |
| R13 | `ConstantActiveDomainsRegistry` | none at runtime | T2 (`filter_deltas`) | read-only | ✅ |

## GPU happens-before bridges (the design claimed two; as built there are FIVE)

| Event | Direction | Closes |
|---|---|---|
| `ready_event` | T2/sim → T1'/render | fill must not read a slot before the gather finished |
| `free_event` | T1'/render → T2/sim | re-gather must not overwrite a slot still being read |
| `guard_event` (D2) | sim stream → T2 host (+ save stream waits it, D3) | pinned-table reuse; eviction D2H ordered after the removing swap |
| `load_done_event` (D3) | load stream → sim stream | table upload (and later ticks) ordered after the loaded pages' H2D/init |
| in-flight ring ×2 (D1b) | sim stream → T2 host | bounds host run-ahead to K=2 ticks |

## Wait-for graph (acyclic → deadlock-free)

`T1 → T2` (step/save futures; owner never takes `g_api_mutex`, never waits on T1);
`T2 → T4` (join, gated by the done flag → instant); `T2 → T5` (join at the next
eviction/sync — bounded by a few page writes); `T2 → GPU` (guard / ring / cold
device-sync — own finite work); `T1' → Unity Present`. No edge into T1 → no cycle.
Liveness: the owner loop blocks only on the inbox cv (woken by every post and by
`stop()`), naps 1 ms while a rebuild is in flight, and all its joins are bounded.
Render-stopped case: `free_event` of an unconsumed slot stays signaled from its
last fill → the producer never deadlocks on a dead consumer.

## Shutdown (three layers, as built)

`g_api_mutex` (no new API entries) → `MainController::stop` (alive=false → wake →
join T2) → **`cudaDeviceSynchronize` BEFORE the frees** → component resets →
storage dtor LAST (its `sync()` joins a possibly-still-running T4/T5; anything T4
submitted after the early drain touches ONLY storage-owned memory, freed after
that sync) → stream destroys → `cudaDeviceReset` (API side). Verified safe
including "Shutdown during an in-flight deferred load".

## Design-doc drift (documentation, not bugs)

The design's correctness section describes the D1 sketch: spawn/remove wait on
futures (as built: enqueue + return), rebuild inline (as built: deferred machine),
"exactly two event bridges" (as built: five, table above), no tempo/inbox-until
wait. This audit supersedes that section as the as-built reference.

## FINDINGS (real crossings that were NOT safe — BOTH FIXED same day)

> **F-1 FIXED:** sinks switched to `_mt` (`logger_factory.cpp`); the `LogSession`
> threading-model comment updated (logging is multi-threaded; the session
> lifetime stays main-thread-only). **F-2 FIXED:** `g_api_mutex` added to
> `SimAPI_GetMoleculeSpacing` / `GetMaxFillDensity` / `IsInitialized` /
> `GetSubstancesJson` (none of them call other `SimAPI_*` — the non-recursive
> mutex invariant holds). Verified: build clean; A/B golden PASS (the guarded
> `GetMaxFillDensity` probe path exercised); `playpause` PASS (concurrent
> owner/load-thread logging exercised by the pan storm); log clean.

1. **F-1: single-threaded log sinks under multi-threaded logging.** `LogSession`
   explicitly declares "logging ONLY from the main simulation thread" and
   `LoggerFactory` builds `rotating_file_sink_st` + `stdout_color_sink_st`. As
   built, logging is routine on T2 (owner: warnings/errors every mode) and
   occasional on T1 (API errors), T4 (`find_page`/`load_pages` errors), T5.
   T4-vs-main existed BEFORE the decoupling (pre-existing hole), but D1b made
   concurrent logging the steady state. Concurrent `_st` sink writes are a data
   race (garbled lines up to UB inside spdlog). **Fix options:** (a) switch the
   sinks to `_mt` (two-word change; a mutex per log call — negligible at our
   rates); (b) route all logging through the owner (heavy, not worth it).
2. **F-2: unguarded API entries dereference `g_sim`.**
   `SimAPI_GetMoleculeSpacing` / `SimAPI_GetMaxFillDensity` (and, mildly,
   `SimAPI_IsInitialized`, `SimAPI_GetSubstancesJson` reading `g_catalog`) take
   no `g_api_mutex` → a concurrent `SimAPI_Shutdown` can delete `g_sim` mid-call.
   Pre-existing (before all D-work); low practical risk (Unity calls these from
   UI while alive) but a formal use-after-free window. **Fix:** add the standard
   `lock_guard` (+`check_initialization` under the lock) to the four entries.

Everything else checked out: the single-writer discipline, the SPSC snapshot
channel, the event bridges, the eviction protocol, tempo, the view-camera
channel, and shutdown ordering match the design's argument as extended by the
D1b–D5 specs.
