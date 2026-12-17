# Step D3 — deferred-load rebuild (sim never waits on disk)

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). Staging: `… D1 → D2 → D3 → D4 …`.
Predecessors: D1b (owner thread, `MainController` loop), D2 (async table upload +
`guard_event` in `ActiveDomainsIndex`).

> **STATUS: IMPLEMENTED (2026-07-02) — C++ verified; Unity verification pending
> (user). Locked with the user: F1 fast-path residency swap, F2 kill the teleport
> special-case, F3 names as below.**
>
> Verified: build clean; SimTests A/B golden PASS (molecule counts byte-identical
> to pre-D3: 973360 / 158840 — set, neighbors, transfers intact); `playpause`
> smoke PASS incl. the deferred FIRST rebuild, the Running pan storm (40
> back-to-back fast-path swaps + background prefetch + region-crossing
> evictions) and a post-storm `SimAPI_Save` (the eviction-flush path);
> `simulation.log` clean (no single-flight warnings). Perf note: a seeming
> 11.5→8.3 ms/Update "speedup" turned out to be laptop GPU clock state — the D2
> binary rebuilt and re-run in the same session also gives 8.33; D3 is
> perf-neutral on the tick path, as expected (the win is the REMOVED owner
> stalls at rebuild time, not tick time).
>
> Implementation deviations from the spec body below (both simplifications):
> - No separate `flush_evictions` API: `save_worlds` already calls `sync()`
>   first, and `sync()` gained the cold-path inline flush (device-sync + inline
>   `save_pages`) — finding 3 is closed there.
> - `MainController`'s paused wait: while `rebuildInFlight()` the owner naps 1 ms
>   and re-polls instead of sleeping on the inbox (an in-flight load completes
>   with no inbox activity — the swap must still land).
> - Eviction saves launch only after a SUCCESSFUL swap; on a capacity-dropped
>   swap (degraded mode) the batch stays pending (pages alive — the dropped
>   domains still sit in the active table) and flushes at the next launch/sync.

## Goal

Remove the two remaining owner-thread stalls in the rebuild:

| Today (`update_camera_active_domains`) | Cost |
|---|---|
| `storage.sync()` PRE + POST around every changed rebuild | owner waits for the **prefetch load** (disk + H2D + init kernels) every pan step |
| teleport branch: `update_storage` + inline `sync()` | owner waits the **whole region load** |

After D3 the owner never blocks on storage: loads run in background threads/streams
while sim keeps stepping the **old** active set; the swap applies when the load is
done (non-blocking poll). Teleport is the same path with a bigger load ("freeze →
cut" per the design; edge inaccuracy accepted).

## Survey findings this spec is grounded in

1. **What `sync.post` actually protects** (the "functional barrier" comment):
   (a) `resolve_slot`/`has_domain` must not read page metadata while the load
   thread allocates slots (the historic host-AV crash); (b) a second
   `add_domains` must not assign `m_load_thread` while the previous thread is
   still joinable (`std::thread` operator= on a joinable thread → `std::terminate`).
   D3 makes both impossible **by construction** (swap only after thread-done poll;
   single flight).
2. **LATENT BUG (since D1a): eviction D2H vs in-flight ticks.** The eviction save
   (D2H on `m_save_stream`) is launched while the evicted domains may still be
   referenced by up to K=2 queued ticks — and, on teleport, while they are still
   IN the active table. Pre-D1a the null-stream sim serialized with the blocking
   save stream automatically; since D1a (sim on its own blocking stream)
   blocking↔blocking do NOT serialize → a torn page save is possible. D3
   implements the design invariant **swap → evict(save) → free** literally (see
   the eviction protocol).
3. **Save-command hole once evictions are deferred:** `collect_eviction_requests`
   removes pages from `pages` and marks `cached_on_disk` at collect time; if
   `save_worlds` runs before the deferred eviction save has been launched, it
   would copy a cache `.spp` that does not exist yet → data loss. Fixed by a
   flush step in the Save path (below).

## Architecture (locked)

### DomainSetController — the deferred-rebuild state machine (F3 names)

```cpp
// public (called by MainController):
void requestRebuild(double world_x, double world_y, double vp_w, double vp_h);
                                   // latest-wins pending target (absolute -> coalescable)
bool pollAndApply();               // one call per owner iteration; drives B then C;
                                   // returns true if a swap was applied (-> visual_dirty)
bool saveWorlds(const std::filesystem::path& dir);   // D1b body + eviction pre-flush

// private state:
CameraInfo  m_pending_target;  bool m_target_dirty = false;   // latest requested camera
int         m_pending_world;                                   // world captured at request
enum class Flight { Idle, Loading } m_flight = Flight::Idle;
DomainsUpdateSet m_flight_active_deltas;   // computed at C, applied at B
CameraInfo       m_flight_camera;          // stamps set_camera_info ON SWAP only
cudaStream_t     m_sim_stream;             // ctor-injected (initializer), for the swap ordering
```

`updateCamera(x,y,w,h)` **dies**; `setWorldIndex` sets `current_world_index` +
re-posts the pending target. `set_camera_info` now updates **on successful swap
only** (fixes a pre-existing wart: today a capacity-dropped rebuild still stamped
the failed camera).

**`pollAndApply()` — phase B then phase C in one call** (a finished flight and a
new start can land in the same iteration):

```
-- B: finish the in-flight rebuild ------------------------------------
if m_flight == Loading && storage->prefetch_done(add_world):
    join the load thread (instant — the done flag means the body finished)
    swapped = applySwap()                    // see below
    storage->launch_eviction_save(remove_world, guard_event)   // evict protocol
    m_flight = Idle
-- C: start a new rebuild ---------------------------------------------
if m_flight == Idle && m_target_dirty:
    m_target_dirty = false
    active_deltas  = active_calculator(rect(target, halo))     // advances state ONCE
    if !has_changes: return swapped
    storage_deltas = storage_calculator(rect.expanded(margin)) // + constant-active filter
    if all active adds RESIDENT (checked BEFORE any thread launch):   // F1 fast path
        swapped |= applySwap()                                  // zero-lag pan, as today
        storage->launch_eviction_save(remove_world, guard_event)
        storage->update_storage(storage_deltas)                 // prefetch load, background
        // m_flight stays Idle w.r.t. the swap; the load-thread slot is guarded by
        // prefetch_done() before the NEXT update_storage (single flight)
    else:                                                       // deferred (teleport / fast pan)
        storage->update_storage(storage_deltas)                 // load thread launched
        m_flight = Loading                                      // swap at a later B
return swapped
```

Single-flight rule: **C never runs `update_storage` while a previous load thread
is not yet joined.** In the fast path the flight state is nominally Idle (the swap
is done), but the next C still gates on `prefetch_done` before touching storage —
implementation-wise both paths set `m_flight = Loading` after `update_storage`
and B's join/eviction/Idle transition is shared; the fast path merely swaps
*before* launching the load instead of after it. (So the machine is: every C with
storage changes ends in Loading; B closes it; only the SWAP moment differs.)

**`applySwap()`** (shared by both paths):

```
cudaStreamWaitEvent(m_sim_stream, storage->load_done_event(add_world), 0)
    // GPU-side ordering: the table upload + next ticks run after the init/H2D
    // kernels of the LAST load into this world (fast path: the previous flight's
    // load — its event instance is captured before the new thread re-records).
get_domain_pointers(active_deltas.adds)     // metadata stable: no thread running
ok = active_domains_index->apply_deltas(deltas, pointers)   // D2 guard + async upload
if ok: set_camera_info = m_flight_camera
```

### Storage primitives (SpatialPageManager + StorageController facade)

| New / changed | Behaviour |
|---|---|
| `std::atomic<bool> m_load_done{true}` + `cudaEvent_t m_load_done_event` | flag set false at `add_domains` thread launch, true as the thread's last action; the event recorded by the thread on `m_load_stream` after the init kernels (a fresh event is already signaled → first swap never waits) |
| `bool load_done()` / `cudaEvent_t load_done_event()` | the non-blocking poll + the GPU-ordering handle (facade: `prefetch_done(world)` / `load_done_event(world)`) |
| `bool all_domains_resident(positions)` | fast-path check: page exists && `has_domain` for every position; legal only with no thread running (guaranteed: C runs after B) |
| `remove_domains` | still decrements counts + collects evictions into `pending_evictions` + `m_pending_save_requests`, but **no longer launches the save thread** |
| `launch_eviction_save(cudaEvent_t after)` | the eviction protocol (below); called by the controller AFTER the swap of the rebuild that queued the evictions |
| `sync()` | unchanged role (Save/shutdown cold path) + flushes any still-pending eviction requests safely (`cudaDeviceSynchronize` first — cold path only), then frees `pending_evictions` |

### Eviction protocol (fixes finding 2, implements swap→evict→free)

`launch_eviction_save(after_event)`:

1. If a previous eviction save thread is joinable → **join** (usually long done;
   genuinely blocking only if two region-crossings happen faster than a few page
   writes — rare and bounded) → **free** the previous batch's pages
   (`pending_evictions` of that batch): its save waited on the guard → the D2H
   completed → the guard fired → no in-flight tick references them.
2. If the new batch is empty → done. If it contains only empty pages
   (`gpu_bytes == 0` — never referenced by sim) → free them immediately, done.
3. `cudaStreamWaitEvent(m_save_stream, after_event, 0)` — the D2H batch is
   GPU-ordered **after** the table upload of the swap that removed the domains
   (FIFO ⇒ after every tick that could still reference the page). Then launch the
   save thread (`save_pages`: D2H → streamSync → compress/write).

`after_event` = `ActiveDomainsIndex::sync_guard_event()` (the D2 guard — recorded
after every table upload; new tiny accessor).

### Save command / shutdown interplay (fixes finding 3)

`DomainSetController::saveWorlds` (the D1b Save-barrier body) gains a pre-flush:
`storage->flush_evictions(guard_event)` — launches any not-yet-launched eviction
saves (guard-ordered) and joins them — then `save_worlds` + `wait_for_save` as
before. So the cache `.spp` files exist before `collect_cached_files` copies them.
Shutdown: unchanged (device drained by the initializer before storage dtors; the
dtor's `sync()` joins threads and frees evictions).

### MainController loop delta

```cpp
if (m_inbox.takeCamera(cam))
    m_domain_set->requestRebuild(cam.world_x, cam.world_y, cam.viewport_w, cam.viewport_h);
if (m_domain_set->pollAndApply())   // EVERY iteration (not only on camera posts)
    visual_dirty = true;            // paused: refresh shows the swapped-in set
```

`pollAndApply` must run every iteration (also with no camera post) so an in-flight
load completes into a swap while the user is idle/paused.

## What dies

- `storage.sync()` PRE + POST in the rebuild (the "functional barrier" comment and
  the crash it guarded — obsolete by construction).
- The `changed_significant` teleport branch (`update_storage` + inline `sync`) —
  F2: one machine, the residency check routes it (locked with the user).
- `DomainSetController::updateCamera` (replaced by `requestRebuild` + `pollAndApply`).

## Known costs / non-goals (documented, not fixed here)

- A spawn during an in-flight load: its synchronous null-stream upload barriers
  against the blocking load stream → the owner can stall up to the load tail.
  Rare interactive op; goes away with the "non-blocking flip + async editor
  upload" package (D3+/separate decision).
- Deferred (non-resident) swaps lag by the load time — by design (sim steps the
  old set; render shows the old coherent frame; D4's camera hybrid improves the
  visual during the gap).
- `cudaFree` of evicted pages on the owner thread may context-sync on some
  drivers (today it sits in `sync()` anyway); `cudaFreeAsync` is a later option.

## Verification

- Build clean; SimTests A/B golden PASS; `time 5` sane; `simulation.log` clean.
- `playpause` smoke (incl. the Running pan storm — now exercising fast-path swaps
  with background prefetch) PASS; extended with a mid-session `SimAPI_Save` (the
  eviction flush path) returning success.
- Unity (user): pan/zoom smooth (no per-rebuild hitch), teleport = freeze→cut,
  spawn/remove OK, save/load round-trip OK.
