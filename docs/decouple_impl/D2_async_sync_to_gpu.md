# Step D2 — async sync_to_gpu + guard-event

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). Staging: `… → D1 → D2 → D3 …`.

> **STATUS: IMPLEMENTED (2026-07-02) — as pinned, open items resolved below.
> Verified: build clean; SimTests A/B golden PASS; `time 5` = 11.55 ms/Update
> (pre-D2 11.79 — within noise); `playpause` smoke extended with a Running
> pan-storm phase (40 back-to-back rebuilds, one domain per post — the
> guard-event's real exercise) — PASS; `simulation.log` clean. Unity re-check
> rides the next user session (the rebuild path is SimTests-covered).**
>
> Resolved open items (locked with the user):
> - **`guard_event` home = `ActiveDomainsIndex`** (owns the sync path). ONE event
>   for both copies: recorded in `sync_to_gpu()` after the second copy (same
>   stream, FIFO); `cudaEventSynchronize` at the top of `apply_deltas`, **BEFORE
>   `add_domains`/`remove_domains`** — the point of reuse is the MUTATION of the
>   pinned host tables, not the next copy (a wait placed just before the copy
>   would come after the mutations and let the still-in-flight previous copy read
>   a half-mutated table → torn device table for the steps queued between the two
>   uploads; copy-vs-copy ordering needs no wait at all — stream FIFO gives it).
>   No other h-block mutators exist outside this path (`NeighborsManager::clear`
>   is init-only).
> - **Stream injection = `ActiveDomainsIndex` ctor** (created after the stream in
>   the initializer); passed as an argument down to the two `sync_to_gpu(stream)`
>   calls — the sub-objects stay stream-stateless.
> - **Pageable-staging audit:** exactly two blocks pinned — `h_sync_block`
>   (`cudaMallocHost`, was `new char[]`) and `cpu_neighbors` (`cudaMallocHost`
>   raw bytes + the existing memset; POD). Nothing else in the active-set path is
>   read by the GPU asynchronously (`get_domain_pointers`/`DomainsIndex` are
>   host-only; `DomainInitializer` staging is the storage/load path → D3).
> - **Explicit non-goal:** the sim stream STAYS BLOCKING — the D1b content-editor
>   contract (sync spawn upload on the null stream ordered against in-flight sim
>   kernels) depends on it. Flipping it non-blocking is a separate later decision
>   (D3+) and requires first moving the spawn upload onto the async+guard pattern.
>   Storage barriers (`storage.sync` in the rebuild) also untouched → D3.
> - **Noted for D3 (pre-existing, NOT introduced here):** the swap→evict→free
>   invariant vs K=2 in-flight has a theoretical window — a tick/refresh enqueued
>   before rebuild R may still be executing when rebuild R+1's `storage.sync`
>   frees a page evicted at R; verify the actual free ordering when doing D3.

## Goal

Remove the per-rebuild **host stall** on the owner thread: the working_set /
neighbors pointer-table upload is a **synchronous `cudaMemcpy` H2D from pageable
host memory** — a device-wide barrier on the legacy null stream today. Make it
**async on the sim stream + pinned host + a guard event**, so a rebuild no longer
blocks the owner thread (or, in a multi-stream world, barriers everything).

This is also where the **sim stream finally flows through the active-set update**
(`3_DomainsManagement` / working_set + neighbors) — D1a deliberately left it out
(the copies are synchronous → host-ordered before the step; moving them onto the
stream *requires* making them async, which is exactly this step).

## Exact targets (verified in code, D1a survey)

Both reached via `ActiveDomainsIndex::sync_to_gpu()` (`active_domains_index.cu`),
called from `apply_deltas`:

| Site | Today | D2 |
|---|---|---|
| `DomainWorkingSet::sync_to_gpu` (`domain_working_set.cu:85`) | `cudaMemcpy(d_sync_block, h_sync_block, layout.total_bytes(), H2D)` — sync, pageable | `cudaMemcpyAsync(..., sim_stream)`; `h_sync_block` **pinned** |
| `NeighborsManager::sync_to_gpu` (`neighbors_manager.cu:115`) | `cuda_utils::copyHostToDevice(d_neighbors, cpu_neighbors, capacity)` — sync, pageable | async on `sim_stream`; `cpu_neighbors` **pinned** |

Everything else in storage stays as-is for D2 (load/save on `m_load_stream`/
`m_save_stream` + `streamSync`; `storage.sync` barriers) — that overlap is **D3**.

## The change

1. **Thread the sim stream into the active-set sync path.** Inject the sim stream
   into `ActiveDomainsIndex` (D1a injects it only into WSM / DomainContentEditor /
   SnapshotPublisher); pass it down to `DomainWorkingSet::sync_to_gpu` /
   `NeighborsManager::sync_to_gpu` (add a `cudaStream_t` param or hold it).
2. **`cudaMemcpy` → `cudaMemcpyAsync(sim_stream)`** in both.
3. **Pin the host staging blocks** — `h_sync_block` (DomainWorkingSet) and
   `cpu_neighbors` (NeighborsManager) become pinned (`cudaHostAlloc` /
   `allocPinnedMemory`). *Required:* async H2D from pageable degrades back to
   synchronous.
4. **Guard the host-block reuse with one `cudaEvent` (`guard_event`).** Record it
   after the async copies on the sim stream; `cudaEventSynchronize(guard_event)` at
   the **start of the next rebuild**, BEFORE `apply_deltas` mutates the host tables
   (`h_sync_block` / `cpu_neighbors` — the `h_offsets` writes in DomainWorkingSet,
   the `add_domain`/`exclude_domain` writes in NeighborsManager). Virtually always
   already-signaled (many sim steps elapse between rebuilds) → no-op in the common
   case; never a null-stream sync.

## Correctness (design R5)

Single CPU writer (the owner thread) of `h_sync_block` / `cpu_neighbors`; the GPU
reads them via the async H2D. The one hazard is the host overwriting the block
while a prior async H2D is still in flight — closed by `guard_event` synced at the
**point of reuse** (start of the next rebuild), not at production. No double buffer
needed (many steps between rebuilds; the event is a no-op in steady state).

General principle carried in: **guard a reused host-staging buffer with a completion
event and synchronize at the point of reuse.**

## Open (to lock when implementing D2)

- **Where `guard_event` lives** — `ActiveDomainsIndex` (owns the sync path) is the
  natural home; the record-after-copy is in `sync_to_gpu`, the sync-before-mutation
  at the top of `apply_deltas`. Confirm the exact record/sync placement (one event
  covering both working_set + neighbors copies, recorded once after both).
- **Sim-stream injection into ActiveDomainsIndex** — ctor vs per-call. (In D1b the
  stream is MainController-owned; D2 just needs it reachable in the sync path.)
- **Which other pageable host staging exists** in the active-set path (audit before
  flipping to async — anything else read by the GPU async must be pinned).

## Not D2 (deferred)

Load/save stream overlap + non-blocking storage streams + deferred-load poll = **D3**.
Removing the spawn/remove `cudaDeviceSynchronize` = D-general (owner-loop). Stream
priority (render-fill high / sim low) = D1/D5.
