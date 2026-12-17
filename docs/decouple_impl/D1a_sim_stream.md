# Step D1a — dedicated sim stream

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). First sub-step of D1
(concurrency). Foundational + behaviour-preserving: move the sim-side GPU work
off the legacy null stream onto ONE dedicated stream, so D1b can run it on a
separate thread and overlap render.

> **STATUS: IMPLEMENTED + pushed (`LJPartSim c6008b4`). Verified: Rebuild clean;
> A/B golden PASS; full-Update no crash; log clean; Unity renders both modes (the
> cross-stream `ready_event` handshake now spans sim→render for real).**
> D1b CORRECTION: the "stream create/own moves to MainController in D1b" plan below
> was reversed at the D1b architecture lock — the stream STAYS owned by
> `SimulationInitializer` (all its consumers are initializer-built; moving ownership
> would only add construction-order coupling). In D1b it gained LOW priority
> (render stream HIGH + non-blocking). See `D1b_owner_thread.md`.

## Scope (locked)

- **On the sim stream:** all sim kernel launches (WSM phases), the spawn/remove
  content kernels (`DomainContentEditor`), and the snapshot gather + prefix + D2H
  (`SnapshotPublisher`).
- **NOT on the sim stream (verified host-ordered / synced; → D2/D3):**
  `sync_to_gpu` (working_set/neighbors) stays a synchronous `cudaMemcpy` — host-
  blocking, so ordered before the step (async-on-sim-stream = **D2**); storage
  load/save on `m_load_stream`/`m_save_stream` + `streamSync`; `render_stream1`
  (overlap flip = D1b/D2).
- **Stream = BLOCKING** (`cudaStreamCreate`): it synchronizes with the synchronous
  `sync_to_gpu` at the null-stream op points (conservative + correct). Two blocking
  streams (sim + render_stream1) do NOT directly serialize with each other, so
  steady-state sim↔render overlap is preserved for D1b; they barrier only at
  null-stream ops (the rebuild's `sync_to_gpu`).
- **Behaviour-preserving:** single-threaded still (g_api_mutex serializes the API);
  a blocking sim stream barriers like the null stream did for the synchronous flow.

The plumbing already exists: every `phase::execute(..., cudaStream_t stream)` →
`pipeline::run(..., stream)` → `launch<Op>(..., stream)` → `KernelLauncher::launch`
already forwards a stream. The only gap: **WSM calls the phases with no stream**
(→ null default). D1a just sources the stream and passes it.

## Changes

1. **`SimulationInitializer`** — create a blocking `cudaStream_t m_sim_stream`
   (`cudaStreamCreate`); inject the raw handle into the WSM ctor +
   `DomainContentEditor` ctor + `SnapshotPublisher` ctor (the last currently gets
   `nullptr`); `cudaStreamDestroy` in `shutdown()` (after the consumers reset).
   In D1b the stream's create/own moves to `MainController`; the injection pattern
   is unchanged.
2. **`WorldSimulationManager`** — ctor gains `cudaStream_t sim_stream` (member
   `m_sim_stream`); pass it to every `phase::execute(front_data_set, domains_count,
   m_sim_stream)` in `runPreparation` / `runCompletion` (and the debug methods, for
   consistency — single-threaded there anyway).
3. **`DomainContentEditor`** — ctor gains `cudaStream_t sim_stream` (member);
   add it to the spawn/remove kernel launch configs
   (`<<<grid, block, shared, m_sim_stream>>>`). The per-op `cudaDeviceSynchronize`
   stays (removed later in the owner-loop D-work).
4. **`SnapshotPublisher`** — no code change; the initializer injects `m_sim_stream`
   instead of `nullptr`. Gather/prefix/D2H + `ready_event` record now run on the sim
   stream; the render consumer already waits `ready_event` (cross-stream handshake
   from B3).
5. Downstream (phases → pipelines → `launch`) already forwards the stream. ✓

## Verification

- VS2022 Rebuild clean.
- SimTests A/B golden PASS (physics unchanged); full-Update no crash; `simulation.log`
  clean. Behaviour identical (the sim stream barriers like null in the synchronous flow).
- Unity: renders both modes as before (the `ready_event` handshake now spans sim
  stream → render stream for real).
