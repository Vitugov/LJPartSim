# CPU↔GPU Synchronization Profiling Report

**Goal (step 0):** Measure, do not refactor. Quantify where the GPU idles waiting on
the CPU in the real per-frame Unity call cycle, as input for a future stream/event graph.

## What was measured

- **Mode A — real Unity client** (`ParticleCraft.exe`, standalone Player, D3D11).
- Tool: **Nsight Systems 2025.5.2**, launch mode (required: CUDA injection happens at
  process start; attach does not capture CUDA on Windows).
- Trace: `-t cuda,nvtx,dx11`, `--delay=20 --duration=10`.
- Build: `Sim.dll` Release x64 with `PC_NVTX_ENABLED` (committed in `Sim.vcxproj`).
- **Captured window: 746 frames in 10 s ≈ 75 fps**, steady state (camera zoomed out to a
  dense field so library calls do real work).
- Report: `nsys_reports/particlecraft_steady.nsys-rep` (+ `.sqlite`).

> ⚠️ Limitation: CPU context-switch trace and CPU sampling were disabled by nsys (require
> administrator privileges). So we have no direct "CPU thread parked on a mutex/sync"
> view. The analysis below is built from the CUDA API trace (CPU-side durations of blocking
> calls on the calling thread) + NVTX ranges + the GPU kernel timeline, which is sufficient
> to localize the idle bubbles. Re-run elevated if thread-level blocking detail is needed.

## Headline result

**The GPU is busy only ~49% of wall-clock; it idles ~51% of the time.**

| Quantity | Value |
|---|---|
| GPU kernel busy time (sum, serial on null stream) | **4.87 s** / 10 s |
| GPU busy per frame | ~6.5 ms |
| Frame period (75 fps) | ~13.4 ms |
| **GPU idle per frame** | **~6.9 ms (≈51%)** |

If CPU-side work overlapped GPU execution (async pipeline, no per-frame full drain), the
frame floor approaches the GPU-busy time (~6.5 ms → ~150 fps). **This confirms the ~2×
throughput hypothesis almost exactly.**

## The #1 stall — `gpu_log.flush` (per-frame full pipeline drain)

`WorldSimulationManager::update()` ends every frame with `gpu_log_session->flush_if_needed()`
(`world_simulation_manager.cu:120`). That function (`gpu_log_session.cu:67`) does:

```cpp
// "✅ Use a synchronous cudaMemcpy for the counter (4 bytes — cheap)"
uint32_t tail = 0;
CHECK_CUDA_ERROR(cudaMemcpy(&tail, dev_tail_.data(), sizeof(uint32_t), cudaMemcpyDeviceToHost));
```

The 4-byte transfer is cheap; the **synchronous `cudaMemcpy` on the default (null) stream is
not** — it blocks the CPU until *every* kernel queued earlier in the frame (lj.prep + narrow
loop ×N + mol.prep) has finished. It runs **unconditionally every frame**, even when the log
is empty (`tail == 0`).

- `PHASE_SYNC()` is a **no-op** here (`DEBUG_PER_PHASE_SYNC` off), so all phase kernels are
  queued async — and this one flush memcpy is where the whole frame drains.
- Gated by `PC_GPU_LOG_ENABLED`, **hardcoded to `1` in Release** (`gpu_log_config_flags.h:16`).
  The "costs almost nothing" comment is correct about the device-side *push* (error-path only)
  but wrong about the host-side *flush*, which is a full GPU sync every frame.

Evidence — NVTX `gpu_log.flush` total time ≈ synchronous `cudaMemcpy` total time:

| Signal | Total over 10 s | Per frame (median) |
|---|---|---|
| NVTX `:gpu_log.flush` | 5.08 s (25% of all NVTX time) | 10.1 ms |
| CUDA API `cudaMemcpy` (synchronous) | 5.345 s (**78% of all API time**) | 41 µs median / **11.37 ms max** |
| GPU memcpy D2H actual bytes moved | **4.16 ms total** (3729 ops, ~1 µs each) | trivial |

The 5.3 s of `cudaMemcpy` is **wait time, not transfer time** (only 4 ms of bytes actually
move). The bimodal distribution (median 41 µs, max 11.37 ms) is exactly: cheap visual-counter
copies vs. the one per-frame log-flush drain.

## Ranking of sync points by GPU-idle / CPU-block contribution

| # | Sync point (NVTX / API) | Per frame | Total / 10 s | Frequency | Notes |
|---|---|---|---|---|---|
| 1 | **`gpu_log.flush`** synchronous `cudaMemcpy` (null stream) | ~10.1 ms | **5.08 s** | every frame | Full pipeline drain from a 4-byte counter read. **Dominant.** |
| 2 | `cudaGraphicsMapResources` + `Unmap` (render interop) | ~0.40 ms | 0.30 s | every frame | 257 µs + 139 µs; render path. |
| 3 | `render.stream.sync` (`cudaStreamSynchronize` ×2 in render) | ~0.17 ms | 0.13 s | every frame | NVTX `render.stream.sync`. |
| 4 | `UpdateCamera` visual-prepare D2H counters (×4) | ~0.5 ms | folded into #1 bucket | every frame | Cheap (~41 µs each) because prior frame already drained via #1. |
| 5 | `storage.sync.post` | ~1.0 ms when it fires | 0.021 s | ~22× (every ~34 frames) | Occasional, not per-frame. |
| — | `cudaStreamSynchronize` max 138 ms | — | — | 1× | One `storage.teleport` outlier at capture start; ignore. |

### Round-trips per frame

~**11 CPU↔GPU round-trips per frame**: ~6 synchronous `cudaMemcpy` (4521/746), ~3
`cudaStreamSynchronize` (2268/746), 1 graphics map + 1 unmap. The single dominant one is the
`gpu_log.flush` drain; the rest are individually small but all serialize against the null
stream.

## Why the bubble exists (mechanism)

The entire simulation runs on the **default (null) stream**. The Unity cycle is
`UpdateCamera` (main) → `Update` (main) → `UpdateUnityBuffer` (URP render thread). Within a
frame:

1. `UpdateCamera` does 4 cheap D2H counter copies (prior frame already drained).
2. `Update` queues all sim kernels async on the null stream, then **blocks ~10 ms** in the
   `gpu_log.flush` synchronous memcpy until they finish.
3. `UpdateUnityBuffer` maps the D3D11 resource, launches 2 render kernels, and
   `cudaStreamSynchronize` ×2, then unmaps.

Because the CPU blocks on the log-flush drain, it cannot queue the *next* frame's work while
the GPU runs, and the GPU then sits idle during the CPU-side camera/render/Unity work. Net:
~51% GPU idle.

## Conclusion

- **Hypothesis "synchronous D2H on the null stream is the #1 stall" — CONFIRMED.**
- **"~2× throughput" — CONFIRMED quantitatively** (GPU ~49% utilized; ~51% idle bubble).
- **#1 optimization target by ROI:** the per-frame `gpu_log.flush` synchronous counter read.
  It is a 4-byte read that costs a full-frame GPU drain, runs unconditionally, and is a
  diagnostics feature believed to be free. Secondary targets: moving the simulation off the
  null stream (so render and sim don't implicitly serialize) and the render-interop
  map/unmap + `render.stream.sync`.

---

# Follow-up: A/B re-measurement after removing the `gpu_log.flush` sync

The per-frame synchronous tail readback in `flush_if_needed()` was changed to an
**asynchronous ping-pong snapshot** on the dedicated log stream (`cudaMemcpyAsync` on
`stream_`, reading the value that landed a previous frame; `do_flush()` still does a real
synchronous read on its rare error path). The identical capture was repeated.

- Same Unity client / scene / camera, steady state.
- **Trace `-t cuda,nvtx` (note: `dx11` removed — see BSOD note below).**
- Report: `nsys_reports/particlecraft_async_flush.nsys-rep`.

## Result — the bubble moved, it did not disappear

| Metric | Baseline (sync flush) | Async flush | Δ |
|---|---|---|---|
| Frames / 10 s | 746 (~75 fps) | 865 (~86 fps) | **+15%** |
| GPU busy per frame | 6.53 ms | 6.53 ms | = |
| **GPU idle per frame** | 6.87 ms (**51%**) | 5.07 ms (**44%**) | −7 pp |
| `:gpu_log.flush` median | 10.1 ms | **27 µs** | eliminated |
| `:WorldSim.update` median | 10.8 ms | **0.78 ms** | drain left Update |
| `:SimAPI_UpdateCamera` median | 0.52 ms | **11.0 ms** | drain arrived here |
| Synchronous `cudaMemcpy` total | 5.35 s (78% API) | 6.53 s (78% API) | relocated, not removed |

**The fix is correct but the win is modest (+15% fps, idle 51% → 44%), not ~2×.** This is
balloon-squeezing: `gpu_log.flush` was the *first* synchronous null-stream D2H readback per
frame, not the only one. Removing it let the *next* synchronous readback absorb the full-frame
drain — the **4 `copyDeviceToHost` particle-counter reads in `VisualPipeline::prepare()`**,
which is why `SimAPI_UpdateCamera` ballooned from 0.5 ms to 11 ms while `WorldSim.update`
collapsed to 0.78 ms.

## Revised conclusion

- Root cause is a **class** of calls, not a single point: **multiple synchronous `cudaMemcpy`
  D2H readbacks on the null stream per frame.** `cudaMemcpy` is still 78% of API time after the
  fix — it just changed address.
- `gpu_log.flush` was correctly the #1 single contributor and the right first domino, but
  reaching ~2× requires removing **all** per-frame synchronous null-stream readbacks:
  1. Make the `VisualPipeline::prepare()` counter reads async / double-buffered / event-based
     (same pattern already applied to the log tail).
  2. And/or move the simulation off the default stream so render and sim stop implicitly
     serializing.
- This is the input for the full stream/event-graph redesign, not a one-liner.

---

# Note: BSOD during the `dx11`-traced capture (NVIDIA driver, not our code)

The first re-measurement attempt used `-t cuda,nvtx,dx11` and **bugchecked the machine
(~30 s in, right at capture end).**

- **BugCheck `0x000000D1` (DRIVER_IRQL_NOT_LESS_OR_EQUAL).** Minidump `062526-16500-01.dmp`
  analyzed with `cdbX64` (Microsoft.WinDbg) + the MS public symbol server.
- **Culprit: `nvlddmkm.sys`** — the NVIDIA kernel-mode GPU driver, **v32.0.15.9174
  (2025-12-30)**. Faulting frame `nvlddmkm+0xcfe406` (`test byte ptr [rcx+80h],1`, rcx ≈ 0 →
  near-null read at DISPATCH_LEVEL); stack goes straight `nt!KiPageFault → nvlddmkm`. No Nsight
  kernel shim in the stack.
- **Interpretation:** the fault is a bug **inside the NVIDIA driver**; a user-mode app cannot
  cause 0xD1. Nsight's `dx11`/WDDM kernel tracing was the trigger/workload (it heavily exercises
  the driver's perf-counter / context-tracking paths), now more so because the async-flush fix
  keeps the GPU pinned near 100% instead of idling 51%. No WHEA events → not a hardware/thermal
  fault.
- **Mitigation applied:** drop `dx11` from the trace. `-t cuda,nvtx` captured cleanly and is
  sufficient for everything here (CUDA API durations + NVTX + GPU timeline). Only render-API
  correlation is lost. Update/roll back the NVIDIA driver before attempting a `dx11` capture
  again.

---

---

# Iteration 3: `VisualPipeline::prepare()` counters → async (controlled steady-state re-run)

The 4 `copyDeviceToHost` particle-counter reads in `VisualPipeline::prepare()` were converted
to async 1-frame-late ping-pong (`cudaMemcpyAsync`, `visual_pipeline.cu:250-253`). Re-captured
clean steady state (`-t cuda,nvtx`, 30 s delay so the scene settles, camera held still).

- Report: `nsys_reports/particlecraft_async_counts.nsys-rep`. 711 frames / ~71 fps / 14.1 ms,
  no `storage.teleport` (clean steady state).
- **The change landed** (synchronous `cudaMemcpy` dropped from ~5/frame to ~1/frame;
  `cudaMemcpyAsync` rose to ~5/frame) **but `SimAPI_UpdateCamera` stayed at 11.0 ms** — the
  drain relocated again, not removed.
- **CUDA API:** exactly **one synchronous `cudaMemcpy`/frame, median 10.6 ms, 88 % of API
  time** — a single full-frame pipeline drain.
- **Culprit identified precisely:** the synchronous H2D upload of domain indices —
  `cuda_utils::copyHostToDevice` (`cudaMemcpy(..., cudaMemcpyHostToDevice)`, no stream,
  `cuda_utils.h:43-50`) called every frame from `VisualCommonDataPreparer::updateDomainIndices`
  (`visual_common_data_preparer.cu:46`) ← `prepareCommonData` ← `updateCamera`. On the null
  stream it waits for the previous frame's kernels to finish → ~10.6 ms drain. Same
  "cheap copy / expensive implicit sync" trap as `gpu_log.flush`. Note: in steady state the
  camera is still, so the domain indices are *identical* every frame yet re-uploaded with a
  full drain — so the fix is either async upload (`copyHostToDeviceAsync` already exists) or
  skip-when-unchanged.

> Correction to an interim note: a background agent flagged "possibly CPU-bound" from a run
> where this copy measured only ~4 ms. That was a lighter manual scene. On a proper heavy
> steady state the single synchronous H2D explains ~75 % of the frame — the bottleneck was
> GPU-side and explicit, not CPU-bound.

# Iteration 4: domain-index upload fixed → drain reaches the render path

The domain-index upload was made async / skipped-when-unchanged. Re-captured clean steady
state on the **new NVIDIA driver** (see BSOD section below).

- Report: `nsys_reports/particlecraft_domidx_fixed.nsys-rep`. 775 frames / **~77.5 fps** /
  12.9 ms.
- **`SimAPI_UpdateCamera` collapsed to a 273 µs median** (from 11.0 ms). **No synchronous
  `cudaMemcpy` remains in the per-frame path at all** — it dropped out of the CUDA API top
  list entirely; only `cudaMemcpyAsync` is left.
- **The drain moved to the render path, as predicted:** `render.stream.sync` (the two
  `cudaStreamSynchronize(render_stream1/2)` in `VisualPipeline::render`,
  `visual_pipeline.cu:314-316`) now holds **median 9.5 ms/frame**. `cudaStreamSynchronize` is
  87 % of API time (~3 calls/frame; the render ones block up to 10.36 ms). `SimAPI_UpdateUnityBuffer`
  / `VisualPipeline.render` ≈ 10.0 ms median.
- `cudaGraphicsMapResources` + `Unmap` ≈ 0.48 ms/frame (the D3D11-interop floor — secondary).

## The domino walk (the controlled, scene-independent result)

Each fix peeled exactly one synchronous null-stream readback; the per-frame drain then
relocated to the next synchronous GPU-wait. *Where the drain sits* is the meaningful result
(it does not depend on the hand-driven scene); the absolute ms vary with scene density.

| Iteration | Fix applied | Per-frame drain now sits in | Drain median |
|---|---|---|---|
| 0 baseline | — | `gpu_log.flush` (sync 4-byte tail read) | 10.1 ms |
| 1 | log tail → async ping-pong | `VisualPipeline::prepare` counters (sync D2H ×4) | 11.0 ms |
| 2 | counters → async ping-pong | domain-index H2D upload (`copyHostToDevice`) | 10.6 ms |
| 3 | domain-index upload → async / skip | **`render.stream.sync` (`cudaStreamSynchronize` ×2)** | 9.5 ms |

## Conclusion — the architectural boundary is reached

Iterations 0–2 were all the same trap — a *cheap copy* whose synchronous issue on the null
stream forced a *full-frame pipeline drain* — and each was removable with a one-line async/skip
change. **Iteration 3's drain is qualitatively different:** `render.stream.sync` is a *genuine
data dependency* — the render kernels must wait for the simulation frame they consume. It
cannot be peeled with a one-liner.

This is the entry point to the architectural step. The remaining work is a **stream/event
graph**, not point fixes:
1. **Pipeline frames** — overlap render of frame N with simulation of frame N+1, instead of
   render-thread blocking on the current frame.
2. **Replace the full `cudaStreamSynchronize` with event-based dependencies** so the CPU thread
   is not stalled for the whole frame.
3. **Move the simulation off the default (null) stream** so sim and render stop implicitly
   serializing (and so `storage.sync.*`, already flagged in code as a "CANDIDATE for rework in
   step 3", can be decoupled).

Per-frame **synchronous `cudaMemcpy` drains are now fully eliminated** in steady state — that
milestone is done. Further throughput requires overlapping the render↔sim handoff.

# Note 2: the 0xD1 BSODs were an NVIDIA driver bug — fixed by a driver update

Three more BSODs of bugcheck **`0x000000D1` (DRIVER_IRQL_NOT_LESS_OR_EQUAL)** occurred across
the iteration runs, all in **`nvlddmkm.sys`** (NVIDIA kernel driver, v32.0.15.9174). The fault
offset matched across dumps (`nvlddmkm+...e406`; only the ASLR base differed), and there were
no WHEA events → a driver bug, not hardware/thermal.

- It recurred even with `-t cuda,nvtx` (no `dx11`) once the async fixes pinned the GPU harder.
  Observed timing: the crash fired *after* the app window closed, while Nsight was still
  collecting/finalizing — i.e. in the CUPTI/driver teardown path, which is why the lost-run
  reports came out 0 bytes (the crash beat the report finalization).
- **Resolution: updating the NVIDIA driver fixed it.** The `particlecraft_domidx_fixed` capture
  on the new driver completed cleanly (no BSOD). If profiling a future build BSODs again, treat
  it as a driver issue first (update/roll back), not a code or thermal problem.

## Methodology caveat (applies to all runs)

The scene is driven by hand each capture (camera zoom / particle density), so it is **not a
controlled A/B across runs** — absolute fps and GPU-idle% are not directly comparable between
captures (GPU busy/frame varied 5.6–10.6 ms purely from scene density). What *is* reliable and
scene-independent: the code-level facts (which calls are synchronous vs async, calls/frame) and
*where the per-frame drain sits*. Trust the domino-walk table, not cross-run fps deltas. A
fully controlled comparison would need a fixed/scripted camera state; an admin capture
(`-s cpu --cpuctxsw`) would add CPU-thread stall visibility if a future run looks CPU-bound.

---

# Iteration 5: `render.stream.sync` removed → floor reached, ~2× achieved

The two `cudaStreamSynchronize(render_stream1/2)` were removed from `VisualPipeline::render`.
Map + both render kernels + unmap now run on a single `render_stream1`; CUDA→D3D ordering is
held by the documented GPU-side guarantee of `cudaGraphicsUnmapResources`, so the host no longer
blocks. (Cheaper than the "needs a full rearchitecture" prediction — the host-block was
removable via unmap-ordering; the genuine GPU data-dependency stays but does not stall the host.)

Two confirming captures (`particlecraft_rendersync_removed`, `particlecraft_final`), clean
steady state, consistent with each other:

- ~77–83 fps, ~12.1–12.9 ms period. `render.stream.sync` gone from NVTX; **no synchronous
  `cudaMemcpy` anywhere in the per-frame path**; no NVTX range holds a per-frame drain (all
  medians sub-ms).
- **GPU busy ≈ 11.05 ms/frame vs ~12.1 ms period → GPU idle ≈ 9 %.** We are GPU-bound.
- The host now runs ~1 frame ahead, throttled by healthy back-pressure: `cudaLaunchKernel`
  (median ~8 µs, occasional ms-scale block when the launch queue fills) and
  `cudaGraphicsMapResources` (**median ~240 µs — small**, occasional ms-scale block waiting for
  the GPU to release the buffer). No big consolidated map-drain → the "we're at the floor"
  branch, not the "needs full stream/event graph" branch.

## Final result

- **GPU idle: 51 % (baseline) → ~9 %.** For a fixed scene that is ≈0.49→0.91 utilization ≈
  **~1.85× more GPU work per unit time — the ~2× target is met**; the CPU↔GPU idle bubble is
  closed. (Absolute fps is not comparable across the hand-driven scenes; the reliable read is
  GPU-busy-vs-period and *where the drain sits*.)
- **The heavy architectural step (simulation off the null stream + double-buffering) was NOT
  needed for throughput.** The chain of point fixes reached the GPU-bound floor on its own. The
  null-stream rearchitecture remains available as future work, but is not required to hit ~2×.
- Input latency: host ~1 frame ahead (bounded by launch-queue / buffer-reuse back-pressure), not
  unbounded — acceptable.

# Major bug fix along the way: CUDA–D3D11 interop crash at high FPS (`ID3D11Multithread`)

Removing the per-frame sync drains let the frame rate climb, which exposed a latent crash: the
**build crashed at high FPS** (~5 hours to diagnose). Root cause was a **CUDA–D3D11 interop
threading race** — the simulation/interop touches the D3D11 device from one thread while Unity's
render thread uses it, and at high frame rates the unsynchronized access raced and crashed.
**Fix: serialize access via `ID3D11Multithread`** (enable D3D11 multithread protection on the
device/context so the CUDA-interop and D3D11 render-thread accesses are mutually serialized).
Committed as part of `4b66f7a` (async per-frame readbacks + CUDA-D3D11 interop multithread fix).
Lesson: closing GPU-idle bubbles raises FPS, which can surface previously-masked concurrency
races in the graphics-interop path.

---

*(Profiling + five isolated point fixes that walked the per-frame sync drain — `gpu_log.flush` →
prepare-counters → domain-index H2D → `render.stream.sync` → gone — to the GPU-bound floor.
GPU idle 51 %→~9 %, ~2× achieved without the null-stream rearchitecture. A high-FPS CUDA-D3D11
interop race surfaced and was fixed via `ID3D11Multithread`. Task complete.)*
