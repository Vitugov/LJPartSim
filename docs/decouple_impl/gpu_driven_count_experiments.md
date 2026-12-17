# Experiments: eliminating the D2H readback of the draw instance count

Status: **all approaches dropped** (2026-06-29). Outcome: keep the existing async,
1-frame-late count. This doc records *what we tried and why each failed*, so the
direction isn't re-attempted blindly. If you ever want to revisit exact-in-frame
GPU-driven count, **read this first** — the dead ends are concrete and reproducible.

## Goal

Today the render draws `count` instances via `DrawMeshInstancedIndirect`, where
`count` is the visible particle total. Historically that total was read back to the
CPU (D2H) to set the Unity indirect-args `instanceCount` (`args[1]`). We wanted to
remove the CPU round-trip entirely and make the count **exact-in-frame**, GPU-side.

**Important precondition (often forgotten):** the *per-frame D2H stall was already
removed* by the sync optimization (`4b66f7a`). In steady state the count is read
**asynchronously, 1-frame-late** via a pinned ping-pong (no host stall); a
synchronous D2H happens only on zoom (`exactCount`). So the only thing left to gain
was *exactness in the current frame* — not stall removal. That gain turned out not
to be worth it (see Conclusion).

Environment: Unity **6000.0.26f1**, URP **RenderGraph**, NVIDIA driver
**32.0.16.1062**, CUDA 13.1, `Sim.dll` via CUDA↔D3D11 interop.

## Approach 1 — CUDA writes the IndirectArguments buffer directly

Register Unity's `GraphicsBuffer.Target.IndirectArguments` buffer with CUDA
(`cudaGraphicsD3D11RegisterResource`), map it on the render stream, and have a
1-thread kernel write `args[1] = clamped_total`. Ordered before the draw by the
existing unmap.

**Result: HARD CRASH.** `cudaGraphicsD3D11RegisterResource` returned
`cudaErrorInvalidResourceHandle` ("invalid resource handle") for the args buffer
(logged in `simulation.log`); the guard caught it and fell back cleanly — but the
**act of attempting registration destabilized the NVIDIA D3D11 user-mode driver**,
and the Editor crashed shortly after on a driver worker thread (crash stack in
`nvwgf2umx.dll`: `SetDependencyInfo` / `NVDEV_Thunk`).

**Root cause:** an `IndirectArguments`-only D3D11 buffer has no SRV/UAV binding and
is **not a valid CUDA graphics-interop resource**. Registering it is unsupported and
*also unsafe* (don't even try). The particle buffer registers fine because it is
`Structured` (has shader-resource binding).

## Approach 2 — CUDA → Structured meta buffer + compute shader copies to args

CUDA never touches the args buffer (that crashed). Instead CUDA writes the count
into a **`Structured` meta buffer** (interop-safe, same type as the working particle
buffer). A Unity compute shader (`RWByteAddressBuffer _Args; _Args.Store(4, _Meta[0])`)
then copies it into the indirect-args buffer. To make the args buffer writable from
compute, it was created `IndirectArguments | Raw`.

**Result: IMPOSSIBLE (no crash).** Unity logged:
```
Compute Buffer: Invalid combination of ComputeBufferType flags, IndirectArguments & Raw. Ignoring Raw
Failed to create Compute Buffer UAV, HRESULT: 0x80070057   (E_INVALIDARG)
Failed to create Compute Buffer SRV, HRESULT: 0x80070057
```

**Root cause:** D3D11 **forbids combining `MISC_DRAWINDIRECT_ARGS` with the
structured/raw misc flags**, so an indirect-args buffer **cannot have a UAV**. A
compute shader therefore cannot write it. (CUDA registration was safe here — the
crash mode of Approach 1 did not recur — but the copy step is unbuildable.)

## Approach 3 — CUDA → Structured|CopySource meta + `Graphics.CopyBuffer` → args

Avoid the UAV entirely. Meta buffer = full **5-uint indirect-args layout**,
`Structured | CopySource`, seeded with the mesh args; CUDA writes `meta[1] = count`
each frame. Args buffer = `IndirectArguments | CopyDestination`. Each frame, after
the CUDA fill, `Graphics.CopyBuffer(meta, args)` blits the count GPU-side. The copy
was dispatched inside the URP RenderGraph render-feature pass (right after
`SimAPI_UpdateUnityBuffer`, before the draw) to be exact-in-frame.

**Result: CORRECT BUT UNUSABBLE — FPS collapsed to a slideshow.** No errors; the
flag combos were accepted; the count was driven GPU-side. But the frame rate
cratered.

**Root cause:** an **immediate-mode `Graphics.CopyBuffer` issued inside a RenderGraph
`RasterRenderPass` execute** forces a render-graph flush / pipeline serialization
every frame — reintroducing exactly the kind of CPU↔GPU stall we set out to avoid,
much worse than the tiny async D2H.

## Common root cause

Exact-in-frame requires writing the count **between the fill and the draw — i.e.
inside the render pipeline**. In this Unity 6 / URP RenderGraph / D3D11 setup, every
in-pipeline mechanism is either impossible (no UAV on indirect-args; no CUDA interop
on indirect-args) or stalls (immediate copy inside a render pass). The exactness
gain is fundamentally at odds with the pipeline here.

## Conclusion (chosen)

**Keep the existing async, 1-frame-late count** (the sync-optimization mechanism).
- The per-frame D2H stall is already gone; the count is async in steady state.
- 1-frame staleness is **visually negligible** (it is an instance count; being off
  by the few particles that crossed a domain boundary in one frame is invisible).
- Exact-in-frame is not worth a per-frame pipeline stall.

For the decouple **B/B3** design: the count rides the **snapshot publish**
(CPU-side, 1-frame-late, as today). The small **meta buffer carries only the `mode`**
tag (for the shader's molecule/atom path select) — **not** the count.

## If revisited later (the only viable path)

Do **not** re-try Approaches 1–2 (crash / impossible). For exact-in-frame:
- Keep the count GPU-side end-to-end in a `Structured` meta buffer (Approach 3's
  CUDA half is fine and safe).
- Do the meta→args copy with a **graph-native command**, NOT an immediate
  `Graphics.CopyBuffer`: a proper RenderGraph **compute pass** (`AddComputePass`) or
  **unsafe pass** (`AddUnsafePass` + `cmd.CopyBuffer` / `cmd.DispatchCompute`), so it
  batches into the graph instead of flushing it. This belongs in `RenderController`
  (decouple-D), implemented and **profiled** iteratively in the live Editor — never
  blind. Verify the FPS does not regress before keeping it.

See `../decouple_sim_render_design.md` (snapshot / count contract) and
`../decouple_sim_render_decisions.md` (this effort's reasoning trail).
