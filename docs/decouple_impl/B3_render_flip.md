# Step B3 — Flip render to the snapshot (owner→render consumer)

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`, `B_snapshot.md`).
Staging: `A → M → B1→B2→B3 → D1 → D…`. **B3 is the last B step.**

> **STATUS: IMPLEMENTED — C++ verified; Unity verified by the user.**
> Committed: core flip `LJPartSim 53074d0` + `ParticleCraft 01adc7d`; the old
> system removal + `renderMargin` land in a follow-up commit. Predecessor B1+B2
> was `590df72`. Render now reads the published snapshot; the old render path is
> gone. This closes step B (`A → M → B1→B2→B3`); next is D1 (concurrency).
>
> **Implemented as specced, no structural deviations.** The single render-side
> class is `UnityBufferFiller` (not a `RenderController` + filler split — a
> universal layer would be a hollow delegator with one backend and no render
> thread; re-aligns with the original `architecture.md`). Count reroute, the
> CameraController shrink, the `_SnapshotMeta` device write (D4 i), and
> `renderMargin → SimVisualSettings` all shipped. Old classes deleted in step 4
> (see below). Verified: VS2022 Rebuild clean; SimTests A/B golden PASS; snapshot
> path no crash; Unity renders both modes from the snapshot.

## Scope (locked)

B3 keeps B's contract: **single-threaded, behaviour-preserving** (the picture
Unity draws is the same, just sourced from the published snapshot instead of
live domain memory). Explicitly **deferred**:

- render **thread** → D1 (B3 render is still the synchronous API call path).
- camera **hybrid** (fresh vs held `set_camera`, the `disp` test) → D4. B3 uses
  `snapshot.meta.set_camera` directly (in synchronous B it equals the live camera).
- exact-in-frame count / count-path timing → D1 (B3 uses `latestCount`, 1-frame-late).

## Decisions (locked)

| # | Decision |
|---|---|
| Fork 1 | **Single render-side class** consuming the snapshot; discards the old render-prep path (see Blast radius). |
| Fork 2 | **Full single unified particle buffer + `_SnapshotMeta`** contract this step (paired ParticleCraft change). |
| Fork 3 | Fill transforms with **`snapshot.meta.set_camera`** (no hybrid yet). |
| Fork 4 | Drop `PopulateVisualData` / `lj_data.visual` **only AFTER** the new path is verified. |
| Fork 5 | **`renderMargin` → `SimVisualSettings`** now (was constant `1`). |
| Single vs two-layer | **ONE class `UnityBufferFiller`** — not a `RenderController` + filler split. A universal layer earns its keep only with a 2nd backend (Vulkan) or the render thread (D1); neither is in B3, so it would be a hollow delegator. Collapsing re-aligns with the original `architecture.md` (one render-side consumer owns the fill). No abstract `IBufferFiller` interface yet (YAGNI) — extract a backend filler member if/when a 2nd backend appears. |
| D1 | Files `unity_buffer_filler.{h,cu}` + `unity_buffer_fill_operation.cuh`; filter `4_Visualization\3_UnityBufferFiller`. |
| D2 | `UpdateCamera` returns `SnapshotBuffer.latestCount()` as-is (1-frame-late + `+renderMargin` over-count — both benign; buffer guards clamp; exactness is a D1 concern). |
| D3 | Keep the name `CameraController` (rename to `DomainSetManager` in D1). |
| D4 | `_SnapshotMeta` `mode` is written by **CUDA in the fill pass** (1 thread), so mode is atomic with the particles of the same snapshot. |
| D5 | `unity_matrix_4x4.h` and the `Mode::Extractor` render use are dead post-B3 → delete. |

## Blast radius

Grounded in the current code (`camera_controller.cu`, `visual_pipeline.cu`).
`CameraController::updateCamera` does three things; B3 splits them:

| Today in `updateCamera` | B3 |
|---|---|
| `update_camera_active_domains` (rebuild) | **stays** in CameraController (→ DomainSetManager in D1) |
| render-prepare: `get_domain_indexes` + `prepareCommonData` + `molecules/atoms_pipeline.prepare` | **deleted** (the publisher's rect+gather+prefix+total replaces it) |
| return `pipeline.getParticleCount()` | **reroute** → `SnapshotBuffer.latestCount()` |

`renderVisualData()` and `registerGraphicsBuffer()` move to `UnityBufferFiller`.

**Discarded (dead once render reads the snapshot):**
- `4_Visualization\1_VisualDataManager`: `visual_common_data_preparer.{cu,h}`,
  `visual_data.h`.
- `4_Visualization\3_VisualPipeline`: `visual_pipeline.{cu,h}` — replaced by
  `UnityBufferFiller`; its `prepare`/`render` (prefix + fill over live domains) die,
  its **interop** (register/map/unmap/`ID3D11Multithread`, `RawParticle`,
  `UnityRendererContext`) **migrates** into `UnityBufferFiller`.
- `unity_matrix_4x4.h` (`2_UnityRenderManager`) and the `Mode::Extractor` render use.
- `PopulateVisualData` (from `lj.prep`) + `lj_data.visual` — **after** verification
  (the gather already reads `win_spatial`).

**`CameraController` shrinks** to rebuild + camera state (proto-`DomainSetManager`):
loses both pipelines, `common_preparer`, `d_domain_indices`, `commonData`,
`registerGraphicsBuffer`, `renderVisualData`, and the render-prepare + count block.

## Architecture (locked)

```
Sim (API)
└── SimulationInitializer
    ├── CameraController      (rebuild + camera state; render pieces removed)
    ├── SnapshotBuffer        (shared)
    ├── SnapshotPublisher     (producer; unchanged from B2)
    └── UnityBufferFiller ◄── NEW: snapshot consumer + Unity/D3D interop
```

### `UnityBufferFiller` — `4_Visualization\3_UnityBufferFiller`

Files: `unity_buffer_filler.{h,cu}` + `unity_buffer_fill_operation.cuh` (fill kernel).
The single render-side class; everything it does is subordinate to one job:
**fill the Unity particle buffer from the latest snapshot.**

- **Owns:** the CUDA-D3D11 interop context (single particle buffer + the
  `_SnapshotMeta` buffer), `render_stream1`, `ID3D11Multithread` (interop-hang fix,
  preserved verbatim). Holds a non-owning `SnapshotBuffer*`.
- **`registerGraphicsBuffer(UnityRenderSettings)`** — register the single particle
  buffer + the meta buffer; set up `ID3D11Multithread` (moved from VisualPipeline).
- **`render()`** (= today's `renderVisualData` entry):
  ```
  const Snapshot& s = buffer->acquireLatest();
  d3dLockEnter(); map(particle); map(meta)
  cudaStreamWaitEvent(render_stream1, s.ready_event, 0)   // gather (stream 0) done
  unityBufferFill<<<..., render_stream1>>>( s, particles, meta_out )
  cudaEventRecord(s.free_event, render_stream1)           // slot may be re-gathered
  unmap(meta); unmap(particle); d3dLockLeave()
  ```
  No host `cudaStreamSynchronize` (unmap orders kernels before the D3D draw on the
  GPU — the sync-optimization discipline preserved).
- **`latestCount()`** — passthrough of `buffer->latestCount()` (for the API count).
- Display mode is **snapshot-authoritative**: reads `s.meta.mode`; no display-mode
  field. The mode *command* still flows Unity → `SimulationController::setDisplayMode`
  → publisher (wired in B2).
- **No abstract interface** (single backend). A future `VulkanBufferFiller` is a
  later extraction, not a B3 concern. (Note: `SnapshotBuffer`'s `cudaEvent_t`s live on
  the CUDA producer side; a non-CUDA backend would bridge them via external
  semaphores — a bridge-later concern.)

### Fill kernel `unityBufferFill` (`unity_buffer_fill_operation.cuh`)

De-templated `writeRawParticlesKernel` (mode-agnostic — the snapshot is uniform).
One block per **viewed slot** (grid.y = `meta.viewed_count`), stride over particles:

```
slot = blockIdx.y;  if (slot >= meta.viewed_count) return;
// slot -> world domain position via the rect (inverse of the gather mapping):
lx = slot % rect.w;  ly = slot / rect.w;
dom_x = rect.x0 + lx;  dom_y = rect.y0 + ly;
for layer l in [0, meta.layer_count):
    n    = layer[l].count[slot];
    base = layer[l].prefix[slot] + layer_base(l);   // back=0; front base = layer[back].total (device)
    domain_off = (dom - meta.set_camera.domainPosition)*domainW - set_camera.localPosition;
    for i in stride: p = decode(layer[l].domains[slot].local_pos[i]);
        out[base+i] = { domain_off + p, layer[l].domains[slot].type_id[i] | layer_flag(l) };
// D4(i): thread (0,0) of the first block writes meta_out = { mode, count } once.
```

- **Layer packing** mirrors today: back at `[0, back.total)`, front at
  `[back.total, back.total+front.total)`; `back.total` read on the device
  (`layer[back].total`, always current) — same discipline as the current kernel.
- **Camera** = `meta.set_camera` (fork 3). Same transform math; positions decoded
  from `vis_pos_t`.
- **Guards:** `base < 0 || base+n > buffer_size` → skip slot (OOB defense retained).
- **`_SnapshotMeta` write (D4 i):** one thread writes `{ mode = meta.mode,
  count = latestCount }` into the mapped meta buffer, same pass → mode atomic with the
  particles. (Instance count for the draw comes via the API/indirect-args; `count` in
  meta is for the shader if it needs it.)

### SharedDefs — `UnityRenderSettings.sdef` (breaking; paired ParticleCraft change)

```
STRUCT( UnityRenderSettings,
    FIELD(int  , particleBufferSize)
    FIELD(void*, particleBuffer)
    FIELD(int  , snapshotMetaBufferSize)   // small StructuredBuffer [mode, count]
    FIELD(void*, snapshotMetaBuffer)
)
```
(was `moleculeBuffer/Size` + `atomBuffer/Size`.)

**ParticleCraft (paired):** register ONE particle buffer + the meta buffer; the
renderer binds BOTH lookup sets (molecule + atom color/size); the shader reads
`mode` from `_SnapshotMeta` and selects the lookup set. `RawParticle` layout unchanged.

### Wiring (files touched)

- New: `unity_buffer_filler.{h,cu}`, `unity_buffer_fill_operation.cuh`
  (+ `Sim.vcxproj` / `.filters`, filter `4_Visualization\3_UnityBufferFiller`).
- `UnityRenderSettings.sdef` — single buffer + meta (+ regenerated SharedDefs).
- `Sim.cu` — `registerGraphicsBuffer` / `updateUnityBuffer` route to
  `UnityBufferFiller`; `updateCamera` count from `SnapshotBuffer.latestCount()`.
- `camera_controller.{h,cu}` — strip render pieces (pipelines, common_preparer,
  d_domain_indices, commonData, register/renderVisualData, render-prepare + count).
- `simulation_initializer.{h,cu}` — build `UnityBufferFiller(SnapshotBuffer*)`; drop
  what CameraController no longer needs.
- `SimVisualSettings` — `renderMargin` field, threaded to the publisher (was `1`).
- **After verification:** delete `visual_common_data_preparer.{cu,h}`,
  `visual_data.h`, `visual_pipeline.{cu,h}`, `unity_matrix_4x4.h`; drop
  `PopulateVisualData` from `lj.prep` and `lj_data.visual`.

## Sequencing

1. SharedDefs contract + ParticleCraft shader/renderer (single buffer + meta).
2. `UnityBufferFiller` + fill kernel; route API to it; count reroute; `renderMargin`
   → settings. Keep `PopulateVisualData` alive (parallel, for a fallback A/B).
3. **Verify** in Unity (both modes, pan/zoom, mode switch).
4. Delete the discarded classes + `PopulateVisualData` / `lj_data.visual`.
5. Reconcile docs (design / decisions / architecture / B_snapshot).

## Verification

- Build clean (VS2022 MSBuild, .sln, Release x64).
- SimTests: split step + snapshot still runs (no crash / CUDA error); A/B golden
  PASS (physics untouched).
- Unity: both display modes render correctly from the snapshot; pan/zoom smooth;
  mode switch works (snapshot-authoritative); FPS not regressed in the player build;
  `ID3D11Multithread` interop-hang fix and the sync optimization intact.
```
