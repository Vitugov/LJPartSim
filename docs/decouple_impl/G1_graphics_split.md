# Step G1 — two-step init: sim core / optional graphics

Post-Option-B follow-up (user request, 2026-07-02). Completes the M-step note:
"`SimVisualSettings` is the natural graphics bundle that later detaches to
buffer-registration time".

> **STATUS: IMPLEMENTED (2026-07-02) — C++ + paired ParticleCraft edits done;
> Unity Editor compile/run verification pending (user).** Verified DLL-side:
> build clean; `playpause` PASS through the snapshot-only register (null
> buffers); A/B golden PASS running LEAN (no snapshot machinery at all);
> `time 5` = **8.00 ms/Update — the NEW lean baseline** (was 8.30 with the
> per-tick snapshot cost; the ~0.3 ms delta IS the gather/prefix/D2H price
> headless runs no longer pay); log clean. ParticleCraft paired changes:
> `.gen.cs` (SimSettings without visualSettings), `SimPlugin` (two-param
> P/Invoke), `ParticleRenderer.Setup/Init(SimVisualSettings)`,
> `SimulationSettings.GetVisualSettings()`, `ParticleSimulation` start/load
> paths, `NewSimulationForm`; the `.sdef` was auto-copied by the post-build.

## Contract (locked)

- **`SimAPI_Initialize(SimSettings)`** — the SIMULATION only. `SimSettings` LOSES
  `visualSettings` (SharedDefs breaking change, paired ParticleCraft update).
  No snapshot machinery is created: headless runs allocate no snapshot VRAM
  (~3 × viewed_max × 16 KB per layer — ~384 MB at viewed_max 8192) and pay no
  per-tick gather/prefix/D2H (the old `SNAPSHOT_PUBLISH_ENABLED` diagnostic
  toggle dies naturally).
- **`SimAPI_RegisterUnityRender(UnityRenderSettings render, SimVisualSettings visual)`**
  — the GRAPHICS step: creates the whole visual stack (SnapshotBuffer sized by
  `visual.viewedDomainsMaxCount` × the init-time layer count; SnapshotPublisher
  with `visual.renderMargin` on the sim stream; UnityBufferFiller) and registers
  the interop buffers. **Null buffers are legal** — "snapshot-only" mode (the
  policy is real, the interop is absent): render() no-ops on the null resource;
  used by SimTests for count-bearing scenarios. One-shot per instance:
  a second call → warning + `false` (a new instance after Load re-registers as
  today). Two parameters, NOT a merged struct: `UnityRenderSettings` = backend
  resources (D3D handles — a future Vulkan filler differs), `SimVisualSettings`
  = backend-agnostic visual policy; merging would blur the B3 backend seam and
  make the null-buffer test call half-meaningful.
- Headless behaviour: `UpdateCamera` returns 0 (nothing is visible — honest);
  `UpdateUnityBuffer` no-op; owner refresh() no-ops (existing null guards).
  `SetDisplayMode` before/without graphics: the mode is CACHED in
  `SimulationController` and applied to the publisher at attach.
- `particleSize` stays a field of `SimVisualSettings` but the DLL never consumed
  it (verified: only the settings.json codec touched it) — it is client-side
  passthrough; ParticleCraft now keeps it locally.
- **settings.json loses the visual fields** (they are client display
  preferences, not world state); old save files with the fields load fine (extra
  keys ignored); after `SimAPI_Load` Unity re-registers with its own current
  visual settings, as it already re-registers a fresh instance today.

## Threading (the one subtle point)

`RegisterUnityRender` runs on an API thread while the owner loop may be ticking;
`SimulationController.snapshot_publisher` is read by the owner every tick. So:
objects are CREATED on the API thread (CUDA allocs are thread-safe), but the
publisher pointer is ATTACHED on the owner thread via a new inbox FIFO command
`AttachVisualsCommand{publisher*, promise}`; the register call blocks on the
future (the owner is normally paused-idle at that point → instant). Single-writer
discipline intact. The filler pointer lives in `Sim`/initializer and is touched
only under `g_api_mutex` (T1 register / T1' render) — no command needed.

## Wiring

- SharedDefs `SimSettingsStructures.sdef`: `SimSettings` drops `visualSettings`
  (the `SimVisualSettings` STRUCT stays). `sim_api.h/cpp`: two-param register.
- `settings_catalog.cpp`: drop the three visual fields (write + read).
- `SimulationInitializer`: stores `m_layer_count`; visual stack members stay but
  are null until `createVisuals(render, visual)` (called from
  `Sim::register_graphics_buffer`); `SimulationController` ctor loses the
  publisher param (+ gains `attachPublisher`, owner-thread only, applies the
  cached display mode).
- `MainController`: `attachVisuals(publisher)` = post + wait; FIFO routing.
- SimTests: ~18 `SimSettings` aggregate-init sites drop the `vis` member;
  `playpause` (count-bearing) calls `RegisterUnityRender({0,null,0,null}, vis)`
  after Initialize; bench/validation/time run LEAN (note: `time 5` loses the
  per-tick snapshot cost → NEW baseline, not comparable to previous numbers).
- ParticleCraft (paired): `.sdef` auto-copied by the post-build; hand-edit
  `SimSettingsStructures.gen.cs` (drop the field), `SimPlugin.cs` (two-param
  P/Invoke), `ParticleRenderer.Init` takes `SimVisualSettings` and passes both
  structs, `ParticleSimulation`/`SimulationSettings`/`NewSimulationForm` build
  the visual struct locally (particleSize read from it, not from SimSettings).

## Verification

- Build clean; SimTests A/B PASS (lean — no snapshot machinery); `playpause`
  PASS via the null-buffer register (counts + snapshot path exercised); `time 5`
  re-based (lean tick); log clean.
- Unity (user): init → register → play flow unchanged; both display modes; Load
  round-trip (re-register after load); speed limit UI unaffected.
