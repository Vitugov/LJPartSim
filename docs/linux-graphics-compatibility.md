# Linux Graphics Compatibility — Implementation Plan & Decision Record

**Status: SHELVED (2026-06-18).** Analyzed and planned, then deferred — not a hard requirement
at this stage. No code was committed; spike scaffolding was rolled back. This document preserves
the plan and the reason for shelving, so the work can be resumed cheaply later.

---

## Goal

Make the GUI client (Unity + Sim.dll) run on Linux. The simulation core already compiles on Linux;
the only Windows-only piece is the **render interop** that lets CUDA write particle data into the
Unity GPU buffer. On Linux that path is currently compiled out (no rendering).

## Current state of the interop (what exists today)

The CUDA↔graphics interop is tightly isolated in `Sim/visual_pipeline.cu`:

- The **only** API-specific call is `cudaGraphicsD3D11RegisterResource` in `registerBuffer()`,
  guarded by `#ifdef _WIN32`. On Linux the branch returns `false` and `render()` no-ops.
- `mapGraphicsResource` / `unmapGraphicsResource` / `render()` use the **generic**
  `cudaGraphicsResource*` API (`cudaGraphicsMapResources` / `...GetMappedPointer` /
  `...UnmapResources`) — graphics-API-agnostic, reusable as-is.
- `UnityRenderSettings.moleculeBuffer` (a `void*`) carries the native DX11 buffer pointer obtained
  from Unity's `GraphicsBuffer.GetNativeBufferPtr()`.
- Unity side: `ParticleRenderer` creates the `GraphicsBuffer` and registers it; `SimulationRenderFeature`
  (URP RenderGraph) calls `SimAPI_UpdateUnityBuffer` each frame; particles drawn via
  `DrawMeshInstancedIndirect`.

## The three routes considered

| Route | Mechanism | Pros | Cons |
|-------|-----------|------|------|
| **1. D2H copy** | Sim copies RawParticle to host; Unity uploads via `GraphicsBuffer.SetData()` each frame | Backend-agnostic (DX11/Vulkan/GL/Metal, **works on WSL**); zero interop code; lowest risk | Per-frame PCIe round-trip (~12 bytes × N particles) |
| **2. CUDA↔OpenGL interop** | `cudaGraphicsGLRegisterBuffer` on the GL buffer name; reuses existing map/unmap/render | Zero-copy; reuses most existing code | Must run register+map on the **GL render thread** (`IssuePluginEvent`); must force OpenGLCore on Linux; **does not work under WSL's virtualized GL** |
| **3. CUDA↔Vulkan interop** | External memory (`cudaImportExternalMemory`) | "Native" zero-copy on Vulkan (Linux default) | No `cudaGraphicsVulkanRegisterResource`; Unity does **not** expose exportable `VkDeviceMemory`; needs a native Vulkan plugin + custom draw → large, fragile |

**Why not Vulkan (route 3):** CUDA↔Vulkan is not a drop-in for CUDA↔DX11. DX11 lets you hand CUDA the
native resource pointer directly (which Unity gives you). Vulkan interop requires the buffer to be
allocated with exportable external memory and the handle imported into CUDA — and Unity-managed
`GraphicsBuffer`s are not created that way, nor does Unity expose the underlying `VkDeviceMemory`.
That makes route 3 the most expensive, not the "just swap the buffers" it appears to be.

**Chosen route: 2 (OpenGL).** Lowest-effort zero-copy on Linux because it reuses the existing
generic map/unmap/render code; the only new CUDA call is `cudaGraphicsGLRegisterBuffer`.

## Agreed API design (for route 2)

- **Backend dispatch — runtime flag.** Unity passes `SystemInfo.graphicsDeviceType` into
  `UnityRenderSettings` (new `int graphicsApi` field); the DLL branches on it. Chosen over
  compile-time `#ifdef _WIN32` because forcing OpenGL on Linux is required either way, and a runtime
  flag also catches backend mismatches instead of silently using the wrong API.
- **Render call model — unified `IssuePluginEvent`.** Both platforms drive rendering via
  `CommandBuffer.IssuePluginEvent` → a DLL render-event callback. Single code path; required on GL
  (render-thread / GL-context constraint), valid on DX11. Negligible perf cost (thin CPU dispatch,
  no extra GPU work or copies).
- **GL registration timing — lazy.** `SimAPI_RegisterUnityRender` only stores `{api, handle, size}`;
  the first render-event (on the render thread) performs the actual registration, then map/write/unmap.

## Planned phases (route 2)

- **L0 — De-risk spike.** Isolated throwaway native `.so` + minimal Unity script: confirm a
  `GraphicsBuffer`'s GL name is registrable and `cudaGraphicsGLRegisterBuffer` + map/unmap succeed on
  the render thread via `IssuePluginEvent` (no `cudaErrorOperatingSystem`); verify a CUDA write is
  visible to GL via read-back. **Hard gate** before building anything else.
- **L1 — DLL: graphics-API field + GL registration branch.** Add `graphicsApi` to
  `UnityRenderSettings.sdef`; in `visual_pipeline` branch DX11 vs `cudaGraphicsGLRegisterBuffer` (GL
  guard + `<cuda_gl_interop.h>`). map/unmap/render unchanged.
- **L2 — DLL: render-event plumbing + lazy registration.** Export `SimAPI_GetRenderEventFunc`
  (UnityRenderingEvent); render-event callback lazy-registers then runs `updateUnityBuffer`;
  `SimAPI_RegisterUnityRender` stores handles only.
- **L3 — Linux build: `libSim.so`.** New CMake SHARED target (currently `linux_build/CMakeLists.txt`
  builds only an executable and is **stale** — missing `substance_catalog.cpp`,
  `settings_catalog.cpp`, `strategy_params_serializer.cpp`); add nlohmann include; enable the GL path
  + link GL; export plugin symbols.
- **L4 — Unity client.** Pass `SystemInfo.graphicsDeviceType`; switch `SimulationRenderFeature` to
  `IssuePluginEvent`; force OpenGLCore in Linux Player Settings; package `libSim.so`; regenerate
  `UnityRenderSettings.gen.cs`.
- **L5 — Verify.** Windows regression (the previously-working DX11 path changes its call model) +
  Linux render via GL interop.

---

## Why it was shelved

The de-risk spike (L0) could not be run in a representative environment:

1. **The only available Linux is WSL2, where OpenGL is virtualized.** `/usr/lib/wsl/lib` contains
   `libcuda.so` (CUDA works) and `libd3d12.so` (Mesa-on-D3D12 backing) but **no native NVIDIA `libGL`**.
   OpenGL in WSLg goes through Mesa's D3D12 driver, not the NVIDIA GL driver. CUDA↔GL interop requires
   the GL context to live on a native NVIDIA GL device, so `cudaGraphicsGLRegisterBuffer` would almost
   certainly fail under WSL — and a result there would not represent native Linux either way. The spike
   would test the wrong thing (false negative risk).
2. **WSL Ubuntu had no build toolchain** (`nvcc`, `cmake`, `gcc`, GL dev headers all missing), so even
   building the spike `.so` there required a heavy CUDA-toolkit install first.
3. Building the Linux player from the Windows Editor and running it under WSL is fine for general
   testing, but for *this* interop specifically WSL adds a confounding variable to exactly the thing
   the gate exists to isolate.

Given Linux is not a hard requirement right now, the approach was rolled back rather than forced
through an unrepresentative environment.

## Recommendation if revisited

1. **Decide the real target first:** native Linux desktop (NVIDIA driver + native GL) vs WSL.
2. **If WSL matters**, route 2 (GL interop) likely won't work even at runtime there → use
   **route 1 (D2H copy)**, which is backend-agnostic and needs no graphics interop. L0 then becomes
   unnecessary.
3. **If native Linux**, run the L0 spike on a real Linux box with an NVIDIA GPU before investing in
   L1–L4. Keep route 1 as the fallback if the spike fails.
4. Either way, the Linux build needs a new `libSim.so` SHARED target and its source list refreshed to
   match the current `Sim.vcxproj`.
