# Visual System Analysis - LJPartSim + ParticleCraft

## Strengths

### S1. Zero-copy GPU pipeline
Data never leaves GPU. CUDA kernel reads directly from `Domain.molecules.position[]` and writes directly into D3D11 buffers through `cudaGraphicsD3D11RegisterResource`. No intermediate staging buffers, no GPU -> CPU -> GPU round-trips. This is the optimal data path for "simulate on GPU, render on GPU".

### S2. Single draw call for all particles
All particles (up to 1M) are rendered with one `Graphics.DrawMeshInstancedIndirect` call. CPU-side rendering overhead is minimal: one command, one material, one mesh. The GPU handles all per-particle variation through `StructuredBuffer` reads in the vertex shader.

### S3. Parallel CUDA streams for layers
Back and front layers fill the output buffers in separate CUDA streams (`stream1`, `stream2`). Real GPU parallelism: while one kernel writes to the beginning of the buffer (back layer), the other writes to the end (front layer, offset by `backLayer.totalParticlesCount`).

### S4. Temporal separation of prepare and render
Data preparation (`prepareVisualData` in `SimAPI_UpdateCamera`) and buffer filling (`renderVisualData` in `SimAPI_UpdateUnityBuffer`) are split across two separate API calls. Unity controls when each happens: prepare runs in `Update()`, render runs in URP pass `AfterRenderingOpaques`. This allows Unity to schedule other work between them.

### S5. Camera-relative coordinates
The rendering kernel computes particle positions relative to the camera, not in world space. The camera uses `double` precision (`GlobalPosition` = `int2` domain index + `float2` local), while the output positions are small `float` values. No precision loss at large distances from origin — correct for an infinite world.

### S6. Shared structure generation (.sdef)
`UnityRenderSettings`, `LibraryConstants`, `SimSettings` are generated from `.sdef` files into both C++ headers and C# classes. Eliminates marshalling mismatches and field ordering bugs.

### S7. Incremental active domain updates
`DomainsUpdateCalculator` computes the diff between previous and current camera rects. When the camera moves, only domain "strips" along the edges are added/removed — not the entire set. Efficient for smooth panning.

### S8. Clean separation of concerns (DLL side)
Each class has a single responsibility:
- `VisualCommonDataPreparer` — copies domain indices to GPU
- `VisualLayerDataPreparer` — runs prefix-sum kernel
- `UnityRendererManager` — D3D11 interop + CUDA kernels
- `VisualDataManager` — owns GPU arrays, delegates to preparers
- `CameraController` — orchestrates all of the above

Components don't know about each other directly; coupling only through `CameraController`.

---

## Weaknesses

### W1. CUDA streams created and destroyed every frame
**File**: `unity_renderer_manager.cu:229-268`

Two `cudaStreamCreate` + two `cudaStreamDestroy` per frame. Stream creation is a driver call with resource allocation overhead. At 60 fps this is 240 unnecessary driver calls/sec. Streams should be created once in the constructor and reused.

### W2. Colors are procedural, unstable, and meaningless
**File**: `unity_renderer_manager.cu:92-97`

Color = hash of `global_idx`. Three problems:
- **Flickering**: when the camera moves, the visible domain set changes, prefix sums shift, the same physical particle gets a different `global_idx`, its color jumps
- **No connection to physics**: color doesn't reflect molecule type, velocity, temperature, phase state — nothing meaningful
- **Redundant per-frame computation**: the hash is recalculated every frame, producing arbitrary visual noise

### W3. Kernel outputs only position — ignores all other particle data
**File**: `unity_renderer_manager.cu:43-98`

From `Domain.molecules`, only `position[i]` is read. Available but unused fields:
- `molecule_type_id` — could drive color/shape per type
- `orientation` — could rotate sprites
- `velocity` — could visualize speed/direction/energy
- `lambda` — could show phase state
- `angular_velocity` — could animate rotation

Extending the output requires simultaneous changes in: the CUDA kernel, Unity GraphicsBuffer layout, the shader, and the C# code. The current design has no extension points for additional per-particle data.

### W4. Base matrix set once — no runtime particle size changes
**File**: `unity_renderer_manager.cu:11-41`, `simulation_initializer.cu:154-158`

`initializeMatricesKernel` writes `base_matrix` (scale = `particleSize`) into all matrix slots at `registerBuffer()` time. After that, `updatePositionsKernel` only overwrites elements 12-14 (position). Consequences:
- Cannot change particle size at runtime without re-registering buffers
- Cannot have different sizes for different molecule types
- Cannot animate scale (e.g., pulse on collision)

### W5. Fixed grid launch: always MAX_PARTICLES_PER_DOMAIN blocks per domain
**File**: `unity_renderer_manager.cu:234-237`

`grid.x = (6912 + 255) / 256 = 27` blocks per domain, regardless of actual particle count. For a domain with 10 particles, 26 out of 27 blocks execute `return` at the first `if`. With many sparsely populated domains, this is significant overhead from launching and retiring empty warps.

### W6. No buffer overflow protection
**File**: `unity_renderer_manager.cu:64` (kernel), `ParticleRenderer.cs:10` (Unity)

Unity creates buffers for 1M particles (`bufferParticleSize = 1_000_000`). Theoretical max: 1000 domains * 6912 particles * 2 layers = 13.8M. The kernel does not check `global_idx < buffer_size` before writing. Extreme zoom-out could write past buffer boundaries — undefined behavior, potential crash.

### W7. Full float4x4 matrix (64 bytes) for 3 floats of position
**File**: `unity_renderer_manager.cu:85-90`, shader `_TransformBuffer`

The shader does `mul(instanceMatrix, vertex)` — the full 4x4 matrix supports scale, rotation, and translation. But the kernel only writes translation (elements 12, 13, 14). Scale is fixed from `base_matrix`, rotation is never set. 64 bytes per particle are transferred/stored for what is effectively: 3 float position + 1 float uniform scale = 16 bytes of useful data. 48 bytes overhead per particle. At 1M particles: 48 MB of wasted GPU bandwidth per frame.

### W8. Fixed rendering bounds (Unity side)
**File**: `ParticleRenderer.cs:13-14`

`boundsSize = (1000, 1000, 1000)` — a fixed enormous bounding box. Unity uses bounds for draw call frustum culling. This box means the draw call is never culled, even when the buffer is empty or all particles are off-screen. For 2D orthographic camera this is minor, but it also affects URP sorting and batching decisions.

### W9. No dynamic buffer resize (Unity side)
**File**: `ParticleRenderer.cs:10, 73-107`

Buffers are created once in `Init()` with fixed size. No mechanism to grow if `particleCount > bufferParticleSize`, no mechanism to shrink when particle count is low (1M buffer always allocated = 68 MB always reserved).

### W10. `SimAPI_UpdateUnityBuffer` called without readiness check
**File**: `SimulationRenderFeature.cs:48`, `unity_renderer_manager.cu:205-209`

`ExecutePass()` calls `SimAPI_UpdateUnityBuffer()` unconditionally. There is no verification that:
- `prepareVisualData` has already completed
- Buffers are registered
- `domainsCount > 0`

Inside `renderVisualData` there is a `cuda_resource != nullptr` check and a `domain_count <= 0` early return, but conceptually the render pass has no knowledge of whether data is ready. If frame ordering ever changes (e.g., `UpdateCamera` skipped, render pass still fires), the kernel operates on stale data.

### W11. Two synchronous cudaMemcpy D2H per frame in data preparation
**File**: `visual_layer_data_preparer.cu:41`

After each prefix-sum kernel, 1 int is copied GPU -> CPU (`cudaMemcpy D2H`). This is an implicit synchronization point — much more expensive than the 4 bytes suggest, because the CPU must wait for all prior GPU work to finish. The back and front layer prefix-sum kernels have no dependency on each other, but run strictly sequentially because of this sync.

### W12. Per-frame std::vector allocations in domain index gathering
**File**: `active_domains_manager.cu:56-66`, `camera_controller.cu:58`

Every frame:
1. `camera_view.addPositionsToVector()` — CPU loop generating all `int2` positions in viewport rect
2. `domains_registry.get_domain_indices()` — CPU lookup per position
3. Result: `std::vector<int>` heap-allocated, then copied to GPU

For viewport 10x10 domains = 100 positions — fast. For zoom-out 30x30 = 900 positions — noticeable. Plus heap allocation every frame.

---

## Observations

*Not necessarily good or bad — context-dependent factors important for redesign.*

### O1. Hard-coded D3D11 interop
Only `cudaGraphicsD3D11RegisterResource` is used. The system cannot work with Vulkan, OpenGL, or Metal. For current goals (Windows + Unity + DX11) this is appropriate, but it blocks non-Windows platforms entirely.

### O2. Two-layer system (back/front) is domain-specific
The back/front layer concept is tied to the domain architecture (`get_back_domains_link()` / `get_front_domains_link()`). If the world becomes 3D or layers become dynamic in the future, the current hardcoded two-pass approach will need generalization.

### O3. Domain-level culling only — no per-particle frustum culling
All particles in visible domains are rendered, even those outside the actual viewport. For domain size 75x75 and typical viewport size this means up to one domain width of over-rendering at each edge. At low zoom levels the waste is small; at extreme zoom-in (viewport << domain size) the waste ratio increases.

### O4. CameraController mixes simulation scope and visual scope
`CameraController::updateCamera()` handles both:
- Activating domains for simulation (with `additionalSimulatingLayers` padding)
- Determining visible domains for rendering (without padding)

These are different concerns with potentially different update frequencies. The simulation area and the visual area are coupled through a single method.
