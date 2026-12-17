# Visual Architecture - LJPartSim + ParticleCraft

## Overview

The visual system spans two projects: the **LJPartSim** CUDA library (C++/CUDA) and the **ParticleCraft** Unity application (C#). The library prepares particle data on GPU and writes it directly into Unity's graphics buffers via CUDA-D3D11 interop. Unity renders particles using GPU instancing (`DrawMeshInstancedIndirect`) in a single draw call.

The system operates on a domain-based visibility model: the camera viewport determines which domains are visible, and all particles within those domains are rendered. There is no per-particle frustum culling.

---

## DLL API (Visual-Related Exports)

`sim_api.h` / `sim_api.cpp` expose four relevant functions:

| Function | When Called (Unity Side) | Purpose |
|----------|------------------------|---------|
| `SimAPI_RegisterUnityRender(UnityRenderSettings)` | Once, after `Initialize` | Registers Unity's D3D11 GraphicsBuffers with CUDA for direct GPU interop |
| `SimAPI_UpdateCamera(worldX, worldY, vpWidth, vpHeight)` | Every frame, from `Update()` | Updates active domains, prepares visual data, returns visible particle count |
| `SimAPI_UpdateUnityBuffer()` | Every frame, from URP render pass | Maps D3D11 buffers, launches CUDA kernels to fill them, unmaps |
| `SimAPI_GetLibraryConstants()` | Once, at startup | Returns domain dimensions and capacity limits |

All calls route through the global `Sim` instance (`g_sim`) to `CameraController` and `UnityRendererManager`.

---

## Shared Data Structures (DLL <-> Unity)

Defined in `.sdef` files, auto-generated into C++ headers and C# classes:

**UnityRenderSettings** (`UnityRenderSettings.sdef`):
```
int   bufferSize        // Max particles the buffers can hold
void* transformBuffer   // ID3D11Buffer* for float4x4 matrices (16 floats per particle)
void* colorBuffer       // ID3D11Buffer* for uint32 colors (ABGR format)
```

**SimVisualSettings** (part of `SimSettings`):
```
float particleSize              // Particle visual scale (used for base matrix)
int   invisibleDomainsLayers    // Extra domain layers beyond viewport for simulation
```

**LibraryConstants**:
```
float domainWidth/Height     // 75.0 units
int   maxActiveDomains       // 1000
int   maxViewedDomains       // 1000
```

---

## Component Architecture (DLL Side)

### Ownership and Initialization

`SimulationInitializer` creates all visual components as `unique_ptr`:

```
SimulationInitializer
  |-- VisualDataManager(maxDomains=1000)
  |-- UnityRendererManager(baseMatrix=UnityMatrix4x4(particleSize))
  |-- CameraController(activeDomainsMgr, visualDataMgr, unityRendererMgr, worldsMgr, additionalSimLayers)
```

`CameraController` holds raw pointers to the other three and orchestrates the frame-level flow.

### Class Responsibilities

**CameraController** (`camera_controller.h/.cu`) - namespace `particle_craft::orchestration`
- Orchestrator for the entire visual pipeline each frame
- On `updateCamera()`: creates `CameraInfo`, updates active domains (with extra layers for simulation), gets viewable domain indices (without extra layers), calls `VisualDataManager::prepareVisualData()`
- On `renderVisualData()`: passes prepared `VisualData` to `UnityRendererManager`
- Holds the "additional simulating layers" parameter for domain padding

**VisualDataManager** (`visual_data_manager.h/.cu`) - namespace `particle_craft::visual`
- Owns GPU arrays: `d_domain_indices`, `d_back/front_prefix_sums`, `d_back/front_total_count`
- Delegates to `VisualCommonDataPreparer` and `VisualLayerDataPreparer`
- Produces the final `VisualData` struct
- Reports `getParticleCount()` = backLayer.total + frontLayer.total

**VisualCommonDataPreparer** (`visual_common_data_preparer.h/.cu`)
- Copies domain indices from CPU `std::vector<int>` to GPU via `cudaMemcpy`
- Fills `VisualCommonData` struct with camera position, domain offsets, domain dimensions

**VisualLayerDataPreparer** (`visual_layer_data_preparer.h/.cu`)
- Runs a prefix-sum GPU kernel to compute particle offsets per domain
- Uses `DomainParticleCountExtractor` to read `domain->molecules_count` per visible domain
- Uses `PrefixSumWriter` to output exclusive prefix sums
- Copies total particle count GPU -> CPU (`cudaMemcpy D2H`)
- Called twice: once for back layer, once for front layer

**UnityRendererManager** (`unity_renderer_manager.h/.cu`)
- Manages CUDA-D3D11 interop lifecycle:
  - `registerBuffer()`: registers D3D11 resources with `cudaGraphicsD3D11RegisterResource`, initializes all matrices with base values
  - `mapGraphicsResource()` / `unmapGraphicsResource()`: maps both buffers simultaneously
  - `renderVisualData()`: creates 2 CUDA streams, launches `updatePositionsKernel` for back/front layers in parallel, synchronizes, unmaps

---

## Data Structures (Internal)

### VisualData

```cpp
struct VisualData {
    VisualCommonData common;     // Shared across layers
    VisualLayerData  backLayer;  // z = -2.0
    VisualLayerData  frontLayer; // z = 0.0
};
```

### VisualCommonData

```cpp
struct VisualCommonData {
    int*            domainIndices;    // GPU array of visible domain indices
    DomainOffsets** domainOffsets;    // GPU array of domain world positions (int2 per domain)
    int             domainsCount;    // Number of visible domains
    GlobalPosition  cameraPosition;  // Camera center (domainPosition + localPosition)
    float           domainWidth;     // 75.0
    float           domainHeight;    // 75.0
};
```

### VisualLayerData

```cpp
struct VisualLayerData {
    Domain** domains;            // GPU pointer array to domain data
    int*     prefixSums;         // Exclusive prefix sums of particle counts per domain
    int      totalParticlesCount;// Sum of all particles in this layer
    float    zOffset;            // Z depth: -2.0 (back) or 0.0 (front)
};
```

### Supporting Structures

**GlobalPosition** (`global_position.h`):
```cpp
struct GlobalPosition {
    int2   domainPosition;   // Domain grid index (can be negative, infinite world)
    float2 localPosition;    // Position within domain [0..75)
    // Constructors: from int2+float2, from double2 world coords
    // toWorldPosition(): domain * 75.0 + local
};
```

**CameraInfo** (`camera_info.h`):
```cpp
struct CameraInfo {
    GlobalPosition centerPosition;
    double viewportWidth;
    double viewportHeight;
    // Constructors: from GlobalPosition, from double2 world coords
};
```

**DomainGridRect** (`domain_grid_rect.h`):
```cpp
struct DomainGridRect {
    int2 minCorner;  // Bottom-left domain index
    int2 maxCorner;  // Top-right domain index
    // Constructed from CameraInfo: viewport bounds -> domain indices
    // expanded(cells): grows rect by N domains in all directions
    // computeDifference(): returns positions in this rect but not in other
};
```

**UnityMatrix4x4** (`unity_matrix_4x4.h`):
- Column-major 4x4 matrix matching Unity's format
- Default constructor creates scale matrix with value 2.0 on diagonal
- Constructor `UnityMatrix4x4(float size)` creates uniform scale matrix
- Used as base matrix: scale components define particle visual size

**DomainOffsets** (`domain_offset.h`):
```cpp
struct DomainOffsets {
    int2 domain_offset;  // Domain position in world grid
};
```

---

## Frame-Level Pipeline

### Step 1: Camera Update (`SimAPI_UpdateCamera`)

```
Unity: MainCameraController.UpdateCamera()
  -> SimCamera.UpdateSimAPI()
    -> SimPlugin.SimAPI_UpdateCamera(worldX, worldY, vpWidth, vpHeight)
      -> Sim::updateCamera()
        -> CameraController::updateCamera()
```

Inside `CameraController::updateCamera()`:

```
1. Create CameraInfo from world coordinates (double2 -> GlobalPosition)

2. Update active domains for simulation:
   DomainGridRect activeRect = DomainGridRect(cameraInfo, additionalSimulatingLayers)
   ActiveDomainsManager::update_camera_active_domains(activeRect, worldIndex)
     -> Computes diff with previous rect
     -> Adds/removes domains as needed
     -> Allocates/deallocates Domain GPU memory

3. Get viewable domain indices (no padding):
   DomainGridRect renderRect = DomainGridRect(cameraInfo, 0)
   vector<int> viewableIndices = ActiveDomainsManager::get_domains_indexes_to_view(renderRect)

4. Prepare visual data:
   VisualDataManager::prepareVisualData(
     cameraPosition, viewableIndices,
     backDomains, frontDomains, domainOffsets,
     backZ=-2.0, frontZ=0.0)

5. Return total particle count -> Unity uses it for DrawMeshInstancedIndirect
```

### Step 2: Visual Data Preparation (inside step 4)

```
VisualDataManager::prepareVisualData():

  A. VisualCommonDataPreparer::prepareCommonData():
     - cudaMemcpy: domain indices CPU -> GPU
     - Fill VisualCommonData struct

  B. VisualLayerDataPreparer::prepareLayerData() [back layer]:
     - Launch prefixSumKernel (Blelloch, single block, max 1024 domains)
       - DomainParticleCountExtractor reads domain->molecules_count
       - PrefixSumWriter outputs exclusive prefix sums to GPU array
       - Total sum saved to d_total_count
     - cudaMemcpy: total count GPU -> CPU
     - Fill VisualLayerData struct

  C. Same for front layer
```

Prefix sum example:
```
Domains:       [A: 100 particles] [B: 50] [C: 200]
Prefix sums:   [0]                [100]   [150]
Total:         350
```

### Step 3: Buffer Update (`SimAPI_UpdateUnityBuffer`)

```
Unity: SimulationRenderFeature.ExecutePass() (URP render pass, AfterRenderingOpaques)
  -> SimPlugin.SimAPI_UpdateUnityBuffer()
    -> Sim::updateUnityBuffer()
      -> CameraController::renderVisualData()
        -> UnityRendererManager::renderVisualData(visualData)
```

Inside `UnityRendererManager::renderVisualData()`:

```
1. mapGraphicsResource():
   cudaGraphicsMapResources(2 resources)  // transform + color
   cudaGraphicsResourceGetMappedPointer() // get raw float* and uint32_t*

2. Create 2 CUDA streams

3. Launch updatePositionsKernel for BACK layer (stream1):
   Grid: ((6912+255)/256, domainCount), Block: (256)
   base_offset = 0

4. Launch updatePositionsKernel for FRONT layer (stream2):
   Grid: same, Block: same
   base_offset = backLayer.totalParticlesCount

5. cudaStreamSynchronize(stream1), cudaStreamSynchronize(stream2)
6. cudaStreamDestroy(stream1), cudaStreamDestroy(stream2)
7. unmapGraphicsResource()
```

### Step 4: The Rendering Kernel

```cpp
__global__ void updatePositionsKernel(
    VisualCommonData common_data,
    VisualLayerData  layer_data,
    float*           out_matrices,
    uint32_t*        out_colors,
    int              base_offset
)
```

Thread mapping:
- `blockIdx.y` = domain index within visible set (0..domainsCount-1)
- `blockIdx.x * blockDim.x + threadIdx.x` = particle index within domain (0..6911)
- Thread block size: 256

Per-particle logic:
```
1. Validate: domain_idx < domainsCount, domain != null, particle_idx < molecules_count
2. Global output index = prefixSums[domain_idx] + particle_idx + base_offset
3. Read local_pos = domain->molecules.position[particle_idx]  (float2)
4. Compute domain_diff = domain.offset - camera.domainPosition  (int2)
5. Compute local_diff = local_pos - camera.localPosition  (float2)
6. relative_pos = domain_diff * 75.0 + local_diff  (float2, camera-relative)
7. Write to transform matrix (only position elements):
   out_matrices[global_idx * 16 + 12] = relative_pos.x
   out_matrices[global_idx * 16 + 13] = relative_pos.y
   out_matrices[global_idx * 16 + 14] = layer_data.zOffset  (-2.0 or 0.0)
8. Generate procedural color (hash of global_idx):
   hash = global_idx * 2654435761 + 0x12345678
   ABGR = (0xFF << 24) | (b << 16) | (g << 8) | r
   out_colors[global_idx] = color
```

The scale/rotation components of each matrix are set once during `registerBuffer()` via `initializeMatricesKernel` using the base matrix. Only position (elements 12, 13, 14) is updated per frame.

---

## Component Architecture (Unity Side)

### Frame Loop

```
ParticleSimulation.Update():
  1. int count = MainCameraController.UpdateCamera()
     -> SimCamera.UpdateSimAPI()   // calls SimAPI_UpdateCamera
  2. ParticleRenderer.UpdateRenderer(count)
     -> Sets indirect args (instance count)
     -> Graphics.DrawMeshInstancedIndirect()
  3. SimPlugin.SimAPI_Update()     // physics step (unrelated to visual)
```

```
URP Render Pipeline:
  ... render opaques ...
  SimulationRenderFeature.ExecutePass():
    -> SimPlugin.SimAPI_UpdateUnityBuffer()  // fills transform+color buffers
  ... DrawMeshInstancedIndirect reads from filled buffers ...
```

### Unity Components

**ParticleSimulation** (`ParticleSimulation.cs`)
- Main MonoBehaviour, owns the frame loop
- `OnEnable()`: gets library constants, initializes simulation, initializes renderer
- `Update()`: updates camera -> renders particles -> steps physics
- `OnDestroy()`: calls `SimAPI_Shutdown()`

**ParticleRenderer** (`ParticleRenderer.cs`)
- Creates and owns GraphicsBuffers:
  - `transformBuffer`: Structured, `bufferParticleSize` elements, 64 bytes each (float4x4)
  - `colorBuffer`: Structured, `bufferParticleSize` elements, 4 bytes each (uint)
  - `indirectArgsBuffer`: IndirectArguments, 5 uints
- `Init()`: creates buffers, binds them to material (`_TransformBuffer`, `_ColorBuffer`), registers native pointers with DLL via `SimAPI_RegisterUnityRender`
- `UpdateRenderer(count)`: updates indirect args instance count, calls `DrawMeshInstancedIndirect`
- Default buffer size: 1,000,000 particles
- Rendering bounds: 1000x1000x1000 (large fixed bounds, no per-frame update)

**SimCamera** (`SimCamera.cs`)
- Tracks world position (double precision) and viewport width
- `ViewportHeight = ViewportWidth / cam.aspect`
- `UpdateSimAPI()`: calls `SimAPI_UpdateCamera(worldX, worldY, vpWidth, vpHeight)`
- Initial viewport width: 600.0 units

**MainCameraController** (`MainCameraController.cs`)
- WASD movement: `delta = movement * Time.deltaTime * moveSpeed * viewSize`
- Mouse wheel zoom: multiplies viewport width by `zoomSpeed` (1.1), clamped [48, 1000]
- Delegates world-space tracking to `SimCamera`, screen-space to `CameraViewManager`

**CameraViewManager** (`CameraViewManager.cs`)
- Manages Unity Camera's orthographic size
- `orthographicSize = viewportWidth * cameraScale` (cameraScale = 0.27)
- Handles camera position reset

**SimulationRenderFeature** (`SimulationRenderFeature.cs`)
- URP ScriptableRendererFeature, injection point: `AfterRenderingOpaques`
- Uses Unity 6 RenderGraph API
- `ExecutePass()`: calls `SimAPI_UpdateUnityBuffer()` with profiling markers
- Only runs for game camera (`CameraType.Game`)

**DomainGridRenderer** (`DomainGridRenderer.cs`)
- Debug overlay: draws domain grid lines using `GL.Begin(GL.LINES)`
- Calculates visible domain range from camera viewport
- Uses `OnRenderObject()` callback

### Shaders

Three variants, all URP-compatible unlit shaders:

1. **IndirectInstancedUnlitURP.shader** - basic
2. **IndirectInstancedUnlitURPwithOffset.shader** - adds material color, UV tiling/offset
3. **IndirectInstancedUnlitURPwithOffsetAndTransperency.shader** - adds alpha blending

Common pattern:
```hlsl
StructuredBuffer<float4x4> _TransformBuffer;
StructuredBuffer<uint>     _ColorBuffer;

// Vertex shader:
float4x4 instanceMatrix = _TransformBuffer[instanceID];
float3 worldPos = mul(instanceMatrix, float4(positionOS.xyz, 1.0)).xyz;
positionHCS = TransformWorldToHClip(worldPos);
color = DecodeRGBA8(_ColorBuffer[instanceID]);

// DecodeRGBA8: ABGR uint32 -> float4(r, g, b, a)
// Fragment: texColor * instanceColor * _Color
```

---

## Layered Rendering (Back / Front)

The world supports two depth layers:
- **Back layer** (`z = -2.0`): rendered behind, provides visual depth
- **Front layer** (`z = 0.0`): rendered in front

`ActiveDomainsIndex` maintains separate domain pointer arrays:
- `get_back_domains_link()` -> `Domain**` for back layer
- `get_front_domains_link()` -> `Domain**` for front layer

Both layers share the same domain indices and offsets; only the domain data arrays and Z offset differ. The rendering kernel runs separately for each layer in parallel CUDA streams, with the front layer offset in the output buffer by `backLayer.totalParticlesCount`.

---

## Memory Layout

### Output Buffers (Unity GraphicsBuffers)

**Transform buffer**: `float[bufferSize * 16]`
```
Particle 0:  [m00 m10 m20 m30 | m01 m11 m21 m31 | m02 m12 m22 m32 | posX posY posZ m33]
Particle 1:  [... same layout ...]
...
Layout: [back layer particles] [front layer particles] [unused space]
```
- Elements 0-11: set once during `registerBuffer()` (scale from base matrix)
- Elements 12-14: updated every frame (camera-relative position)
- Element 15: set once (base_matrix.m33)

**Color buffer**: `uint32[bufferSize]`
```
[ABGR_0] [ABGR_1] ... [ABGR_N]
Layout: [back layer] [front layer] [unused]
```
- Currently: procedural hash-based colors (regenerated every frame)
- Alpha always 0xFF

### GPU Memory (DLL internal)

| Array | Size | Purpose |
|-------|------|---------|
| `d_domain_indices` | 1000 ints | Visible domain indices on GPU |
| `d_back_prefix_sums` | 1000 ints | Exclusive prefix sums for back layer |
| `d_front_prefix_sums` | 1000 ints | Exclusive prefix sums for front layer |
| `d_back_total_count` | 1 int | Total back layer particle count |
| `d_front_total_count` | 1 int | Total front layer particle count |

### Capacity Limits

| Parameter | Value |
|-----------|-------|
| Max active domains | 1000 |
| Max viewed domains | 1000 |
| Max particles per domain | 6912 (aligned to 256) |
| Max total visible particles | 1000 * 6912 * 2 layers = 13,824,000 |
| Default Unity buffer size | 1,000,000 particles |
| Transform buffer memory | bufferSize * 64 bytes |
| Color buffer memory | bufferSize * 4 bytes |

---

## Synchronization Points

Per frame, the following CPU-GPU synchronization occurs:

1. **In `prepareLayerData()`** (x2 for back/front):
   - `cudaMemcpy H2D`: domain indices CPU -> GPU
   - `prefixSumKernel` launch (async)
   - `cudaMemcpy D2H`: total particle count GPU -> CPU (implicit sync)

2. **In `renderVisualData()`**:
   - `cudaGraphicsMapResources()`: syncs with D3D11
   - `updatePositionsKernel` launch x2 (async, separate streams)
   - `cudaStreamSynchronize()` x2: waits for both kernels
   - `cudaStreamCreate/Destroy` x2: per-frame stream creation
   - `cudaGraphicsUnmapResources()`: releases buffers back to D3D11

---

## Data Flow Diagram

```
                    Unity (C#)                              DLL (C++/CUDA)
                    ==========                              ==============

 OnEnable:
   SimPlugin.Initialize(settings) -------->  Sim::initialize()
                                                -> Create VisualDataManager
                                                -> Create UnityRendererManager(particleSize)

   ParticleRenderer.Init()
     Create GraphicsBuffers
     SimAPI_RegisterUnityRender() --------->  UnityRendererManager::registerBuffer()
                                                -> cudaGraphicsD3D11RegisterResource (x2)
                                                -> initializeMatricesKernel (set base scale)

 Every Frame:
   MainCameraController.UpdateCamera()
     SimAPI_UpdateCamera(x,y,w,h) --------->  CameraController::updateCamera()
                                                -> ActiveDomainsManager::update_camera_active_domains()
                                                -> ActiveDomainsManager::get_domains_indexes_to_view()
                                                -> VisualDataManager::prepareVisualData()
                                                     -> cudaMemcpy H2D (indices)
                                                     -> prefixSumKernel (back)
                                                     -> cudaMemcpy D2H (back count)
                                                     -> prefixSumKernel (front)
                                                     -> cudaMemcpy D2H (front count)
     <---- returns particle count ----------  return backTotal + frontTotal

   ParticleRenderer.UpdateRenderer(count)
     Set indirect args (instance count)
     DrawMeshInstancedIndirect()              [GPU reads from buffers later]

   SimPlugin.SimAPI_Update() --------------->  Physics step (unrelated)

 URP Render Pass (AfterRenderingOpaques):
   SimulationRenderFeature.ExecutePass()
     SimAPI_UpdateUnityBuffer() ------------>  UnityRendererManager::renderVisualData()
                                                -> cudaGraphicsMapResources (2 buffers)
                                                -> updatePositionsKernel <<< stream1 >>> (back)
                                                -> updatePositionsKernel <<< stream2 >>> (front)
                                                -> cudaStreamSynchronize (x2)
                                                -> cudaGraphicsUnmapResources

   [GPU executes DrawMeshInstancedIndirect]
     Vertex shader reads _TransformBuffer[instanceID]
     Vertex shader reads _ColorBuffer[instanceID]
     Fragment shader: texColor * instanceColor * materialColor
```

---

## File Index

### DLL - Visual System Files

| File | Layer | Description |
|------|-------|-------------|
| `sim_api.h/cpp` | API | DLL exports, global Sim instance |
| `Sim.h/cu` | Orchestration | Top-level class, delegates to CameraController |
| `simulation_initializer.h/cu` | Orchestration | Creates and owns all visual components |
| `camera_controller.h/cu` | Orchestration | Orchestrates camera, domains, visual data, rendering |
| `visual_data_manager.h/cu` | Visual | Manages GPU arrays, delegates preparation |
| `visual_common_data_preparer.h/cu` | Visual | Copies domain indices to GPU, fills common data |
| `visual_layer_data_preparer.h/cu` | Visual | Runs prefix-sum kernel, fills layer data |
| `unity_renderer_manager.h/cu` | Visual | CUDA-D3D11 interop, rendering kernels |
| `visual_data.h` | Visual | VisualData, VisualCommonData, VisualLayerData structs |
| `unity_matrix_4x4.h` | Visual | Column-major 4x4 matrix for Unity format |
| `mini_prefixsum_kernel.h` | Kernel | Blelloch prefix-sum GPU kernel + extractors/writers |
| `camera_info.h` | Core | CameraInfo struct |
| `global_position.h` | Core | GlobalPosition (domainPos + localPos) |
| `domain_grid_rect.h` | Core | Rectangle in domain grid space |
| `domain_offset.h` | Data | DomainOffsets (domain world position) |
| `active_domains_manager.h/cu` | Domains | Manages domain activation/deactivation |
| `active_domains_index.h/cu` | Domains | Index of active domains, back/front/offsets arrays |
| `visual_core_import.h` | Visual | Namespace aliases and using declarations |
| `visual_data_set_import.h` | Visual | Data type imports (Domain, DomainOffsets, etc.) |
| `data_manager_config.h` | Config | ACTIVE_DOMAINS_MAX_COUNT, VIEWED_DOMAINS_MAX_COUNT |
| `SharedDefs/UnityRenderSettings.sdef` | Shared | bufferSize, transformBuffer, colorBuffer |
| `SharedDefs/LibraryConstants.sdef` | Shared | Domain dimensions, capacity limits |
| `SharedDefs/SimSettingsStructures.sdef` | Shared | SimVisualSettings (particleSize, invisibleDomainsLayers) |

### Unity - Visual System Files

| File | Description |
|------|-------------|
| `Scripts/ParticleSimulation.cs` | Main MonoBehaviour, frame loop |
| `Scripts/ParticleRenderer.cs` | GraphicsBuffer creation, DrawMeshInstancedIndirect |
| `Scripts/Plugins/SimPlugin.cs` | DllImport wrappers for Sim.dll |
| `Scripts/Camera/SimCamera.cs` | World-space camera position, viewport, calls SimAPI |
| `Scripts/Camera/MainCameraController.cs` | WASD movement, mouse wheel zoom |
| `Scripts/Camera/CameraViewManager.cs` | Unity Camera orthographic size management |
| `Scripts/Rendering/SimulationRenderFeature.cs` | URP render feature, calls SimAPI_UpdateUnityBuffer |
| `Scripts/DebugGrid/DomainGridRenderer.cs` | Debug domain grid overlay |
| `Scripts/SimulationSettings.cs` | Visual/physics settings (particleSize, invisibleDomainsLayers) |
| `Scripts/Generated/UnityRenderSettings.gen.cs` | Auto-generated from .sdef |
| `Scripts/Generated/LibraryConstants.gen.cs` | Auto-generated from .sdef |
| `Scripts/Generated/SimSettingsStructures.gen.cs` | Auto-generated from .sdef |
| `Shaders/IndirectInstancedUnlitURP.shader` | Basic instanced unlit shader |
| `Shaders/IndirectInstancedUnlitURPwithOffset.shader` | + material color, UV tiling |
| `Shaders/IndirectInstancedUnlitURPwithOffsetAndTransperency.shader` | + alpha blending |
