# Visual System Migration Plan

## Target Buffer Format

```
float2   position    — 8 bytes (camera-relative x, y)
uint32   compressed  — 4 bytes:
  [15:0]   uint16 type_id
  [23:16]  uint8  alpha
  [31:24]  uint8  layer    (0 = front, 1 = back → shader maps to z)
// Total: 12 bytes per particle
```

Lookup tables (cbuffer in shader, per display mode):
```
float4 _ColorTable[MAX_TYPES]   — RGBA color by type_id
float  _SizeTable[MAX_TYPES]    — sprite size by type_id
```

Two display modes, same buffer format:
- **Molecules**: source = `molecules.position`, `molecules.molecule_type_id`
- **Atoms (LJ sites)**: source = pre-computed atom data (positions + lj_type_id)

Different type_id spaces, different lookup tables. Switching mode = switching data source + uploading new lookup table to shader.

---

## Migration Steps

### Step 1. Compact buffer format + lookup tables

Replace the current 68-byte-per-particle output (float4x4 matrix + uint32 color) with 12-byte compact format. Shader builds transform from position + size lookup. Color from lookup + per-particle alpha.

Sub-steps:

**1.1. Create lookup tables (DLL + Unity) — validate on current rendering**
- DLL side: create `VisualLookupTable` — GPU arrays for color (uint32[]) and size (float[]) per molecule type, populated from settings or hardcoded defaults
- DLL side: kernel reads `molecule_type_id`, looks up color from table, writes to current color buffer (replacing hash-based color)
- Unity side: create color/size arrays per type, upload to shader as cbuffer or StructuredBuffer
- For now: shader ignores the cbuffer, still uses `_ColorBuffer` from kernel — but the lookup infrastructure exists and can be tested
- **Validation**: particles render with stable, type-based colors instead of flickering hash. No format changes yet.

**1.2. New compact buffer format (DLL side)**
- Define new output struct (12 bytes: float2 + uint32)
- Write new kernel that outputs compact format instead of float4x4 + uint32
- Layer (back/front) encoded in reserved byte
- Type_id from `molecule_type_id`, alpha = 0xFF for now
- Modify `UnityRendererManager` to work with new buffer layout
- **Validation**: DLL writes correct compact data (can verify with diagnostic kernel / NSight)

**1.3. New shader + Unity buffer setup**
- Unity side: create GraphicsBuffer with 12-byte stride instead of 64+4
- New shader: reads float2 position + uint32 compressed from `StructuredBuffer`
- Shader unpacks type_id → looks up color and size from cbuffer
- Shader unpacks alpha, layer → computes z
- Shader builds transform matrix from position + size
- Update `UnityRenderSettings` sdef: single buffer pointer instead of transform+color
- Update `ParticleRenderer` to create and register new buffer
- **Validation**: full pipeline works end-to-end with compact format

**1.4. Cleanup**
- Remove old `initializeMatricesKernel` (no longer needed — no base matrix)
- Remove `UnityMatrix4x4` if no longer used
- Remove old shader variants or keep as fallback
- Remove old color buffer from `UnityRenderSettings`

---

### Step 2. Templated display modes

- Extract kernel Operation-struct: data extractor + count extractor for prefix-sum
- Molecules mode: first implementation (already working from step 1)
- Atoms mode: second implementation with pre-computed LJ site data
- API: `SimAPI_SetDisplayMode(int mode)` or mode parameter in `UpdateCamera`
- Each mode provides: its own `Domain**` source, count extractor, data extractor
- Prefix-sum parameterized by mode

---

### Step 3. Tick-tock double buffering

- Unity creates two sets of compact buffers, registers both with DLL
- DLL alternates write/read index each frame
- Kernel writes to write-buffer, draw call reads from read-buffer
- Remove `cudaStreamSynchronize` from critical path
- One frame of visual latency (acceptable at 60 fps)

---

### Step 4. Optimizations from analysis

- W1: persistent CUDA streams (create once, reuse)
- W12: remove per-frame `std::vector` allocations in domain index gathering
- W6: add `global_idx < buffer_size` check in kernel
- W5: adaptive grid launch based on actual particle count per domain (if needed)

---

## Reference

- Architecture doc: `docs/visual_architecture.md`
- Analysis doc: `docs/visual_analysis.md`
