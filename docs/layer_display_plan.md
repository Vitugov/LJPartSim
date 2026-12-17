# Layer display modes — plan

Status: **IMPLEMENTED, not committed** (2026-10-22). Library steps 1–4 +
client steps 5–7 done; `layerdisplay` 21/0, smoke 25/25. NOT verified: the
Editor run (fill kernel + shader dimming with real interop buffers; the C#
and shader edits were not compiled by Unity). `layerdisplay` is not in
SMOKE_SET yet (owner call).
First of the two render tasks (layers, then bond segments). Bond rendering
reuses everything fixed here: the layer bit, the meta channel, the dimming.

## Owner decisions (2026-10-22)

- **Three modes, nothing else:**
  `0 = FrontOnly`, `1 = BackOnly`, `2 = FrontOverBack` (front ahead at 100 %,
  back behind at 50 % brightness). **Default = 2.** Today's "both at 100 %" is
  removed.
- **Where the filtering lives — variant 2:** the snapshot always carries both
  layers (it stays mode-independent); the Unity-buffer FILL writes only the
  visible layer(s); the shader only DIMS (it does not cull).
- **Layer bit flipped to the API index:** `packed` bit 15 = layer number
  (0 = front, 1 = back). Today bit 15 = 1 means FRONT — inverted.
- **One-layer world:** no special casing — `BackOnly` simply shows nothing
  (the back layer does not exist), `FrontOverBack` shows the single layer at
  100 %. Simplicity over validation.
- Not persisted in saves (a view setting).

## Contract (what the buffers mean after this step)

`RawParticle { float2 position; uint packed; }` — unchanged size (12 B);
`packed` = `type:15 | layer:1 (bit 15, 0 = front, 1 = back) | speed:16`.
The particle buffer contains ONLY the visible layer(s), back first, then front
(mode 2), so `count` = Σ visible layer totals.

`_SnapshotMeta` grows from `int2 (mode, count)` to
`int4 (displayMode, count, layerMode, reserved)` — written by the fill kernel
in the SAME pass as the particles (the existing D4(i) rule: the shader's view
of the mode is atomic with the data it shades — no torn frame on a switch).

Shader: depth `layerBase = layer ? -2 : 0` (as today, keyed on the new bit);
**Revised after the owner's Editor test (2026-10-22): not a brightness dim —
the back layer is drawn SEMI-TRANSPARENT**: alpha `_BackLayerAlpha` (material
property, default 0.5; the particle shader blends, front sites output alpha 1)
iff `layerMode == 2 && layer == 1`. BackOnly looks like the front (opaque).
(The first version scaled the colour by `_BackLayerBrightness`)
`layerMode == 2 && layer == 1`.

A CPU filler (editor block B) must follow the same contract: write only the
visible layers, set `layerMode` in the meta. This goes into the buffer-format
doc of the bond step.

## Steps

### Library (LJPartSim)

1. **API**: `SimAPI_SetLayerDisplay(int mode)` → 1 on accept, 0 on a mode
   outside 0..2 (loud). `Sim` caches the mode (default 2) and forwards it to
   the `UnityBufferFiller` under `g_api_mutex` (the `set_view_camera`
   precedent — the render path reads it under the same guard); a filler
   created later (RegisterUnityRender) receives the cached value.
2. **Filler** (`unity_buffer_filler.{h,cu}`): member `m_layer_mode`.
   - flags: `FRONT_LAYER_FLAG = 0`, `BACK_LAYER_FLAG = 1u << 15` (the flip);
   - `render()`: mode 0 → front only at base 0; mode 1 → back only at base 0
     (absent in a one-layer world → nothing); mode 2 → back at base 0, front
     at base = back total (today's packing);
   - `write_snapshot_meta_kernel`: totals of the visible layers only, plus
     `layer_mode`; `SnapshotMetaGpu` → `{mode, count, layer_mode, reserved}`.
3. **Count contract**: `SnapshotBuffer` keeps the landed per-layer totals
   (today it stores only their sum); `UnityBufferFiller::latest_count()` sums
   the visible ones — so `SimAPI_UpdateCamera`'s count (the draw count) matches
   the buffer.
4. **Test** `layerdisplay` (SimTests): two-layer scene with different gas
   counts per layer, snapshot-only render; for each mode the count returned by
   `SimAPI_UpdateCamera` == front / back / front + back; bad modes rejected.
   (The fill kernel itself needs real interop buffers — covered by the Editor
   check below.) Candidate for SMOKE_SET.

### Client (ParticleCraft)

5. `SimPlugin.cs`: `SimAPI_SetLayerDisplay` import.
6. `ParticleRenderer.cs`: `enum LayerDisplay { FrontOnly, BackOnly,
   FrontOverBack }`, serialized field (default FrontOverBack) + property,
   applied on Init and on change (the display-mode pattern); meta buffer stride
   8 → 16, initial data `(0, 0, 2, 0)`.
7. `CompactParticleUnlit.shader`: `StructuredBuffer<int4> _SnapshotMeta`; layer
   from the flipped bit; `_BackLayerBrightness` property (0.5); dim in mode 2.

### Verification

- SimTests: `layerdisplay` + smoke (the bit flip touches only the fill and the
  shader; headless tests are unaffected).
- Editor run in ParticleCraft (owner, or me if the Editor is reachable): the
  three modes on a two-layer world, switching on pause and while running.

## Commits

LJPartSim: steps 1–4 (one commit). ParticleCraft: steps 5–7 (one commit in
its own repo). Both only on the owner's command.
