# Render buffers — formats and the CPU fill contract

Status: current (2026-10-22; bond multiplicity + strain bits 2026-10-23). Audience: anyone who fills the render buffers
WITHOUT the library — first of all the blueprint editor (ParticleCraft,
`docs/editor_v1_blocks.md` block B), which must draw a blueprint exactly like
the simulation.

Background: `docs/layer_display_plan.md` (layer modes),
`docs/bond_render_plan.md` (bond segments), `docs/snapshot_staged_plan.md`
(where the library gathers).

## 1. Two sources, one render path

The client draws through `SimRenderView` (ParticleCraft
`Assets/Scripts/Rendering/SimRenderView.cs`): it owns the GraphicsBuffers and
issues the two draw calls (particles, then bonds). It does not know who filled
the buffers.

| source | who fills | counts |
|---|---|---|
| simulation | the library on the GPU (`SimAPI_UpdateUnityBuffer` from the render feature), after `ParticleRenderer` registered the view's buffers via `SimAPI_RegisterUnityRender` | `SimAPI_UpdateCamera` (particles), `SimAPI_GetBondCount` (bonds) |
| CPU (editor) | `SimRenderView.Upload(particles, n, bonds, m, meta)` — `GraphicsBuffer.SetData` | returned by `Upload` |

Same shaders (`CompactParticleUnlit`, `BondLineUnlit`), same material assets
(`Particles.mat`, `Bonds.mat` — their tuning applies to every view), same
colour/size lookups. Per-view state (buffers, `_PositionOffset`, `_ColorMode`)
rides a `MaterialPropertyBlock`, so several views never rebind each other.

## 2. Records

All little-endian, 4-byte packed. C++ (`Sim/data_set/primitives/raw_particle.h`),
C# (`Assets/Scripts/Rendering/RenderData.cs`) and HLSL agree byte for byte.

### RawParticle — 12 bytes
| offset | field | meaning |
|---|---|---|
| 0 | float2 position | relative to the view's origin (§4) |
| 8 | uint packed | type:15 \| layer:1 \| speed:16 |

### RawBond — 20 bytes
| offset | field | meaning |
|---|---|---|
| 0 | float2 a | one end, relative to the view's origin |
| 8 | float2 b | the other end |
| 16 | uint packed | class:15 \| layer:1 \| strain:16 |

### packed — particle
- bits 0–14 — the TYPE (§3);
- bit 15 — the LAYER as the API numbers it: 0 = front, 1 = back;
- bits 16–31 — normalized speed (0..1 of the engine velocity limit, ×65535)
  for the Velocity colour mode, 0 for static content.

### packed — bond
| bits | field | meaning |
|---|---|---|
| 0–3 | multiplicity − 1 | m = the number of bonds between this molecule pair (clamped to 16); 0 = a single line |
| 4–7 | index | this line's index i in its group, 0..m−1 (clamped to 15) |
| 8–14 | reserved | 0 |
| 15 | layer | 0 = front, 1 = back |
| 16–31 | strain | u ∈ [0, 1], unorm16 (`round(u·65535)`) |

**Multiple bonds** (Molecules mode only — in Atoms mode the ends are the bonded
sites, lines never coincide, the class bits are 0). Two molecules joined by m
bonds (site pairs) are drawn as m parallel lines, chemistry-style: m records
with the SAME ends in the SAME order (a → b), indices 0..m−1. The shader shifts
line i by `(i − (m−1)/2) · spacing` along the normal `(−t.y, t.x)` of
`t = b − a`:
- m = 2..3 — separate lines: `spacing = min(_BondSpacing, _BondMaxSpread/(m−1))`,
  width `min(_BondWidth, 0.55·spacing)` (a gap always stays);
- m ≥ 4 — ONE band: the m strips abut (`spacing = width = _BondBandWidth/m`),
  so 4 and more bonds look the same; each strip keeps its own strain colour.

The library orders the lines GEOMETRICALLY:
i ranks the signed offset of each bond's site midpoint from the COM axis along
that normal, so a line sits on the side where its bond really is (and its
strain colour with it). A CPU source should do the same when it can.

**Strain** — ONE linear scale over the distance r of the bonded SITES (the
physical bond, also in Molecules mode where the line runs COM to COM), in
units of σ_AB (the sum of the two sites' σ halves):

    u = clamp((r/σ_AB − 0.3) / (2.5 − 0.3), 0, 1)

- u = 0 — pressed to the 0.3σ tech floor (the LJ/bond force freezes below it);
- u ≈ 0.318 — r = σ_AB, wall contact;
- **u ≈ 0.374 — at rest**, r_e = 2^(1/6)·σ_AB (a format constant, not a setting);
- u ≈ 0.818 — r = 2.1σ, the force taper starts;
- u = 1 — r = 2.5σ, the bond cut: the bond is about to vanish.

The scale is the same for every type pair, so a colour means the same thing
everywhere. The strain bits are always filled; showing them is the client's
choice (`SimRenderView.BondColorMode`, §5).

C# helpers: `RenderPacking.Particle(type, layer, speed01)`,
`RenderPacking.Bond(layer, multiplicity = 1, index = 0, strain01 = RestStrain)`,
`RenderPacking.Strain(r, sigmaAB)`; constants `StrainRMin`, `StrainRMax`,
`RestStrain`. `Bond(layer)` alone writes a single line at rest. C++:
`visual::bond_packing` in `Sim/visual/snapshot/snapshot.h`.

### `_SnapshotMeta` — one int4 (16 bytes)
`(displayMode, particleCount, layerMode, bondCount)`:
- displayMode — 0 = Molecules, 1 = Atoms (how the shader reads the type, §3);
- layerMode — 0 = front only, 1 = back only, 2 = front over back;
- the counts — what the buffers hold (`Upload` sets them).

The library writes the meta in the SAME pass as the records, so the shader's
view of the modes is always atomic with the data. A CPU source gets the same
property for free: `Upload` writes records and meta together.

## 3. Types by display mode

| displayMode | one record per | type = | colour / size lookup |
|---|---|---|---|
| 0 Molecules | molecule, at its COM | molecule type index (catalog `molecules[]` order) | `VisualSettingsHelper.GetMoleculeColors / GetMoleculeSizes` |
| 1 Atoms | LJ site | LJ (atom) type index (catalog `atoms[]` order) | `GetAtomColors / GetAtomSizes` |

Atoms mode on the CPU: site position = molecule position + the catalog's site
offset rotated by the molecule's orientation; site type = the catalog's site
atom. Bonds: Atoms = site to site (the bond's own sites), Molecules = COM to
COM. The lookups are sized by the catalog (up to 32 768 types since the type
palette, 2026-10-23: the engine's per-window `lj_type` byte is a PALETTE index
and is decoded to the catalog atom id through `palette.lj_global[]` at the
snapshot gather — the client never sees palette indices).

## 4. Positions and `_PositionOffset`

The shaders draw a record at `position + _PositionOffset` (bonds: both ends).

- The library writes positions already relative to the simulation camera
  centre (precision far from the origin) — its view keeps `_PositionOffset = 0`.
- A CPU source writes positions relative to ITS OWN origin `O` (sim world
  coordinates, e.g. the blueprint's anchor) ONCE, and every frame sets
  `view.PositionOffset = O − camera centre` (`ParticleSimulation.GetCameraCenter`).
  Panning never re-uploads. Zoom is the camera's orthographic size — it never
  touches the buffers in either source.
- Read the camera centre AFTER this frame's camera update — in `LateUpdate`.
  `ParticleSimulation.Update` applies the camera input and posts the centre to
  the library, which offsets its positions by exactly that value; an offset
  computed from the previous frame's centre makes the CPU content trail the
  simulation by one frame's pan while the camera moves (found in the Editor,
  2026-10-22).
- Re-upload only when the content changes (an edit, undo/redo, a layer-mode
  switch — §5).

## 5. Layers

- The buffers hold ONLY the visible layers; with both visible the BACK layer
  comes first, the front after it (the library's packing). The CPU source must
  apply the layer filter itself and set `layerMode` in the meta.
- Depth: the camera looks +z from z ≈ −97 (smaller z = closer). Front base 0,
  back base +2; bonds at their layer's base + 0.5 (behind their own atoms, ahead
  of the other layer).
- Depth cones (client, `ParticleRenderer.depthCones`, on by default): a
  particle is drawn with an 8-segment cone fan, depth rising by `_ConeDepth`
  (0.4) from the centre to the circle's edge — overlapping circles meet on a
  FIXED boundary instead of flickering with the per-frame instance order. Any
  view built by `CreateCompatibleView` inherits it; nothing for a source to do.
- Appearance (the material assets): in front-over-back the back layer's
  particles are semi-transparent (`_BackLayerAlpha`, 0.5); bonds are always
  semi-transparent black (`Bonds.mat`: `_BondAlpha` 0.5, back layer in
  front-over-back `_BackLayerBondAlpha` 0.25). Back-only looks like the front.
- Bond colour mode (per view, `SimRenderView.BondColorMode`; the HUD «Bonds /
  Bond strain» button drives the simulation view): 0 = plain `_BondColor`;
  1 = the strain gradient — compression `_StrainCompressColor` (full at
  `_StrainCompressAt`, default u(σ) = 0.318) ← rest `_BondColor` (u ≈ 0.374) →
  tension `_StrainTensionColor` (full at `_StrainTensionAt`, 0.5) → break
  `_StrainBreakColor` (blended from `_StrainTaperAt`, u(2.1σ) = 0.818, to u = 1);
  a strained line rises toward opaque by `_StrainAlphaBoost`. All stops live in
  `Bonds.mat`. Multiple-bond geometry: `_BondSpacing` (0.9), `_BondMaxSpread`
  (1.6), `_BondBandWidth` (2.0).

## 6. Using it from a CPU source

```csharp
var view = particleRenderer.CreateCompatibleView(particleCapacity, bondCapacity);
// on content change:
var meta = new RenderMeta { displayMode = 0, layerMode = 2 };
(int n, int m) = view.Upload(particles, particleCount, bonds, bondCount, meta);
// every frame, in LateUpdate (after the camera update — §4):
sim.GetCameraCenter(out double cx, out double cy);
view.PositionOffset = new Vector2((float)(O.x - cx), (float)(O.y - cy));
view.Draw(n, m);
// on teardown:
view.Dispose();
```

`CreateCompatibleView` uses the simulation renderer's mesh, materials and
visual sizes (valid once a simulation has been set up). A working example is
`Assets/Scripts/Rendering/CpuRenderViewExample.cs` (add it to any scene object
while a simulation runs).

## 7. Capacities

`Upload` clamps the counts to the view's capacities. The simulation view uses
`SimulationSettings.particleBufferSize` / `bondBufferSize`; a CPU view picks
its own (a blueprint's size).
