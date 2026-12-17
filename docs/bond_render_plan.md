# Bond rendering — plan

Status: **IMPLEMENTED and pushed** (2026-10-22) — results in §8. Step 2
(multiple bonds + strain colouring, 2026-10-23): **IMPLEMENTED, not
committed** — §9; the Editor check of step 2 is pending (§9.5).
Second render task after the layer display modes (`docs/layer_display_plan.md`,
done). Rests on the snapshot-on-Staged package (`docs/snapshot_staged_plan.md`):
at the gather point (Staged, or Viewable on a pause) the Stage has already
built everything bonds need.

## Owner decisions (2026-10-22)

- **Endpoints follow the display mode:** Atoms → the two bonded SITES;
  Molecules → the two molecules' centres of mass.
- **Multiple bonds between two molecules** (parallel lines, chemistry-style)
  in Molecules mode — NOT in this step; recorded as the next step (§6).
- **Strain field** — reserved (16 bits = 0), filled later.
- **Bond buffer capacity** default = the particle buffer capacity, configurable
  in SimulationSettings, the same overflow warning.
- **Per-domain early exit** — a producer flag written by the fused resolve with
  ONE block vote (`__syncthreads_or`), one store per domain (§2).
- **Order:** bonds first on the current `ParticleRenderer`; the source-agnostic
  split (buffers + DLL feed / CPU feed for the editor) + `docs/render_buffers.md`
  as the step right after.
- **Performance must be measured** (ncu Duration, ≥ 4 runs per point): the new
  gather kernels on a scene with many bonds; the fused resolve before/after
  the flag (§5).

## 1. Data source at the gather point

All of it is workspace built THIS update (intra-update; valid on Staged and on
Viewable — the fused resolve runs in StageView too):

- `BondWorkspace::pairlist` (`BondPairList`): per OWN dom site, 2 packs × 6
  partner deltas (10 bit) relative to the site's window index; only RESOLVED
  partners (sleeping halves are not emitted — and not drawn).
- `lj_data.dom_spatial.to_win_spatial[r]` (own site → window index),
  `win_spatial.position[w]` (`lj_pos_t` = `vis_pos_t`, the owner domain's frame —
  exactly the coordinates the Atoms-mode particle gather copies).
- Identity for the duplicate rule: own site → `dom_spatial.to_molecule[r]`
  (direction, molecule, rank); partner site → `win_spatial.molecule_ref[w]`.

**One segment per bond.** Both halves are resolved (each by its home domain).
The half whose key (absolute domain grid of the molecule's home, molecule slot,
site rank) is SMALLER emits — viewer-independent (the
`bond_dict_lookup_symmetric` key idea), so it holds across seams. A bond whose
emitting domain is outside the viewed rect is lost at the rect edge — the render
margin keeps that off-screen.

**Positions.** Atoms: `a = win_spatial.position[own_w]`,
`b = win_spatial.position[own_w + delta]` — both in the owner domain's frame.
Molecules: `a` = own molecule's `position`, `b` = partner molecule's `position`
+ its direction offset × domain size (the same frame). Both stored as
`vis_pos_t`.

## 2. Producer flag (early exit)

- `BondWorkspace::has_packs` (int, per domain). Writer: `BondResolveFusedOperation`
  — one block per domain (`StrideTraversal` → 1 block), no early returns in
  `process` (all exits are `continue` inside the site loop). Each thread keeps a
  local `emitted |= (n_emit > 0)`; after the loop
  `const int any = __syncthreads_or(emitted);` and thread 0 stores
  `has_packs = any` — ONE plain store per domain, every update, 0 or 1 (no reset
  rider needed — the value is always this update's).
- Reader: the gather count pass reads it first; 0 → return without touching packs.
- Intra-update workspace only — constitution-clean; `pauseinv`/determinism gates
  confirm it.

## 3. Library side

### 3.1 Snapshot (`visual/snapshot/`)

- Per layer a FLAT segment array, not per-domain fixed slots (per-domain slots
  sized for a fully bonded domain × `viewedDomainsMaxCount` would cost hundreds of
  MB): `count[Vn]` + `prefix[Vn]` + `total` (as particles) and
  `segments[cap]` with `BondVisualSegment { vis_pos_t a; vis_pos_t b;
  uint32_t packed; }` (12 B). `cap` = the Unity bond buffer capacity
  (`UnityRenderSettings.bondBufferSize`; 0 = no bond snapshot). Allocated only
  in bond worlds.
- Gather = three launches per layer (bond worlds only; zero launches otherwise):
  **count** (block per viewed domain: flag → walk packs → count emitted
  segments) → **prefix** (existing `PrefixSumKernel`) → **emit** (same walk,
  writes at `prefix[slot] + local index`; the local index is a block-scan rank
  — deterministic, no atomics). Truncation at `cap` is LOUD (gpu-log marker,
  once).
- `packed` = `class:15 (0 now; multiplicity/index next step) | layer:1 (bit 15,
  API index) | strain:16 (0, reserved)`.
- Landed per-layer bond totals ride the count contract next to the particle
  totals (`SnapshotBuffer`).

### 3.2 Unity fill (`visual/unity/`)

- `RawBond { float2 a; float2 b; uint packed; }` (20 B).
- Fill kernel: block per viewed slot, decode `vis_pos_t`, add the camera
  transform (the particle path's `domain_offset`), write at
  `prefix + base`; only VISIBLE layers (the layer-mode contract), back first.
- `_SnapshotMeta.w` (the reserved field) = bond count (Σ visible).
- `UnityRenderSettings.sdef` += `bondBufferSize`, `bondBuffer` (appended at
  the end — additive; regenerates `UnityRenderSettings.gen.cs`).
- API: `SimAPI_GetBondCount()` → the landed visible bond count (the draw count),
  `UpdateCamera`'s particle count untouched.

## 4. Client side (ParticleCraft)

- `SimulationSettings`: `bondBufferSize` (default = `particleBufferSize`).
- `ParticleRenderer`: the bond `GraphicsBuffer` (stride 20) + its args buffer,
  registered with the DLL next to the particle buffer; per frame
  `Graphics.RenderPrimitivesIndirect` (6 vertices per segment, procedural).
- New shader `BondLineUnlit.shader`: `StructuredBuffer<RawBond>`, vertex id →
  quad corner, `_BondWidth`, `_BondColor`. **Revised after the owner's Editor
  test (2026-10-22):** bonds are always semi-transparent — `_BondColor` BLACK
  (owner: at 50 % alpha it reads as grey), alpha `_BondAlpha` = 0.5; colour,
  width and alphas live in `Materials/Bonds.mat` (no longer pushed from
  `ParticleRenderer`); in FrontOverBack the back
  layer's bonds use `_BackLayerBondAlpha` = 0.25 (BackOnly looks like the
  front); queue Transparent+1 (strictly after the particles), blend, depth test
  without depth write. The back layer's PARTICLES are semi-transparent too
  (`_BackLayerAlpha` 0.5 — see the layer plan). Known simplification: a back
  bond under a semi-transparent back atom is hidden by the atom (it is drawn
  after it and fails the depth test). Originally: layer depth + the back-layer dim from
  `_SnapshotMeta.z` exactly as particles; segments sit slightly behind their own
  layer's atoms. **To verify on a two-layer world:** the depth sign convention
  (the particle shader's comments and its layer bases do not agree on which way
  is "on top" — this decides where bonds go and whether the back layer really
  draws behind).

## 5. Verification

- **Correctness test `bondvis`** (SimTests, snapshot-only render): a new debug
  export dumps the layer's bond snapshot segments; scenes:
  (a) a spawned chain + an auto-hex body with a known bond graph — segment count
  == bond count, no duplicates, endpoints on the bonded sites (Atoms) / on the
  COMs (Molecules); (b) a body across a domain seam — every bond exactly once;
  (c) pause: the same segments on Viewable; (d) remove a rect — its bonds vanish
  from the next snapshot; (e) bond-free world — zero gather launches.
- **Gates:** smoke (pauseinv, determinism, bond suite), goldens.
- **Performance (ncu, Duration, ≥ 4 runs per point):** scene = a large fully
  bonded lattice (the bond lattice filler, several domains, ~3 bonds/site):
  1. `BondResolveFusedOperation` — HEAD vs with the flag;
  2. the new count / emit / fill kernels — absolute times on the same scene,
     plus the bond-free early-exit cost.
  Raw numbers + table into the report.
- **Editor check** (owner): bonds visible in both display modes, on pause and
  running, layer modes applied to bonds.

## 6. Next steps (recorded 2026-10-22; 1 and 3 done in step 2 — §9; 2 done)

1. **Multiple bonds in Molecules mode:** group a molecule pair's bonds (gather
   per molecule), emit m records with (m, i) in the class bits; the bond shader
   offsets line i by `(i − (m−1)/2) · _BondSpacing` perpendicular to the segment.
   Performance measured the same way.
2. **Source-agnostic client** (buffers + DLL feed / CPU feed for editor block B)
   + `docs/render_buffers.md` (formats, the visible-layers contract, CPU fill).
3. Strain colouring (the reserved 16 bits).

## 7. Commits

LJPartSim (library + tests + this plan) and ParticleCraft (client + Sim.dll
sync) — one each, only on the owner's command.

## 8. Results (2026-10-22)

### 8.1 Correctness — `bondvis` 28/0

Water (single-site) chain + an auto-hex patch across the x = 75 seam,
formation off: segments == catalog bonds (124), no duplicates, worst endpoint
offset 0.0017 (Molecules) / 0.0019 (Atoms) world units; the pause (Viewable)
shows the same 124; `SimAPI_GetBondCount` == the catalog (123 after a cut);
after a rect removal 63 == 63; a bond-free world has no bond snapshot and a
count of 0. At scale (`ncubond`): the API count 1 326 080 == the catalog's
live half-records / 2.

### 8.2 Performance — ncu `gpu__time_duration`, 4 runs × 5 updates = 20 samples

Scene `SimTests.exe ncubond 500000 5 <mode> <bonds>`: bond lattice filler,
water, densityFactor 1.0, temperatureFactor 0.5, 471 040 molecules,
1 326 080 live bonds (~2.8 per molecule), one layer.

| kernel | config | median µs | min | max |
|---|---|---|---|---|
| `BondResolveFusedOperation` | HEAD (no flag) | 393.5 | 390.2 | 415.2 |
| `BondResolveFusedOperation` | + `has_packs` (block vote) | 397.7 | 395.9 | 407.3 |
| `bond_count_kernel` | Molecules | 45.4 | 44.9 | 51.1 |
| `bond_emit_kernel` | Molecules | 98.5 | 97.2 | 100.5 |
| `bond_count_kernel` | Atoms | 42.4 | 41.7 | 48.0 |
| `bond_emit_kernel` | Atoms | 89.1 | 86.8 | 94.9 |
| `bond_count_kernel` | lattice WITHOUT bonds (early exit) | 5.6 | 5.4 | 9.1 |
| `bond_emit_kernel` | lattice WITHOUT bonds (early exit) | 5.7 | 5.7 | 5.9 |

- The flag costs +4.2 µs median (+1.1 %); registers 89 → 90, barriers 0 → 1.
- The gather: ~144 µs (Molecules) / ~131 µs (Atoms) per layer per published
  snapshot at 1.33 M bonds; the emit walks every site's packs twice (scan
  value + write) — the obvious lever if it ever matters (cache the per-site
  counts from the count pass).
- `bond_count_kernel` spills 8 B (32 registers reported) — small; noted.
- The Unity fill kernel (`unity_bond_fill_kernel`) needs real interop
  buffers — NOT measured headless.

Raw samples (µs, run order):
- fused HEAD: 404.9 390.2 391.5 392.9 392.5 415.2 400.3 395.5 391.4 390.2 403.3 395.7 390.4 391.7 393.2 411.4 391.1 398.2 393.7 394.9
- fused + flag: 407.3 397.6 395.9 397.5 396.0 404.2 397.6 397.9 398.0 397.7 402.2 398.5 397.7 403.3 396.4 400.8 398.1 397.3 397.4 396.0
- count Molecules: 51.1 45.4 45.3 44.9 45.5 47.8 45.3 45.5 45.1 45.4 49.5 45.4 45.5 45.7 45.9 47.6 45.3 45.2 45.1 45.4
- emit Molecules: 98.4 98.4 99.6 98.5 97.2 99.0 97.9 99.1 99.1 98.6 99.3 99.2 99.7 97.4 98.0 98.2 100.5 98.1 97.7 97.7
- count Atoms: 46.7 42.9 42.8 42.3 42.4 48.0 41.7 42.4 42.4 42.2 43.5 42.3 42.8 42.1 42.1 47.9 42.4 41.7 42.2 42.6
- emit Atoms: 89.9 89.3 93.4 88.8 90.3 89.3 88.6 87.3 88.8 89.0 89.2 88.1 89.6 88.8 86.8 89.5 94.9 89.4 88.6 88.4
- count no-bonds: 8.7 5.5 5.7 5.6 5.4 8.6 5.5 5.6 5.5 5.6 8.5 5.5 5.6 5.5 5.6 9.1 5.6 5.5 5.5 5.5
- emit no-bonds: 5.7 5.7 5.7 5.7 5.7 5.7 5.7 5.7 5.8 5.7 5.7 5.7 5.7 5.7 5.8 5.9 5.7 5.7 5.7 5.7

### 8.3 Found on the way — the layer depth was inverted (client)

The camera sits at z ≈ −100 looking +z (smaller z = closer), and
`CompactParticleUnlit` put the back layer at −2: the back layer drew ON TOP
of the front since before the layer-display step (invisible in one-layer
worlds). Fixed in the client: back base +2; bonds at base + 0.5 (behind their
own layer's atoms, ahead of the other layer). To confirm in the Editor on a
two-layer world.

## 9. Step 2 — multiple bonds + strain colouring (2026-10-23)

### 9.1 Owner decisions

- **Strain = ONE linear scale** over the bonded SITES' distance in σ_AB
  units: `u = (r/σ_AB − 0.3) / 2.2`, clamped to [0, 1]. 0 = pressed to the
  0.3σ tech floor, 1 = the 2.5σ cut (about to vanish); the rest point
  r_e = 2^(1/6)σ falls at u ≈ 0.374 — a consequence of the geometry, not a
  free constant. The near-empty 0…0.3 stretch is fine: resolution is the
  palette's job (stops dense around rest and near 1), not the encoding's.
  unorm16. The strain is the physical bond's in BOTH display modes
  (Molecules draws COM to COM, the strain still reads the sites).
- **Palette:** a 1D gradient anchored at rest — compression blue ← rest (the
  plain bond colour) → tension red → bright yellow at the cut; a strained
  line rises toward opaque. Stops in `Bonds.mat`.
- **Switch:** per view (`SimRenderView.BondColorMode`), the HUD button
  «Bonds / Bond strain»; off by default.
- **Multiplicity:** Molecules mode only (Atoms: the ends are the sites, lines
  never coincide, class = 0). m exact up to 16 (4 bits), i in 4 bits;
  spacing `min(_BondSpacing, _BondMaxSpread/(m−1))` — a big group tightens.
  Same line width for m > 1.
- **Line order i: GEOMETRIC** — the signed offset of each bond's site
  midpoint from the COM axis along the shader's normal; otherwise a strain
  colour could land on the wrong side of the group.
- Reserved bits 8–14 stay empty (liq_pair there = a recorded option).

### 9.2 Implementation

- `snapshot.h` — `visual::bond_packing` (the layout + `strain_bits` /
  `class_bits`, host+device; the test's host mirror reproduces it).
- `bond_gather_operation.cuh` — COUNT unchanged (m lines = m bonds, the
  record count is the same). EMIT fills `packed`:
  - strain: the two window positions + a per-block shared σ/2 table (128 LJ
    types) indexed by both sites' `lj_type_lambda`;
  - multiplicity (Molecules only): a single-site pair exits at once (m = 1);
    otherwise pass 1 counts the emitting molecule's catalog records that
    point at the partner's tag (all its rows) = m; if m > 1, pass 2 ranks
    the bond's side among its siblings (site layouts rotated by both
    orientations, every sibling by the same expression, ties by (rank,
    ord)). No cross-block coordination: all bonds of a pair are emitted by
    the same molecule (the emit key compares molecules first), but its
    sites may sit in different domains' blocks — the per-bond derivation
    from canonical data covers that (the seam ladder in `bondvis`).
  - Known, visual only: m comes from the catalog, so a sibling not emitted
    this update (formed by THIS update's resolve; asleep on a dictionary tag
    collision) leaves a gap in the row of lines.
- `SnapshotPublisher` takes the `LookupTables` (by value) for the gather.
- Client: `BondLineUnlit.shader` (offset + gradient), `RenderPacking.Bond(layer,
  m, i, strain)` + `Strain(r, σ)` (the old `Bond(layer)` = a single line at
  rest), `SimRenderView.BondColorMode`, `ParticleRenderer.BondStrainColor`,
  the HUD button, `CpuRenderViewExample` (a strain row + a double and a
  triple bond — the CPU path shows both features with the shipped catalog).

### 9.3 Verification

- `bondvis` (was 28): + single-site worlds carry class 0 and their
  strain matches the host mirror (worst |Δu| 0.0015 — the vis_pos_t /
  half-delta ends); + the multi-site section (custom catalog: W, dimer D2,
  linear trimer T3; 16 bonds in 7 pairs: a double-bond ladder ACROSS the
  x = 75 seam, a tilted double pair with two different strains 0.348 /
  0.404, a triple stack, a W bonded to both dimer sites): one line per bond,
  m per pair, indices exactly 0..m−1, line i carries the strain of the i-th
  bond along the normal (cross-checked against the Atoms segments of the
  same paused state), Atoms class = 0, the packed words repeat bit-exactly
  on a second paused refresh; + the shipped-Dimer section (62/0 in total):
  the demo's stacked pairs with 2 / 3 / 4 bonds hold 300 updates and draw
  m = 2 / 3 / 4 lines (the 4-pair: straight bonds u 0.371 outside, the
  crosswise ~1.6σ ones u 0.583 in the middle — the geometric order).
- smoke PASS (every entry, incl. pauseinv / determinism / the bond suite);
  goldens d0_star / mech_tunnel / react_energy BIT-EXACT (both before and
  after the catalog addition below).

### 9.3a Shipped catalog + demo (owner, 2026-10-23)

- `Sim/substances.json` += molecule 8 **"Dimer"** — bondable, two `Water`
  sites at ±1.77685 (= r_e/2: stacked dimers bond site-to-site at rest),
  moment of inertia 113.7, the water melt window. Appended LAST: every
  existing type index is unchanged (saves carry their own catalog anyway).
- ParticleCraft: New World form → **«Multi-bond demo»**
  (`DemoScenes.StartMultiBondDemo`): a one-layer bond world, formation off —
  a 6×8 dimer brick plate (double bonds vertically, single horizontally),
  stacked pairs with 2 / 3 / 4 bonds, a water bonded to both sites of a dimer.

### 9.4 Performance — ncu `gpu__time_duration`, 4 runs × 5 updates = 20 samples

Scenes: `ncubond 500000 5 <mode> 1` (the §8.2 water lattice, 1.33 M bonds,
single-site — the multiplicity early exit) and the NEW
`ncubond 480000 5 <mode> 2` — dimer bricks: 12 cold blocks of 100×200
two-site dimers (240 000 molecules, 715 200 bonds; dimer (i, j) is
double-bonded to (i, j+1) and single-bonded to (i+1, j): 2/3 of the bonds
sit in m = 2 pairs).

| kernel | scene / mode | before µs | after µs | Δ |
|---|---|---|---|---|
| `bond_emit_kernel` | water, Molecules | 97.9 | 138.9 | +41.0 (+42 %) |
| `bond_emit_kernel` | water, Atoms | 88.3 | 117.7 | +29.4 (+33 %) |
| `bond_emit_kernel` | dimers, Molecules | 54.7 | 208.6 | +153.9 (×3.8) |
| `bond_emit_kernel` | dimers, Atoms | 51.0 | 75.9 | +24.9 (+49 %) |
| `bond_count_kernel` | water, Molecules | 44.9 | 44.8 | — |
| `bond_count_kernel` | dimers, Molecules | 37.5 | 37.5 | — |

Medians; "after" = the final kernel. A first cut (σ via the global lookup
per end, the sibling geometry computed even for m = 1) measured
152.6 / 125.4 / 228.7 / 94.7.

- Strain: ~25–40 µs per million bonds; multiplicity in a multi-site body:
  ~0.3 µs per thousand m > 1 bonds (the catalog row scan + the sibling
  geometry). Per published snapshot, per layer.
- `bond_emit_kernel`: 64 registers, 20 B spill stores / 12 B loads (was 0);
  `bond_count_kernel`: 30 registers, its 8 B spill of §8.2 is gone.
- Levers if it ever matters: the emit still walks every site's packs twice
  (scan value + write) — cache the per-site counts from COUNT; the
  multiplicity scan could run once per molecule pair instead of once per
  sibling.
- The scene note: `SimAPI_Update` is asynchronous (the owner inbox), so the
  API counts right after a burst of spawns lag; the dimer scene prints them
  after a synchronous dump + `SimAPI_DebugRefresh(2)`.

Raw samples (µs, run order):
- emit water M before: 98.2 98.0 98.5 98.6 99.6 100.0 97.7 98.6 97.7 98.8 97.2 98.2 97.4 97.5 97.1 97.8 99.0 97.0 97.6 97.5
- emit water M after: 150.5 138.6 138.4 138.7 139.0 142.0 137.8 138.8 138.7 138.0 145.8 140.4 139.0 138.4 138.5 143.8 139.4 140.1 138.4 139.2
- emit water A before: 88.9 89.1 87.9 87.8 88.5 89.6 89.2 87.6 88.4 87.5 88.2 87.6 88.5 87.9 86.8 90.4 88.3 87.9 87.6 89.2
- emit water A after: 123.0 118.4 120.6 116.4 118.0 121.8 117.7 117.7 116.7 117.5 121.3 115.3 115.7 118.0 117.1 120.9 116.8 117.0 117.2 118.3
- emit dimer M before: 54.7 54.7 54.8 54.7 54.4 54.6 54.6 55.2 55.0 54.7 54.9 54.9 54.4 54.9 54.8 54.9 54.4 54.6 55.6 54.0
- emit dimer M after: 231.8 207.7 213.7 209.7 213.1 225.5 210.7 208.0 208.2 207.6 222.0 217.1 208.1 207.9 207.7 228.1 208.4 207.7 208.8 207.2
- emit dimer A before: 50.9 51.3 50.7 51.1 50.6 51.0 51.1 51.0 50.6 50.8 50.9 51.5 51.2 50.9 51.3 50.8 50.6 52.5 50.9 51.1
- emit dimer A after: 78.9 76.0 75.9 76.2 75.3 78.8 76.2 75.8 75.5 76.2 80.6 75.9 75.8 75.6 75.5 77.5 75.8 76.0 75.5 75.9
- count water M before: 47.1 44.9 44.9 44.8 44.6 47.3 44.7 44.8 44.8 44.9 48.2 44.8 44.8 45.0 45.2 48.5 44.9 44.9 44.9 44.7
- count water M after: 46.9 45.0 44.7 44.7 44.9 47.6 44.6 44.6 44.4 44.4 47.5 45.5 44.7 44.9 44.7 47.5 44.7 44.8 44.4 44.9
- count dimer M before: 40.8 37.4 37.5 37.4 37.3 40.3 37.3 37.4 37.5 37.4 42.9 37.5 37.3 37.5 37.4 40.4 37.3 37.6 37.5 37.3
- count dimer M after: 39.0 37.5 37.2 37.4 37.4 39.7 37.5 37.7 37.0 37.4 39.0 37.5 37.6 37.5 37.4 39.4 37.5 37.4 37.4 37.6

### 9.5 Editor check (owner) — pending

- HUD «Bonds» → «Bond strain»: the gradient on a running body (thermal
  flicker around rest; a stretched / pressed body shows red / blue);
- multiple bonds: «Multi-bond demo» (§9.3a) in Molecules mode — parallel
  lines; Atoms mode — the individual site bonds; the CPU path
  (`CpuRenderViewExample`) shows a double, a triple and a quadruple bond (the band) as well;
- the layer modes / the back-layer alpha apply to the coloured bonds unchanged.

## 10. After the first Editor look (owner, 2026-10-23) — client only

1. **Tighter groups.** The triple bond reached ±2.0 from the axis (spacing
   1.5, width 1.0) — past a water ball's radius (1.58). Now `_BondSpacing`
   0.9, `_BondMaxSpread` 1.6 and, for m > 1, width `min(_BondWidth,
   0.55·spacing)`: double ±0.70, triple ±1.02 (spacing 0.8, width 0.44). This
   supersedes §9.1 «same width for m > 1».
2. **4+ bonds = one band.** m = 2..3 stay separate lines; for m ≥ 4 the m
   strips abut into one band of `_BondBandWidth` (2.0 ≈ the triple's
   extent): 4 and more bonds are deliberately indistinguishable in
   Molecules mode (Atoms mode shows every bond). Each strip keeps its own
   strain colour, so a band still shows its stretched side.
3. **Overlap flicker (an old bug the Dimer surfaced).** A molecule is drawn
   as one circle of its catalog `size`; same-type circles had EQUAL depth
   (`layer base − type·0.01`) and `ZTest LEqual` let the last-drawn win — the
   instance order changes every frame, so the boundary jumped. Fix = **depth
   cones**: `ParticleRenderer` draws every particle with a generated
   8-segment fan (centre z 0 → the circle's edge z 1, rim circumscribing the
   circle) and `CompactParticleUnlit` adds `_ConeDepth`·z (0.4): two
   overlapping circles meet on a fixed boundary between their centres (each
   pixel goes to the circle it is relatively nearer to) — draw-order-free,
   hardware-interpolated depth (no SV_Depth, early-z kept), both display
   modes. Cone + type slot stay below the bonds' +0.5. The fragment clips
   to the circle explicitly (the fan's uv leaves [0, 1] slightly and the
   texture repeats). `depthCones = false` restores the flat quad.
   Plus the Dimer's visual `size` 6.7 → 5.0 (closer to its real outline).
4. **Render cost — to be measured in the Editor** (no headless D3D path):
   per particle 9 vertices / 8 triangles instead of 4 / 2 (the vertex
   shader — one RawParticle + the size/colour lookups + the meta — runs
   ×2.25), fragments −17 % (the circumscribed octagon is 3.31 R² vs the
   quad's 4 R²) plus one clip. Method: the Unity Profiler's GPU module (or
   the Frame Debugger / RenderDoc timing of the particle draw) on the same
   paused world, `depthCones` on vs off (it applies when the render view is
   rebuilt — start the world again after toggling).


## 11. Multiplicity cost — open (2026-10-23)

The emit's multiplicity work was optimized once more (both molecule types
now ride the site refs; site counts in shared): `bond_emit_kernel` medians
water M 130.2 / A 119.4, dimers M 202.2 / A 76.2 µs (from §9.4's 138.9 /
117.7 / 208.6 / 75.9). Three further attempts (once-per-site, an
out-of-line class function, register caps) were slower and reverted. The
full problem statement, every measurement, the ncu counters and the open
directions: `docs/bond_multiplicity_perf_problem.md`.
