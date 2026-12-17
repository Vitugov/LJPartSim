# Step B — Snapshot (owner→render data channel)

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). Staging:
`A → M → B1→B2→B3 → D1 → D…`.

> **STATUS: B1 + B2 + B3 IMPLEMENTED & verified. Step B is complete.**
> B1+B2 committed `590df72`; B3 core flip `53074d0` (+ old-system removal /
> `renderMargin` follow-up). The snapshot is now **consumed** by `UnityBufferFiller`
> (render reads it, not live domains); the old render path is deleted. B3 details:
> `B3_render_flip.md`. Verified: VS2022 Rebuild clean; SimTests A/B golden PASS;
> snapshot path no crash; Unity renders both modes from the snapshot. Next: D1
> (concurrency — sim/render on separate threads).

Single-threaded, behaviour-preserving (the snapshot is inert side-work). Triple
buffer + the two GPU events are wired now (used in D1); in B they are effectively
no-ops on a single stream.

## The channel, in one picture

```
owner (sim) side                           render side (B3)
────────────────                           ───────────────
runPreparation (mol.prep + lj.prep)
  │  consistent, canonical data
  ▼
SnapshotPublisher.buildAndPublish(camera, data, offsets)
  rect = view(camera)+renderMargin
  per layer: memset count → gather<Mode> → prefix → D2H total
  record ready_event → publish()  ──────►  SnapshotBuffer  ──►  RenderController
  ▼                                        (triple buffer)      acquireLatest → fill
runCompletion (verlet + integrate + trailing)                   Unity buffer + _SnapshotMeta
```

## Data contract — `snapshot.h` (`4_Visualization\4_Snapshot`)

Lifted OUT of domain memory (render must never read live domains once concurrent).
Positions are camera-INDEPENDENT (local + rect); the camera transform is applied
only at the render fill (camera-hybrid at render).

```
DomainVisualSnapshot   // per-domain fixed slots, shape ≈ data_set::LjVisualData
  vis_pos_t local_pos[VIS_PER_DOMAIN_LIMIT];   // 4B; atoms copy, molecules quantize
  uint32_t  type_id  [VIS_PER_DOMAIN_LIMIT];   // mode-interpreted (molecule_type_id | lj_type)

SnapshotLayer          // one display layer; owns nothing (POD view over SnapshotBuffer arrays)
  int* count;  int* prefix;  int* total;  DomainVisualSnapshot* domains;   // device

SnapshotMeta           // host-authored scalars; passed BY VALUE to kernels
  int mode, layer_count, viewed_count; RectPod viewed_rect; int total[MAX_LAYERS];
  GlobalPosition set_camera; int render_margin; float z_offset[MAX_LAYERS];

Snapshot               // one buffer entry
  SnapshotMeta meta;  SnapshotLayer layer[MAX_LAYERS];
  cudaEvent_t ready_event;  cudaEvent_t free_event;
```

Locked decisions (rationale in the decisions log):
- **Per-domain fixed slots (not compact)** mirroring `LjVisualData` → the gather
  reuses the per-domain populate shape; the data fill needs **no prefixes** (the
  gather writes each domain's own block); prefixes are a **separate pass**. `count`
  is a **separate contiguous array** (clean scan), not inside the block.
- **Positions quantized (`vis_pos_t` = `lj_pos_t` encoding, 2×int16 = 4B).** Atoms
  are a direct copy (`win_spatial.position` is already `lj_pos_t`); molecules
  quantize `float2 → vis_pos_t`. Halves the frequent gather write + the render
  read. `vis_pos_t` is defined separately with a `static_assert(== lj_pos_t)`.
- **`type_id` kept `uint32`** (mode-interpreted): the 2-byte saving is ~0.1% BW and
  costs kernel/alignment complexity; uint32 pairs cleanly with the 4B position (8B
  aligned) and leaves headroom for future modes.
- **Unified `P` = `VIS_PER_DOMAIN_LIMIT = max(MOL, LJ) = 2048`** — one buffer serves
  either mode (mode is a tag, never both at once).
- **Two render layers** (back/front) carried as `layer[layer_count]` (runtime, from
  `DomainTopology`). B fills front; back yields count 0 (empty, as today).
- **Rect (`RectPod {x0,y0,w,h}`) instead of a `viewed_indices` list.** Mapping is
  arithmetic: `slot = (y-y0)*w + (x-x0)` (bijective in the rectangle). This drops
  **both** the `get_domain_indexes` list (+ its H2D) **and** the `domain_offset`
  array (position derived from slot+rect).
- **Meta = one type, host-authored, passed BY VALUE to kernels** (the launch is the
  implicit H2D) — no device-resident meta mirror. The only device-computed scalar
  is `total` (prefix output): device-primary, feeding `_SnapshotMeta`/args on the
  device, with an independent async D2H mirror into `meta.total` for the API count.
- **Two events per slot:** `ready_event` (gather done → fill may read;
  producer→consumer) and `free_event` (fill done → producer may re-gather;
  consumer→producer). The CPU triple-buffer keeps the write/read slots distinct;
  the events serialize the async GPU read/write of a reused slot across streams.

## Buffer — `snapshot_buffer.h/.cu` (`4_Visualization\4_Snapshot`)

`SnapshotBuffer` = **lock-free triple buffer (SPSC, latest-wins)**, 3 slots, one
atomic (published index + dirty bit). Producer owns `write_idx`, consumer owns
`read_idx`, the third is the published spare; the three indices stay distinct →
the producer never overwrites the consumer's current slot.

- **Owns via `d_array` (RAII)**; `Snapshot`/`SnapshotLayer`/`SnapshotMeta` stay POD
  views (raw `.data()` pointers) so they pass to kernels by value. Slots are
  **pinned host** memory (so `meta.total` is a valid async-D2H target).
- API: `producerSlot()` / `publish()` / `acquireLatest()` / `latestCount()`.
- `BUFFER_SLOTS = 3` from the start (we go triple now; D1 flips single→concurrent
  with no rework). Footprint = `3 × layer_count × viewed_capacity × 16 KB` — set
  `viewedDomainsMaxCount` realistically.

## Build — `4_Visualization\4_Snapshot\Publisher`

`SnapshotPublisher` (host orchestration) + `snapshot_gather_operation.cuh` (the
kernel + mode sources). **NOT in `6_PhysicsEngine`** — the gather is Publisher-local
(the render kernel already lives in `4_Visualization`; reuse of `PopulateVisualData`
is not mandatory).

- **The snapshot is gathered INSIDE the step, between prep and integration** — the
  ONLY point with consistent + complete data (`lj.prep` just produced win_spatial/
  visual, positions canonical; integration then mutates them, and the trailing
  phase is `mol.prep`, not `lj.prep`). Hence the WSM 2-way split below.
- **Gather** (`gatherSnapshotKernel<Source>`): one block per **active** domain →
  read its device offset → `rect`-slot (skip off-rect) → gather its particles into
  `domains[slot]`, write `count[slot]`. `count` pre-zeroed with `cudaMemsetAsync`
  on the gather stream (empty rect cells stay 0). Mode source reads the **ORIGINAL**
  location (atoms: `win_spatial` via `dom_spatial.to_win_spatial`, zero-copy;
  molecules: `domain->molecules`, quantized) and is `vis_pos_t`-native — **not** the
  `float2` `Extractor` (which would lose the atom zero-copy). Launch over all active
  domains with a rect-membership filter (thin waste ring; compact list is a later opt).
- **Prefix** reuses `core::common::kernel_prefabs::PrefixSumKernel` over `count[]` →
  `prefix[]` + `total`.
- **`buildAndPublish(camera, data, domain_offsets)`**: acquire producer slot; rect
  = `GridRect(camera, renderMargin)`; wait `free_event`; per layer memset→gather→
  prefix→D2H total; record `ready_event`; stamp host meta (`mode`, `viewed_rect`,
  `viewed_count`, `set_camera=camera.centerPosition`, `render_margin`, `z_offset`);
  `publish()`. Null-safe (no camera / no publisher → skips; degenerate viewport →
  early return).
- **Rect from the CAMERA, not a pre-computed rect** (the publisher owns the viewed
  selection, per the D-plan; the active rebuild already computes its own rect from
  the camera). The **last-applied** camera (in B = `CameraController::getCurrentCameraInfo()`,
  synchronous rebuild) is used → `set_camera` coherence for free. In D this migrates
  to `MainController`'s tracked set-camera. `renderMargin` is a distinct display
  ring (1 ≤ renderMargin ≤ `invisibleHaloDomainsMargin`); constant `1` for now,
  a `SimSettings` field later.

## WSM 2-way split — the snapshot point

`WorldSimulationManager::update()` → **`runPreparation()` + `runCompletion()`** (the
`update` entry is removed). The gather is sandwiched by the orchestrator between them:

```
runPreparation = mol.prep.1 + lj.prep
   ── [publisher.buildAndPublish] ──
runCompletion  = verlet.build + [lj.int → mol.int]×N + mol.prep.2 + gpu_log.flush + iteration++
```

- **PauseLive (D6) alignment (bonus):** PauseLive keeps `runPreparation` + gather and
  skips `runCompletion` (verlet + integration + trailing all drop together) — a
  clean 2-way cut, no third boundary needed.
- **`WorldSimulationManager` stays pure physics** (front-only): it exposes the two
  phase methods; the gather (Publisher) is inserted by the orchestrator, not by WSM.
- **Orchestrator (B) = `SimulationController::update()`**: `runPreparation` →
  (if publisher+camera wired) `buildAndPublish` → `runCompletion`. Null-safe: with no
  publisher (headless/tests without camera), it is a plain prep→completion step. In
  D1 this role moves to `SimulationEngine` (the method migrates almost as-is).

## Render output (locked for B3, not yet implemented)

- **Single unified Unity particle buffer** (not the legacy molecule+atom pair) — one
  mode per frame; less VRAM, one interop resource, no buffer/material swap.
- **Display mode is snapshot-authoritative**, conveyed to the shader via a C++-written
  `_SnapshotMeta` side buffer (`[mode, count, …]`) written in the same interop pass;
  the shader binds both lookup sets and selects by `mode`. A mode change is a COMMAND
  (its effect lags the publish but never tears). See the decisions log
  "Render output buffer & display-mode".

## Wiring (files touched)

- New: `snapshot.h`, `snapshot_buffer.{h,cu}`, `snapshot_publisher.{h,cu}`,
  `snapshot_gather_operation.cuh`. `vis_pos_t` (`base_types_declaration.h`),
  `VIS_PER_DOMAIN_LIMIT` (`base_types_alliases.h`).
- `world_simulation_manager.{h,cu}` — `update` split into `runPreparation`/`runCompletion`.
- `simulation_controller.{h,cu}` — holds `SnapshotPublisher*` + `CameraController*`;
  `update()` orchestrates prep→gather→completion; `setDisplayMode` forwards to the publisher.
- `simulation_initializer.{h,cu}` — creates the shared `SnapshotBuffer` + `SnapshotPublisher`,
  wires them into `SimulationController`; frees them in `shutdown()`.
- `Sim.cu` — `setDisplayMode` also forwards to the publisher.
- `Sim.vcxproj` + `.filters` — new files under `4_Visualization\4_Snapshot` (+ `\Publisher`).

## Remaining in B / follow-ups

- **B3** — flip render to read the snapshot: `RenderController` (`acquireLatest` →
  wait `ready_event` → fill the single Unity buffer + `_SnapshotMeta`, camera-hybrid
  transform, record `free_event`) + the paired ParticleCraft change (one buffer/
  material, both lookups bound, shader reads `mode`). Then `PopulateVisualData` /
  `lj_data.visual` can be dropped (the gather already reads the original).
- **Snapshot content validation** (snapshot vs live) — a comparison harness or live
  ParticleCraft check (SimTests only proved no-crash).
- **`renderMargin` as a `SimSettings` field** (currently constant 1).
- **Count path timing** (1-frame-late) is a D1 concern; `latestCount` is approximate now.
