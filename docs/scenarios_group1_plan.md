# Scenarios Program — Group 1 Implementation Plan

Status: PLAN (approved design discussions 2026-07-03, this doc is the bootstrap for
implementation tasks). Owner decisions are marked **[OWNER]**.

---

## 1. Program context (all three groups, for orientation)

Goal: ship ParticleCraft as a set of **launch scenarios** — pre-built worlds that are
either cinematic (record with OBS) or interactive (give friends a Windows .exe build).
Scenarios showcase: 1M particles on screen, honest zoom from atoms to continuum
("zoom without cheating" is a property of EVERY scenario, not a scenario itself
**[OWNER]**), infinite persistent world, rigid multi-site molecules.

Three groups by required engine features:

| Group | Engine features | Scenario families |
|-------|----------------|-------------------|
| **1 (this doc)** | scene forge, boundary bands (sink/source), site limit 8→16 | diffusion, explosions, Karman street, impacts, Brownian, molecule zoo, windmill/bearing, sieve, gravity classics |
| 2 | velocity coloring, thermo brush + force hand, runtime gravity (vector), pair-interaction matrix, multi-biome worldgen — kinematic solids DROPPED 2026-07-04 (ballistic/spawn-with-velocity instead) | phase transitions, convection, immiscibles, self-assembly, piston/shock (ballistic), LC field, endless world, sandbox |
| 3 | molecule editor UI, self-gravity solver, reactions, game layers | Invent-a-Molecule, star system birth, combustion, Factory/Lock games |

Cut from program **[OWNER]**: rocket/raft control, Tetris/pinball/Angry Birds,
BZ oscillating reaction, multiplayer canvas.

### Standing decisions [OWNER]

- **Camera is always free**; a scenario only sets the initial position/zoom.
- **Interactivity is first-class**: scenarios expose live parameters and player tools
  where it makes sense.
- **Scenario replaces the fill strategy in the New Simulation UI.** Bare strategies
  (UniformFill/FlowFill/Empty) disappear from the UI and become engine internals /
  scenario building blocks.
- Scenario = **C# class + JSON params** (hybrid): class declares world creation,
  camera, live params (auto-generated UI panel), enabled tools, optional Tick().
- **Two-layer scene layout**: finite scenes are authored offline into **world
  templates** (standard save folders); infinite backgrounds stay Sim-side worldgen
  strategies (group 2).
- Templates are authored by a **headless C++ CLI ("forge")** — no human, no Unity in
  the loop. Iteration loop: edit scene JSON → run forge → inspect PNG preview + stats.
- Forge **settle run** is OK; `settle` is a per-scene JSON flag (off where identical
  initial conditions matter, e.g. the molecule zoo).
- **Boundary bands** (sink/source) are world-space rects INSIDE the constant-active
  zone. The paging boundary, frozen skin and rule 7b are untouched by design.
- **Removal inside the frozen skin becomes allowed** in the library (needed so sinks
  stay correct when the camera parks the paging boundary across a band). **Spawn in
  the skin stays forbidden** (not needed).
- Video capture = OBS from screen; ParticleCraft is NOT a video-production app.
- Target = Windows x64 .exe (CUDA; no WebGL/mobile).

---

## 2. Verified engine facts this plan builds on (checked 2026-07-03)

- **Spawn path**: `DomainContentEditor::spawnMolecules` stages requests via
  `SpawnBufferStorage` (`Sim/spawn_buffer.h`), **capacity 100 000 molecules per call**
  (loop for larger scenes). Sync H2D + one kernel. **No overlap check** — insertion is
  blind. Per-domain `MOLECULES_LIMIT` cap enforced by atomicAdd+rollback: overflowing
  molecules are **silently dropped** (enqueue contract reports OK) → forge must verify
  post-spawn counts itself.
- Spawn into an **inactive domain** fails CPU-side with status 1 (`out_of_bounds`) →
  forge must activate the scene bbox first.
- **Remove path**: `remove_molecules_kernel.cuh` — per-domain mark + swap-with-last
  compaction; the skin guard is a single predicate (`!fs::is_frozen_position`, line
  ~75); spawn guard in `spawn_molecules_kernel.cuh` (~line 39). Removal-in-skin change
  is those few lines + `sim_api.h` doc update.
- **Cleaning stage** (`molecules_cleaning_operation.cuh`) zeroes leave_flags +
  accelerations per domain — the natural pipeline slot for a sink predicate is right
  next to it (mark like remove_molecules does, reuse compaction).
- **No chunk-occupancy index exists**; an insertion check must iterate molecules of the
  candidate's chunk (+neighbors). Chunk-sorted order from the previous frame is valid
  and sufficient for a source band (positions move ≪ chunk per frame).
- **Headless active-set control**: `igw::InfiniteGpuWorld::request_target(rect)` +
  `set_constant_active(rect)` + `poll_and_apply()` loop — no camera/Unity needed
  (see `SimTests.exe constactive`). Capacity `ACTIVE_DOMAINS_MAX_COUNT = 8192` domains
  → max scene bbox ≈ 90×90 domains ≈ **6750×6750 Å** (far more than any Group-1 scene).
- **Save folder** = `substances.json` + `settings.json` + `world_N/r_X_Y.spp` (LZ4).
  `SimAPI_Save/Load` are fully headless; save is async → poll `SimAPI_SaveInProgress()`
  before exit. Load is self-contained (reads its own substances).
  **Template rule: settings.json inside a template must use the Empty strategy** so
  domains outside the authored area are generated empty when the user flies away.
- **Velocity cap**: 61 Å per 1000 integrations (per time unit; TIME_STEP=0.001 →
  ~0.061 Å/step). Sink band of one domain (75 Å) cannot be tunneled.
- **Site limit**: `PER_MOLECULE_LIMIT = 8` (`lj_config.h:11`). Raising it touches:
  `substance_catalog.cpp` validation (~101), lookup dims
  (`molecule_lj_positions_lookup.h`, `molecule_lj_types_lookup.h` Pack4 rows),
  histogram/scatter ops, `loop_bound_check.cuh`. Sites are read on demand from
  **shared-memory lookup tables sized [TYPES_LIMIT × PER_MOLECULE_LIMIT]** → raising
  the limit inflates the fused kernel's dynamic shared memory: re-check the 34 KB
  shmem gate, blocks/SM (currently 3) and ptxas spills after the raise.
- **Molecule radius bound**: `RADIUS_LIMIT = 12.5 Å` (`molecules_config.h:60`, chunk /
  frozen-skin geometry) → diameter < 25 Å confirmed as the hard constraint.
- **Verlet partners**: real limit is `PARTNERS_LIMIT = 132` per site (chained
  6-per-uint64 packs), not 64. Dense many-site molecules are safer than feared, but
  wheel scenes still need the overflow tic-tac check.
- **Fill math to reuse**: `uniform_domain_particle_filler.cu` — host
  `calculateFillParameters()` (hex spacing from `packing::molecule_spacing() ×
  densityFactor`) + device hex-lattice kernel; velocities = uniform speed × random
  direction (engine convention; keep it for consistency).
- **MoI is a JSON scalar**, not derived from geometry → forge authoring must compute
  Σmᵢrᵢ² for custom molecules (see A1 stats/validation).

---

## 3. Phase A — Sim engine work

### A1. Scene forge (`SimTests.exe scenegen <spec.json> <out_dir>`)

New mode in SimTests (links everything already). Steps:

1. **Scene spec JSON** (`*.scene.json`), schema:
   ```jsonc
   {
     "substances": "path/to/substances.json",   // per-scenario catalog
     "physics":  { "gravity": 0.0 },
     "bbox":     { "x": 0, "y": 0, "w": 1500, "h": 1500 },  // Å, snapped to domains
     "settle":   { "steps": 2000, "afterVelocities": "keep|zero|rescale:<f>" },
     "seed":     12345,
     "layout": [
       { "kind": "rect",   "type": "Water", "density": 0.8, "temperature": 1.0,
         "velocity": [0,0], "x":..., "y":..., "w":..., "h":... },
       { "kind": "circle", "type": "Benzene", ... , "cx":..., "cy":..., "r":... },
       { "kind": "ring",   ... },
       { "kind": "mask",   "cell": 5.0, "map": { "#": "Solid", "~": "Water" },
         "rows": ["####  ####", "#  ~~~   #", ...] },
       { "kind": "single", "type": "Wheel16", "x":..., "y":..,
         "velocity": [..,..], "orientation": 0.0, "angularVelocity": 0.0 }
     ]
   }
   ```
2. **Pipeline**: parse → load substances (NOTE 2026-07-04: F10 replaces
   `SimAPI_LoadSubstances(path)` with `SimAPI_SetSubstances(json)` + schema v2,
   see `f10_substances_api_plan.md` §2.1 — prefer landing F10 step 1 before
   mass-producing templates, else regenerate them after) → init Empty world (settings.json
   with Empty strategy, given gravity) → `set_constant_active(bbox + 1-domain margin)`
   → drive `poll_and_apply()` until stable → spawn layout via `DomainContentEditor`
   in ≤100k batches (host-side hex-lattice generator ported from
   `calculateFillParameters`; per-region velocity = bulk + thermal jitter, engine
   convention) → optional settle (N updates) → optional velocity post-op → 
   `SimAPI_Save(out_dir)` → wait `SaveInProgress` → **artifacts**.
3. **Artifacts (closes the no-human loop)**:
   - `preview.png` — CPU rasterization of D2H positions, color per type (readable by
     Claude for iteration);
   - `report.txt` — per-region requested vs actually-spawned molecule counts (catches
     silent MOLECULES_LIMIT drops), per-type totals, kinetic energy before/after
     settle, log-warning scan (CAP_OVERFLOW_LEAVE_LIST=77 must be absent).
4. **Determinism**: single seed drives jitter/velocity hashes → same spec = same
   template (regression-friendly).
5. **Substance authoring aid**: a `checksubstances` sub-step validating custom
   catalogs: site count ≤ limit, site radius ≤ 12.5 Å, and printing computed MoI
   (Σmᵢrᵢ²) to paste into JSON.

Register new files in SimTests project (.vcxproj + .filters).

### A2. Boundary bands (sink/source) + removal-in-skin

1. **Removal-in-skin** (separate commit, ships first): drop the
   `!fs::is_frozen_position` predicate in `remove_molecules_kernel.cuh`; spawn guard
   stays; update `sim_api.h` docs. Run the standard smoke set — this touches 7b
   semantics, so verify constactive + saveload smokes specifically.
2. **Config & API**:
   ```c
   struct BoundaryBand { float x1,y1,x2,y2; int mode; /*0 sink,1 source*/
                         int typeId; float targetDensity; float vx,vy;
                         float temperature; int refillPeriod; };
   SimAPI_SetBoundaryBands(const BoundaryBand*, int count);   // replaces set
   SimAPI_UpdateBoundaryBand(int index, const BoundaryBand*); // runtime knob (wind slider)
   ```
   Lives next to `DomainContentEditor` (`domains_management::content`); bands buffer
   on device; igw stays content-opaque.
3. **Sink kernel**: mark molecules whose *center* (canonical position — transfer
   invariant) is inside any sink rect → reuse remove-style compaction. Runs every
   molecules-prep, adjacent to Cleaning. Sink band width = 1 domain (75 Å) —
   untunnelable given the velocity cap.
4. **Source kernel**: every `refillPeriod` prep phases, per band: iterate hex-lattice
   candidate sites (seeded jitter), occupancy test against previous-frame chunk-sorted
   molecules of the candidate chunk + 8 neighbors (reject if any center closer than
   spacing·k), insert with bulk velocity + thermal jitter. Runs BEFORE chunk-sort so
   inserted molecules are sorted the same frame. Natural grand-canonical behavior:
   band drains under flow → refills; back-pressure blocks insertion.
5. **Counters**: per-band atomic in/out counters, host-visible via the existing
   count_event pattern → HUD flow display.
6. **Constraint**: bands must sit inside the constant-active zone with ≥1 domain
   margin from its edge — validated at `SetBoundaryBands` (error via error_sink).

### A3. Site limit raise 8 → 16 — SUPERSEDED (2026-07-04)

Absorbed by F10 step 0 (`f10_substances_api_plan.md`) in a modified form:
`PER_MOLECULE_LIMIT` 8→16 traded against `molecules::TYPES_LIMIT` 128→64
(byte-neutral in shared memory), same verification gates. Kept below for
reference only.

1. Bump `PER_MOLECULE_LIMIT` to 16; raise `substance_catalog.cpp` validation; add a
   site-radius ≤ `RADIUS_LIMIT` assert there (currently unchecked).
2. Lookup dims auto-follow; **Rebuild** (header constant!) and verify:
   - fused-kernel dynamic shared memory vs 34 KB gate (lookups are
     [128 types × 16 sites] in shared now);
   - ptxas `-warn-spills` output: 0 spills, register count, blocks/SM (was 40 reg /
     3 blocks);
   - Nsight Duration on Water+Benzene reference scene — no regression (rule:
     kernel perf via ncu only).
3. Verlet overflow check on the densest wheel scene (tic-tac invariant + log scan);
   PARTNERS_LIMIT=132 headroom expected to hold.
4. If shmem/occupancy regresses: fallback options (in order) — 12 sites; or split
   TYPES_LIMIT for shared staging (do NOT redesign silently — report to owner).

**Phase A verification**: full smoke set (`shmem | saveload | playpause |
constactive | genhook | rebuildproto | memcheck 6 300`) + compute-sanitizer over
`memcheck 6 500` + self-variance bit-exactness on a no-bands, 8-site scene (A2/A3
must not disturb existing physics paths).

---

## 4. Phase B — ParticleCraft scenario framework

### B1. ScenarioBase + registry + menu

```csharp
abstract class ScenarioBase {
    abstract string Id, Title, Description;
    abstract WorldSource CreateWorld();          // TemplateDir | SimSettings(worldgen)
    abstract CameraPose StartCamera();
    virtual  LiveParam[] LiveParams();           // → auto UI panel
    virtual  ToolMask   Tools();                 // drawer subset per scenario
    virtual  BoundaryBandSpec[] Bands();         // applied after world create/load
    virtual  void Tick(float dt) {}              // scripted events (rarely needed in G1)
}
```
- Registry (static list) → **scenario picker replaces the strategy dropdown** in the
  New Simulation form; bare strategies removed from UI **[OWNER]**. Keep an
  "Advanced/Custom" entry exposing the old form during development (behind a flag).
- `LiveParam` kinds: `InitParam` (changing it recreates the world — e.g. density) vs
  `RuntimeParam` (wired to an API call — e.g. wind speed → `SimAPI_UpdateBoundaryBand`).
  Panel UI generated from declarations (reuse UITheme/UIKit).

### B2. Template shipping & loading

- Templates live in `StreamingAssets/Scenarios/<id>/` (a save folder). Scenario start
  = existing Load flow pointed at that dir. **Templates are read-only**: verify the
  Load path never writes into the source dir; quicksaves keep going to
  `persistentDataPath/saves/<slot>` (a running scenario world saves/loads like any
  world — free feature).
- Interop additions: import `BoundaryBand` struct + 2 API functions into the C#
  bindings (SharedDefs codegen path, same as SpawnStructures).

### B3. Toolbox pass

- Wrap MoleculeDrawer as the first tool behind `ToolMask`; scenario enables a subset
  (e.g. zoo: none; sandbox-ish scenes: spawn+delete). No new tools in Group 1 —
  thermo/wind brushes arrive with Group 2; the mask API just leaves room for them.

### B4. HUD niceties (cheap, high demo value)

- Particles-on-screen counter + measured integrations/s (already available via
  `SimAPI_GetSimulationSpeed`) surfaced in HUD; per-band flow counters where bands
  exist.

**Phase B verification**: Editor run of one template scenario end-to-end (pick →
load → play → params → tools → quicksave/quickload back into the scenario).

---

## 5. Phase C — Scenarios

**Per-scenario delivery cycle [OWNER — mandatory]**: implement → verify → only then
next scenario. Verification protocol for EVERY scenario:

1. **Forge check**: preview.png visually correct; report.txt — requested==spawned,
   no warnings.
2. **Headless soak**: load template in SimTests, run ≥1 min wall-clock (owner rule for
   stress tests), assert: no CAP_OVERFLOW (77), molecule count within expected band
   (exact for closed scenes; flux-stable for banded scenes), clean log.
3. **Editor run**: visuals, live params, tools, free camera, save/load mid-scenario.
4. **Demo check**: 30-second OBS capture is actually interesting (subjective, owner).
5. Scene spec committed; headless soak added to the regression list (growing
   `scenes/regression_list.txt` consumed by a `scenegen-regress` smoke).

Milestone order (dependencies in brackets):

**M1 — pipeline proof [A1, B1, B2]**
- **C1. Diffusion of two colors.** Two rects R|B (e.g. Methane vs Water tinted types),
  settle per-half, free camera. Live: temperature (init). The E2E validator for
  forge+framework. Risk: none.

**M2 — flow family [A2]**
- **C2. Vacuum explosion.** Dense disk in empty bbox + sink ring at bbox edge —
  debris exits cleanly. Live: blob density, initial temperature (init). Safe range:
  post-settle rescale so peak speeds ≤ ~40 Å/u (cap 61).
- **C3. Karman street / gas galaxy (flagship).** Source band left (type, density,
  vx=wind), sinks right/top/bottom, 1–3 Solid cylinders (mask or circles of Solid).
  Live: wind speed (**runtime**, band update), density (init). Tools: none or drawer
  (add obstacles!). Risks: stagnation-point density spikes → soak watches 77;
  start density ≤0.5 of substance max. Full glory arrives with G2 velocity coloring —
  ship now on type colors, revisit later.

**M3 — shape family [A3]**
- **C6. Brownian dust grain.** Custom heavy multi-site "grain" (unique type) in small
  solvent; Unity traces its snapshot position (unique-type scan in buffer — client
  only) as a fading trail. Live: solvent temperature (init). No sim changes.
- **C7. Molecule zoo / different liquids.** Substances suite: 1,2,3-site, triangle,
  square, hexagon (+16-site star). Template = vertical stripes separated by Solid
  walls, identical density/temperature, **settle OFF** [OWNER-relevant: identical
  initial conditions]. Live: temperature (init). Camera starts wide, invites zoom.
- **C8. Windmill / molecular bearing.** Wheel = 12–16-site ring molecule (diameter
  ~20 Å) pinned? No — free wheel between Solid guides; bearing = ring + inner disk
  spawned concentric (`single` layout entries with orientation). Gas flow (bands,
  from A2) drives rotation honestly. Live: wind speed (runtime). Risks: verlet
  density near ring — verify per A3.4.
- **C9. Shape filter / sieve.** Solid wall with slit(s) sized between species;
  source band pushes mixed flow; sinks beyond. Two variants: size filter and
  orientation gate (long 4–6-site rod vs slit). Live: wind, slit width (init —
  regenerate). The "aha" scenario for rigid-body geometry.

**M4 — gravity classics [nothing new; g is per-world already]**
- **C4. Crystal impact.** Solid-block projectile (`rect` with velocity) into a large
  settled crystal. Live: impact speed (init; range 10–40 Å/u), projectile mass/type.
  Risk: compression overflow — soak is the gate; reduce crystal density if 77 fires.
- **C5. Mega-collision of two drops.** Two settled liquid disks, opposing
  velocities, sinks at bbox edges. Live: closing speed (init).
- **C10. Dam break.** g>0 world; Solid basin (mask), water column released by…
  (no kinematic gate in G1) → author the column already unsupported at t=0 (settle
  with a temporary Solid wall, then forge removes it via removeMolecules before
  save — "pre-cut" trick, no engine change).
- **C11. Hourglass.** Solid mask funnel + granular species; optional top-source /
  bottom-sink for the eternal loop. Live: none / grain size preset.
- **C12. Labyrinth / turbulent city.** Big ASCII-mask showcase + source/sink wind;
  camera flythrough is the demo. Also doubles as forge stress test.
- **C13. Drop coalescence (zero-g).** Two tangent settled drops merging; macro
  surface-tension demo; simplest "satisfying" clip.

(Numbering = identity, milestones = order; C4/C5 may run before M3 if A3 lags.)

---

## 6. Phase D — Final verification & packaging

1. Full smoke set + `scenegen-regress` over all committed scenes + sanitizer on the
   heaviest scene (C12 or C3).
2. Perf sanity: flagship scenes hold interactive rates at 1M-particle views (measure
   end-to-end wall-clock, not ncu).
3. Windows build checklist: Release x64 .exe, templates present in StreamingAssets,
   Sim.dll copy step, run all scenarios once from the built .exe (not Editor).
4. OBS capture pass: one 30–60 s clip per cinematic scenario; owner reviews.

---

## 7. Risks & safe ranges (consolidated)

| Risk | Guard |
|------|-------|
| Silent spawn drops at `MOLECULES_LIMIT` | forge report: requested vs spawned per region |
| Verlet/leave-list overflow in impacts/stagnation (code 77) | headless soak per scenario; density & speed ranges per scene |
| Velocity cap 61 Å/u | impact/wind params capped at ~2/3 of limit in scenario UI |
| Shmem/occupancy regression from 16-site lookups | A3.2 gate: shmem bytes, spills, blocks/SM, ncu Duration |
| Template + Empty-strategy mismatch | forge writes settings.json with Empty strategy always |
| Async save races in forge | poll `SimAPI_SaveInProgress` before exit |
| Removal-in-skin semantic change | dedicated smoke pass on constactive/saveload before anything builds on it |
| Read-only StreamingAssets templates | B2 check: Load never writes to source dir |

---

## 8. Task cutting (owner works in separate tasks)

Suggested task granularity, in order:

1. **T-A1** Forge CLI + PNG/report + checksubstances.
2. **T-B1B2** Scenario framework + picker UI + template loading (+ C# band bindings,
   stubbed until T-A2).
3. **T-C1** Diffusion (E2E proof).            ← after 1+2
4. **T-A2** Removal-in-skin + boundary bands + counters.
5. **T-C2, T-C3** Vacuum explosion; Karman flagship.
6. **T-A3** Site limit 16 + validation asserts.
7. **T-C6…T-C9** Shape family (one task each; zoo substances authored in T-C7).
8. **T-C4, T-C5, T-C10…T-C13** Gravity/impact classics (can interleave earlier if
   A3 blocks).
9. **T-D** Packaging + regression consolidation.

Each T-C task ends with the 5-step verification cycle from §5 — no batching of
scenarios without it.
