# Group 2 Engine Features — Implementation Plan (F6, F4, F5)

Status: PLAN (approved planning session 2026-07-04; owner decisions resolved in
session are marked **[OWNER]**). Input requirements:
`docs/scenarios_group2_engine_requirements.md` (F7 dropped — tombstone there).
Implementation order: **F6 → F4 → F5**.

Shared conventions: "update" = one `WorldSimulationManager::update()` cycle
(`run_preparation` + `run_completion`); every feature is exactly free when unused
(dormant paths bit-exact, standard smoke set + self-variance stay green); all
runtime controls ride the owner inbox, applied latency ≤ 1 update; kernel perf is
measured with Nsight Compute Duration only.

---

## 0. Verified engine facts this plan builds on (checked 2026-07-04)

- **Update pipeline**: `run_preparation` = mol.prep(1) → lj.prep; owner gathers the
  snapshot; `run_completion` = verlet.build → [lj.integration → mol.integration] ×
  NARROW_PHASE_ITERATIONS → mol.prep(2). Velocities live on the half step
  v(t−dt/2); the kick (`velocity += acc·dt`) is in `LeapfrogIntegrationOperation`.
  Molecules prep runs TWICE per update (leading + trailing).
- **Acceleration flow per narrow iteration**: LJInteraction atomically accumulates
  into `Domain.molecules.acceleration_x/y`; `LeapfrogIntegrationOperation` reads,
  `clamp_acceleration`s, adds gravity, kicks, drifts, then zeroes the accumulators
  for ALL molecules (incl. frozen).
- **Gravity today**: single float in `PhysicsConstantsLookup`
  (`data_set/structures/physics_constants_lookup.h`), built by
  `PhysicsConstantsBuilder` from settings, device copy lives in
  `LookupTables.physics_constants` (`DeviceSpan`), loaded to shared per block;
  `acc.y += get_gravity()` in the kick. Persisted as `"gravity"` in settings.json
  (`settings_catalog.cpp`).
- **Interop particle**: `RawParticle` = 12 B `{float x, y; uint32 packed}`;
  today packed = type_id (bits 0–15) | layer flag (bit 16,
  `unity_buffer_filler.cu`). Snapshot per-particle payload: `vis_pos_t` (2×int16,
  no spare bits) + `type_id` (uint32, upper 16 bits free).
- **Snapshot gather** (`snapshot_gather_operation.cuh`): stride loop per domain
  block; MoleculesSource reads `Domain.molecules` directly (SoA, coalesced);
  AtomsSource reads via `dom_spatial.to_win_spatial`. Site→molecule reverse map
  exists: `dom_spatial.to_molecule` (`mol_scatter_ref` = mol_ref{domain_dir,
  mol_idx} + lj_rank + mol_type) — the fused LJ kernel already resolves it through
  a shared 9-entry neighbor-domain pointer table.
- **Frozen skin**: predicate family in `physics/helpers/frozen_skin.cuh`;
  integrator skips kick/drift for skin molecules but they stay LJ force sources.
- **Inbox** (`orchestration/controllers/command_inbox.h`): latest-wins registers
  (camera, display mode, run state, speed limit) + FIFO `Command` variant events;
  owner drains per tick. New tool states follow this split.
- **Worldgen temperature convention**: `temperatureFactor` IS the per-molecule
  speed magnitude (uniform |v|, random direction) — a SPEED unit, not an energy.
- **Thermostat placement fact (closed [VERIFY])**: rescaling stored half-step
  velocities in the prep window has no interaction with the kick — a(t) is a pure
  function of positions. Snapshot gather runs after the prep window, so rescaled
  velocities are visible to F4 coloring the same frame.
- **Bit-layout headroom (closed [VERIFY])**: 16 free bits in snapshot `type_id`,
  15 free bits in `RawParticle.packed` → the speed channel fits with ZERO stride
  growth on either side.

---

## 1. F6 — Runtime gravity vector

### 1.1 Data & kernel

1. `PhysicsConstantsLookup`: `float gravity` → `float2 gravity` (gx, gy);
   `get_gravity()` returns float2; `load_from` copies both. Builder takes
   (gx, gy) from settings (gy = legacy scalar).
2. `LeapfrogIntegrationOperation` kick site:
   ```cpp
   const float2 g = sh_physics_constants->get_gravity();
   if (g.x != 0.0f) acc.x += g.x;   // guarded: bit-exact with today when gx == 0
   acc.y += g.y;                    // unconditional, exactly like today
   ```
   The guard on the NEW x-term keeps the dormant path bit-identical (including
   the −0.0 sign-bit edge of `x += 0.0f`); the y-term stays unconditional so
   gy == old g reproduces today's arithmetic exactly (F6-R3).

### 1.2 Runtime channel (encapsulated) **[OWNER]**

Host-side channel class next to the lookup (same header,
`data_set/structures/physics_constants_lookup.h`, host-only section):

```cpp
// Host-side writer for the device PhysicsConstantsLookup. Owns a pinned staging
// slot; set() enqueues the H2D on the given (sim) stream — ordered after the
// in-flight update, applied from the next one.
class PhysicsConstantsChannel {
public:
    PhysicsConstantsChannel(core::common::DeviceSpan<PhysicsConstantsLookup> span);
    void set_gravity(float2 g, cudaStream_t stream);  // pinned staging + cudaMemcpyAsync
    float2 current() const;                            // host mirror (for save)
};
```

Initializer creates it alongside the lookup upload; the owner
(MainController/SimulationController) holds it. This channel class is the
template for every later "host writes a small device constant" need.

### 1.3 API & inbox

- `API_EXPORT int SimAPI_SetGravity(float gx, float gy);` — validation: finite,
  |g| within the documented magnitude range (same bound as today's scalar).
- Inbox: new latest-wins register `post_gravity(float2)` / `take_gravity` (a
  slider drag posts many; only the last matters). Owner drains before the tick →
  `channel.set_gravity(g, sim_stream)`; applied next update.

### 1.4 Persistence (F6-R2)

- `SimPhysicsSettings` (sdef) gains `FIELD(float, gravityX)` — additive interop
  change, regenerate ParticleCraft bindings (pairs naturally with the F4 commit
  pair; until the Unity side is regenerated the extra trailing field is
  ABI-compatible for the existing calls only if appended LAST — append it last).
- settings.json: keep `"gravity"` = gy (old saves load unchanged, gx defaults 0);
  add optional `"gravityX"` (read via `value("gravityX", 0.0f)`).
- Save path: the settings catalog must serialize the CURRENT owner-applied
  gravity, not the init-time value — owner pushes applied (gx, gy) into the
  catalog state on change (same place run-state-affecting settings live).

### 1.5 Verification

- Rebuild (header constant struct changed) + full smoke set.
- Self-variance bit-exact vs baseline with gx = 0, gy = old value.
- Manual: tilt demo (gx ≠ 0) — bulk drift direction flips with sign; shake test
  (alternating gx) visibly sloshes a liquid.

---

## 2. F4 — Velocity coloring

### 2.1 Bit layout (interop contract) **[OWNER]**

`RawParticle.packed` (uint32), BOTH display modes:

| bits  | content |
|-------|---------|
| 0–14  | type id (mode-interpreted: molecule type / lj type) |
| 15    | layer flag (front = 1) — **moves from bit 16** |
| 16–31 | speed, uint16: 0 = 0, 65535 = VELOCITY_LIMIT (normalized; NO v_max in meta) |

`static_assert`s: `molecules::TYPES_LIMIT <= 0x7FFF` and the lj-type bound
likewise. Snapshot `type_id` word carries the same layout minus the layer flag
(speed packed at gather, layer OR-ed at fill as today). Shader decode:
`type = packed & 0x7FFF; layer = (packed >> 15) & 1; speed01 = (packed >> 16) / 65535.0`.
The client (v_min, v_max) gradient window is a shader-side remap over `speed01`
— the engine ships raw normalized speed and no constants cross the boundary.

### 2.2 Quantization helper (one definition, both sources)

`visual/speed_encoding.cuh` (header-only):

```cpp
__device__ __forceinline__ uint32_t encode_speed16(float2 v) {
    float s = sqrtf(v.x * v.x + v.y * v.y) * (1.0f / physics::VELOCITY_LIMIT);
    if (!(s >= 0.0f)) s = 0.0f;          // NaN guard (F4-R3)
    s = fminf(s, 1.0f);                   // overflow clamp
    return static_cast<uint32_t>(s * 65535.0f + 0.5f) << 16;
}
```

### 2.3 Gather changes (`snapshot_gather_operation.cuh`)

- **MoleculesSource**: add `velocity[i]` read (SoA float2 — fully coalesced, +8 B
  per particle, the only cost) → `type_id(i)` returns
  `type | encode_speed16(vel)`. No new writes: speed rides the existing word.
- **AtomsSource** (atoms share their molecule's COM speed, F4-R1): resolve via the
  existing reverse map, same pattern as the fused kernel:
  - kernel gains `DomainAccessor` + `DomainNeighbors*` parameters (owner has
    both); per block, thread 0..8 fills a shared 9-entry neighbor-domain pointer
    table (exactly `sh_domains` in `lj_interaction_operation.cuh:128`);
  - per site: `dom_spatial.to_molecule[i]` (coalesced 4 B) → `mol_ref{dir, idx}`
    → `sh_domains[dir]->molecules.velocity[idx]` (one dependent gather-class
    load, same locality class as the existing `win_spatial` reads).
  - Fallback if the ncu gate fails (not expected): per-molecule speed pre-pass +
    single indirection per site — decided by measurement, not implemented
    speculatively.
- Gather is read-only on sim state → physics bit-exactness is structural.

### 2.4 Fill changes (`unity_buffer_filler.cu` / `unity_buffer_fill_operation.cuh`)

`BACK_LAYER_FLAG/FRONT_LAYER_FLAG` → bit 15. Nothing else: `packed =
type_word | layer_flag` already carries speed in the high half. `SnapshotMeta` /
`SnapshotMetaGpu` untouched.

### 2.5 ParticleCraft side (coordinated commit pair, F4-R4)

- Shader: layer bit 16 → 15; speed decode; velocity color mode = gradient LUT
  (blue→green→yellow→red) over `speed01` remapped by client (v_min, v_max)
  visual settings.
- UI: third display-mode toggle (Molecules / Atoms / Velocity). **Engine keeps
  TWO modes** — Velocity is a client coloring mode over either geometry
  (`DisplayModeId` unchanged, no Sim API change) **[OWNER]**.
- Old shader + new DLL are incompatible (layer bit moved): flag-day pair, both
  repos commit together, Sim.dll post-build copy carries it over.

### 2.6 Verification

- ncu Duration on both gather kernels before/after: budget ≤ +5% (F4-R5).
- Full smoke set; self-variance bit-exact (no physics writes).
- Visual: velocity mode on a Karman-street scene; NaN/overflow scene clamp check.

---

## 3. F5 — Runtime region tools (thermostat zones, thermo brush, force hand) + temperature monitoring

### 3.0 Resolved decisions **[OWNER, 2026-07-04]**

- Zones are **domain-granular stamps**: Add stamps every domain the world-space
  rect INTERSECTS; later Add overwrites overlapping stamps; zones live until
  cleared. No zone-list entity engine-side.
- Brush and hand are **single channels** (one of each per simulation), radius
  ≤ 75 Å (domain size) → tool bbox touches ≤ 3×3 = 9 domains; each tool acts in
  its OWN small kernel over those domains — global kernels stay untouched.
- κ (coupling) stays a per-call parameter (fraction of the gap to target closed
  per update, κ ∈ (0, 1]).
- **R2**: rotational KE is included in the temperature proxy AND rescaled
  (ω scales with the same λ).
- **R13**: hand profile = soft bump `b(r) = 4·(r/R)·(1 − r/R)` (zero at center
  and rim); push/pull = sign of strength S. WCA "stick" parked in backlog.
- **R14**: force vs acceleration — compile-time switch, default FORCE
  (`a += F/m`); final call after the feel prototype.
- Temperature monitoring is a first-class flag: when enabled, the per-domain
  measure pass runs over ALL active domains every update; thermostats build on
  the same field. Readback API `SimAPI_GetDomainTemperatures` ships now.

### 3.1 Temperature scale (one product-wide convention)

Worldgen `temperatureFactor` is a SPEED. Definition used everywhere:

- Per-domain kinetic proxy: `T_kin = 2·KE_mean / m_mean`, where KE_mean = mean
  per-molecule kinetic energy INCLUDING rotation
  (Σ(½m|v|² + ½Iω²)/N over non-skin molecules), m_mean = Σm/N.
  A fresh worldgen fill at factor tF measures T_kin = tF² (ω = 0 at spawn).
- API temperatures (zone/brush targets, readback values) are in
  **temperatureFactor units**: target_kin = target², readback = √T_kin.
- Berendsen per domain: `λ = sqrt(1 + κ·(target_kin/T_kin − 1))`, guards:
  N == 0 or T_kin ≤ EPS → λ = 1 (no-op, never NaN); λ clamped to a sane band
  (e.g. [0.5, 2.0] per update) as belt-and-suspenders against tiny-N spikes.
- Apply (thermal component only, F5-R4): `v' = v̄ + λ·(v − v̄)` with
  v̄ = Σm·v/Σm (per domain); `ω' = λ·ω` (no bulk rotation concept). Thermal part
  needs NO second pass: Σm|v−v̄|² = Σm|v|² − |Σmv|²/Σm.
- Post-apply: existing VELOCITY_LIMIT / ANGULAR_VELOCITY_LIMIT clamps (F5-R6).

### 3.2 State model & data flow

Host (owner side, new `orchestration/controllers/tools_controller.h`):

- `std::map<DomainCoord, ZoneStamp{float target_kin; float coupling;}>` — the
  stamp map. Mutations: Add (stamp intersected domains), ClearAll, ClearInRect.
- Brush state `{bool active; float cx, cy, r, target_kin, coupling}` and hand
  state `{bool active; float cx, cy, r, strength}` — latched latest-wins.
- Monitoring flag.

Inbox additions: zones = FIFO `Command`s (`ThermoZoneCommand{Add/ClearAll/
ClearRect, rect, target, coupling}` — order matters vs clears); brush, hand,
monitoring = latest-wins registers (camera-style; a 144 fps client posts many,
owner consumes the last before each tick).

Device:

- `DomainTempAccum` buffer `[active_domains_capacity]`:
  `{float m_sum; float2 mv_sum; float e2_sum /*Σm|v|²*/; float rot_sum /*ΣIω²*/;
  int count}` + `float t_domain[capacity]` (finalized √T_kin for readback).
- Stamp buffer: compact `{int domain_idx; float target_kin; float coupling}`
  list, refreshed (H2D via a `PhysicsConstantsChannel`-style small channel) on:
  stamp-map change, active-set remap (rebuild applied). Stamps whose domain is
  not active simply drop out of the compact list and return with the domain.
- Brush/hand states + their ≤9 resolved domain indices: kernel arguments by
  value (the launch is the H2D; no device residency). The owner resolves world
  bbox → active domain indices through the existing bridge mapping each tick.

Pinned readback: `t_domain` D2H (async, sim stream) + event per update while
monitoring is on; `GetDomainTemperatures` reads the last COMPLETED mirror
(count_event pattern — non-blocking, no sync stalls, F5-R9).

### 3.3 Kernels & pipeline placement

New phase `tools::ThermostatPhase`, called from `run_preparation` BETWEEN
`molecules::PreparationPhase` and `lj::PreparationPhase` — after transfer +
chunk-sort (canonical positions), before any kick, once per update. Explicitly
NOT inside `PreparationPhase` (it runs twice per update — embedding would
double-apply κ). All launches conditional host-side:

1. **MeasureDomains** — gate: monitoring || stamps ≠ ∅ || brush.active.
   One block per active domain, stride over molecules, skip skin
   (`frozen_skin` predicate — pinned molecules carry stale velocities and must
   not bias T); block-reduce the 6 accumulators, thread 0 writes
   `DomainTempAccum` + finalized `t_domain` (no cross-block atomics).
2. **ZoneApply** — gate: stamps ≠ ∅. One block per STAMPED domain (grid over the
   compact stamp list): thread 0 computes λ from the domain's accumulators
   (preamble, no separate finalize launch), block applies
   `v' = v̄ + λ(v − v̄)`, `ω' = λω`, clamps, skips skin.
3. **BrushMeasure / BrushApply** — gate: brush.active. ≤ 9 blocks (resolved
   domain indices as args), per-molecule disk test `|p − c| < r`, own small
   accumulator (single struct, device scratch); apply preamble computes λ.
   Runs AFTER ZoneApply → the hand tool wins on overlap (deliberate: manual
   tool beats scenario boundary condition).

**ForceHand kernel** — different site: inside the narrow loop, appended to
`lj::IntegrationPhase::execute` after LJInteraction (host-conditional on
hand.active), i.e. N times per update between force accumulation and the
integrator — **dt-consistent by construction** (F5-R12), cursor latched once per
update. ≤ 9 blocks; per molecule (skip skin):

```cpp
float2 d = position - hand.center; float rr = length(d);
if (rr < hand.radius && rr > 0) {
    float b = 4.0f * (rr / R) * (1.0f - rr / R);          // R13 bump
    float2 f = (hand.strength * b / rr) * d;               // sign of S = push/pull
    // R14 switch: FORCE mode (default) divides by mass via inverse-mass lookup
    atomicAdd? -> plain += (no concurrent writer in this launch slot)
    acceleration_x[i] += f.x * inv_mass; acceleration_y[i] += f.y * inv_mass;
}
```

The contribution flows through the UNTOUCHED integrator: `clamp_acceleration`,
kick, velocity clamps — stability (F5-R15) is inherited, `S` validation at the
API is a sanity bound only (finite, radius ≤ 75). `LeapfrogIntegrationOperation`
is not modified by F5 at all.

Dormant cost (F5-R10): every tool launch is host-gated — nothing active means
NOT A SINGLE extra kernel launch and zero device state consulted; bit-exactness
is structural, not branch-discipline.

### 3.4 API surface

```c
// --- thermostat zones (domain-granular stamps; rect in world coords, stamps
//     every intersected domain; target/readback in temperatureFactor units) ---
API_EXPORT int SimAPI_AddThermoZone(double x1, double y1, double x2, double y2,
                                    float targetTemperature, float coupling);
API_EXPORT int SimAPI_ClearThermoZones();
API_EXPORT int SimAPI_ClearThermoZonesInRect(double x1, double y1,
                                             double x2, double y2);

// --- thermo brush (single channel; latest-wins; active=0 clears) ---
API_EXPORT int SimAPI_SetThermoBrush(int active, float cx, float cy,
                                     float radius,   // <= 75 (domain size)
                                     float targetTemperature, float coupling);

// --- force hand (single channel; latest-wins; strength: >0 push, <0 pull) ---
API_EXPORT int SimAPI_SetForceHand(int active, float cx, float cy,
                                   float radius,     // <= 75
                                   float strength);

// --- temperature monitoring & readback ---
// enabled=1: per-domain temperature field measured every update (all active
// domains). Thermostat features force the measure pass regardless of the flag;
// the flag makes the field available with no zones/brush and gates readback.
API_EXPORT int SimAPI_SetTemperatureMonitoring(int enabled);
// Rect snapped to the domain grid; out[] row-major (w×h domains), value =
// temperature (temperatureFactor units) from the last completed update, or
// -1.0f for inactive/unmeasured domains. Returns entries written (w*h), or
// negative on error (capacity too small, monitoring off and no thermostats).
API_EXPORT int SimAPI_GetDomainTemperatures(double x1, double y1,
                                            double x2, double y2,
                                            float* out, int capacity);
```

Validation (error via sticky last-error, consistent with existing API): finite
coords, radius ∈ (0, 75], coupling ∈ (0, 1], target ≥ 0, |strength| ≤ documented
bound. Load clears zones/brush/hand (F5-R11: scenario re-applies; monitoring
flag survives — it is a client preference, not world state).

### 3.5 ParticleCraft bindings

New externs + two toolbox tools (brush, hand) posting per-frame while held;
zones exposed to the scenario framework (Group-1 `ScenarioBase.Bands()`-style
declaration). HUD thermometer fed by `GetDomainTemperatures` (optional, cheap).

### 3.6 Acceptance (from requirements, mapped to harnesses)

1. **Bulk-flow preservation** (F5-R4): SimTests directed test — uniform-stream
   scene through a stamped domain; assert mean velocity drift < EPS while
   thermal variance converges to target.
2. **Brush frame-rate independence**: same scene, brush posted at 30 vs 144
   calls/s (posting rate, sim rate fixed) → T(t) profiles of the brushed region
   identical (they must be: the engine consumes one latched state per update).
3. **Convection reference scene**: hot floor stamps + cold ceiling stamps +
   gravity ≥ 1 min soak, visible circulation, no code-77.
4. **Hand**: wake/swirl sweep (visual); pull gathers a droplet and drags it;
   Solid barely responds in FORCE mode (directed); skin skip (directed check at
   a paging seam).
5. **Dormant bit-exactness**: no tools, monitoring off → self-variance bit-exact
   vs baseline; full smoke set; sanitizer over the thermo smoke.
6. Readback sanity: fresh fill at tF measures √T_kin ≈ tF per domain.

---

## 4. File inventory

New files (register EVERY one in `Sim/Sim.vcxproj` + `.filters`, filter =
directory path):

| File | Content |
|------|---------|
| `Sim/visual/speed_encoding.cuh` | F4 §2.2 encode helper |
| `Sim/physics/tools/tools_state.h` | POD states (brush/hand/stamp entry), shared host/device |
| `Sim/physics/tools/temperature_field.cuh` | MeasureDomains op + accumulator struct |
| `Sim/physics/tools/thermostat_apply.cuh` | ZoneApply + BrushMeasure/BrushApply ops |
| `Sim/physics/tools/thermostat_phase.cuh` | phase wiring (gated launches) |
| `Sim/physics/tools/force_hand_operation.cuh` | hand kernel (launched from lj::IntegrationPhase) |
| `Sim/orchestration/controllers/tools_controller.h/.cu` | stamp map, latches, device buffers/channels, readback mirror |

Modified (main): `physics_constants_lookup.h` (+channel), `physics_constants_builder.h`,
`molecules_integration_operation.cuh` (F6 two-line kick change ONLY),
`snapshot_gather_operation.cuh`, `snapshot_publisher.cu` (gather args),
`unity_buffer_filler.cu` (layer bit), `lj_integration_phase.cuh` (hand launch),
`world_simulation_manager.cu` (+ThermostatPhase call, tools state plumb),
`command_inbox.h`, `main_controller.*`, `sim_api.h/.cpp`,
`settings_catalog.cpp`, `SimSettingsStructures.sdef` (gravityX, appended last).

ParticleCraft: regenerated bindings, shader (bit 15 + speed decode + gradient),
display-mode UI, brush/hand tools, optional thermometer HUD.

## 5. Commit plan

1. **F6** (one commit, Sim only + sdef): vector gravity + channel + API +
   settings. Gate: Rebuild, smoke set, self-variance bit-exact (gx=0).
2. **F4 pair** (Sim + ParticleCraft, flag-day): bit layout + gather speed +
   layer bit move ∥ shader/UI. Gate: ncu gather ≤ +5%, smoke, visual.
3. **F5 series** (Sim): (a) inbox + tools_controller + API skeletons (no-op
   kernels) — smoke green; (b) temperature field + monitoring + readback;
   (c) zone stamps + ZoneApply + bulk-flow test; (d) brush; (e) hand + feel
   prototype for R14 decision; (f) acceptance harnesses in SimTests
   (`thermo` smoke mode) + docs. Each step ends Build + relevant smokes;
   full verification gate at the end (Rebuild, 7 smokes + thermo, sanitizer,
   self-variance dormant bit-exact).

## 6. Risks & guards

| Risk | Guard |
|------|-------|
| Layer-bit move desyncs old shader/new DLL | flag-day commit pair; smoke = run Editor once after both land |
| Atoms-mode speed resolve costs > 5% | ncu gate; measured fallback = per-molecule pre-pass (§2.3) |
| Tiny-N domains give λ spikes | λ clamp band + N/T guards (§3.1) |
| Stamp buffer stale after active-set rebuild | refresh hook on rebuild-applied ticket (same place bridge remaps) |
| Thermostat double-apply via trailing prep | ThermostatPhase lives in run_preparation only, never inside PreparationPhase (§3.3) |
| Hand force blows past caps | contribution rides existing clamp_acceleration + velocity clamps; API sanity bound |
| −0.0 bit-inexactness at gx = 0 | guarded x-term (§1.1) + self-variance gate |
| Monitoring always-on tax | measure pass host-gated: off + no tools = zero launches |
