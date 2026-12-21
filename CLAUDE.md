# LJPartSim — GPU-Accelerated Lennard-Jones Particle Simulator

## Overview
- CUDA-accelerated molecular dynamics: Lennard-Jones potential, leapfrog (kick–drift) integration — velocities live on the half step
- C++20 / CUDA 13.1, Visual Studio 2022 (v143), sm_80
- DLL library (`Sim.dll`) consumed by Unity project (ParticleCraft)
- The domain system (active set + spatial paging + world save/load) lives in the
  **InfiniteGpuWorld** static library (namespace root `igw`), linked into Sim
- Generic GPU/host utilities (cuda utils, containers, logging facade) live in the
  header-only **GCore** project (namespace `gcore`; layering: GCore ← InfiniteGpuWorld ← Sim;
  admission rules in `GCore/README.md` — nothing "for future use")
- Version: 0.3.0.0
- Namespace roots: `particle_craft` (Sim), `igw` (InfiniteGpuWorld), `gcore` (GCore)

## Architecture

### Simulation Pipeline (the 4A update ring — kernel execution order)
Since package 4A the update is an EXECUTABLE six-transition ring: static
transition tables in `world_simulation_manager.cu` (`RING_BEGIN` / `RING_STAGE` /
`RING_FINISH` + the pause-only `RING_VIEW`), one N-layer group-major driver with
world-state asserts (Settled→Prepared→Staged→Drifted→Mutated→Settled; pause:
Prepared→Viewable). The bracket (constitution v2.5, `docs/snapshot_staged_plan.md`):
`begin_update(domains_count, Update)` (Settle+Prepare) → `stage_update(activity)`
(Stage; the update's context + salt advances live here until finish) →
[drive: snapshot gather on **Staged**, asserted via `world_state()`] →
`finish_update()` (Loop+Tail+TrailingSettle + gpu-log flush/iteration++).
THE PAUSE INVARIANT: a paused refresh IS `view_update(domains_count)` =
`begin_update(…, Refresh)` (re-stamps the LAST completed mech index — bit A
unchanged) + **StageView** (the Stage with every writer of persistent state
struck out: no thermostat, no X1/X2, no meter, no liq bake — read-only
distributor instead, bond resolve on `make_view_data_set` with cut/formation/
zones OFF; gates from wiring only, no activity) → **Viewable** + gather. A new
Stage writer never reaches the pause unless listed in `RING_VIEW` explicitly;
`pauseinv` (smoke) proves the content blocks stay byte-identical.
Transition bodies, per layer f→b unless (once):
- **Settle**: `molecules::PreparationPhase` #1 (+obj-removals hook + content rect-removals — solid authoring S3: leave_flags + obituaries) → `[bond::BondConsolidationPhase]` → `mech::MechRefresh` (once)
- **Prepare**: `lj::PreparationPhase` → **Prepared**
- **Stage**: {`tools::ThermostatPhase`, `fields::FieldsPreparationPhase`} (permutable) → `lj::BasePairListBuildPhase` → `[mech::SparkLaunch]` (spark plug: pair-list partners of a sparking electrode get `e_int = max(e_int, E)`; gate = any spark on; NOT in `RING_VIEW`) → `[measurement group]` (energymeter Zero→M→P→Finalize per layer, stride-gated) → `[bond::BondWallListPhase]` → `collisions::SystemsPairListBuildPhase` (K0/K1) → `energy::ExchangePass` (X1→X2) → `[bond::BondPreparationPhase]` (resolve: dictionary → mutual prune (+obituary drop-vs-sleep + clear) → notes (+BondZone override; gate = formation || zones) → fused; events are booked against the OLD liq) → `[bond::BondLiqBakePhase + WcaList]` (LATCH on fresh packs — scheme Б′ order (б)) → `[measure.bond]` (blend pair pass) → `collisions::ReactionsDecisionPhase` (K2) → **Staged** (the production snapshot state)
- **Loop ×`NARROW_PHASE_ITERATIONS`** (ROTATED, (ж) 2026-08-05 — `docs/loop_rotation_plan.md`): Couple {`[mech::BodyResolve]`} (once) → Consume {`molecules::IntegrationPhase`} → Zero → Accumulate {`lj::ForcesPhase`, `[tools::ForceHand]`, `[fields::FieldsApplyPhase]`} — the update ends with a force pass over the final x(t): the boundary accumulators = the EXACT a(x(t)) and ARE STATE (persistent across sort/transfer/E3/paging/save); they are read by the sync frame X1/X2 (exact reconstruction of v(t) — the cure for the stale-sync leak), Tail tunnel weigh and the first Couple+Consume of the next update; the GUARD budget covers the forces at x₁₀ exactly (computed for 10 drifts)
- **Tail**: `collisions::CollisionTailPhase` (E2′→E3) → `molecules::LambdaTick` → `mech` tunnel weigh f/b + commit (once) → `[zones]` (feed / sink zones: Z1 census → Zs sink marks → Z2 serial birth commit; gate = a zone of the layer is due; Tail-only ⇒ absent from the pause by construction)
- **TrailingSettle**: `molecules::PreparationPhase` #2 (+tunnel-removals hook, +sink-removals hook — the same generic `mech::ApplyRemovals`) → `[bond::BondConsolidationPhase]` → `mech::MechRefresh` (once) → `mech::PoseStamp` (once, telemetry) → `mech::CollectDying` (once)

Record gates: the drive-owned `UpdateActivity` POD (thermostat/hand per layer,
reactions, tunnels, energymeter per layer, zones feed/sink per layer), the WSM mech-content latch (needed
on pause), the λ-ramp latch; fields/exchange = wiring presence (type-1). A false gate = ZERO launches
(bit-exact dormancy). Stable references are wired ONCE (`WSM::wire`,
`SystemsWiring`); controllers own event-updated runtime PODs — no per-update
tick assembly exists. The trailing prep re-canonicalizes domains before they
may be paged out (molecules drift past domain bounds during the narrow loop).

**Mech objects (v2 generalized bodies)** — `Sim/physics/mech/` + owner-side `MechController`:
the ONLY coupling between layers, plus anchoring to the world. ONE model
(`docs/mech_v2_design.md`): **body = anchor mask {X,Y,Θ} × payload-per-layer (type|empty)
× [drive] × [aperture-circle ⌀d]**; the v1 kinds are points of it (axis = {X,Y} + twin
payloads, pin = ∅ + twins, static tunnel = full mask + aperture + NO payloads). Payloads are
addressed through the tracked table (pair id, RegistryRefresh per prep; loss = DYING → drain,
all-stale = DORMANT zombie curable by RemoveMechObject; a SINGLE-payload loss is
indistinguishable from paging and parks DORMANT by design). `BodyResolve` (pre-integration,
narrow gap) mixes the free DOF by the **Σ-convention** `a* = (m_A a_A + m_B a_B)/(m_A+m_B)`
(same-type path = exact integer `(a+b)>>1`; mixed = float weights, deterministic by
one-thread-one-write) and applies the anchor constraints PER COMPONENT (masked linear =
encode(−g) + re-pin v/pos; masked Θ = ω=0 + orientation:=anchor). The **drive** is a runtime
regulator on ONE free DOF (`τ = c(ω*−ω)`, stability cap `c·dt/Σ ≤ 0.25`), booked into the
ledger as `w_mech` (Domain flow slot → the existing meter column). The **aperture** is a circle
on the body's pose: probabilistic p(|a|) jumps in the completion TAIL (T1 weigh → T2 sorted
serial commit → T3 removals consumed by the SAME update's trailing prep); its host coverage is
a CONSERVATIVE LAUNCH GATE ONLY — centre, containment, overlap ownership (min body id over the
REGISTRY) and the draw are device facts, which is what makes a MOBILE portal deterministic.
`PoseStamp` (trailing gap) stamps the live pose for the telemetry snapshot. Registry persists as
`mech.json` (schema 4) in saves. **Bonds × mech (О9 LIFTED 2026-07-28)**: an aperture REFUSES
bonded molecules (`bond::molecule_is_bonded` over the catalog's `partner_count`, §4d stage 0) and
a jump CARRIES the jumper's `bond_tag` + `liq` anchor (T2) — a jump is a TRANSFER, not a birth.
Accepted, marked leak: a welded payload removed by mech books nothing (`MECH_BONDED_REMOVAL`;
unreachable while mech payloads are content-spawned and thus tagless).
API: `SimAPI_AddMechBody / RemoveMechObject / SetMechDrive / ClearMechDrive / GetMechObjects`
(layer-agnostic, two-layer-only, loud reject otherwise). NOTE: solid authoring S1 lifted the
«mech payloads are tagless» footnote — content spawns stamp birth tags now; welding a payload
is reachable, the `MECH_BONDED_REMOVAL` leak stays accepted+marked and the obituary channel
cleans the partners' halves. **Exchange × mech (BEHAVIOR CHANGED 2026-07-30)**: mech payloads
are buffer-inert ALWAYS — the X1 exchange filter reads `tracked_id != 0` (both transaction
sides), NOT bit A (bit A = reaction parity «not my turn»: it alternates, and the old filter let
ONE twin take a one-sided velocity kick per update = the free-DOF twin-drift engine, ICE Э4.3).
Free-DOF state contract (mech_v2_design §4): nothing but the integrator may write twin
velocities — a per-layer velocity writer must exclude payloads or hit both halves symmetrically.
**Spark plug (2026-11-06, `docs/spark_plug_plan.md`)**: a runtime property of a body like
the drive (`SimAPI_SetMechSpark(id, energy, updates)` / `ClearMechSpark`, persisted as the
optional `"spark"` key of `mech.json`, schema stays 4). The payload is the material electrode;
while on, `physics/mech/spark_operation.cuh` (one block per domain, early exit unless an
electrode's sites live in the partition) walks the electrode's OWN BasePairLists (reach =
`2.5·σ_ij + GUARD`) and tops every partner's buffer up to the LEVEL `E` (energy units,
quantized to e_int quanta): `atomicMax` + the exact quanta door into `w_thermostat`. Partner
filters = the exchange's three (skin, tracked, immature λ); bonded molecules are NOT skipped.
`updates` = simulated updates until auto-off (host countdown next to the bond zones, 0 =
until Clear). Needs `energy.enabled`. Gates: `spark` (smoke).

**Feed / sink zones (2026-11-09, `docs/feed_sink_zones_plan.md` — read its §0)** —
PORT DEVICES: world rects on one layer that give birth to matter (feed: each listed
species is topped up to a target density) or remove it (sink: down to a floor; no
entries = every species). `Sim/physics/zones/` + owner-side `ZonesController`
(registry 32 zones × 8 entries per layer, device entries re-uploaded at EVENTS only,
`zones.json` schema 1 in saves). Evaluation is ONE Tail record per layer, every
`period` updates of a zone: **Z1 census** (block per domain, early exit; counts by
integer atomics, and each domain tests ITS OWN molecules against the feed candidates
near it — candidates are a pure hash of (zone id, zone clock, ordinal), so no
neighbour reads and a seam candidate is tested by both sides) → **Zs sink marks**
(removal list, consumed by the SAME update's trailing-prep hook through the generic
`mech::ApplyRemovals`; never removes frozen skin, tracked, BONDED, or a molecule
outside its domain) → **Z2 commit** (ONE block, zones ascending, candidates ascending —
the T2 "sorted serial commit"). THE BIRTH RULE: a newborn clears every existing LJ
site by `R_EQ·σ_ij` (an exact stand invariant) and is born **MATURE — no intro-λ**
(measured: the λ-ghost phase lets neighbours drift into the newborn and HEATS the gas,
KE 292 vs 68 at a configured 72); velocity = zone vector + Gaussian thermal part;
`e_int` = `bufferTemperature·c` with the liq anchor computed at the deposit (the
reaction-product primitive); fresh bond tag in bond worlds; single-site species only
(v1). Targets are `density × active_area` (rect ∩ active set − frozen skin,
host-resolved at events). The zone CLOCK (persisted) is both the schedule and the
candidate salt ⇒ a world saved mid-run continues bit-exactly. Energy is NOT booked
(owner decision). Kernels take the flat per-layer `ZonesLayerInput` (indexing a
per-layer pointer array by a runtime layer = a stack frame per thread). Throughput of a
directed stream lies in `[n·v·h, 2·n·v·h]` (stand: strip 1.52, deep 1.33). Gates:
`zones` (NOT in smoke yet — owner's call).

**Solid authoring (bond solids)** — `docs/solid_authoring_design.md` + plan/report
(`solid_authoring_plan/report.md`), package 2026-07-28: (S1) EVERY runtime spawn in a bond world
gets a fresh `bond_tag` (host hash `spawn_birth_tag` in `bond_birth_tag.cuh`, shared with
worldgen); (S2) `SimAPI_SpawnMolecules(..., bonds, bondCount, autoBonds)` — birth of a ready-made
solid: ONE `SpawnBondRequest` record per bond (both halves are materialized by the
library), the batch is ATOMIC (pre-flight of pool+row capacities) and is born MATURE; birth =
baseline, heat is NOT booked (thermodynamic boundary "birth vs event"); (S3) a SINGLE
DEATH CHANNEL: any exit = leave_flags + OBITUARY (`bond_obituary.cuh`, the killer publishes the deceased's OWN
tag; three-outcome rule: resolve→alive, death→drop IN THE SAME UPDATE
(`BondDeathDropPhase` after EACH ring consolidation — lists are strictly intra-update, across
the update boundary nothing is carried over), dictionary miss→sleep — pure paging);
`SimAPI_RemoveMolecules` = pending rects,
fires on the next prep; (S4) `SimAPI_AddBondZone` — forced formation in a rect
30 updates (seam weld; booking is standard — welding heats; in a formation-off world only
its own rect welds). Future clients of the death channel: cluster tunnel; reactions×bonds are NOT
connected to the channel (the minimal patch did not need it — see below), they will be connected by the inheritance package.

**Bonds × reactions — INHERITANCE (part B, 2026-07-28, THE norm)** — `docs/bond_inheritance_plan.md`
(+report; supersedes the part-A interim gate "bonded ⇒ not a reactant"): **identity = the lattice
node**. The FIRST-PER-RULE reagent (`ReactionRuleGpu.reagent_a`; same-type ties by
`first_is_placer`; `VERDICT_INHERIT_FLAG`) MUTATES IN PLACE — slot, tag, bond rows, POSITION
and tracked_id kept (tag-addressed rows ⇒ partners' halves stay valid with zero edits; rust
stays in the lattice). Placement is NODE-based EVERYWHERE (products stand on their reagents'
nodes, not the COM — the react_energy golden was regenerated for it); momentum per-node
(v′ = v·m_old/m_new). 2→1: the dying side pays the RUPTURE DEBT through the K2 energy gate
(`… ≥ max(Ea,−ΔE) + debt`; debt = Σ 2·`bond_event_delta_per_side` over its live bonds,
seam-symmetric via the dying-frame arithmetic + the window-independent duplicate tie-break of
`bond_dict_lookup.cuh`) and its OWN tag rides the obituary channel (revision-1: obituary = tag
OF THE DECEASED — partner-tag publish only covered cluster deaths; revision-2 "variant 1", owner:
obituaries are consumed THE SAME UPDATE by `BondDeathDropPhase` after EACH ring consolidation —
BondWorkspace carries NOTHING across update boundaries, the prune's obituary branch and the
Stage clear rider are retired, "dictionary miss → sleep" is pure paging semantics again);
2→2 executes symmetrically
(both nodes mutate, capacity-immune); fission's parent inherits in place, B is born at 2·FPO.
The Tail is FOUR passes: E2a0 (old-state snapshot into `TailStash` — the BasePairList alias)
→ E2a1 (events) → E2b (bond ledger: dying debt + re-parameterization Δ = δ_new − δ_old per
surviving bond, full/half shares; `BOND_REPARAM_SHORTFALL`) → E3 (dead rows zeroed + bond-aware
compaction); each launch boundary is the barrier the foreign reads stand on. EARLY EXIT: K2
sets the per-domain `collision_has_events` flag — every tail pass returns on one read (the 99%
case). λ NEVER enters the bond forces (S_i mirrors that exactly); the mutation force step is
bounded by `BOND_INHERIT_SIGMA_CAP` (0.25, stand-calibrated: +24% clean) + v1 single-site
participants (both = ctor caps in ReactionsController, the E1-promotion pattern). Products of
part A machinery stay: computed liq anchor at deposit, `product_birth_tag` for BORN products
and tagless inheritors. Recorded future: site exchange (multi-site generalization).

**Field module (F11/F12)** — `Sim/physics/fields/` (grid/, gravity/, coulomb/; raw-launch
phases, the F5 thermostat pattern): dense cell grid over the CONSTANT-ACTIVE bounding rect
(G13; 24 cells/domain default, EVEN init knob 8..32 — 16 halves the overhead), precomputed
Green-function kernel tables (both gravity laws resident, Coulomb pair/grid switch + outer
taper baked, `field_kernel_table.h`), quarter-domain COM far tier (radial complement of the
grid taper), charge site window + ChargePairList + fused refresh/pair kernel. Owner-side
`FieldsController` (orchestration/controllers); runtime G via `SimAPI_SetGravityG`.

**Reactions (F13, collision pipeline v2)** — `Sim/physics/collisions/` + `Sim/physics/reactions/`
+ `core/substances/reaction_*`: reactions.json (schema v1, `SimAPI_SetReactions`/
`ValidateReactions`/`GetReactionsJson`, persisted with saves). Decision rides the Stage
(K0/K1 SystemsPairList notes on the fresh BasePairLists → X1/X2 exchange → K2 mutuality +
buffer-inclusive rel-KE gate + hash draws → verdict slot-array); event physics rides the Tail
executor (E2′ events/deposits/dead-marks → barrier → E3 compaction + REACTION_DROP_CAPACITY).
λ-lifecycle: intro-λ on spawn/products, per-update `LambdaTick` in the Tail (latched via
`lambda_state.h`), `min(λi,λj)` live in `lj_force_math.cuh`. Reaction identity hashes
POSITION BITS, not slot indices (chunk-sort slot order is not run-reproducible). Spawn uses
deterministic CPU-ordinal slots.

**Energymeter (measurement v1 + v1.5)** — `Sim/physics/measurement/` + owner-side
`EnergymeterController` (design `docs/energy_meter_design.md`, plan
`docs/energy_meter_plan.md`): host-gated per-layer energy accounting OBSERVER
(never writes sim state; dormant = zero launches = bit-exact). Measurement
group rides the Stage right after the Verlet build (zero-drift lists):
Zero → M-pass (½mv², ½Iω², e_buf, e_chem stock chemistry, u_ext) → P-pass
(u_lj = exact primitive of the applied force, truncated-SHIFTED, 0.3σ floor
mirrored linearly) → measure.fields (v1.5, double gate meter && fields:
u_grav = ½·G·m·(bilinear(φ-grid) + φ_far[quarter]); u_coulomb = pair-U over
the ChargePairList — closed-form primitive NEXT to the force in
coulomb_pair.cuh, ×min(λi,λj) — + ½·q·bilinear(φ_c-grid), RAW charge);
Finalize rides the TrailingSettle end (one block/layer sums the per-domain
`DomainWorkspace.measurement` int64 accumulators — NO standalone GPU
buffers — and pushes a W record into the meter's own gpu_log-rails channel
with a file sink). φ tables/grids/far-profile live in FieldsController/
FieldPlane (sanctioned exception), built by the `field_kernel_table.h` φ
builders from the SAME split functions as the force tables (U′ == −F by
construction, host-unit-proven). API: ONE handle
`SimAPI_SetEnergyMeter(stride, layers, path)` (0/1/2 = front/back/both;
loud reject in a one-layer world for 1/2); text file, ALL-integer columns
(byte-identical across identical runs — plain scenes; field scenes are
outside the bit guarantee), quanta 2⁻²⁴ (e_buf native 2⁻⁷).
Decoder + `energy_drift_gate` live in `SimTests/common/meter_file.h`; the
calibrated NVE bars (plain/grav/coulomb scenes) live in the plan (nightly
`energymeter nve <updates> [plain|grav|grav0|coulomb]`).

**Molecules Preparation** (`molecules_preparation_phase.cuh`, 5 sub-pipelines):
Cleaning → Transfer (CollectLeaving [fused identify+compact+directions] → BuildTransferData → TransferMolecules) → ChunkSort (BuildChunkHistogram → ScatterMoleculesByChunks) → IWBuild (BuildMoleculesIW) → WindowRefs (BuildMolWindowRefs — the flat H2 ref list, moved here 2026-07-17 so it is fresh after BOTH ring preps → BuildTypePalette — the window's type palette, see below)

**Type palette (2026-10-23, `docs/type_palette_plan.md`)** — the substance/atom
LIMITS live in TWO layers now. Persistent/global: a molecule's type is the
GLOBAL catalog id (`MolType`, 15 bits → 32 768 types per world; `lj::TYPES_LIMIT`
= 32 768 atom types = the Atoms-mode snapshot word); the per-type data is the
RUNTIME-SIZED `CatalogTables` (`lookup_tables.catalog`: a sites CSR
`site_base/site_rel_pos/site_lj_type` + inv_mass/inv_moi/max_lj_radius/
chemical_energy/heat_capacity/liq_bounds per molecule type, potential/
bond_scalars per LJ type) in global memory — read by every kernel that resolves
a type through `Domain` (thermostat, exchange, liq bake, K2/tail, meter, mech,
coulomb, integrator). Per window: `LJWorkspace::palette` (`TypePalette`,
rebuilt by `BuildTypePaletteOperation` after the mol refs on BOTH ring preps,
never persisted) = the ascending-global-id compaction of the types present in
the H2 window (≤ 255 molecule types / 256 LJ types / `WinH1 LJ_LIMIT` site
rows) with the site CSR, scalars and potentials as BYTE COPIES of the catalog,
plus `win_mol_pal` per window molecule. EVERY per-site byte of the LJ window
(`mol_scatter_ref` / `win_spatial.molecule_ref` extra byte, `LjTypeLambda.lj_type`)
is a PALETTE index — THE RULE: «ref ⇒ palette, Domain ⇒ global id», never
mixed in one lookup; decode through `palette.mol_global[] / lj_global[]`
(snapshot Atoms mode does). Kernels stage the palette through
`physics/helpers/palette_shared.cuh` (`PalSitesShared` = site_base whole +
a 512-row {rel_pos, lj_pal} prefix, `PalMolShared` = 64-type 1/m 1/I prefix —
both TWO-TIER: shared prefix / workspace tail, identical bytes ⇒ the knobs are
pure ncu knobs; `PalPotentialsShared` / `PalBondScalarsShared` = WHOLE, read
per pair). Overflow (owner 2026-10-23): admission is a PREFIX of the canonical
order cut by the three limits; non-admitted molecules get `PAL_NONE`, the
scatter gives them NO sites (no forces, no partners, ballistic drift for the
update) and the domain logs `PALETTE_OVERFLOW` (WARNING). Reactions worlds
are still capped at 256 molecule types (u8 ids in `ReactionRuleGpu`, loud init
reject); `PER_MOLECULE_LIMIT` (16) stays an init-time cap and no longer
multiplies any shared table. Gates: `palette` (smoke: catalog mirror, window
mapping, 1200-substance catalog, overflow legs, determinism ×2), goldens
bit-exact across the switch.

**LJ Preparation** (`physics/lj/prep/lj_preparation_phase.cuh`):
BuildLJHistograms → BuildLJOffsets → BuildLJScatter → BuildDomainSpatialIndices → BuildLJTypeLambda → UpdateLJPositions (the molecular layout carries FULL per-molecule spans + `to_win_spatial` slots since bond prep §2)

**BasePairList Build** (`physics/lj/pairlist/base_pairlist_build_phase.cuh`):
BuildBasePairList — its own once-per-update phase at the head of the Stage (valid the whole
narrow loop by the GUARD constitution)

**LJ Forces** (`physics/lj/forces/lj_forces_phase.cuh`):
ONE fused LJInteraction kernel: window positions recomputed into shared (`window_slot_position` in `lj_site_geometry.cuh`) + single-pass force + per-molecule warp aggregation (op `LJInteractionOperation` in `lj_interaction_operation.cuh`, force math in `lj_force_math.cuh`). UpdateLJPositions runs only in LJ prep (and in the F11 §5.3 gravity-only mode); the global window positions are NOT rewritten inside the narrow loop

**Molecules Integration** (`physics/molecules/integration/molecules_integration_phase.cuh`):
LeapfrogIntegrationOperation (kick–drift; consults `frozen_skin.cuh` — skin molecules are pinned; boundary reflection kernel removed in `0abd213`)

### Core Systems
- **Domains**: 75×75 units, 20-unit halo, multi-domain world
- **Spatial indexing**: 6×6 chunk grids per domain/window
- **BasePairList (pair lists)**: `lj_config::PARTNERS_LIMIT = 132` partners per LJ site (packed 6-per-word, 10-bit deltas); family: BasePairList / SystemsPairList (K1 notes) / ChargePairList
- **Acceleration**: split into X/Y arrays, vectorized shared loads

### Kernel Framework
- `kernel_launcher.cuh` + `generic_kernel.cuh` — template-based launch using C++20 concepts
- `kernel_grid_maps.cuh` — grid mapping strategies (PerDomainElementGrid, StrideTraversal)
- `shared_memory_layout.cuh` — compile-time dynamic shared memory layout (Slot list → aligned offsets + DYNAMIC_SHARED_MEMORY_BYTES)
- Operations implement concept interface and compose into pipelines

### Key Config Files (all in `Sim/core/configs/`)
| File | Purpose |
|------|---------|
| `physics_config.h` | Physics limits (velocity/force), time step derivatives |
| `simulation_core_config.h` | TIME_STEP, phase iteration counts, SIGMA_MIN |
| `lj_config.h` | LJ potential params, cut radius, PARTNERS_LIMIT |
| `molecules_config.h` | Molecule density, per-domain limits, angular limits |
| `domains_config.h` | Domain dimensions (75×75), FROZEN_SKIN_CHUNKS |

### Domain System (InfiniteGpuWorld library)
- Facade: `igw::InfiniteGpuWorld` (`infinite_gpu_world.h`) — own init cycle
  (`Config{cache_dir, error_sink, compute_stream, prefetch_margin}` +
  `add_world(WorldDesc)`), deferred-rebuild machine (`request_target(rect)` /
  `poll_and_apply()`, target tickets), constant-active zones, world save/load
- Content is OPAQUE (byte sizes in WorldDesc); typed via `igw::TypedWorld` /
  `Accessor` / `ActiveView` (`typed_world.h`, `core/accessor.cuh`)
- `storage/domain_content_provider.h` — per-world content provider:
  `prepare_template` (broadcast-stamped) + `generate_domains` load-thread hook
  (first-created domains only; pure function of position+seed)
- Sim-side seam (`Sim/domains/`): `DomainSetController` (camera adapter),
  `active_domains_bridge.h` (RawActiveView → CurrentDomainsData). The Block-4
  TRANSITIONAL shims are gone — Sim spells `igw::` / `gcore::` names directly
  and includes library headers with their prefix (`"core/…"`, `"active/…"`,
  `"gcore/…"`)

### Data Layer
- `gcore/d_array.h` / `h_array.h` — GPU/pinned memory wrappers (aliases of `gcore::basic_array`)
- `physics/kernel_data_set.h` — GPU kernel input bundle (`KernelDataSet`)
- `data_set/structures/lookup_tables.h` — `{catalog (CatalogTables, runtime-sized), physics_constants, tools}`; `type_palette.h` — the per-window palette
- Layer alias headers (ONE per layer): `physics/physics_aliases.h` (DomOps/WinH1Ops/WinH2Ops),
  `data_set/structures/data_set_aliases.h` (config namespace aliases + Dom/WinH1/WinH2),
  `domains/content/content_import.h` — everything else is spelled with honest qualified names

### Public API (`sim_api.h`)
DLL exports (extern "C") for Unity:
- `SimAPI_Initialize / Shutdown` — lifecycle
- `SimAPI_Update` — simulation step
- `SimAPI_UpdateCamera` — camera + visible particle count
- `SimAPI_RegisterUnityRender / UpdateUnityBuffer` — graphics interop
- `SimAPI_AddMechBody / RemoveMechObject` — mech bodies (mask × payload-per-layer
  × theta0 × aperture circle; two-layer-only, layer-agnostic, optimistic statuses)
- `SimAPI_SetMechDrive / ClearMechDrive` — the body regulator (one free DOF)
- `SimAPI_SetMechSpark / ClearMechSpark` — the spark plug (energy level + auto-off
  countdown; the payload is the electrode; buffers required)
- `SimAPI_GetMechObjects` — telemetry snapshot (world pose per id; missing = dead)
- `SimAPI_SpawnMolecules` — molecules + OPTIONAL birth bonds (solid authoring S2:
  `SpawnBondRequest` list | autoBonds; a bonded batch is atomic and born mature,
  no formation heat; bond errors = whole-call reject SPAWN_INVALID_BOND)
- `SimAPI_RemoveMolecules` — rect removal via the unified death channel (next
  prep; bond rows die with the molecules, partners' halves drop the same update)
- `SimAPI_AddBondZone` — one-shot forced-formation zone (30 updates; welds cold
  seams, books the standard formation heat; bond worlds only)
- `SimAPI_SetEnergyMeter` — energymeter (stride, layers 0/1/2, full file path;
  stride 0 = off)
- `SimAPI_AddFeedZone / AddSinkZone / SetZoneEntries / SetZoneEnabled / RemoveZone /
  ClearZones / GetZones / GetZoneEntries` — feed / sink zones (port devices: target
  density per species, zone velocity vector + thermal speed + buffer temperature,
  evaluation period; SetZoneEnabled = the valve; loud rejects; persisted)

## Project Structure
```
LJPartSim.sln
├── Sim/                    # Main library (DLL output); directories mirror the namespaces
│   ├── core/               #   configs/ (constexpr config namespaces), common/ (host+device
│   │                       #   utilities, scans), log/ (gpu_log), substances/ (catalog)
│   ├── data_set/           #   primitives/ (quantized scalar/vec types, refs, chunk),
│   │                       #   structures/ (Domain, workspaces, spatial grid/ops, lookups)
│   ├── kernel_launcher/    #   template launch framework (concepts, grid maps, shmem layout)
│   ├── physics/            #   kernel_data_set.h, physics_aliases.h, WSM;
│   │                       #   lj/{prep,pairlist,forces}, molecules/{prep,integration}, helpers/,
│   │                       #   mech/ (tunnel/axis/pin kernels: exchange, rebind, tunnel T1/T2/T3),
│   │                       #   measurement/ (energymeter state/phase — ALL measurement kernels)
│   ├── domains/            #   post-Block-4 remainder: set controller, bridge, topology;
│   │                       #   content/ (spawn/remove edit), worldgen/ (strategies + fillers)
│   ├── visual/             #   snapshot/ (triple-buffer publisher), unity/ (buffer filler)
│   ├── orchestration/      #   api/ (sim_api, Sim), controllers/ (main/simulation/tempo,
│   │                       #   inbox), init/ (initializer, settings, lookup builders)
│   ├── shared_structures.h #   interop bridge composing SharedDefs/*.sdef
│   └── SharedDefs/         #   .sdef shared structures for Unity interop (codegen source)
├── GCore/                  # Header-only generic utilities (gcore::): cuda utils/error check,
│   └── gcore/              #   basic_array (d_array/h_array), pinned pool, math, hashes, log facade
├── InfiniteGpuWorld/       # Static library: GPU data management for an unbounded 2D world (igw::)
│   ├── infinite_gpu_world.h/.cu  # Facade (init cycle + rebuild machine)
│   ├── rebuild_protocol.h  # Sans-IO deferred-rebuild machine (host-only, unit-tested)
│   ├── typed_world.h       # Header-only typed facade over the type-erased engine
│   ├── core/               # Domain vocabulary: GridRect, UniPos, offsets, error_sink, config
│   ├── active/             # Active set: index, working set, neighbors, deltas, const-active
│   └── storage/            # Paging: pages, page manager, PageIO, transfer, content provider
├── SimTests/               # Test executable (links Sim.lib + InfiniteGpuWorld.lib)
│   ├── main.cpp            #   Command table (dispatch + help from ONE list) + argv adapters
│   ├── harness.h           #   CHECK/REQUIRE/SECTION/summary + out_path (test_out/ artifacts)
│   ├── common/             #   worldgen_json.h, dump_formats.h, scenario_utils (shared helpers)
│   ├── scenarios/          #   one scenario per file (saveload, playpause, reactions, …)
│   └── bench/              #   kernel_bench + throughput/NCU profiling scenarios
└── external/
    └── spdlog/             # Logging library (vendored plain files, v1.17.0; nvcc CUDA-13 fmt patch baked in)
```
Sim-internal includes are project-root-relative (`"core/configs/lj_config.h"`,
`"physics/lj/prep/…"`); `$(ProjectDir)` is on the include path.

## Build
- **IDE**: Visual Studio 2022 (toolset v143 / MSBuild v170), platform x64, configs: Debug / Release.
- **CLI build**: `msbuild LJPartSim.sln /p:Configuration=Release /p:Platform=x64`. Build the **.sln**, not `Sim.vcxproj` directly. Parallelism (`/m`) is auto-applied via `Directory.Build.rsp` at the repo root — no need to pass it. CLI builds work fine — spdlog is vendored as plain files (no submodule, no include-path issues).
- **⚠️ CRITICAL — use the VS2022 MSBuild, NOT VS18 ("18"):** the CUDA 13.1 BuildCustomizations (`CUDA 13.1.props/.targets`) exist only under VS2022 (v170). Building with the VS18 MSBuild fails with `MSB4019: CUDA 13.1.props not found`. ALWAYS use:
  `C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe`
  Note: `vswhere -latest` returns **VS18** on this machine — do NOT use it. Pick the 2022 path explicitly.
- **CUDA flags**: `FMT_UNICODE=0`, `-std=c++20`, Release adds `-O3 --use_fast_math`. The project already passes `-Xptxas=-v,-warn-spills` (per-kernel register/spill info appears in the build output).
- **⚠️ CRITICAL — incremental builds & the stale-kernel trap.** Do NOT `/t:Rebuild` by
  default (~157 s vs ~61 s incremental). MSBuild does NOT track `.cu → .cuh/.h`
  dependencies, so:
  - `.cu`/`.cpp`-only edits → plain `/t:Build` (tracked correctly, fast);
  - **ANY `.cuh`/header edit → `touch` (bump LastWriteTime of) the instantiating
    `.cu` files BEFORE the Build** — usually `Sim/physics/world_simulation_manager.cu`,
    plus `SimTests/kernel.cu` or the relevant `SimTests/*_test.cu`. Skipping the touch
    silently leaves STALE KERNELS in Sim.dll: the build "succeeds", behavior does not
    change, hours get lost chasing a fix that never shipped (hard-confirmed 2026-07-04).
    Verify actual recompilation via the `ptxas -v` lines in the build log;
  - full Rebuild ONLY for truly global changes (header constants consumed by many
    kernels, `.sdef` / `shared_structures.h` / `KernelDataSet`).
- **Post-build**: NOTHING is copied into the Unity project (the auto-copy was removed 2026-12-08). The client needs three things from this repo, always together: `Sim.dll`, `Sim/SharedDefs/*.sdef`, `Sim/substances.json` — they are copied into the ParticleCraft checkout by hand. The only post-build step left puts `substances.json` next to the binaries (SimTests reads it there).

## Testing
- `SimTests.exe` with NO arguments prints the command list (generated from the
  Command table in `SimTests/main.cpp`) and exits 0; unknown command = help + exit 2.
  The pre-2026-07 no-arg behavior (LJ fuse validation) is the explicit `ljfuse` command.
- **`SimTests.exe smoke`** (run from `x64\Release`) runs the documented smoke set as
  CHILD processes and prints an aggregated table; exit 0 iff all children passed. The
  set lives in ONE place (`SMOKE_SET` in main.cpp): `shmem | saveload | playpause |
  constactive | genhook | rebuildproto | memcheck 6 300 | determinism 0 layout |
  determinism 50 | determinism dump ×2 + cmp (the cross-process pair) | mech 5 |
  tracked | bondstorage (bond catalog lifecycle: drift/migration/paging/
  save-load + bonds-ON determinism ×2) | bondseam (a bond astride a domain
  seam with ONE side away: rows byte-untouched while the partner is out, exact
  return; camera shift + pinned / evicted to disk, both directions) |
  bondrupture (the exact
  canonical-frame survivor gate + mirror + determinism) | bondformation
  (cooling condensation: window checks, the exact D1/D2 liq gates, the
  reheat cycle + meter: shortfall ≡ 0 + closed NVE) | bondlatch (latch
  stationarity: byte-frozen step response at three St scales + the
  latch↔meter identity + determinism ×2) | solidauth (birth tags,
  spawn-with-bonds, unified death channel, BondZone weld+expiry) | bondreact
  (bonds×reactions: in-place rusting, tag + exact anchor of products,
  E3 integrity, determinism ×2) | bondinherit (inheritance: caps, reparam credit,
  etching debt gate, jerk stand Δσ, obituaries without zombies, seam ×2) | reactions |
  energyledger smoke
  (integer-ledger + seam bit-identity tripwires) | energymeter (observer
  invisibility + exact integer cross-checks + analytic u_lj micro-scene) |
  pauseinv (pause invariance: K paused refreshes leave the raw content blocks
  byte-identical + continuation ×2; witness = `SimAPI_DebugDumpContent`) |
  palette (type palette: per-domain palette == catalog mirror via
  `SimAPI_DebugDumpPalette` "LPAL", window mapping, a generated 1200-substance
  catalog, the mol/LJ overflow legs, determinism ×2) | spark (spark plug: reject
  matrix, exact deposit inside the list reach + integer ledger identity, seam write,
  two-site electrode astride the seam, pulse countdown, ignition of a cold premix,
  determinism ×2, save/load mid-pulse, pause invariance)` (+ compute-sanitizer over `memcheck 6 500` when
  sanitizing; `mechsoak` is the mech sanitizer target)
- Layout: `main.cpp` (dispatcher; all argv adapters), `harness.h` (CHECK/REQUIRE/
  SECTION/summary — mandatory for new tests; `harness::out_path()` routes ALL test
  artifacts to `test_out/` under the CWD, gitignored), `common/` (shared helpers +
  dump readers), `scenarios/` (one scenario per file), `bench/` (profiling drivers)
- `genhook` is a STANDALONE InfiniteGpuWorld test (own opaque content type, no SimAPI);
  `rebuildproto` is a host-only unit test of the sans-IO rebuild machine
- **`zones`** — feed / sink zones gates (A: reject matrix + registry calls; B: the EXACT
  birth-clearance invariant on a sticky ε=40 gas + target reached + no birth heating;
  C: mixtures 1:1 / 1:3; D: newborn velocity = zone vector; E: throughput inside the
  kinematic bracket; F: steady flow with the exact integer ledger born − removed == N;
  G: sink filter / everything / statistical floor / a bonded body survives; H: frozen
  skin, layer, pool-capacity drop; I: bond+energy births — tags, exact e_int, stable
  anchor; J: pause invariance; K: determinism ×2; L: save/load mid-run; M: dormancy);
  NOT in SMOKE_SET (candidate, owner's call); full run ~1 min. Acceptance scene:
  `demo furnace` (default `engine=1`; `engine=0` = the host prototype)
- **`bondbody [ramp] | pump …`** — gameplay stand #1 (gravity settle + slow cool to a
  solid body, R=3, c sweep) + the buffer-pump discriminator rig; NOT in smoke; report
  tool `tools/bondbody_report.py`. Uses the BOND lattice filler with `latticeBonds=0`
  («gas with tags») — `UniformFill` does not stamp `bond_tag`, formation stays dead
  (owner ruling 2026-07-27: not a bug to fix — use the lattice filler). NOTE (solid
  authoring S1, 2026-07-28): RUNTIME spawns DO stamp fresh tags now — worldgen fillers
  are the only tagless producers left
- **`solidauth`** — solid authoring gates (A: birth tags; B: spawned matter forms at
  the window; C: spawn-with-bonds — chain graph == request, auto hex == window sweep,
  reject matrix, 1000-update stability; D/F: determinism ×2; E: removal discipline —
  same-update partner-half drops; G: BondZone seam weld + expiry in a formation-off world);
  IN SMOKE_SET (owner 2026-07-28; full run ~6 s)
- **`bondseam`** — a bond ASTRIDE a domain seam with ONE side away (added 2026-12-17). A cold
  auto-bonded 8×6 Water patch on the x = 0 seam (117 bonds, 11 across), formation off. Legs
  B/C: camera shift — the away side leaves the ACTIVE set only (its page stays in VRAM). Legs
  D/E: the stayer pinned constant-active, camera to three far stations — the away page is
  evicted and its `.spp` file is written. While away: the stayer's catalog rows are
  byte-identical to S0 and no partner across the seam is live; after the return: pair
  multiset == S0, mirror halves, live partners back. NOT covered: thermal motion across the
  seam, a horizontal / corner seam, multi-site molecules. The disk READ has no API witness —
  only the file write is gated; check `simulation.log` for "reclaimed just-evicted page".
  Note: `bondstorage` section D does NOT reach the disk (its return reclaims the
  just-evicted pages); it gates leaving the active set, not a disk restore.
  IN SMOKE_SET (owner 2026-12-17; full run ~3 s)
- **`starsystem key=value …`** — stand for the "birth of a star system" scene (added
  2026-12-18; NOT a pass/fail test, not in the smoke set). ONE substance (Water, heat
  capacity overridden by `c=`) under F11 self-gravity (p = 2), energy buffers ON as the only
  heat sink — no thermostat. Layout "core + lanes": a central disk cloud (`core`, `cpitch`)
  collapses into the star; rectangular streams at the distances listed in `lanes`
  (alternating sides, counter-moving, `vf` × circular speed) contract into bodies in orbit.
  G comes from `vref` / `rref` (circular speed around the total mass). Writes LMOL dumps to
  `test_out/<out>_NNN.bin`; `tools/starsystem_view.py <prefix> all --track` lists the bodies
  per dump, `--sheet out.png` renders frames. The argument table is at the top of
  `SimTests/scenarios/starsystem_test.cu`. What the runs of 2026-12-18 showed (10 000
  molecules): without buffers the gas ends 3–6 ε hot and nothing condenses; `c = 100` at
  `vref = 3` freezes everything into rigid lumps that stick; `vref = 6` with `c = 25…50`
  gives a round fluid star and solid-to-melting planets; planets heavier than ~2 % of the
  star on orbits closer than ~2.4× apart scatter each other (Hill spacing); a stream that
  starts closer than ~1.35 core radii is thrown onto an eccentric orbit by the collapse.
  Reference run (`A3`): `starsystem energy=1 vref=6 pitch=3 aspect=3 vf=0.95 c=50
  cpitch=2.0 core=0.96 zone=38 lanes=460,1060 updates=400000` — star 95.2 % (T 33–34) +
  two planets of 187–196 molecules for the whole run, the inner between 328 and 475 A
  (star radius ~173 A), the outer between 981 and 1080 A; L/L0 = 1.003; ~7 min at
  1.4–1.8 ms per update. Lengths scale as sqrt(n) (`rref`, `lanes`, `zone`); at 100 000
  one update costs ~15 ms, at 300 000 ~45 ms (power-capped laptop GPU, two runs sharing
  it). The client scene is `StarSystemDemo` in ParticleCraft (molecule `Stardust` of the
  shared catalog, `c = 100` since the second pass).
  Second pass, same day — NOTHING pre-placed: the default layout (`core=0 shape=rect`) with
  two uniform streams at `v=21.3` (1/3 of the velocity limit), runs `s2_*`. The integrator
  clamps speed at the limit (energy is lost there); 0–5 % of the molecules touch it for a
  moment at the collapse. Findings at 10 000 molecules, `c=100`, `sep=2`:
  `aspect=1 pitch=5.4..5.6 b=0.4` — the overlapping 80 % stop each other and fall into the
  star (80–90 %, T ≈ 400, i.e. ~18× the melting point, held by gravity), the free edges
  curl into 2–5 bodies of 2–8 %; `vref` 22–25 throws them to the zone wall, 26–26.4 keeps
  them longer (one usually returns and is swallowed), 28 and above gives one ball; the
  outcome changes with `seed`. `aspect=0.33 pitch=3 b=0.3 vref=20..24` — a star (90–95 %)
  with two arms of hot gas (local T ≈ 300) that fall back, no bodies. `b=1` — 42 % + two
  bodies of 25–29 %; `b=2` — two equal balls. Shocked gas never condenses (the buffers take
  at most c/(3+c) = 97 % of the heat); bodies come only from stream edges that were not
  shocked. The same short streams at `v=7.1 vref=7.33` stick into one ball (98.8 %, T 40).
  A whole-zone thermostat (`cool=0.0003..0.001 tcool=0.5`) gave no bodies either and cost
  angular momentum (L/L0 = 0.84 and 0.50 after 30 000 updates).
- **`bondreact`** — bonds × reactions gates (A: init — formerly В7; B: IN-PLACE RUSTING —
  tag set/graph/body positions unchanged across mutations, types converted; C: products
  tagged + EXACT liq anchor on an isolated micro-pair (liq == f(e) bit-for-bit,
  host mirror); D: structural integrity of the catalog after E3; E: determinism ×2);
  IN SMOKE_SET (owner 2026-07-28; full run ~2.2 s)
- **`bondinherit`** — inheritance (A: validator caps; B: reparameterization — the bond
  survives the mutation, deepening of the well is booked as credit; C: cold etchants hold
  by DEBT; D: fast ones pay the debt — obituaries clean up without zombies IN THE SAME update; E: stand
  jerk Δσ +0/+12/+24% — cap 0.25 confirmed; F: etching across a domain seam ×2);
  IN SMOKE_SET (owner 2026-07-28; full run ~3.3 s)
- **⚠️ TWO TEMPERATURE SCALES (2026-07-27).** Thermostat zone/brush targets and worldgen
  `temperatureFactor` are SPEEDS (`target_kin = target²`, tools_state.h); melt windows
  `{T_lo, T_hi}` are T_buf = E_buf/c units. The exchange EQUIPARTITIONS buffers to
  T_buf ≈ ¼·m·v_rms² (measured ~3%; condensed in-window phase ≈ ×0.53 of that). To park
  material at window temperature T set the zone target **v = 2·√(T/m)** (mixtures: mean
  mass). NEVER copy window numbers into a thermostat target — the old `t_hi + 4` idiom
  overheats ×(m·T/4) and reads as a slow unbounded «buffer pump» (bondbody worklog entry)
- No formal test framework (no GTest/Catch2); tests are functional smoke tests
- **Determinism invariants (D1/D2, 2026-07-07).** The plain pipeline is bit-exact
  reproducible for the SAME binary on the SAME GPU architecture under a FIXED command
  schedule (sequence of make_step / camera / zone / settings). Cross-process bit
  comparisons are now VALID under those conditions — `SimTests.exe determinism`
  (in-process ×2, `dump`+`cmp` for cross-process) is the gate and lives in the smoke
  set. Historical note: pre-D1 the chunk-sort scatter drew slots via racy `atomicAdd`
  (in-chunk order differed every run); D1 made the layout CANONICAL (counting rank
  over state bits — `segment_rank` in `physics/helpers/segment_sort.cuh`), D2 made
  acceleration accumulation int32 fixed-point (associative — order-free).
  - **SCOPE**: the guarantee covers the PLAIN pipeline — all host-gated features
    (thermostat/fields/coulomb/reactions/mech objects) dormant, non-overflowing runs.
    Enabling a gated feature currently VOIDS it (their internal float atomics/
    compactions are catalogued in the qa_determinism_plan Phase F table — per-module
    path in; mech is designed near-deterministic, audit pending).
  - **Rules for future code**: no float atomics into simulation state; no
    arrival-order compactions on layout paths (canonical rank or scan instead); new
    writers into the acceleration accumulators go through the `encode_accel`/
    `encode_ang_accel` helpers (`acceleration_helpers.cuh`); any kernel touching
    layout or accumulation must keep the determinism smoke entries green.
  - The in-process self-variance methodology (freeze prep via `SimAPI_DebugPrepareLJ`,
    dump twice, `cmp`) remains for isolating the LJ pass. Related design facts:
    content spawn uses deterministic CPU-ordinal slots; reaction identity hashes
    POSITION BITS, not slot indices.
  - **Goldens** (`SimTests.exe golden record|check <name>`, lz4 dumps committed in
    `SimTests/goldens/`; NOT in smoke — manual/nightly): a golden may only be
    REGENERATED by a commit whose message explains WHY the physics changed; a failing
    `golden check` without such an explanation is a regression, full stop.
    `saveloadeq` proves a saved world resumes bit-exactly (save at n1, both sides
    run n2, compare).

## Profiling
- NSight Compute for kernel-level profiling (occupancy, memory, throughput)

## Code Conventions

### Naming
- **Namespaces**: `snake_case`, nested; root `particle_craft`, then layer (`core`, `physics_engine`, `orchestration`, etc.)
  - Configs: `particle_craft::core::config::{physics, base, lj, molecules, domains}`
  - Physics: `particle_craft::physics_engine::lj::integration`, `...::molecules::integration`, etc.
  - Kernel framework: `particle_craft::kernel_launcher`
- **Types/Structs**: `PascalCase` (`LJInteractionOperation`, `SharedLayout`, `DomainWorkspace`)
- **Type aliases in operations**: `using Data = KernelDataSet;`, `using GridMap = ...;`
- **Variables/fields**: `snake_case` (`total_win_lj`, `domain_idx`, `sh_force_x`)
- **Member fields**: `m_` prefix (`m_ptr`, `m_size`)
- **Constants**: `UPPER_SNAKE_CASE` as `static constexpr` (`BLOCK_SIZE`, `WINDOW_LJ_LIMIT`, `TIME_STEP`)
- **Kernel operations**: `PascalCase` struct name (`LJInteractionOperation`, `BuildBasePairListOperation`)
- **Template parameters**: `PascalCase` (`PartCount`, `MaxParts`, `LayoutT`, `Columns`, `Rows`, `AdditionalLayers`)
- **Methods/functions**: `snake_case` (`latest_count()`, `spawn_molecules()`); the extern "C" `SimAPI_*` exports keep their ABI names
- **Files**: `snake_case`; numeric prefix ONLY where it orders siblings inside a phase directory (`0_collect_leaving_molecules_operation.cuh` in `physics/molecules/prep/`) — a lone pipeline/op in its directory carries no prefix

### File Organization
- **`.h`** — pure C++ headers (configs, data structures, utilities, host-only code)
- **`.cu`** — CUDA source with implementation (compiled by nvcc)
- **`.cuh`** — CUDA kernel operations and pipelines (header-only, `__device__`/`__global__` code)
- All files use `#pragma once`
- Pipeline files: `*_phase.cuh` or `*_pipeline.cuh`
- Numbered prefix (`0_`, `1_`, ...) only for pipeline ordering within a phase directory

### Code Style
- **Indentation**: tabs (not spaces)
- **Braces**: opening brace on same line for functions/methods, Allman style (new line) for namespaces/classes
- **Namespace closing**: no comment after `}` (just `}`)
- **Namespace declaration**: short form `namespace a::b::c {` everywhere (normalized in Block 6d)
- **Comments**: mix of Russian and English; Russian for explanatory comments, English for section headers
  - Section dividers: `// ============================================================================`
  - Block comments for config sections: `/*********/` style
- **CUDA qualifiers**: `__device__ __forceinline__` on device helper functions
- **Operation struct pattern**: static struct with `using Data`, `using GridMap`, `static constexpr` sizes, `static void process(const Data&, int)`
- **Shared memory**: `SharedLayout<Slot<T, COUNT>...>` (`kernel_launcher/shared_memory_layout.cuh`) — one slot list derives aligned offsets + `DYNAMIC_SHARED_MEMORY_BYTES`
- **Move semantics**: classes managing GPU resources use deleted copy, enabled move
- **Concepts (C++20)**: used in kernel framework (`OperationConcept`, `GridMapConcept`, `TraversalConcept`)

### Config Constants Pattern
```cpp
namespace particle_craft::core::config::{section} {
    static constexpr float CONSTANT_NAME = value;
    static_assert(CONSTANT_NAME > 0.0f, "description");
}
```

## CRITICAL: Adding Files to Project

**When creating a new file in `Sim/`, ALWAYS update both:**

1. **`Sim/Sim.vcxproj`** — add to appropriate `<ItemGroup>` with the
   directory-relative path:
   - `.h` / `.cuh` (header-only) → `<ClInclude Include="physics\lj\prep\file.cuh" />`
   - `.cu` (compiled) → `<CudaCompile Include="dir\file.cu" />`
   - `.cpp` (compiled) → `<ClCompile Include="dir\file.cpp" />`

2. **`Sim/Sim.vcxproj.filters`** — filters MIRROR the physical directories
   since Block 6a: the `<Filter>` value is simply the file's directory path
   with backslashes (e.g. `physics\lj\prep`). If the file starts a NEW
   directory, also add a `<Filter Include="...">` declaration with a fresh
   GUID for it (and each new parent level).

**The same rule applies to `InfiniteGpuWorld/`**: register new files in
`InfiniteGpuWorld/InfiniteGpuWorld.vcxproj` + `.filters` (filters: `core`,
`active`, `storage`; the facade files sit at the root with no filter).
**And to `GCore/`** (`GCore/GCore.vcxproj` + `.filters`) — but read the
admission rules in `GCore/README.md` first: nothing goes there "for future use".

**Without these entries, VS2022 will not compile the new file.**

## Communication
- Respond in Russian, code/docs in English
- Use extended thinking for architectural decisions
- When modifying kernels: always verify shared memory usage and thread block alignment
