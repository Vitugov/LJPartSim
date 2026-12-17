# ICE (diesel) — Implementation Worklog

*Goal of the stage: a scene in Unity with a working internal combustion engine —
a diesel, compression self-ignition, driving a mech shaft into rotation.*

*Design anchor: `memory/project-ice-engine-design` (the revision of 2026-07-28
SUPERSEDES the original sketch of 2026-07-10 with a Scotch yoke). Related docs:
`mech_v2_design.md`, `solid_authoring_design.md`, `bond_links_design.md`.*

*Working mode: step by step, a step starts only on the owner's go-ahead;
deviations from the letter of the plan are flagged immediately (a standing rule).*

---

## 0. Agreed design (2026-07-28)

**Kinematics — a classic slider-crank mechanism** (not a Scotch yoke): a joint = a mech body with the mask
`THETA` and payloads in BOTH layers. The piston in layer A, the pusher (connecting rod) in
layer B, two joints: piston↔pusher, pusher↔crank.

**A unified rig "a pin in a closed pocket"**: a ring molecule
(6 sites, pitch 1.122σ = r_min, the same material as the body) in a pocket-hole
of 7 single-site molecules. The roles differ only by the mask and the pocket size:

| Role | Mask | Pocket | Purpose |
|---|---|---|---|
| Anchor nail | {X,Y,Θ} | for 7 nodes (splined) | nail the body to the world |
| Joint | Θ (X,Y free) | larger, ~round | free rotation |
| Main axis | {X,Y} (Θ free) | for 7 nodes (splined) | transmitting the drive torque |

**Cold bodies = WCA** (NO attraction, the liq blend suppresses the LJ tail). What holds is not
cohesion but the CLOSEDNESS of the pocket; welding (BondZone) is not needed. A single nail does not
fix rotation → at least 2, better 3-4 along the perimeter. Play is unavoidable
(at the equilibrium fit the force is exactly 0) — measured by gate Э2.

**Choosing the "pin/pocket" pair — arithmetic, not search**: σ is a parameter
of the substance, a separate type "pin material" with a fitted σ matches any pair
(the owner's decision 2026-07-28; removes the risk "the naive numbers do not converge").

**The aperture = an INTERLAYER tunnel** (checked against the code: `sim_api.h` §mech,
`tunnel_weigh_operation.cuh`): a jump to the same (x, y) of the OTHER layer, p grows with the
|acceleration| of the molecule, the exchange is TWO-WAY, bound (О9) and skin molecules do not jump.
NOT a spatial portal. Hence the layout:

* **layer A** — cylinder, piston, crank, main axis;
* **layer B** — pusher, the tank under the intake window, the exhaust pit under the exhaust window;
* **valve v1** — the client CREATES/DELETES a materialless tunnel (full
  mask, zero payloads) by the shaft angle from telemetry. Engine edits: zero.

**New APIs (agreed, execution at Э5.5)**: a persistent despawn zone =
a full analogue of `RemoveMolecules` every update, WITHOUT filters ("we divert to
a separate place"); a density-maintenance zone = ONE whole domain, counting all
molecules of the domain, proportions by spawn probabilities, single-site gases/liquids,
the mean filling density from the fractions. The pump pumps energy — accepted
deliberately (the energy meter ceases to be a measure of the cycle efficiency).

**Owner's goals**: timing — fit within 10 s/revolution, longer is acceptable; diesel —
we want an honest compression self-ignition.

## 0.1 Ladder of stages

| Stage | What | Gate |
|---|---|---|
| **Э0** | Client revision after a month of changes | build + two-layer render + smoke of the new APIs in the Editor |
| Э1 | Jig: drawing, calculation of pin/pocket pairs | the part assembles, survives save/load |
| Э2 | Material, walls, nails | leak table + backlash/deflection |
| Э3 | Piston in the cylinder | stroke without jamming, blow-by within norm |
| Э4 | Shaft, flywheel, starter, brake | ω by the law I/c, w_mech closed |
| Э5 | Slider-crank mechanism without chemistry (motor mode) | 10 revolutions by the drive, joints do not jam |
| Э5.5 | Per-domain counter, mixture regulator, despawn zone | the density in the tank holds |
| Э6 | Flash from compression | reproducible self-ignition, body intact |
| Э7 | Gas exchange: tank/pit in layer B, valves by shaft phase | the cycle repeats by itself |
| Э8 | Start-up | ≥5 revolutions without the starter |
| Э9 | Scene in Unity | save + gauges + starter button |

---

## Э0. Client revision

*Started 2026-07-28 on the owner's command. Context: Unity had not been launched for ~a month,
in that time mech v2, solid authoring, bonds×reactions,
Б′ blend+latch were merged into the library.*

### Э0.1 Library build — PASS

`msbuild LJPartSim.sln /p:Configuration=Release /p:Platform=x64` → exit 0,
InfiniteGpuWorld.lib, Sim.dll, SimTests.exe were built. The post-build worked:
`ParticleCraft/Assets/Scripts/Plugins/LJPartSim/x64/Sim.dll` matches
`x64/Release/Sim.dll` in time and size (3 895 808 bytes, 18:45:04).

### Э0.2 SharedDefs synchronization — **FAIL (two outdated structures)**

All six `.sdef` files in `ParticleCraft/Assets/SharedDefs/` match the
repo byte for byte (the post-build copies them). But the generated C# was NOT regenerated after
two edits of `.sdef`:

**(1) `SimSettingsStructures.gen.cs` — a BREAKING ABI desync.**

| | `.sdef` (C++) | `.gen.cs` (C#) |
|---|---|---|
| `EnergySettings` | `enabled`, `exchangeBeta` | `enabled`, **`heatCapacity`**, `exchangeBeta` |
| `SimPhysicsSettings` | … `energy`, **`bond`** | … `energy` (no `bond`) |

`heatCapacity` was REMOVED from `.sdef` on 2026-07-20 (catalog schema v3, the heat capacity
moved into the substance, the owner's decision У2(б) — explicitly marked as a breaking
layout change). `BondSettings {enabled, formation}` was added AFTER the generation.

Result: `SimPhysicsSettings` in C# = 48 bytes versus 52 in C++, with the energy fields
shifted and `bond` not passed at all. `SimSettings` is passed to
`SimAPI_Initialize` BY VALUE → the library reads `exchangeBeta` from a foreign
slot, `bond.enabled/formation` — from beyond the structure boundary, while `generationSettings`
and `generalSettings` ride behind. **This is exactly the failure the owner was expecting:
in its current state the client cannot initialize the simulation correctly, and a bond world
(mandatory for the ICE) is unreachable from Unity in principle.**

**(2) `FillStrategyParameters.gen.cs` — incomplete, NOT breaking.**
`BondLatticeFillStrategyParameters` is missing (added to `.sdef` on 2026-07-27):
the bond lattice is simply unavailable from the client, the other three strategies are unaffected
(the structures are passed individually, not in a common block).

Remedy: "Tools/Regenerate Shared Structs" in the Editor (the generator is
`Assets/Editor/SharedStructGenerator.cs` + `StructParser.cs`), then compile.
The C# code nowhere refers to `heatCapacity` (grep over `Assets/Scripts` — only
the declaration in the `.gen.cs` itself), so regeneration will break nothing.
A separate leftover: `SimulationSettings.cs` will have to be taught to fill `bond`.

### Э0.3 Library smoke — PASS (23/23)

The second run of `SimTests.exe smoke` — **SMOKE RESULT: PASS, exit 0**, all 23
scenes green: shmem, saveload, playpause, constactive, genhook, rebuildproto,
memcheck, determinism ×4, mech 5 (39.5 s), tracked, bondstorage, bondrupture,
bondformation, bondlatch, solidauth, bondreact, reactions, energyledger,
energymeter. The full run ~104 s.

⚠ The first run aborted after `bondlatch` (exit 255, no final table,
the next child did not start; everything passed before the abort — PASS). `solidauth`
in a separate run immediately gave 101/0 PASS. It did not reproduce on repeat →
recorded as a ONE-OFF FLAKE of the child process launch, not as a defect.
If it recurs — dig in (candidates: a race on `test_out/`, a GPU resource).

### Э0.4 Static revision of the client

What was checked against the code without the Editor:

* **two-layer render — present**: `CompactParticleUnlit.shader:130` parses
  bit 15 of the packed field (`layerBase = (packed & 0x8000) ? 0.0 : -2.0`),
  the layout matches `unity_buffer_filler.cu`. A visual check in the Editor is
  still needed;
* **two-layer is on by default**: `SimulationSettings.cs:22`
  `simulateTwoLayers = true`;
* **❗ the client cannot enable the features the ICE needs**: `PhysicsSettingsHelper.cs`
  fills EXACTLY one field — `gravity`. Everything else goes as zeros, i.e.
  `fields`, `coulomb`, `energy`, **`bond`** are off. Even after the structures are regenerated a
  bond world cannot be assembled from Unity until the helper is taught to fill
  `BondSettings{enabled, formation}` and `EnergySettings{enabled, exchangeBeta}`;
* **DllImport wrappers are missing** (absent from `SimPlugin.cs` entirely):
  `SimAPI_SetReactions` / `ValidateReactions` / `GetReactionsJson` (needed at
  Э6 — the diesel chemistry), `SimAPI_SetEnergyMeter` (gauges), `SimAPI_SetGravityG`,
  `SimAPI_GetMaxFillDensity` (needed by the mixture regulator at Э5.5).
  Already wrapped and ready: mech v2 entirely, spawn with bonds, `RemoveMolecules`,
  `AddBondZone`, thermal zones/brush/hand, constant-active, save/load.

### Э0 — result and what remains with the owner

| Item | Status |
|---|---|
| Release build + post-build copy into ParticleCraft | PASS |
| Library smoke 23/23 | PASS |
| `.sdef` in sync with the repo | PASS |
| Generated C# in sync with `.sdef` | **FAIL** — Э0.2 |
| Two-layer render (statically) | PASS |
| The client can enable bond/energy | **NO** — a leftover of Э1 |
| Wrappers for reactions/meter/GetMaxFillDensity | **NO** — a leftover of Э1 |

Requires the Editor (I cannot launch Unity):
1. "Tools/Regenerate Shared Structs" → regenerate the `.gen.cs`
   (cures the breaking desync Э0.2), then compile Assembly-CSharp;
2. a scene run: start/pause/step/save/load, render, FPS;
3. a visual check of the two-layer world (both layers visible, the back one deeper);
4. a smoke of the new APIs from the client: spawn with bonds, `RemoveMolecules`,
   `AddBondZone`, `AddMechBody` + drive + telemetry.

Items 2–4 make sense only after 1 — before regeneration
`SimAPI_Initialize` receives a shifted structure.

### Э0.5 The owner's Editor run (2026-07-28) — items 1-3 PASS

The owner performed the regeneration, the compilation and the scene run. Checked by me against
artifacts, not on the owner's word:

* all six `.gen.cs` were overwritten (19:16). `EnergySettings` is now
  `{enabled, exchangeBeta}` (the superfluous `heatCapacity` is gone), `bond` appeared in
  `SimPhysicsSettings`, `BondLatticeFillStrategyParameters` in
  `FillStrategyParameters.gen.cs`. **The desync Э0.2 is closed;**
* `Editor.log`: NOT A SINGLE match for `Exception` / `error CS` /
  `DllNotFound` / `EntryPointNotFound` / `Assertion`. Compilation and Play went
  cleanly;
* the log contains `FlowFill: type = 0, densityFactor = 0.500000, flowSpeed =
  31.799999` — worldgen worked, i.e. `SimAPI_Initialize` accepted the already
  CORRECTED structure and the simulation started.

**Item 4 (calling the new APIs from the client) is DROPPED and absorbed by Э1** — under the
agreed strategy "assembly = save" the client does not need a UI for spawning with bonds:
its role is to load a ready save, show the world and provide drives. The first
honest test of this path = loading the save that the Э1 jig will produce.

**Э0 CLOSED (continued below).** The library is healthy (23/23), the client compiles and starts,
the only failure found (the breaking ABI desync) is cured. The known leftovers of Э1 remain:
`PhysicsSettingsHelper` does not enable bond/energy;
there are no wrappers for reactions / energy meter / `GetMaxFillDensity` / `SetGravityG`.

---

## Э1. Jig

### Э1.2 Geometry "pin in a pocket" — CLOSED, no σ fitting was needed

Tool: `SimTests/common/engine_geometry.h` (host arithmetic, no GPU) +
the scene `SimTests.exe engine geom`. The combination mirrors the engine
(`lj_force_math.cuh:35`): σ_ij = (σ_i+σ_j)/2, ε_ij = √(ε_i·ε_j). The stand
material: σ = 3.0, ε = 40 → lattice pitch a = 2^(1/6)·σ = **3.3674 Å**.

Metrics: the minimum clearance with a classification (seated = contacts EXACTLY at
equilibrium / clearance / interference), the rotation barrier (max−min of the energy over a
full revolution), the radial stiffness, the resisting force at displacements
0.05a / 0.10a / 0.20a. The ring radius is chosen by bisection — the largest one that is
clear of the wall AT ANY angle.

| Fit | Sites | Pocket | R | Clearance | Rotation barrier | Radial k | Resist. @0.1a |
|---|---|---|---|---|---|---|---|
| **spline 6-in-7** | 6 | 7 nodes | 1.000a | seated | **7253.7 K** | 1274.9 K/Å² | 952.8 K/Å |
| bearing 7-in-7 | 7 | 7 nodes | 0.732a | clearance | 0.000 K | 120.5 K/Å² | 21.9 K/Å |
| **bearing 11-in-13** | 11 | 13 nodes | 1.000a | seated | **0.000 K** | 150.3 K/Å² | 327.7 K/Å |
| bearing 13-in-13 | 13 | 13 nodes | 1.000a | seated | 0.000 K | 148.9 K/Å² | 289.9 K/Å |

**The main conclusion — one fit, a different number of teeth.** Both the spline and the bearing
seat IDENTICALLY: a ring of radius R = a, the sites lie exactly in the lattice nodes,
all contacts exactly at r_eq (WCA = 0). The difference is only in the number of sites:
* 6 sites are **commensurate** with the 6-fold symmetry of the wall → on rotation the sites
  leave the nodes and butt in: barrier 7253 K = SPLINE (main axis, nail);
* 11 or 13 sites are **coprime** with six → at any angle the minimum
  distance stays ≥ r_eq, the energy is IDENTICALLY zero: barrier 0.000 K =
  BEARING. The fit is still seated, i.e. THERE IS NO FREE PLAY — a displacement
  from the center immediately meets 150 K/Å².

Consequences:
1. **There was no need to fit the pin's σ** — the lever "number of sites + pocket size"
   was enough. The whole engine is made of ONE substance, which removes both the question of
   combination and the extra type in the catalog. (The σ lever stays in reserve.)
2. **A correction to the design**: the joint pin is a ring of **11 (or 13)
   sites in a pocket of 13 nodes**, not 6-in-7 as in the revision §0. The anchor nail and
   the main axis stay 6-in-7 (the barrier is needed there). The `PER_MOLECULE_LIMIT`
   = 16 sites is respected, a margin of 3 sites.
3. **A correction to my own wording "play is unavoidable"** — it is wrong. In a seated
   fit the force is zero, but the STIFFNESS is not: the contact enters
   WCA instantly on a displacement. There is no free play in either the spline or the bearing; only
   the elasticity is compliant (1275 versus 150 K/Å² — the bearing is 8.5 times softer, which
   is logical: its wall is farther).
4. The rings are "sealed": the pitch of the sites along the ring is 1.6–3.4 Å against the contact
   3.367 Å — gas will not pass between the sites.
5. The 7-in-7 variant (auto-radius 0.732a, clearance) is the only one with genuine
   PLAY: at 0.05a the resistance is exactly 0. As a bearing it is worse than 11-in-13 in
   every respect; kept in the table as a counterexample.

Scene gates (4/4 PASS): 6-in-7 seats exactly in the nodes; the spline barrier ≥ 100× the bearing
barrier; the bearing pocket is radially stiff; both fits resist
displacement.

### Э1.1 The jig catalog — CLOSED

`SimTests/common/engine_blueprint.h`, the function `catalog_json()`. ONE atom "P"
(mass 12, σ 3.0, ε 40, bond {eps_B 120, ᾱ 6}) and three molecules:

| id | Name | Sites | Role |
|---|---|---|---|
| 0 | `Part` | 1 | structural material |
| 1 | `PinSpline` | 6 on R = a | spline: anchor nail, main axis |
| 2 | `PinBearing` | 11 on R = a | bearing: the connecting-rod joints |

All three are **bondable** with a common melt_window {4, 12} — this is not cosmetics but a load-bearing
decision: `liq` is computed PER MOLECULE, and the weight of a pair is the MEAN of the two
(`bond_liq_pair`, `bond_dict_lookup.cuh:96`). A non-bondable pin would have liq ≡ 1,
and a "cold part ↔ pin" pair would give liq_pair ≈ 0.5, i.e. HALF of the
attracting LJ instead of a pure WCA — the whole geometry of Э1.2 would have been computed on the wrong
branch. Bondable + cold = liq 0 on both sides = a pure WCA.

**FOR THE SAME REASON formation is SWITCHED OFF in the engine worlds** (`bond.formation = 0`).
At R = a every pin↔wall contact stands exactly at 1.122σ, which lies
INSIDE the formation window σ..√2σ: a world with formation = 1 would have welded the pin to the pocket
on the very first update, and the bearing would cease to be a bearing. Bonds in the
engine come from exactly two places — the birth bonds of the spawn batch and an explicit
BondZone. As a side effect this also gives predictability: nothing welds by itself.

### Э1.3/Э1.4 Assembler and the first part — CLOSED

`engine_blueprint.h`: `PartRect` (a rectangle of triangular-lattice nodes) +
`Pocket` (a recess) → `part_nodes()` → `spawn_part()` = ONE atomic batch
`SimAPI_SpawnMolecules(..., autoBonds = 1)`. The lattice pitch a = 1.122σ lies exactly
in the formation window, therefore autoBonds derives the six-bond graph by itself — an explicit list
of bonds is not needed. `snap_to_part_lattice()` seats the pockets on real nodes
(otherwise the recess is crooked and the pin does not seat). A nail is placed with
`SimAPI_AddMechBody(mask 7 = X|Y|Θ, typeFront = PinSpline)`.

The scene `SimTests.exe engine build [g] [nails] [updates] [rows]` — the gate is
DIFFERENTIAL: the same slab is built twice, with nails and without, in a world
with gravity. The time profile (8 slices) distinguishes "settles" from "creeps",
and the number of bonds and the dimensions are counted along the way.

**Working point (g = −0.5, slab 14×5 = 56 molecules, 2 nails, 400 upd), 12/12
PASS:**

| Leg | COM displacement | Drift 1st/2nd half | Y extent | Bonds |
|---|---|---|---|---|
| with nails | 0.165 Å | 0.416 → 0.251 (×0.60) | 11.67 → 12.83 | 113 → 113 |
| without nails | 4.080 Å | 1.040 → 3.040 (×2.92) | 11.67 → 11.76 | 113 → 113 |

The nailed slab SETTLES (oscillates around equilibrium, the drift decays), the
free one falls with uniform acceleration as a rigid body (the extent is constant — the body does not
fall apart, which is itself a check of the autoBonds graph).

**Load-capacity measurement (a side one, this is already an input into Э2):**

| g | Nails | Slab | Result over 800 upd |
|---|---|---|---|
| −0.2 | 2 | 14×5, 56 mol | HOLDS, drift ≤ 0.17 Å, extent stable |
| −0.5 | 2 | 14×5, 56 mol | HOLDS, drift 0.20 Å |
| −1.0 | 2 | 14×5, 56 mol | FLOWS: COM −2.2 Å and growing, extent 11.7 → 15.6 |
| −1.0 | 4 | 14×5, 42 mol | TEARS: extent → 38 Å, bonds 60 (1.43/mol — a sieve) |
| −1.0 | 4 | 14×9, 98 mol | FLOWS: extent 23 → 49 Å, bonds 220 → 216 |

Conclusions that go straight into Э2:
1. **The material limit lies between g = 0.5 and 1.0** for this slab. At g = −1
   the lattice FLOWS (stretches by 30-100%) almost WITHOUT breaking bonds — this is not a rupture
   but the softness of the Morse bond at eps_B = 120. Cured by raising eps_B (it will run into
   `STIFFNESS_BUDGET` and dt) or by lowering the scene gravity.
2. **A pocket costs strength**: 4 pockets of 7 nodes in a five-row slab eat
   40% of the nodes and drop the connectivity to 1.43 bonds/molecule. A rule: a pocket must
   have ≥2 rows of material around it, i.e. a part with one row of pockets needs
   at least 7 rows.
3. Thickness by itself does NOT save under overload (14×9 at g = −1 flows
   the same) — first the material, then the geometry.

### Э1.5 Save/load round trip — CLOSED

`SimTests.exe engine save`, 10/10 PASS: assemble a slab + 2 nails → 60 upd →
`SimAPI_Save` (waiting for the background write) → `Shutdown` → `SimAPI_Load`
(self-contained: the catalog and settings are read from the folder) → comparison.

| | before | after |
|---|---|---|
| `Part` molecules | 56 | 56 |
| bonds | 113 | 113 |
| mech bodies (`GetMechObjects`) | 2 | 2 |
| COM | (−0.051, 0.291) | (−0.051, 0.291) |

The pose matched to 0.001 Å. **The delivery path into Unity is confirmed**: a world assembled by the
jig travels into the client whole in a single save — together with the matter, the bond graph
and the mech registry.

### Э1 — result

The jig works: drawing → atomic bond batch → mech rig → save.
Command: `SimTests.exe engine geom | build [g] [nails] [updates] [rows] | save | all`.
New files: `SimTests/common/engine_geometry.h`, `SimTests/common/engine_blueprint.h`,
`SimTests/scenarios/engine_test.{cu,h}` (registered in vcxproj/filters/main.cpp).

Leftovers of Э1 that were NOT done (deliberately): the drawing so far lives as C++
structures, not JSON — the format still changes with every step, a JSON parser
makes sense to introduce once it settles (a deviation from the plan, flagging it); the client
part (the reactions/meter wrappers, enabling bond/energy in
`PhysicsSettingsHelper`) is untouched — it will be needed by Э9.

The owner's decision 2026-07-28: **we do NOT add `engine` to SMOKE_SET** (a stand, not
a regression gate). Also there: g = −1 recalculated ≈ the gravity at the surface of a
neutron star, so the "seepage" of a solid body under it is not a material
defect but honest physics; a high g is useful (fast settling, spectacle),
a balance is needed.

---

## Э2. Material and tightness

Stand: `SimTests.exe engine box [updates=600] [eps_B=480] [gas_c=1]` — a closed
vessel of 20×16 nodes, filled with gas, gravity OFF (tightness is not a test
for sagging). The leak is counted GEOMETRICALLY (gas beyond the wall's outer extent), not
by "vanished" molecules: an escaped molecule is alive, just outside. Along the way
the wall bulge, the number of bonds and the mean gas velocity are measured.

Gas was added to the catalog as type 3 `Gas` (σ 2.7, ε 25, m 4, **not bondable**).
A reminder from Э1.1: the pair "non-bondable gas (liq 1) ↔ cold wall (liq 0)"
goes at liq_pair = 0.5, i.e. the gas half-STICKS to the wall. For
tightness this is a plus.

### Э2.1 Sweep "wall thickness × gas velocity"

eps_B = 120 (the original material), 600 updates:

| Wall | v=2 | v=4 | v=8 |
|---|---|---|---|
| 1 row | 0%, bulge +1.80 | 0%, bulge +4.28 | **35.6%**, bulge +16.0, bonds 70→57 |
| 2 rows | 0%, bulge +0.23 | 0%, bulge +1.48 | 1.5%, bulge +8.41, bonds 258→256 |
| 3 rows | 0%, bulge +0.11 | 0%, bulge +0.68 | 0%, bulge +2.66, bonds intact |

eps_B = 480 (the working material), 600 updates:

| Wall | v=2 | v=4 | v=8 |
|---|---|---|---|
| 1 row | 0%, bulge +1.73 | 0%, bulge +4.70 | **27.9%**, bulge +13.6, **bonds INTACT** |
| 2 rows | 0%, bulge +0.14 | 0%, bulge +0.83 | **0%**, bulge +3.86, bonds intact |
| 3 rows | 0%, bulge +0.11 | 0%, bulge +0.36 | **0%**, bulge +1.01, bonds intact |

**The leak mechanism is not rupture but PERMEABILITY FROM STRETCHING.** At eps_B = 480
a one-row wall at v = 8 loses NOT A SINGLE bond, but is blown out like a bubble by
13.6 Å: the neighbours move apart so far that a gap wider than σ opens between them, and
the gas passes through an intact lattice. Hence the rule: a thin wall does not "tear" —
it "breathes", and this is cured by stiffness (eps_B) and thickness, not by a strength margin.

### Э2.2 Material passport

**The eps_B lever (slab 14×5 on 2 nails, g = −1.0, 800 upd):**

| eps_B | COM displacement | Drift 2nd/1st half | Y extent |
|---|---|---|---|
| 120 | 2.24 Å and growing | — (flows) | 11.7 → 15.6 |
| 240 | 0.370 Å | ×0.57 | 11.7 → 13.1 |
| **480** | **0.111 Å** | **×0.10 (stands firm)** | 11.7 → 12.8 |

**The eps_B ceiling = between 12000 and 24000** (12000 accepted, 24000 rejected — at
ᾱ = 6, σ = 3, m = 12; cut by `STIFFNESS_BUDGET`/the validator). The working 480 has a
25-fold margin — the stiffness can be raised further if the flash requires it.

**Result of the passport (normative numbers of the jig):**
* structural material: σ 3.0, ε 40, m 12, **eps_B 480**, ᾱ 6, c 10,
  melt_window {4, 12};
* **the body wall — 2 rows** (tight up to v = 8 with zero bond loss);
  3 rows where we expect the flash (the bulge is three times smaller: 1.01 versus 3.86);
* nails: 2 pcs. on a part of this size hold it at g = −1 (load
  56 × 12 × 1 ≈ 672 K/Å) — the "deflection" gate is closed indirectly, a separate
  stand was not needed;
* the working scene gravity: −0.5 (the Э1 gate); −1.0 is admissible on material 480.

### Э2.3 Heat capacity of the working gas — a finding

The gas loses velocity before our eyes: at c = 10 the mean |v| falls 8.0 → 2.4 over 600
updates. Part goes into its own buffers (the X1/X2 exchange equipartitions the
kinetics into e_int the more eagerly, the larger c is), part into the wall, which at
c = 10 and hundreds of molecules is practically an infinite heat sink.

Comparison at v = 8, wall of 2 rows, eps_B 480:

| gas c | <\|v\|> after 600 upd | bulge |
|---|---|---|
| 10 | 2.69 | +3.86 Å |
| **1** | **3.49 (+30%)** | **+6.71 Å (presses harder)** |

Therefore **the working gas was switched to c = 1** (the `catalog_json` default), which directly
corresponds to the normalization doctrine ("the working gas is low-c": the pressure must
remain in MOTION, where the piston sees it, and not hide in buffers).

⚠ **A risk carried over to Э6**: the wall cools the gas regardless of its c. The owner
had earlier decided that heat removal is not needed — in fact it exists and works against us:
the flash will die out into the wall. Candidates for a remedy if Э6 runs into it: a smaller
c of the wall, a smaller exchange β, a larger charge volume relative to the wall area.

### Э2.4 Revision on the owner's instruction: 6 rows, 4 nails, speeds up to 60

The owner, 2026-07-28: "Make it 6 rows. And 4 nails (2 on top, 2 on the bottom). Note that
the speeds you check at are very small — the engine can handle up to 60; the higher the speed, the faster
the piston (a side goal — a fast cycle)."

Implemented: the vessel received POCKETS IN THE WALL (`vessel_wall_pockets`) — two each in the
upper and lower belt, at mid-thickness, snapped to the nodes. The threshold `wall ≥ 5`
is hard: a pocket occupies 3 rows and requires a row of material on each side, so
2- and 3-row walls do NOT carry nails (the stand shows this: `nails 0`).
The slab in `engine build` with 4 nails was also rebuilt into two belts (it used to be 4 in
one row). The velocity sweep was raised to the engine ceiling: **8 / 30 / 60**.

**⚠ "THE HARD LIMIT OF THE ENGINE" — MY ERRONEOUS DIAGNOSIS, WITHDRAWN.**
I recorded here the conclusion "a bond batch wider than one domain (75 Å) silently loses all
bonds" on the basis of a bisection: 22 columns (72.4 Å) → 338 halves, 23 (75.8 Å) →
0. A separate task (an agent, 2026-07-28) traced the root — the conclusion is WRONG:

* it is not about the batch size and not about the domain boundary, but about the **FROZEN SKIN**:
  every OPEN edge of the active set pins the outer `FROZEN_SKIN_CHUNKS`
  = 3 chunks = **37.5 Å**, and content edits there are rejected
  (`domain_content_editor.cu:102-135`);
* the vessel stood at (0.37, 0.37) and abutted the western and southern edges. For a 3×3 zone
  from (-1,-1) the free rectangle = [-37.5, 112.5]², i.e. the limiting
  half-extent from this center is 37.87 Å → extent ≤ 75.74 Å. **The coincidence with
  the domain size (75) is an accident of the scene geometry**, not a property of the domains;
* the batch did not "lose bonds" — it **was not executed at all**: a bond batch is ATOMIC,
  one rejected molecule cancels the whole of it (`domain_content_editor.cu:156-161`).
  There was no body in the scene. What I took for a "body without bonds" was the GAS — it travels
  in a separate, non-bond batch and went through;
* the failure is silent only for the CALLER (an optimistic `SPAWN_OK` + inbox;
  the real failure happens in the owner thread after the API has already returned); there was
  an entry in `simulation.log`.

There is NO limit on the bond batch size: a body 137 Å across THREE domains
is tied together with a full graph (proven by the agent's scene `SimTests.exe spawnskin`, 13/13).
A rule: center the body in the skin-free rectangle — every open
edge of the active set eats 37.5 Å. The stand was moved to the center (37.5, 37.5).

**A LESSON FOR THE STAND**: print `landed` (the count from the DUMP), not only `accepted`
(the optimistic API reply), and gate on equality. The vessel did not exist, and the stand
showed "shell 160" and "leak 58%" — i.e. it measured the tightness of something
that is not there. The gate was added.

**FINAL SWEEP (the owner's decisions 2026-07-28: we stay at eps_B = 480,
wall of 12 rows, the target mean gas velocity after the flash v = 30).**

Vessel 38×34 nodes (126 × 96 Å) in the skin-free center, 600 upd, eps_B 480,
gas c = 1, 4 nails in the wall:

| Wall | v = 15 | v = 30 (target) | v = 45 |
|---|---|---|---|
| 6 rows | 0%, bulge +10.5 | **14.2%**, +26.9, bonds −17% | **23.1%**, +26.9, bonds −49% |
| 9 rows | 0%, +0.36, bonds intact | 0%, +14.1, bonds −8% | 1.6%, +26.9, bonds −19% |
| **12 rows** | 0%, +0.49, bonds intact | **0%, +1.08, bonds −0.1%** | **0%, +0.91, bonds −3%** |

**The owner is right: thickness replaces stiffness.** The soft material eps_B = 480 with a
12-row wall is tight at the target regime almost perfectly (a bulge of
1.1 Å, 3 bonds out of 3146 lost) and holds a margin up to v = 45. The earlier obtained
"necessity of eps_B = 6000" was a consequence of a thin wall AND the unphysical regime
v = 60 (see the velocity scale below) — both causes are removed.

**THE VELOCITY SCALE (important for all future stands).**
`VELOCITY_LIMIT = GUARD/(2·NARROW_PHASE_ITERATIONS)/dt` = (0.5·2.556)/20/0.001 =
**63.9**. Hence:
* v = 30 — 47% of the cap; for a thermalized 2D distribution with such a mean, ≈ 2.8% of
  the molecules remain beyond the cap: the tail is almost uncut. This is the working point;
* v = 45 — 70% of the cap (a margin for the tail of the flash);
* v = 60 — **94% of the cap**: almost all molecules are pressed to the ceiling, the distribution
  is truncated. The earlier runs at 60 measured the CLAMP, not the gas, and the destruction of the wall
  there is partly an artifact. Removed from the stand.
What `v` means in the stand: the MODULUS of the velocity of each molecule, the direction
pseudo-random, uniform over the circle (a deterministic hash) — i.e.
multidirectional, the total momentum ≈ 0. The initial distribution is a
delta in modulus; the Maxwellian tail builds up by collisions over the first
tens of updates.

**The historical sweep (before the revision, the vessel in the skin — THE NUMBERS ARE UNRELIABLE FOR
THIN WALLS, kept as a trace of the reasoning):**

| eps_B | wall 6 + 4 nails, v=8 | v=30 | v=60 |
|---|---|---|---|
| 480 | 0%, bulge +0.21, bonds 906 | 0%, +0.88, 901 | **10%**, +29.1, **625 (−31%)** |
| 2000 | 0%, +0.11, 906 | 0%, +0.14, 906 | 0%, +8.61, 845 (−7%) |
| **6000** | 0%, +0.05, 906 | 0%, +0.13, 906 | **0%, +1.28→+0.38, 888 (−2%)** |
| 12000 | 0%, +0.04, 906 | 0%, +0.06, 906 | 0%, +1.28, 901 (−0.6%) |

Thin walls at velocities 30–60 fly apart in any material: 2 rows at
v = 60 lose 72% of the gas and bulge by 81 Å (that is the vessel's extent — the wall
is carried away), 3 rows — 43%. **Six rows + eps_B 6000 hold v = 60 tightly**,
losing 2% of the bond graph on direct hits.

**FINAL PASSPORT (replaces the numbers of Э2.2):**
* structural material: σ 3.0, ε 40, m 12, **eps_B 480**, ᾱ 6, c 10,
  melt_window {4, 12}. The owner's decision: we do not go stiffer — a stiff bond
  PUMPS ENERGY IN; strength is bought by thickness. (For reference: the validator
  cuts eps_B somewhere between 12000 and 24000.);
* **the body wall — 12 rows**: tight at the target regime and up to v = 45,
  and carries the seats for the nails;
* mounting — **4 nails: 2 on top, 2 on the bottom** (a pair of belts holds the rotation too,
  not only the displacement);
* the working gas: σ 2.7, ε 25, m 4, not bondable, c = 1;
* slab 14×9 on 4 nails at g = −1: displacement **0.031 Å over 800 upd** —
  practically absolute immobility.

The "settles" gate was reformulated: "settles" is FIRST OF ALL an absolute
statement (the body has gone nowhere), while the ratio of the half-drifts is meaningful only
while the drift exceeds the noise. On a well-nailed slab both halves are thermal noise
(0.008 versus 0.023 Å, 0.7% of the lattice pitch), their quotient is noise/noise. The criterion
became "stands in place (< 0.25 Å) OR the drift slows down". The bar was not lowered —
the formulation was corrected.

Gates (all green): `engine box` 29/29 (including the new "the vessel actually
landed"), `engine all` 26/26, the agent's scene `spawnskin` 13/13.

**Related findings of the agent — RECORDED AS WORK FOR THE FUTURE** (the owner's decision
2026-07-28), the full analysis with the forms of the fix and the conditions to open them:
`docs/deferred_physics_fixes.md` §3. In brief:
1. an explicit bond list at `count > 65535` silently corrupts data — the index is put into
   `SpawnBondRecord.v` as `uint16_t` and wraps around (there is no cap on `count` for
   bond batches, only for autoBonds = 4096);
2. the rule "the skin eats 37.5 Å on every open edge" is formulated neither
   in `sim_api.h` nor in `solid_authoring_design.md` — for authoring this is a
   first-class fact (a 3×3 zone gives 150×150 Å of usable area out of 225×225);
3. a refusal by the capacity pre-flight is silent for the caller just like skin/OOB —
   the three paths are worth closing with one mechanism, if a receipt is made;
4. the auto-sweep of bonds is O(count²·sites²) on the caller's thread: with a cap of 4096 and
   6-site molecules this is 302 M pairs, seconds on the API thread.
The agent added a targeted diagnostic in `domain_content_editor.cu` (the message
names the coordinates and the reason of the first rejected molecule) and the scene
`SimTests.exe spawnskin`. Not committed.

---

## Э3. Piston in the cylinder

Stand: `SimTests.exe engine piston [gas_v=30] [updates=800] [bore=14] [gap_a=0.35] [rows=8]`.
A cylinder with an open top (bottom + two sidewalls, wall 12 rows, 2 nails in the
sidewalls), a gas charge at the bottom, the piston on top. The gate is DIFFERENTIAL: the same
scene without the charge — the piston must sink, otherwise the bore holds it by friction and
any numbers of the charged leg are meaningless.

### Э3.1 Lattice orientation — VERTICAL COMB (the owner's edit)

It was (Э1–Э2): straight horizontal rows, displacement along X. The vertical wall of the
cylinder was thereby TOOTHED — neighbouring rows are shifted by a/2 = 1.68 Å with a period of
5.83 Å, i.e. a "washboard" exactly along the piston stroke.

Now: `lattice_node()` — the columns are straight, the displacement is along the column
(x = a·(√3/2)·i, y = a·(j + ½(i&1))). A vertical face x = const is
a straight line with pitch a: a smooth wall. The price — the HORIZONTAL faces become
toothed, but the bottom of the cylinder slides against nothing. All generators were converted
(slab, vessel, cylinder, piston, pockets, snap).

### Э3.2 Incommensurate piston σ (the owner's edit)

`PISTON_SIGMA_RATIO = 1.18034` → σ_piston = 3.5410 Å versus 3.0 for the body,
the piston lattice pitch 3.974 Å versus 3.367 Å. The ratio of the periods is not
a short fraction, therefore along the stroke there are no positions where many piston
molecules at once fall into the pits of the wall — the same incommensurability principle that gave the
11-in-13 bearing in Э1.2. The piston received its own atom "S" in the catalog
(type 4 `Piston`), mass and ε as for the body.

### Э3.3 Gap

`PISTON_GAP_A` is given in fractions of the body lattice pitch, the piston width is derived
from the bore clearance (not from the number of columns — the materials have different pitches).
* a gap of a WHOLE column (the old fit): a tilt up to ~10°, the piston rattles;
* a ZERO gap: jams — in the control leg the piston stops sinking
  under its own weight (−0.4 Å instead of −16 Å). This cannot be done;
* working: 0.35a → in fact **1.18 Å per side**.

⚠ **The gap is QUANTIZED by the piston lattice pitch** (0.866·a_p = 3.44 Å): the requested
0.35a and 0.20a gave the same width 34.4 Å (the number of columns = floor). Fine
tuning of the gap — only via the piston σ or the bore width, not via the parameter.

### Э3.4 Results (v = 30, 800 upd, g = −0.5, eps_B 480)

| Skirt | Travel with charge | Travel without charge | Peak skew | Blow-by |
|---|---|---|---|---|
| 8 rows | **+28.9 Å** | −15.7 Å | 5.71 Å | 4 of 80 (5%) |
| 16 rows | +16.4 Å | −15.8 Å | 5.88 Å | 3 of 80 (4%) |

* the piston TRAVELS and does not jam: the control leg sinks exactly like a free
  body, the charged one raises it by a third of the cylinder height;
* the piston is INTACT (not a single lost molecule), the gas hardly passes by;
* **the skew is NOT cured by the skirt length** — 8 and 16 rows give the same peak ~5.8 Å,
  and it OSCILLATES rather than grows. In an empty bore the skew ≈ 0 (0.001 Å):
  the swaying is created by the stochastic hammering of the gas, and a free body has
  nothing to hold the angle with.

**A gate on "squareness" is DELIBERATELY NOT SET in Э3** (and this is not a softening
of the bar but its re-addressing): in the assembled engine the angle of the piston is held by the connecting-rod pin,
therefore the check moves to Э5 — onto the mechanism, not onto a free slab. The peak
skew is printed so that the assembly has something to compare against.

Gates (13/13 PASS): the piston is intact; the travel stays inside the bore; without a charge it sinks;
with a charge it stands higher; blow-by is marginal.

**The Э3 working configuration**: bore 14 columns (36.8 Å), piston 11 columns ×
8 rows (34.4 × 24 Å), gap 1.18 Å/side, wall 12 rows, vertical
comb, piston σ ×1.18034.

### Э3.5 Gap on the owner's instruction + an honest skew metric

**The gap.** The owner, 2026-07-28: "a gap of 3.67 Å on each side, without
any additional excess", i.e. EXACTLY the equilibrium contact distance
of the pair. At the same time a confusion in the reference base surfaced: I measured from the piston edge to the line
of the outermost EMPTY column (1.75 Å) — to a place where there is no molecule; the real molecule
of the wall stands a further column pitch (2.92 Å) beyond, therefore the physical distance
between the centers was 4.66 Å at an equilibrium of 3.67.

The problem is self-consistent (the equilibrium depends on the piston σ, while σ sets the width),
so σ is now SOLVED for, not fitted — `piston_sigma_for_fit()`:
s = (D − 2^(1/6)·σ_part) / ((n−1)·(√3/2)·2^(1/6) + 2^(1/6)), where D is the distance
between the centers of the opposite WALL molecules. For bore 14 and 12 piston columns:
**σ_piston = 3.4173** (+13.9% to the wall), gap/side = 3.602 = equilibrium,
excess **+0.000**. The ratio is irrational by construction (√3/2 and 2^(1/6)),
the incommensurability is preserved.

Result of the fit: **blow-by dropped from 4 molecules to 1**, there is NO jamming (in
the control leg the piston sinks −12.5 Å). The earlier conclusion "a zero gap
jams" related to a fit on a COMMENSURATE lattice (piston σ = wall σ) —
there the piston seated into the nodes and caught. With an incommensurate σ and a smooth vertical
wall the equilibrium fit travels freely.

**The metric.** The former "skew" (the difference of the mean y of the halves) did not distinguish tilt from
bending and gave 5.7 Å — FIVE TIMES more than the gap geometry allows. Replaced
with a decomposition: tilt = the least-squares angle of y over x; shape = the residual RMS relative to
its value at birth (1.00 = rigid).

**FINDING: a bond slab IS NOT SUITABLE AS A PISTON.**

| Leg | Tilt, peak | Shape, peak | Travel |
|---|---|---|---|
| charged (v=30) | 6.44° | **×2.27** | +28.7 Å |
| empty (control) | 1.61° | ×1.01 | −12.5 Å |

The gap geometry permits ~2.0° of swaying. In an empty bore the piston is perfectly
rigid (shape ×1.01) and sways within the tolerance. Under gas the shape
grows monotonically to ×2.27 — the gas KNEADS the slab, and the measured 6.4° of "tilt"
is an artifact of a regression over a deformed body.

⚠ The owner's correction, which I should have accounted for earlier: the connecting-rod pin is a
JOINT, it transmits force and does NOT hold a moment, therefore the angle of the piston is held
only by the skirt in the bore. My reference "this is the Э5 gate" was an excuse; the gate is returned to
Э3 and is now HONESTLY RED — this is a signal, not an oversight.

**Conclusion — the piston must be a MONOLITH** (one molecule with sites), exactly as
the original sketch of 2026-07-10 prescribed: "load-bearing/point-loaded — monolithic
molecules (the true rigidity of a constraint); gluing — only for distributed
loads". My data confirm this numerically. A capacity estimate: width
36.5 Å, site pitch ≤ r_eq(gas↔piston) = 3.43 Å for impermeability → 12 sites
in the crown + 2–4 sites of the skirt = 14–16, exactly at the limit `PER_MOLECULE_LIMIT = 16`.
A side gain: the mass falls sixfold (16 sites versus 96 molecules) — a light
piston accelerates faster, which works toward a fast cycle.

### Э3.6 H-blocks: comparison of the finalists + two materials-science discoveries

The owner rejected both the plank frame and the monolith as the working form (the monolith molecule
`PistonMono` is KEPT in the catalog as a rigidity reference but is not used) and
proposed an H-block: two legs + a crossbar, into a socket on top go two legs from
DIFFERENT molecules, the same at the bottom. The row-compression rule gave two finalists:
**H-12** (legs 5, crossbar 1 row, sockets of depth 2) and **H-8** (legs 3,
sockets of depth 1). Both tile the lattice perfectly (period 4×3 and 4×2, nodes
1:1). Implementation: `h_block_nodes/h_sites_json/spawn_h_plate` in the blueprint,
staggered laying, even belts full, odd ones one block shorter (stepped
edges). The piston shapes in the stand: 0=slab, 1=monolith, 2=H-12, 3=H-8.

**Discovery 1 — "STEEL" (more important than the comparison itself).** The melting window {4, 12} is
a GAME material, it cannot be an engine part: gas v=30 carries
T_buf ≈ ¼mv² ≈ 900, the exchange pulls the part's buffers toward this temperature, the window
is flown through, liq → 1, the bond weight → 0. The "kneading ×2.27" of the slab in Э3.4 was
MELTING (the melt was held by LJ cohesion); the death of the H laying under fire
(55 → 1 bonds against 55/55 in the cold control) — likewise. The engine parts
were moved to the window **{1000, 1500}** (`ENGINE_T_LO/HI`) — liq ≡ 0 over the whole
working range. On steel the slab improved to ×1.72 without any edits
of the shape.

**Discovery 2 — c IN THE CATALOG is per-molecule, NOT per-site.** A multi-site block
collects hits with all sites but accumulates into ONE buffer: an H-slab of 5 blocks had a
heat capacity of 50 versus 960 for a single-site slab and heated up ~20 times
faster. For multi-site molecules c has to be scaled by the number of sites;
the validator caps c at 100 (`HEAT_CAPACITY_RANGE`), so H-12 received 100
instead of the honest 120. A side finding there: the mass of the piston atom must
depend on the shape (monolith 96/site, lattice ones 12/site) — an H-slab at mass 96
weighed 5760 and sank, which was nearly taken for a defect of the shape.

**Comparison on steel (v=30, 800 upd, gap = equilibrium, bore 14):**

| Shape | Molecules | Travel | Tilt peak | Shape peak | Bonds survived |
|---|---|---|---|---|---|
| single-site slab | 96 | +30.5 | **7.8°** | ×1.72 | 183/249 = 73% |
| H-12, 2 belts | 5 | +38.4 | 25.1° | **×1.31** | 38/55 = 69% |
| **H-12, 3 belts** | 8 | +31.9 | 16.1° | ×1.49 | **86/101 = 85%, stable from upd 300** |
| H-8, 4 belts | 10 | +30.8 | 15.5° | ×1.53 | 49/90 = **54%** |
| monolith (reference) | 1 | — | — | ×1.00 | — |

Conclusions:
1. **H-12 beats H-8** on both load-bearing metrics: shape ×1.31–1.49 versus
   ×1.53 and bond retention 85% versus 54%. The shallow sockets of H-8 (a lever of 3.4 Å
   versus 6.7) pay exactly as the paper predicted.
2. **The lock works**: the blocks do not fly apart, blow-by ≤ 2, the laying travels as
   a body even after losing some of the bonds.
3. **The tilt is an artifact of the stepped edges of my slab, not of the principle**: the odd
   belts are one block narrower, the wall is guided only by the full belts, the effective gap is
   larger → the laying heels over more than a smooth slab (whose side is flat over
   all 8 rows). A slab-piston needs flat sides; the body (nailed down)
   does not have this problem.
4. Surface bonds under bombardment break in ALL bond shapes (~15-30% over
   800 upd at eps_B 480) — erosion of the front layer, mechanical, not thermal.

The "rocking" gate is still red on the H shapes — its bar was derived from the geometry of
a smooth slab and needs recomputing for a stepped laying; I did not soften it, awaiting
a decision on the shape of the sides.

### Э3.7 Bar-4 in brickwork + a finding about the asymmetric H

**Finding (the owner is right about the grid).** My H was laid out on the nodes of the
triangular lattice, but the legs stand on columns 0 and 3 — even and odd, and
these are shifted relative to each other by a/2. My H is ASYMMETRIC: the right leg
is half a step higher than the left, the sockets meet the incoming legs at different heights. Part of
the bond losses and of the heel comes from this. An honest H has to be drawn right away in the hex layout
(the owner suggested drawing it in the hex editor).

**Bar-4** (`PistonRod4`, type 8): 4 sites in a line with pitch a_p, c = 40,
steel. Laying on the HORIZONTAL comb of the piston's own lattice (the rows are straight
along x, the site pitch in a row = a_p, the row spacing 0.866·a_p, odd rows with a
shift of a/2 + a brick shift of half a brick = 2 sites, the edges of odd rows with
accepted holes). The length of the rod is ACROSS the load. σ is solved by the row
formula: s = (D/2^(1/6) − σ_part)/n → for bore 14 and 12 sites in a row
σ_p = 2.998 (≈ the wall σ — the incommensurability on the piston↔wall pair almost
vanished, a side effect of this width).

**Full table (steel, v = 30, 800 upd, gap = equilibrium):**

| Shape | Molecules | Travel | Tilt peak | Shape peak | Bonds survived |
|---|---|---|---|---|---|
| single-site slab | 96 | +30.5 | 7.8° | ×1.72 | 73% |
| H-12, 3 belts | 8 | +31.9 | 16.1° | **×1.49** | **85%** |
| H-8, 4 belts | 10 | +30.8 | 15.5° | ×1.53 | 54% |
| **bar-4, brick** | 20 | +28.1 | **8.7°** | ×1.81 | 60% |
| monolith (reference) | 1 | — | ×1.00 | — | — |

Readings:
* **bar-4 wins on tilt** (8.7° — the level of a smooth slab): a flat
  crown + horizontal rows hold the vertical compression by columns of
  hex packing, exactly as intended by "length across the load";
* **but loses on shape** (×1.81 — the worst of the layings): in a brick without a
  lock the rows SLIDE along each other, the shear softness is visible directly in the metric.
  The theory is confirmed from both sides: H gives a lock (better shape), the bar
  gives simple flat edges (better tilt);
* bond retention: H-12 85% > slab 73% > bar 60% > H-8 54%.

There is NO winner: H-12 is the best in rigidity and joint survivability, bar-4 — in
the geometry of the fit and simplicity. Both limitations are clear and addressable: H —
a symmetric redraw in hex + flat sides; the bar — the inter-row lock
is absent by construction.

### Э3.8 The owner's hex-H: dense layout = the rigidity of a monolith

The owner drew his H in the hex editor (an I-beam: flanges 4+4 with a phase shift
of half a step, a diagonal web of 2; 10 sites) and then CORRECTED my assembly
with a layout map: I butted the blocks naively (vertical period of 4 rows, flanges to
flanges), leaving the web rows filled by 1/4 — internal voids.

**The correct layout (derived from the owner's map, checked by the algebra
of residues): base rows through EVERY 2 rows, a shift of +2a per base row,
horizontal period 5a.** The blocks interpenetrate; each row = the flange of one
block (4 cells) + the web of another (1 cell) = 5 cells per period 5a, all
residues mod 5 are covered exactly once — an ideal partition of the lattice, voids
only at the edges ("the final layer", accepted by the owner). Implementation:
`hexh_layout()` + `spawn_hexh_plate()` (blueprint).

Incidental fixes from the scene snapshots (SVG snapshots `engine snap` — the stand
can now draw the world, multi-site molecules are reconstructed from
position+orientation): (1) **the body nails 2 → 6** (top/middle/bottom of each
wall; on the t800 snapshot the owner saw that the tops of the walls drift apart —
"the engine is already almost torn apart"); (2) earlier — accounting for the half-step of the shifted rows in
the width (below).

**Result of the dense layout (v=30, 800 upd, the same stand):**

| Metric | Naive butting | **Dense layout** |
|---|---|---|
| bonds at birth | 22 | **38** (+73% joints) |
| bonds by 800 | 17 (−23%) | **35 (−8%, stable from ~100)** |
| shape peak | ×1.36 | **×0.97–1.00 — THE RIGIDITY OF A MONOLITH** |
| tilt | 10.6° | starting artifact 8.8° → decays to ~0–3.6° |
| blow-by | 3 | 2 |

**The laying of hex-H in the dense layout reached shape ×1.0 — the limit
that previously only the monolith showed.** This closes the question
of the structural block: the owner's hex-H in his own layout.

An additional lesson of the stand: the "tilt" by regression over the block centers
has a nonzero BASE level on an asymmetric layout (the block centers stand
in a staircase) — the starting 8.8° is an artifact of the metric, not physics; the dynamics decay.

The debugging history (for future assemblers): the first hex-H assembly was born
PINCHED — the shifted rows (r0/r2) go flush and stick out by +a/2 to the right of
the unshifted ones, I computed the width without this half-step, and the lower flange was born
stuck into the wall 1.7 Å deep into the WCA. The symptom: a uniform upward drift WITHOUT
gas + crumbling of bonds from the first update. The diagnosis was made by printing the zero
slice (the number of bonds at birth was exactly as expected — so the geometry of
the assembly, not the bond mechanics).

### Э3.9 The piston final: rotation of the laying, free nails, reinforced sides

Three edits of the owner from the scene snapshots:

1. **Nails: 0° + FREE ROTATION** (mask {X,Y}, Θ free; supersedes the
  experiment with 15°). A wrongly placed nail now finds the
  registration in the pocket by itself instead of fighting the wall. All 4 nail installation
  points in the stand were converted.
2. **Gas standoff from the piston**: the former computation measured +2a to the CENTER of the slab, forgetting
  the lower half — the gas spawned right on the lower sites. Now the gap =
  the lower extent of the shape + 3.5 Å (a per-shape branch).
3. **The laying is rotated by 90°** (flanges vertical): in the vertical comb a
  column has ONE exact x → both sides are flat (a single notch once per
  5 rows); the toothed final layer moved to the top/bottom. The transposition was
  re-derived: bases on ODD columns through 2, vertical residue
  bj ≡ bc (mod 5); the coverage is proven for both column parities.
4. **Reinforcement of the sides** (the owner): to the staircase were added the next block of the LEFT
  column on top and the next block of the RIGHT one at the bottom — the wall is touched by TWO
  molecules on each side (`reinforce_edges` in `hexh_layout`).

**Result (7 blocks, 70 sites, v=30, 800 upd) — the best in the whole program:**

| Metric | Value |
|---|---|
| bonds | **57/57 — zero losses over the whole run** |
| shape | **×0.98–1.02 — the rigidity of a monolith** |
| tilt | delta ≈ ±2° around the base artifact of the staircase (there is NO real heel) |
| **blow-by** | **0 molecules over 800 updates** |

The two-point contact of the sides killed the swaying (a single flange was a hinge),
flat sides + the equilibrium gap gave full tightness of the
piston↔cylinder pair. **Э3 CLOSED. The structural standard: the owner's hex-H,
dense transposed layout, reinforced edge columns; fastening —
freely rotating 6-in-7 nails.**

### Э3.10 Block revision: TRIANGLE-3 (the final standard)

The owner removed hex-H from the role of the standard on three arguments: (1) a 10-mer
crystal cannot be obtained by self-assembly while cooling a large volume, a 3-mer is
realistic; (2) H is too large; (3) the edge is too uneven. In its place — a
TRIANGLE of 3 sites (two in a column + one between them at the side) with the owner's
layout: bands of PAIRS OF COLUMNS filled by alternating ▶/◀ with a period of
3 rows, the phases of the bands shifted (band % 3). Properties:

* ◀ = ▶ rotated by 180° → ONE type in the catalog (`PistonTri`, c = 30),
  the orientation is set at spawn;
* every column is filled COMPLETELY → both sides are perfectly flat (hex-H
  had a notch once per 5 rows);
* the layout is symmetric — the "staircase" artifact in the tilt metric vanished,
  the tilt became honest;
* at the owner's request the lower-right corner triangle was thrown out ("holds on by
  a thread") — the generator drops the extreme lower-right molecule.

The run (v=30, g=0, 800 upd, bore 14): 27 molecules, 81 sites,
**bonds 125/125 — zero losses** (before the corner removal exactly its 2 were lost),
shape ×1.00–1.03, **blow-by 0**, tilt 5.5→9.5° (honest, without the artifact).

**THE STANDARD IS FIXED: triangle-3 in the owner's band layout,
flat sides toward the rubbing surfaces.** hex-H remains in the catalog as a
studied alternative (stiffer at the joint, but unrealistic for self-assembly).

### Э3.11 The triangle iteration with the owner: corners, floor, tail support

A series of edits from the snapshots (the owner steers the geometry by pictures, SVG snapshots
= the language of communication):

* **bore ×1.5**: 14 → 22 columns (parity of the bands), piston 18 columns,
  σ_p = 3.61; then a trim to 14 and a re-widening to 16 columns,
  bore 18, σ_p = 3.314. A lesson: "add a row on the left" ≠ "recompute the layout" —
  the owner needed a sculpting of the edges, not a refit;
* **the cylinder body was moved to triangles** (`PartTri`, the same wall material)
  with the same band layout; **the nails were redone as 12-site
  plugs** (`NailPlug`) for the canonical cut-out of FOUR triangles
  (a staircase of 4 columns × 3 sites; the band phase shift is always +1 → one type for all
  pockets); mask {X,Y}, Θ free. A plug in a pocket is a pure spline;
* **the floor of the combustion chamber was leveled**: the ceiling of the floor was trimmed by half a step
  (wall − 1.25), which removed exactly the 3 protruding ▶-triangles of phase 1 —
  the owner saw them on the snapshot as a "fill bug";
* **THE RULE OF SINGLE-CONTACT CORNERS** (the owner's goal, formulated after
  several rounds): the four corner molecules of the piston — the most loaded —
  must touch the wall with exactly ONE site. Left face: a single site at ◀;
  right face: at ▶. The solution: the phases of the OUTERMOST bands ONLY (left = 2, right = 0,
  exact for rows ≡ 2 mod 3), the interior band % 3 is not touched;
* **THE TAIL SUPPORT RULE**: the pair of sites of a corner molecule turned away from the wall
  must not dangle without an external bond. Of the four corners only the
  upper-left one sagged (the second band ends one row lower) — its
  phase-legal ▶ at j = rows−1 was added. One molecule closed the hole.

The final piston: 16 columns × 8 rows, 39 triangles, 48.3 Å, σ_p 3.314,
bore 18 (55.4 Å across the faces), gap = equilibrium 3.544 Å. Run v=30, g=0:
**bonds 189/189 — zero losses**, shape ×1.00–1.02, **blow-by 0**, tilt ±6°.
Body: 380 PartTri + 6 plugs. Э3 closed a second time, now with the triangle
standard throughout.

---

## Э3-ФИНАЛ. Single-site iteration of 2026-07-29 — passport and conclusions

*The stage was closed by the owner on 2026-07-29. This section is the normative result: the passport
of the design and ALL conclusions of the iteration. In a conflict with the older sections — this
section is right.*

### Design passport (NORMATIVE)

**Body** — a single-site lattice, a closed box (symmetric vertically as well):
chamber 36 rows, walls 7 columns/rows ON ALL sides, 840
molecules. Material: σ 3.9, ε_LJ 40, **mass 48** ("they do not move — let them be
heavy": inertia swallows the hits, the momentum transfer from the gas m=4 is only ~8%),
**eps_B 16000**, ᾱ 6, c 10, steel window {1000, 1500}.

**Piston** — a single-site slab of 12 columns × 4 rows (48 molecules), σ **4.45**
(fixed by the owner, NOT solved from the bore), mass 12/site, **eps_B 8000**,
ᾱ 6. The fit: bore 14 columns → gap 4.642 Å at a pair equilibrium of 4.686 =
interference 1% (the best integer pair).

**Working gas** — σ **2.556 (= SIGMA_MIN, the validator floor)**, **mass 4**
(a runtime handle, the 6th argument of snap), ε 25, c 1, does not bond; spawn pitch
1.13·σ. **SPAWN ONLY WITH A GHOST STANDOFF ≥ 11 Å from any lattices** (see
conclusion #1).

**Nails** — rings 6+1 (the center is filled, the owner's visual edit),
mech bodies {X,Y}, Θ free, **installation phase θ = 90°** (conclusion #6); 4 pairs
on rows 3 / 17 / 32 / 46 (the extreme ones moved toward the ends, equal steps
14-15-14 — conclusion #5).

**Scene**: a zone of 4×4 domains, center (75, 75) — the 217 Å box requires
a free rectangle of 225 Å (the skin eats 37.5 Å per edge). g = 0 in the
current stands. Reference run: 800 upd, v=30 → piston bonds 113/113,
shape ×1.00, blow-by 0, tilt ≤ 4°.

### Conclusions of the iteration (numbered, for future scenes)

1. **INTRO-λ GHOSTS — the root of ALL gas "intrusions" into the lattices.**
  A non-bond spawn batch is born with λ = 2⁻³³ (`ExpIndexCounter<33,1,1>`,
  `spawn_molecules_kernel.cuh:96`), doubling per update, maturity in 33; the pair
  force takes min(λi, λj), so the gas's ghostliness beats the maturity of
  the wall. At v=30 a ghost flies ~8–10 Å before materializing — INSIDE
  the lattice, if it started nearby. Bond batches are born mature (S2) —
  the body/piston are unaffected. The remedy: **a spawn standoff of 11 Å**. Thermostat
  heating of cold gas is IMPOSSIBLE: the zones stamp whole domains and rescale
  all molecules — the steel would weld (T_buf ~ 10800 at a window of 1500).
2. **The ladders of gas mass (4→1) and σ (2.7→3.24) chased ghosts.**
  After the standoff, mass 4 and σ = minimum work perfectly cleanly. A fine gas
  HONESTLY does not seep: neither into the lattice (the bonds would have to be pushed apart), nor past the
  piston (over 800 upd — zero).
3. **ᾱ — the width of the Morse well**: k_bond = 2·eps_B·(ᾱ/σ)² (quadratic!), a force
  taper [1.6σ, 2σ], a cutoff at 2σ. The bar ALPHA_BAR_MIN = 5 = "the well dies before the
  taper, the declared eps_B is delivered". Experiments: ᾱ=12 — worse (a stiff
  lattice does not push out guests); ᾱ=2 (the bar was temporarily lowered) — "rubber",
  soft and resilient, but the passport is dishonest (the 2σ cutoff discards 32% of the depth).
  ᾱ=6 returned, the bar restored to 5.
4. **ε_LJ of solids — the handle of the solid↔gas contact** (ε_AB = √(ε₁·ε₂)).
  The experiment with 8000 was rejected: the validator requires eps_B > ε_LJ ("freezing is
  exothermic"), and the gas's sticking to the wall (½·√(8000·25) ≈ 223) became equal
  to the thermal energy of the gas — wet walls. ε = 40 returned.
5. **The body's ruptures go along the ligament "nail pocket ↔ chamber"**: the pocket
  eats the wall cross-section. The remedy: wall ≥ 7 (going around the pocket doubles), extreme
  nails toward the ends (away from the loaded zones), equal vertical steps.
6. **A nail at θ=0 is born 30° off the registration** (in the vertical comb the
  neighbours of a node are at angles 30°+60°k, while the ring starts at 0°) — and pries the pocket
  open from the first update. **θ = 90° seats the sites exactly on the nodes.** A free Θ
  ({X,Y} anchor) is mandatory — self-settling.
7. **Two-chamber architecture (the owner's note)**: a closed box gives
  TWO combustion chambers (above and below the piston) — explosions alternately up and down,
  a pushing rod through the piston; the 2D layers give this for free. A candidate
  cycle architecture instead of the classic slider-crank stroke.
8. **Stand**: `engine snap [form] [v] [upd] [g] [gas_mass]`; a film of frames
  every 100 upd; **timestamp prefixes** — the frames are not overwritten
  (`test_out/film_YYYYMMDD_HHMMSS_tN.svg`). Pictures = the language of communication with
  the owner; the owner's eye on a snapshot finds what the counters do not see.
9. The multi-site shapes (monolith, H-12/8, bar-4, hex-H, triangle-3 with
  the corner rules) remain in the catalog and the stand (`PISTON_FORM` 1–6) as
  studied alternatives with recorded passports.

The next stage: **Э4 — shaft, flywheel, starter, brake** (a crank on a mech axis,
the splined pocket, ω by the law I/c, closing w_mech).

============================================================================
Э4.0–Э4.1 — THE JOINT STANDARD: hex cell + single-site pin (2026-07-30)
============================================================================

The owner's task: a bearing is a round molecule around the mech shaft, welded
tight to the body; it spreads the shaft's pressure over the molecules of the body. Four places:
the pin in the piston, the top/bottom of the connecting rod, the drive journal. All four joints are FREE
(no moment is transmitted through them: the thrust goes as a force along the rod, the torque
to the shaft is given by the mech drive; a ring with teeth is needed only by the spline — Э1).

The calculation part (`scratchpad/bearing_fit.cpp`, a continuation of engine_geometry):

1. **Welding a multi-site is standard.** The bond rows are per-SITE
   (mol_to_sites[mol].start + lj_id), the record = (partner_tag, partner_ord),
   SpawnBondRequest carries the site ordinals, the halo multi-site is served in the resolve.
   autoBonds welds the bearing to the lattice by itself: every pair of sites at pitch
   a = 1.1225σ lies in the birth window (σ, √2σ].
2. **A REVERSAL OF THE Э1 INTUITION: under load the mutual primality of the rings does NOT work.**
   The rule "coprime = a smooth bearing" holds only for a CENTERED
   pin (all sites in contact — the phases smear out). A loaded joint
   rests on ONE spot: the period of the ripple = the pitch of the shaft's sites, the lcm of the rings
   is irrelevant. The honest metric is the enthalpy of the floating center H(φ) = min_d[U+F·d].
   The best ring-in-ring: μ ≈ 0.06 (16 sites, small radius); typical 0.2–0.4.
3. **A single-site pin = an exact zero of the rotation ripple** (no angular structure).
   The remainder is the static anisotropy of the cell when the load DIRECTION rotates
   (once per crank revolution).
4. **The owner's variant won in a rout: hex-6 seated.** The contact radius of the
   pin R_EQ·σ_S = 4.995 Å = exactly the lattice pitch of the piston ⇒ the pin sits at the
   center of a hex cell in pair equilibrium with all six neighbours: zero
   play AND zero pre-stress, the body lattice is not broken at all. The centering
   cancels the anisotropy by 6th-order symmetry:
     μ_orb: hex-6 5e-6 (F=500) / 6e-5 (F=2000) / 2.6e-4 (F=5000)
            ring-12 (gap 0.15): 1.1e-3 / 2.0e-3 / 2.2e-3 — 1–2 orders of magnitude worse.
     Sinking-in of hex-6: 0.014/0.053/0.118 Å; runout ~3e-4 Å.
   The moral: it was not the density of the ring that won but the CENTERING (seated, zero play).

The passport of the unit (catalog, types 13/14):
  Bearing6 = ONE rigid molecule, 6 sites of atom S (σ 4.45) at R = a_p =
    4.995 Å, angles 30°+60°k (the registration of the vertical comb; the spawn
    orientation = the tilt of the body); c = min(6·c, 100). Welding: 3 standard bonds of each
    site outward (18 per unit), autoBonds, a stress-free seam, a mature batch.
  Pin1 = 1 site S, bondable (a cold contact on the eps_B scale), NEVER
    welded — formation is OFF in the engine worlds (the fit 1.12σ lies
    inside the birth window — formation would have welded the joint; BondZone is
    FORBIDDEN at joints for the same reason). The unit = a lattice where one node is replaced by
    an unbonded molecule, and its first shell is fused into one body.

Stand Э4.1 (`engine joint [tilt0=90] [upd=3000] [g=-1] [rod_rows=12]`):
  a two-layer world; layer A — a piston slab 13×4 with a cell at (6,2); layer B —
  a connecting rod 3×12 with a cell at the top; ONE mech pin {X,Y}-anchor, the payload Pin1 on
  both layers (twins), both bearings around one node. The start is a "pendulum":
  the rod is born ROTATED by 90° and at rest — velocities at birth are
  forbidden by the ghost phase of the payload (~33 upd; a moving part drifts
  ~1 Å and would hit the seated fit).

Result (6000 upd, g=-1): PASS 12/12.
  The swing 90.00° → −89.71° (t≈2300) → +89.83° (t≈4500) → …: damping
  ~0.2%/half-period — the bearing is effectively lossless; period ~4400 upd.
  The pin on the anchor (dx=dy=0.000), welds 111+67 constant, the piston gained 0.19°
  over 6000 upd — all the friction transmission goes to the "stator". The film
  film_20260730_005639_tN.svg.

A lesson of the stand: a mech payload in the LMOL dump is not always caught (one
of the two twins is visible in the frame) — the canonical fact of existence/pose = GetMechObjects.

============================================================================
Э4.2–Э4.3 — CRANKSHAFT, FULL ASSEMBLY AND THE DISCOVERY OF TWIN DRIFT (2026-07-30)
============================================================================

Э4.2. A crankshaft from a single rotating molecule was declared a dead end by the owner (the cap of
2 chunks = site radius 12.5 Å). The new standard: a ROUND DISC of a bond lattice
of the piston material (R 25.2, 77 molecules) with two hex cells: the main axis
in the center (mech {X,Y}, ONE-SIDED — the payload only on the crankshaft layer, otherwise
the rod on layer B would intersect it), the crank journal on node (0,+3) — r = 3a =
14.99 Å, stroke 29.97 Å. The assembler spawn_disc_with_joints (N cells), the stand
`engine crank`.

Э4.3. The full assembly `engine assembly`: a body with an OPEN BOTTOM (the flag
open_bottom — a classic crankcase; the bottom of the walls at the edge of the disc, the piston is guided
over the whole stroke), a piston 11×4 with a cell in the central column (an odd width
centers the pin; bore 13 ↔ gap 0.22 Å/side), a connecting rod 5×18 with TWO heads
(both cells enclosed in the body — full welding rings; the 3-column rod held the
cells with half-rings and was torn apart by the very first run), the crank parks
at 60° from TDC (the lattice nodes give the exact radius every 60°), the rod
is born inclined (skew sin α = dx/L), charge ×2 (88 molecules, standoff 11 Å,
the standard pitch — denser is not allowed: a birth in the WCA core pumps energy), the body on
6 nails.

Runs (all PASS on the assembly, a failure in the dynamics):
  8000, rod 3 columns: power stroke 60→156°, breakup by t800.
  8000, rod 5 columns: 1.35 revolutions (60→545° unwrapped), breakup by t1500.
  16000 mobile: three strokes with compression, breakup by t1800. (Returned to 8000.)

FALSE DIAGNOSES ALONG THE WAY (all withdrawn): "torn-out head welds" (partially —
only for the 3-column one), "a torn-out piston cell", "the axis is one-sided/the payload
did not spawn". The last two are an artifact of the DUMP TRAP: LMOL carries the RAW
MolType word, bit 15 = "bit A" REACTION_BLOCKED (the parity of the reactions of twins,
written by mech::RegistryRefresh; on one twin it is always set). An unmasked
type comparison hid the front payload from the censuses and the SVG. RULE: any
dump consumer masks the type & 0x7FFF (engine_test.cu was fixed globally).
The bit does NOT leak into the physics (fetch_molecule_pose/.index() — verified).

THE ROOT OF ALL THE FAILURES (honest frames, determinism confirmed by a bit-for-bit repeat):
TWIN PAIRS OF FREE MECH BODIES (mask 0) UNZIP under the opposite
load of the layers — a monotonic drift from the FIRST update: Δ 0.6–0.9 Å by t100,
~4 by t300, by t400 the piston pair is outside the cells, an avalanche; the registry keeps the bodies
alive. The material strength is irrelevant (16000 merely postponed it). The owner's
insight: this is the FIRST load test of mech with FREE coordinates — all the
earlier ones (axes, nails, tunnels) fixed the DOFs by re-pin and masked the drift.
By the constitution the Σ-mix must give the twins identical trajectories —
somewhere in the chain BodyResolve→accumulators→integrator a contribution differs.
The investigation was split off as a separate joint task (repro: `engine assembly
6000`, column pin x; the static control `engine mechprobe`; the reference
of a working anchor unit `engine joint`).

============================================================================
Э4.3-РАЗБОР — THE TWIN DRIFT FOUND AND CLOSED (2026-07-30)
============================================================================

THE ROOT (confirmed by the owner as the prime suspect before reading the code):
the energy-buffer equalization cycle. The X1 filter of the exchange "mech twins are inert"
(§8b of the energy doc) read bit A — while mech v2 (reaction parity E4) changed
the semantics of the bit to "not your turn to react": the front twin is free
on even updates, the back one — on odd ones. The result: every update exactly ONE twin
passed the filter and received an exchange kick of velocity (X2: velocity += dv) from
the contacts of ITS OWN layer. BodyResolve mixes only the acceleration accumulators —
nobody reconciles the velocities of the free DOFs → a monotonic divergence from the first
update. The whole symptomatology fit: under load v_n is alive → kicks
every update; in statics dk≈0 → mechprobe stands; with an {X,Y} anchor the re-pin erases —
the joint worked.

Suspicions withdrawn: BodyResolve is launched on EVERY narrow iteration
(Card::Once = "not per-layer", not "once per cycle"), reads both layers, writes
one value to both — it is clean.

THE FIX (variant А, the owner): the X1 filter (both sides) → `tracked_id != 0`.
Payloads are buffer-inert ALWAYS (as §8b v1 intended). An extension:
any tracked molecule is exchange-inert (the production writer is mech only).
The price: the load-bearing cells of the bearing pocket (note: = the pin) lose the continuous
relaxation of E_buf — the precedent of the frozen skin, the pin = a point inclusion.
There was no interlayer heat conduction through the pin before either. If friction heating
of the units becomes a feature — variant В (a two-sided transaction to both halves).

The behaviour is changed; marked in: exchange_phase.cuh (the X1 filters),
energy_buffers_design.md §8b, mech_v2_design.md §4 (the state contract of
free DOFs), CLAUDE.md (the mech paragraph).

============================================================================
Э4-ФИНАЛ — THE FIRST LIVE RUN OF THE SLIDER-CRANK MECHANISM (2026-07-30, after the fix 660b8dc)
============================================================================

The fix of the twin-pair drift (exchange X1 read bit A instead of the mech flag; the filter
was moved to tracked_id != 0 on both sides — payloads are buffer-inert
ALWAYS) closed the last blocker of the assembly. `engine assembly 6000`, eps_B 8000:

  * the piston pin stays on the axis throughout the run (pin x 74.5–75.7), all 9 mech bodies alive,
    not a single lost molecule or weld — PASS;
  * the kinematics are exact: the bottom of the pin 87.2 at the computed BDC 87.9;
  * the physics are honest: a charge of 88 molecules gave ONE power stroke (60°→172° by t700),
    inertia carried the crank through BDC to 299° (t1600), it did not reach TDC —
    damped swings around BDC (299↔89↔260↔196°). Exactly the behaviour
    of an engine without a flywheel and flashes: one charge — one stroke.

Result of Э4: the joint standard (hex-6 seated + a single-site pin), the crankshaft-
disc, the full slider-crank chain body-piston-rod-crank LIVE under load.
Open leftovers of Э4: the flywheel + starter (a smooth main axis does NOT transmit torque —
the transmission by torque through the disc/gear itself, the owner's decision
deferred "when we get there"); brake/load. Further along the ladder: Э5.5 zones →
Э6 flash → Э7 gas exchange → Э8 self-propulsion → Э9 Unity.

============================================================================
Э5.0 — A SPRING FOR THE VALVE MECHANISM (2026-07-30/31, the saga of the stands)
============================================================================

Decisions of the stage: the engine = a FOUR-STROKE (on ~90 gas molecules there is no continuous
medium and no swirls — two-stroke scavenging is physically impossible; four-stroke
gas exchange = volumetric displacement by the piston, works in any regime); the valve
branch = OHV with vertical sliders (a shutter in a slot + a pushrod + a lower
cam, all native, the shafts are still software); the body wall = 4 rows with
WELDED nails (a test of 3 and 4 rows: both hold the working cycle, the breathing of the bore
0.3-1.2 Å elastic; the assembly default wall=4, weld=1).

The owner's spring: a hex cell of 7 single molecules, 2 bonds out of 6 left at the center
(a bridge across the waist) — compression is converted into STRETCHING of
the bridge (the only soft long-stroke channel of the physics). Stand
`engine springcell [eps_B] [upd] [mass] [σ_center] [tall]`: a full
anchor nail of 3 atoms, the cell, a rigid 3-site bar load (the mass =
the weight handle).

PASSPORT of the ordinary cell (eps_B 500, clean stand): holds 1380 (settlement 1.92 Å,
0 ruptures) / 1440 — total destruction 8/8; up to ~800 stiff (WCA locking of the
center with 4 unbonded neighbours), a soft branch ~360 K/Å² on 1050→1380.
THE OWNER'S MAIN PRINCIPLE: the currency = THE DEGREE OF COMPRESSION (the stroke), the force
is recalculated through eps_B. The best stroke of the ordinary cell ~1.9 Å.

Variant (а), a small center: σ<4 is UNSTABLE — an edge molecule is displaced into the
pocket at a small center (energetically favourable; the owner's diagnosis), σ=4
nearly stands; spawn ONLY in the analytic equilibrium (waist = rest of the
bridge, h = √(a²−(w−a/2)²)), otherwise a birth with a jerk. The "tall
cell" branch (the fallen state with the long axis up, 4 center bonds — only
the vertices are unbonded, the vertex in a socket of the toothed floor-surface of the block): stands
1500 upd, but 1/10 of the bonds die in the shrinkage of the socket — not fully cured. The hexstand per
the owner's hex map is assembled, the map is not cross-checked.

TRAPS OF THE SESSION (all verified the hard way): (1) the LMOL type = a raw word, bit 15 =
mech "bit A" → dump consumers mask &0x7FFF; (2) BondZone over a body =
a thermal bomb (the √3a diagonals in the formation window) — welding by explicit bonds at
birth, zones only spot ones with holds; (3) a nail = the pitch AND PHASE of the lattice of
the pocket (vert. comb 30°+60k/phase 90°, horiz. 0°+60k/phase 0°), the center of the pocket
on a real node; (4) the order of molecules in catalog_json == the enum TYPE_* (an insertion into
the middle silently retypes the spawns); (5) the construction must fit into the zone's WORLD —
a spawn beyond the world poisons the CUDA context; (6) a load chain = a joint (it folds) —
loads only with rigid molecules. The stand discipline is in permanent
memory (t0, a reference without load, unloading, registration of the lattices).
