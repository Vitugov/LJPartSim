# Feed / Sink Zones in the Editor + the Boiler as a Blueprint — report

*2026-11-10. Brief: `docs/zones_editor_furnace_task.md`. Owner's answers to its §5:
(1) **the boiler with water tanks and lids is the only scene of interest** — the plain
firebox was dropped; (2) reactions as a file reference — yes; (3) new shipped
substances — yes; (4) runtime valve + read-out — yes. Nothing is committed in either
repository.*

## 1. What exists now

**Client (ParticleCraft, working tree of `steam-engine`):**

| Piece | Where |
|---|---|
| Model: `Zone` (layer, rect, kind, entries, velocity, thermal speed, buffer temperature, period, enabled-at-launch), `AddZones / SetZones / RemoveZones` with undo, the engine's own limits as invariants | `Blueprint/Zone.cs`, `Blueprint.cs`, `BlueprintChange.cs`, `IBlueprintView.cs` |
| File format: optional root `zones` (substances by name), optional `world.reactionsFile` and `world.gravityRamp`; written only when present, so every old file round-trips unchanged | `Json/BlueprintJson.cs`, `BlueprintExtras.cs` |
| Launch plan: `AddZoneCall` after spawns / mech bodies / regions, present in the dry text; zone species count as "used" (palette check); launch bounds include zones | `Launch/SimCalls.cs`, `SpawnCallBuilder.cs`, `SpawnCallText.cs`, `Queries/SubstanceUse.cs`, `Queries/Geometry.cs` |
| Launch gate: multi-site feed species, buffer temperature without `energy`, the summed density of overlapping feed zones above 0.3 (the engine's exact rule), layer 1 in a one-layer world, 32 per layer | `Launch/ZoneRules.cs`, `BlueprintLauncher.cs` |
| Reactions: `SetReactions` / `ValidateReactions` bindings; the launcher reads `StreamingAssets/reactions/<file>`, adds its reagents AND products to the catalog subset, validates, sets it after the subset and before `Initialize`; a refusal shows the engine's report | `Plugins/SimPlugin.cs`, `Launch/ReactionsDocument.cs`, `BlueprintLauncher.cs` |
| Engine bindings for the eight zone exports + the interop structs | `Plugins/SimPlugin.cs`, `Generated/ZoneStructures.gen.cs` |
| Zone tool (two clicks = a zone, click = select, drag = move, Delete), the zone panel, the drawing (feed = solid frame + velocity arrow; sink = dashed frame + cross) | `BlueprintEditor/Tools/ZoneTool.cs`, `ToolSystem.cs`, `EditorOverlay.cs`, `BlueprintEditorScreen.cs`, `BlueprintSession.cs` |
| Running world: one row per zone with its valve and born / removed / inside / deficit, "Open all feeds" | `BlueprintEditor/ZoneValveController.cs` |
| The boiler asset + its reactions document | `StreamingAssets/blueprints/boiler.json`, `StreamingAssets/reactions/boiler.json` |
| Tests | `Tests/BlueprintZoneTests.cs` (23), `Tests/BoilerAssetTests.cs` (6), shipped counts in `ShippedAssetsTests.cs` |

**Engine repository (LJPartSim, working tree of `steam-engine`):** no engine code was
touched. `SimTests/scenarios/demo_test.cu` — the boiler scene on ENGINE zones, the
portable form, the export; `SimTests/common/blueprint_export.h` — zones, the spark
parameters of a body, `reactionsFile`, `gravityRamp`; `Sim/substances.json` — six new
molecules and four atoms; `tools/demo_boiler_render.py` — the census column.

## 2. The boiler on engine zones (stand)

`SimTests.exe demo boiler <outdir>` (run from the repository root). Defaults are the
tuned scene: `mix=1 ground=0 ea=250 jet=3.5 gramp=1200`.

- **Portable**: the body no longer stands on the frozen skin. It hangs 12 units clear of
  it on 20 `PinSpline23` nails (frame sides, floor, roof, the two flue walls); the
  largest node shift over 24 000 updates is **0.56** (0.4–0.5 before the fire).
- **The fire is the ready MIXTURE** in both blower strips (two entries per zone, Coal
  and Oxygen at 0.0264 per unit² each = 26 % of close packing). Separate fuel / oxidizer
  strips on engine zones burn at 6–10 reactions per 1000 updates and die down — the
  diffusion flame of the prototype, confirmed.
- **Ea = 250, not 60.** The mixture lights ITSELF at a low threshold: the two jets meet
  under the flue, part of the gas goes up the flue and falls back under gravity at 5–6,
  and a falling molecule meeting a rising one makes rare pairs above 100. Measured,
  no spark: Ea 60 and 100 — self-ignition within ~1500 updates of feeding in every
  run; Ea 130 — in one trajectory of four; Ea 250 — **0 reactions in 24 000 updates**.
  It needs both the jets and gravity (jet 0 or gravity 0: no ignition). A stand probe
  (`probe=N`) ruled out the alternative — births of a mixture never come closer than
  ordinary collisions do (closest gas pair 2.46, at the jets' meeting point, none
  inside the strips).
- **Gravity must be ramped.** With gravity as a step the body sags in its nail pockets
  and rebounds; the lids hop 1–3 units for thousands of updates with no fire at all.
  With the 1200-update ramp they lie within 0.2 until the water boils. The client got
  `world.gravityRamp` for this (§4, deviation 2).

Acceptance run `test_out/blr/final` (24 000 updates, feed opened at 1500, ONE spark at
5000 for 300 updates; per 2000-update window; temperatures are buffer T, `kT` kinetic):

| update | reactions /1000 | fed /1000 | flue out /1000 | exhaust inside | feed deficit | T exhaust | T web | T housing | water T / kT | vapour | steam out | lids L / R | shift |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4000 | 0 | 160 | 0 | 0 | 1 | 0 | 0.2 | 0.2 | 0.2 / 0.8 | 0 | 0 | −0.0 / −0.0 | 0.37 |
| 6000 | 137.5 | 91 | 24 | 258 | 22 | 188 | 20.6 | 9.3 | 1.3 / 2.5 | 0 | 0 | +0.1 / +0.1 | 0.42 |
| 8000 | 69.5 | 142 | 40.5 | 324 | 21 | 114 | 28.7 | 20.9 | 7.4 / 17.3 | 18 | 0 | +0.6 / +3.6 | 0.48 |
| 10000 | 49.5 | 96.5 | 37.5 | 352 | 20 | 87 | 29.4 | 24.8 | 17.9 / 36.9 | 38 | 0 | +3.0 / +4.2 | 0.50 |
| 12000 | 47.5 | 97 | 44.5 | 361 | 25 | 86 | 34.3 | 29.2 | 29.6 / 59.4 | 54 | 0 | +5.0 / +9.3 | 0.56 |
| 14000 | 45.0 | 88.5 | 45 | 365 | 25 | 77 | 30.3 | 30.1 | 41.0 / 74.7 | 61 | 0 | +3.5 / +10.3 | 0.53 |
| 16000 | 43.5 | 91.5 | 42.5 | 369 | 24 | 75 | 33.0 | 31.7 | 52.6 / 91.6 | 74 | 0 | +8.1 / +12.4 | 0.50 |
| 18000 | 42.0 | 90 | 40 | 376 | 21 | 81 | 33.5 | 32.1 | 63.5 / 112.6 | 81 | 2 | +12.9 / +18.8 | 0.52 |
| 20000 | 44.5 | 91 | 49 | 374 | 26 | 74 | 33.2 | 31.4 | 75.7 / 127.8 | 82 | 9 | +18.2 / +12.8 | 0.49 |
| 22000 | 39.0 | 82 | 45.5 | 365 | 26 | 70 | 34.2 | 33.2 | 85.6 / 136.9 | 79 | 19 | +25.2 / +22.9 | 0.50 |
| 24000 | 51.0 | 97 | 38 | 392 | 26 | 76 | 39.0 | 35.2 | 91.0 / 151.3 | 68 | 37 | +16.9 / +24.9 | 0.49 |

The flame is stationary: **45.2 reactions per 1000 updates** over 8000..24000 (39–51 per
window), exhaust inside 350–390, fed ≈ burned × 2 (two molecules per reaction), the flue
takes ~43 per 1000. Control `test_out/blr/final_nospark` (same scene, no spark): 0
reactions in 24 000 updates. Pictures: `test_out/blr/final_sheet.png`,
`test_out/blr/final_census.png` (not in git — `test_out/` is ignored).

**What is NOT stationary: the water.** Its only heat sink is the steam that leaves, so it
keeps heating (buffer T 91, kT 151 at 24 000 — far above its melting region ~26). The
lids rise from update ~7000, jump 3–10 units between 8000 and 16000, and from ~18 000
hover 15–25 units up, inside the attic sinks. The interesting stretch is 7000–16 000.
A calmer boil needs a weaker fire (lower feed densities or ΔE) — a staging decision,
not taken here.

## 3. The burn rate is feed-limited

The feed deficit (20–29 of the 40 molecules the two strips ask for) does not go away:
the firebox holds ~370 exhaust molecules, as dense as the strips, and a feed zone is a
pressure regulator. The flue sink sits in the UPPER part of the flue (as in the
prototype); the exhaust reaches it slowly. Lowering the sink to the flue mouth would
raise the rate. Not done — the rate already overheats the water.

## 4. Deviations from the brief (each flagged)

1. **The scene is the boiler, not the plain firebox** — the owner's change. The catalog
   therefore got six molecules, not four: `Coal`, `Oxygen`, `Exhaust`, `Firebrick` +
   `HeatPlate` and `Lid` (atoms `CoalCore`, `OxyCore`, `ExhCore`, `LidCore`). Fuel and
   oxidizer weigh **2** (the exhaust 4) — the boiler's light gases; the names Coal /
   Oxygen are the owner's.
2. **`world.gravityRamp` is new** (not in the brief): updates over which the launcher
   raises gravity from 0. The client has no update counter from the engine, so the
   launcher integrates `SimAPI_GetSimulationSpeed` — an estimate, good for avoiding a
   step load, not a schedule.
3. **Zones are handled by the Zone tool itself**, not by Select: click selects, drag
   moves, Delete (key or button) removes. They are not members of groups, of the
   clipboard, of the marquee, of parts; inserting a blueprint as a part leaves its zones
   out. (The plan sent before the work said "through Select" — that would have meant
   threading a fourth selection kind through the selection, clipboard and group code.)
4. **No draggable velocity arrow** — two numbers (the brief allowed it).
5. **The stand's host-driven zone loop of `demo boiler` is gone** (replaced, not kept
   beside the engine form): its numbers were contaminated by intro-λ births. `demo
   furnace` is untouched and keeps its `engine=0` A/B.
6. **The catalog numbers of the scene are no longer stand keys** (`de`, `cbrick`,
   `cplate`, `ecoal`, `mfuel`, `mlid` were removed from `demo boiler`): the scene reads
   the shipped catalog, and a second copy in a text patch would drift.
7. **`ZoneStructures.gen.cs` is written by hand** in the generator's format: the
   generator runs only from the Editor menu or before a build.
8. **The zone panel and the "reactions · gravity ramp" block are separate columns** left
   of the properties panel / world form: the right edge had no room for them.

## 5. Not done / not verified

- **Nobody has clicked through the UI.** The Unity side (tool, panel, drawing, valves,
  launcher) is verified by compilation and the EditMode tests only — see §6 for what the
  gates actually cover. Layout of the two new columns on the owner's screen is unseen.
- **The boiler has never been launched in the client.** The stand proves the scene; the
  asset test proves the file loads, passes the gate and plans the zones. The client's
  launch differs from the stand's schedule in: one atomic bonded batch for all layer-0
  molecules (water born mature with the body), the active rect chosen by the launcher,
  the estimated gravity ramp, the moment the owner opens the valves and fires the spark.
- The valve read-out shows blueprint zone ids and totals, not per-species counts
  (`GetZoneEntries` is bound but unused).
- `SetZoneEntries` / `RemoveZone` / `ClearZones` are bound and unused (no runtime
  retuning UI).
- No reaction editor; the reactions file name is typed by hand.
- The gate's density rule mirrors `ZonesController::density_fits`; if the engine's
  constants change, `ZoneLimits` must follow by hand.
- `zones` stand and the smoke set were not rerun (no engine code changed; `Sim.dll`
  was not rebuilt).
- Sanitizer / Nsight: not run (no kernel changed).
- `SimTests/main.cpp` help line of `demo` still names only `bondphys`.

## 6. Gates

- `Tooling/unityfree/run.ps1`: **184 passed, 0 failed** (was 155 before the task).
- `Tooling/unityfree/mirror_test.ps1 -Tag zones2` (Unity 6 batchmode on the mirror
  clone): last compile pass **success**, results XML **total 184, passed 184, failed
  0**. This is the only check the Unity-side scripts got: they compile; none of their
  behaviour is exercised by a test.
- `SimTests.exe catalog validate Sim/substances.json`: VALID (72 molecules, 32 atoms).
- Stand: the table above + the no-spark control.

## 7. Click-through checklist for the owner (Editor)

1. Open the blueprint editor, **Open → `boiler`**. Expect: the housing with two tanks,
   blue water, two lids, an electrode at the floor centre; two green solid frames with
   arrows pointing inward (the blowers, drawn fainter — closed at launch); three violet
   dashed frames with crosses (the flue and the two attics).
2. Tool **Zone** (button or `Z`). Click a blower: the zone panel appears left of the
   properties panel — kind, the entry list with "26 % of close packing", velocity ±3.5,
   thermal speed 1, buffer temperature 0.5, period 20, "At launch: closed".
3. Change a number, **Apply**, then `Ctrl+Z`: the number returns. Drag a zone, undo.
4. Draw a new zone (two clicks on empty space), **Delete zone**, undo, redo.
5. Bottom, left of the world form: `reactions file` = `boiler.json`, `gravity ramp` =
   1200. World form: gravity −0.15, energy on.
6. **Launch.** Status: `launched: 2388 molecules, 21 mech bodies, 5 zones`. Bottom-left:
   the zones box (five rows) above the Spark button. The lids must lie still while
   gravity ramps up.
7. **Open all feeds.** Both feed rows read OPEN, `born` grows, tan and blue gas streams
   toward the centre. Wait until the firebox is full (deficit stays near 0).
8. **Spark.** The firebox turns to hot exhaust within a few hundred updates; `born`
   keeps growing, the flue row's `removed` grows, the feed deficit settles at 10–15 per
   zone.
9. Watch: the water starts to boil, the lids lift and drop. Later they hover high — the
   over-firing of §2.
10. Close one feed with its row button: its `born` stops. Stop the world → back in the
    editor, the blueprint unchanged.
11. Negative checks: switch **Energy: off** and launch → refused, naming the zone's
    buffer temperature (and the spark plug); set `reactions file` to a missing name →
    refused, naming the file.
