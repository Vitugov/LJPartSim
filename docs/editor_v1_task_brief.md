# Editor v1 — Task Brief (one big task)

*Hand-off for the executor session that builds the ParticleCraft blueprint editor
v1. Written 2026-10-24 by the design session; the owner launches it and comes back
to the result. Everything below is agreed; the executor decides the ORDER of work
and the internal design of the client code, not the scope or the rules.*

---

## 0. One paragraph of context

ParticleCraft is the Unity 6 client of the
LJPartSim molecular simulator (
`Sim.dll`, API in `Sim/orchestration/api/sim_api.h`, C# bindings in
`Assets/Scripts/Plugins/SimPlugin.cs`). The editor is a mode (`AppState.Editor`)
in which the user draws a blueprint (molecules + bonds + mech bodies + gas regions
+ groups + world settings) and presses Launch: an empty world is initialised and
the blueprint is spawned through the existing API. The in-memory model
(`PC.Blueprint`, pure C#) already exists with tests; everything else is this task.

## 1. Read first, in this order

1. `docs/editor_v1_blocks.md` (LJPartSim) — THE PLAN: scope, blocks, Blueprint
   rules and collections, JSON shape, tool set, acceptance per block.
2. `docs/editor_nodes_concept.md` — the design behind it; §5 groups, §7 snap/weld,
   §8 launch envelope and mech in the blueprint, §12 tools and interaction rules
   (the 1% tolerance, multi-site rules, drag rule, overlap classes and the launch
   gate), §12.5 fasteners palette, §13 catalog (read-only), §14 delivery mode.
3. `docs/autonomy_readiness_audit.md` — what the client looks like today and why
   Unity is blind to agents.
4. Existing code: `Assets/Scripts/Blueprint/*` (A2 + tests, read all of it),
   `Assets/Scripts/BlueprintEditor/BlueprintEditorScreen.cs`,
   `Assets/Scripts/Rendering/SimRenderView.cs` + `RenderData.cs` +
   `CpuRenderViewExample.cs` (the CPU upload path, bond buffer, layer modes),
   `Assets/Scripts/MoleculeDrawer*.cs` (current tools: camera→world, hex fill,
   rect gestures, hold tools, Esc discipline), `UI/UIKit.cs`, `UITheme`,
   `ParticleSimulation.cs` (app states, boot: `SetSubstances` from
   `StreamingAssets/substances.json`, New Game flow, `SimExists`),
   `SimPlugin.cs` (all bindings; `SpawnMolecules` wrapper with bonds,
   `SimAPI_AddMechBody`, `SetMechDrive`, `GetMechObjects`).
5. LJPartSim side for the exporter: `SimTests/scenarios/engine_test.cu`
   (`section_assembly`, ~line 1664), `SimTests/common/engine_blueprint.h`
   (`catalog_json`, `add_pin`, spawners), `SimTests/common/dump_formats.h` +
   `bond_dump.h` (LMOL/LBND readers), `SimTests/main.cpp` (command table).

Older documents (`world_editor_concept.md`, `world_document_schema.md`,
`substances_editor_brief.md`) are references only; where they disagree with the
two documents above, the two documents win.

## 2. Facts you must not rediscover

- **API**: `SimAPI_SpawnMolecules(requests, count, results, layer, bonds,
  bondCount, autoBonds)` — a bonded batch is atomic and born mature;
  `SpawnBondRequest {molA, siteA, molB, siteB}` indexes molecules WITHIN the
  batch; the engine checks `bondable`, site ordinal, distinct molecules and the
  window `σ_AB < r ≤ 2·σ_AB`. `SimAPI_AddMechBody(cx, cy, theta0, anchorMask,
  typeFront, typeBack, apertureD)` returns the id synchronously and spawns the
  payload molecules itself (`-1` = no payload on that layer); `SetMechDrive(id,
  dof, target, gain)` / `ClearMechDrive(id)`; `GetMechObjects` is the telemetry
  snapshot. Mech needs a two-layer world. `SimAPI_SetSubstances` only before
  `Initialize`; the client does it at boot. World-gen strategy `Empty` exists in
  `NewSimulationForm`.
- **Engine facts the editor mirrors**: bond rest length `a_AB = 1.122462·σ_AB`
  with `σ_AB = (σ_A+σ_B)/2`; molecule centre = rotation axis; two temperature
  scales (zone targets are SPEEDS, melt windows are T_buf; `v = 2·√(T/m)` is the
  engine's conversion — ONE marked helper in C#, nothing else); mech payloads
  must sit in carved pockets with a registered phase (θ₀ snaps to 30°).
- **Unity**: 6000.0.26f1, URP, D3D11 pinned, C# 9 / netstandard2.1, no asmdefs
  except `PC.Blueprint` / `PC.Blueprint.Tests`, UI is built in code
  (`UIBootstrapper`, `UIKit`, `UITheme`), legacy `Input`. A folder named
  `Editor` is editor-only in Unity: the mode's code lives in
  `Assets/Scripts/BlueprintEditor/`.
- **Verification method that works without Unity** (used for A2): copy
  `PC.Blueprint` sources into a scratch netstandard2.1 project with warnings as
  errors (proves no Unity types leaked), run the tests with a small .NET 9
  reflection runner against `nunit.framework.dll` from
  `Library/PackageCache/com.unity.ext.nunit*`. Client compilation can be checked
  by building a copy of Unity's generated `Assembly-CSharp.csproj` with the
  VS2022 MSBuild (`C:\Program Files\Microsoft Visual Studio\2022\Community\
  MSBuild\Current\Bin\MSBuild.exe`) in scratch.
- **Unity batchmode**: previously failed without a logged-in Hub; the Hub is
  logged in now and the licence log showed a headless entitlement — UNTESTED.
  The owner keeps the project open in the Editor, and Unity refuses a second
  instance on the same folder: use a **mirror checkout** (`git worktree` or a
  clone of ParticleCraft next to it, its own `Library/`).
- **Rules of the house**: one MSBuild / one Unity batch job at a time, never in
  parallel with another build; never kill processes you did not start; never
  overwrite or delete `Assets/Scripts/Plugins/LJPartSim/x64/Sim.dll` or `.meta`
  files; new interop structures go through `.sdef` + `SharedStructGenerator`,
  never by hand (this task should need none); commit per finished block with a
  plain message, no attribution trailers; do not push.

## 3. Work items (scope; order is yours)

Each item names its acceptance. "Self-verified" = provable by you without Unity.

0. **Design note — before any code.** Write `docs/editor_v1_design.md`: code
   layout (folders, assemblies; what is pure C# and what touches Unity); the tool
   system (`ITool` enter/exit/handlers, who draws which overlay); how the view
   gets its data (Blueprint + catalog → the CPU render path, refreshed by
   `Version`); the interface of the spawn-call builder (ONE code path for the
   dry golden and the live launch); the JSON library choice (item 4); the test
   strategy (Unity-free / batchmode / owner checklist); the order of items and
   why. It must respect the block rules of plan §2–§3. No owner approval is
   needed — it is your reference point: re-read it with this brief after every
   context compaction, and record every later deviation from it in the report.
   Acceptance: the note is committed before the first code commit.
1. **M0 probe** — try `Unity.exe -batchmode -nographics -projectPath <mirror>
   -runTests -testPlatform EditMode` on a mirror checkout. Acceptance: a written
   verdict (works / fails with the exact message). If it works, every later
   client item is verified by batchmode compile + EditMode tests. **If it fails,
   spend a bounded effort on fixing it before going blind** (read the licence
   and Editor logs, try the documented licensing flags, try the other mirror
   form — `git worktree` vs a clone); only then proceed with the scratch MSBuild
   compile as the sole client check, mark every client item in the report as
   "compiled, never run", and grow the owner checklist (§5).
2. **A2 growth** (self-verified): `Length` on bonds + `SetBondLengths`; mech
   bodies, regions, groups, world envelope collections with their invariants and
   inverse-paired primitives (plan §3); tests for every invariant and every
   primitive's undo/redo, including cascade (remove molecule → bonds + group
   membership) and group-tree rules.
3. **E catalog** (self-verified with a fixture JSON): parser of substances JSON
   schema v2 → name ↔ index, sites (local positions, σ, atom index), `bondable`,
   colours; implements `ISiteCatalog`. Unity-free class fed by the client with the
   boot JSON.
4. **A3/A4 JSON** (self-verified). **Decide the JSON library before writing
   code and record the choice in the progress file**: `JsonUtility` cannot hold
   dictionaries or preserve unknown fields, so the byte-identical round-trip
   needs a real library (e.g. Newtonsoft via the Unity package
   `com.unity.nuget.newtonsoft-json`) usable from `PC.Blueprint` without engine
   references. The shape of plan §4; types by name; missing
   names → a loud refusal listing them; `formatVersion` check; unknown fields
   preserved where the serializer allows; sorted by id; load→save byte-identical
   round-trip test; part files (no `world`) insert as groups with fresh ids.
5. **Queries** (self-verified): `FindNearestAtom`, `AtomsInRect`,
   `ConnectedComponent`, `SiteWorldPositions`, `SnapCandidates` (12 points per
   site at `a_AB`, occupied points removed, pair-dependent radius),
   `Conflicts` (red `r < σ_AB`, amber `σ_AB ≤ r < 1.122·σ_AB` for non-bonded
   pairs; bonds outside `σ_AB < r ≤ 2·σ_AB`; per layer). Brute force behind
   interfaces.
6. **Region materialisation** (self-verified, deterministic): hex lattice at the
   pitch implied by density (or count → pitch), clipped by the rect, a node lives
   if nobody existing is closer than `1.122·σ_avg − δ`; substance one per region;
   velocity direction from `hash(node index, seed)`, speed from the marked
   temperature helper. Same function serves the preview and the launch.
7. **D spawn-call builder** (self-verified by a **dry compile golden**): blueprint
   → ordered list of calls (per layer: one `SpawnMolecules` batch with bonds in
   id order; then `AddMechBody` per body + `SetMechDrive` where present; then
   regions in id order) rendered as text; a golden file for the exported ICE
   assembly. The live `D` is the same builder bound to `SimPlugin`.
8. **X exporter** (LJPartSim, self-verified by diff against the golden of item
   7 after a round trip): a `SimTests.exe engine export <dir>` command that runs
   `section_assembly`'s construction WITHOUT updates (zone activated with
   `activate_zone_no_tick`, bodies spawned, no `run_updates`), dumps LMOL/LBND,
   and writes `ice_assembly.json` (plan §4 shape, types by the catalog names of
   `catalog_json`) + the matching `substances.json`; mech bodies written from the
   same literals `add_pin` uses (pose, mask, types, θ₀). Build with the VS2022
   MSBuild, `.sln`, incremental, touch the instantiating `.cu` after `.cuh` edits
   (see LJPartSim `CLAUDE.md`). Alternative if simpler: a recorder around the
   spawn calls instead of dumps — your call, same output.
9. **B view** (client): `SimRenderView` CPU path fed from `IBlueprintView` +
   catalog each frame the `Version` changed: atoms (sites of multi-site
   molecules), bonds (bond buffer; colour by strain later), mech payload ghosts
   from the type, region preview molecules drawn distinguishably, inactive layer
   dimmed with the existing layer modes. Draws no selection.
10. **C tools** (client): the set of plan §6, built on A2 primitives + queries;
    selection overlay, snap ring, dashed to-be-cut bonds, red/amber conflicts and
    the counter are the tools' own overlays; one tool-system (an `ITool` with
    enter/exit/handlers), NOT three enums like `MoleculeDrawer`; Esc discipline
    as in `PauseMenuController`; undo/redo via `BlueprintHistory` transactions
    (one per gesture).
11. **D launch** (client): the world form (envelope fields) next to Launch;
    Launch = refuse if `Conflicts` reports red or out-of-window bonds (list +
    jump) → `Initialize` with the envelope and `Empty` world-gen → the item-7
    builder against `SimPlugin` → `Play`; Stop = `Shutdown` → back to Editor with
    the blueprint as it was. `SimExists` semantics as in step 0.
12. **Parts folder**: `StreamingAssets/parts/` (or a user folder) listing
    blueprint part files; the exporter's output split into parts (cylinder,
    piston, rod, crank, joint cell, gears) is the first content. Insert = group.

Out of scope (do not start): sliders/slabs, radial templates, overlays by
temperature/strain, substance editing, catalog sharing, strict no-overlap mode,
spawn API taking a temperature, any Sim.dll change.

## 4. Gates and stop rules

- A self-verified item is done only when its tests pass in the scratch runner;
  commit it.
- A client item is done when it compiles (batchmode or scratch MSBuild) and, if
  batchmode works, EditMode tests pass; commit it and add its click-through to
  the checklist.
- A red gate you cannot explain in a self-verified item: fix it, do not weaken
  the test; a red gate in a client item you cannot verify: stop THAT item,
  record it in the report, continue with items that do not depend on it.
- Never fit a test to the code; never change `Sim.dll` or the engine to make the
  editor pass.
- **Progress file**: after EVERY finished (or stopped) item append to
  `docs/editor_v1_progress.md` — item, status, commit, decisions taken, what is
  next. The task is long and will outlive context compactions (they happen
  automatically and are normal — do not ration your work around them): after a
  compaction, re-read this brief, the design note and the progress file before
  continuing, never resume from memory.
- **Report, kept from item 0 on** (`docs/editor_v1_report.md`): progress = WHERE
  you are; the report = WHAT you found. Append as it happens: decisions taken on
  the way, deviations from the plan or the design note and why, surprises (where
  reality differs from this brief), workarounds and skipped items, owner
  checklist entries the moment they appear. At the end add the summary: what is
  done per item with commits, what is not, the M0 verdict.

## 4a. Questions, then autonomy

- **Before you start** (before item 0), ask the owner every question that would
  change the scope or the design — in one message. Then wait for the answers.
- **Once you start, you work to the end** without asking. When something cannot
  be solved or done: first make several honest attempts the proper way; only
  then skip it or take a workaround — never a workaround that weakens a test,
  touches `Sim.dll`, or breaks the block rules. Every skip and workaround goes
  into the report with what you tried. A skipped item does not stop the items
  that do not depend on it.

## 5. Owner checklist (filled by the executor, done by the owner)

1. Open ParticleCraft in the Unity Editor; let it import; commit the `.meta`
   files it generates.
2. Test Runner → EditMode → run all `PC.Blueprint.Tests` (count expected: …).
3. Menu → Editor: palette lists the substances; place molecules on both layers;
   snap ring visible; bond two sites; fill a rectangle; select / move / rotate;
   weld; place a nail, an axis, a hinge; draw a gas rectangle; insert
   `parts/cylinder.json`; undo/redo through all of it.
4. Load `ice_assembly.json`; the picture matches the SVG frames of the stand.
5. Launch: the assembly spawns and runs; Stop returns to the editor with the
   blueprint intact.
6. (…items the executor adds…)
