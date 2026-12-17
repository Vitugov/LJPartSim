# Editor v1 — Design Note (the executor's reference point)

*Written 2026-10-24 by the executor session before the first code commit
(`editor_v1_task_brief.md` item 0). Not an owner contract: it is the point I
re-read after every context compaction together with the brief and the progress
file. Every later deviation from it is recorded in `editor_v1_report.md`.
Owner rulings of 2026-10-24 that shaped it: catalog switch on load, ICE export
with `wall=7, weld=0`, gears as a separate part set, in-house JSON, mirror =
clone, file picker = panel over two folders.*

---

## 1. Code layout

### 1.1 ParticleCraft

```
Assets/Scripts/Blueprint/                 asmdef PC.Blueprint (noEngineReferences) — PURE C#
  Blueprint.cs, Molecule.cs, Bond.cs, Vec2.cs, BlueprintChange.cs,
  BlueprintHistory.cs, IBlueprintView.cs, ISiteCatalog.cs      (A2, as shipped)
  MechBody.cs, GasRegion.cs, Group.cs, WorldEnvelope.cs          (A2 growth, item 2)
  EngineUnits.cs            the ONE marked helper: rest length, σ_AB, v = 2·√(T/m)
  Catalog/  ISubstanceCatalog.cs, SubstanceCatalog.cs, SubstancesJsonParser.cs   (E, item 3)
  Json/     JsonValue.cs (tree), JsonReader.cs, JsonWriter.cs, BlueprintJson.cs   (A1/A3/A4, item 4)
  Queries/  BlueprintQueries.cs, Conflicts.cs, SnapRings.cs                       (item 5)
  Regions/  RegionMaterializer.cs                                                 (item 6)
  Launch/   SpawnCalls.cs (call records), SpawnCallBuilder.cs, SpawnCallText.cs   (D dry, item 7)
  Tests/    asmdef PC.Blueprint.Tests (EditMode) — one test file per area
Assets/Scripts/BlueprintEditor/           Assembly-CSharp (Unity) — THIN
  BlueprintEditorScreen.cs   mode shell: panels, palette, world form, file panel, buttons
  BlueprintSession.cs        owns Blueprint + History + catalog + selection; the one object tools share
  CatalogLoader.cs           substances JSON file → SubstanceCatalog; catalog switch (SetSubstances)
  BlueprintRenderer.cs       block B: two SimRenderViews fed from IBlueprintView + catalog
  Tools/ToolSystem.cs, ITool.cs, ToolContext.cs, <OneTool>.cs each        block C
  EditorOverlay.cs           GL overlay drawn by the tool system (selection, rings, conflicts)
  BlueprintLauncher.cs       block D live: SimPlugin sink + residency wait + Stop
  BlueprintFiles.cs          folders, listing, load/save/insert-part
Assets/StreamingAssets/blueprints/ice_assembly.json, substances_engine.json, substances_gears.json
Assets/StreamingAssets/parts/*.json, parts/gears/*.json                 (item 12)
Tooling/unityfree/           the scratch build + NUnit reflection runner (committed; outside Assets)
```

Rules: `PC.Blueprint` never references UnityEngine (proved by the scratch
netstandard build with warnings as errors). The Unity side holds no geometry
logic — picking, snapping, conflicts, materialisation and the call list all
live in `PC.Blueprint` and are tested there. Nothing in `Assets/Scripts/Editor`
(Unity's editor-only folder); everything lives under `BlueprintEditor/`.

`.meta` files: Unity 6 writes a two-line `.meta` for scripts
(`fileFormatVersion: 2` + `guid:`); folders get the `DefaultImporter` block.
I generate them myself (fresh random GUIDs) for every new file and folder, so
the main checkout and the mirror agree and the owner's Editor has nothing to
invent. No script of mine is referenced from a scene, so GUIDs carry no
cross-reference risk.

### 1.2 LJPartSim

```
SimTests/common/blueprint_export.h   recorder (spawn batches, mech bodies, gas) + JSON writer
SimTests/scenarios/engine_test.cu    `engine export <dir>`: section_assembly's construction
                                     without updates, dumps, ice_assembly.json + substances_engine.json + parts
SimTests/scenarios/gears_test.cu     `gears export <dir>`: one wheel pair → parts/gears + substances_gears.json
```

No change to `Sim/` (the brief forbids engine changes; none is needed).

## 2. Blueprint model (A2 growth) — invariants and primitives

One id counter for molecules, mech bodies, regions and groups (ids never
reused; undo restores the same ids through the internal `*Core` paths).

| Collection | Value | Structural invariants (checked) |
|---|---|---|
| molecules | `Molecule{Type, Pos, Angle, Layer}` | as shipped |
| bonds | `Bond{A, B}` key + optional explicit `Length` kept in a side table `Dictionary<Bond,float>` (a struct key cannot carry a mutable payload) | as shipped; `SetBondLengths`: bond exists, length finite and > 0, or clear |
| mech | `MechBody{Pos, Theta0, AnchorMask, TypeFront, TypeBack, ApertureD, Drive?}`, `MechDrive{Dof, Target, Gain}` | types exist or −1, ≥ 1 payload, mask ⊂ {1,2,4}, aperture ≥ 0 finite, drive dof ∈ {1,2,3} and its anchor bit not set, finite pose |
| regions | `GasRegion{Layer, Rect, Type, Fill{Kind: Count\|Density, Value}, Temperature, Seed}` | finite rect, type exists, layer ∈ {0,1}, fill > 0, temperature ≥ 0 |
| groups | `Group{Name, Source, Molecules[], Mech[], Regions[], Groups[]}` | every member exists, no member in two parents (molecule/mech/region/group each has ≤ 1 parent), no cycles |
| world | `WorldEnvelope{Gravity, TwoLayers, Bonds, Formation, Energy, ExchangeBeta, OpenBoundary}` | finite gravity, β ∈ [0,1] |

Cascades (all recorded for undo): removing a molecule removes its bonds, its
bond lengths and its group membership; removing a mech body / region removes
its membership; deleting a group removes it from its parent and frees its
members (child groups become top-level) — ungroup semantics.

Primitives (batched, validated whole, then applied; every one has an inverse
record): `AddMolecules/RemoveMolecules/SetPoses/AddBonds/RemoveBonds` (shipped),
`SetBondLengths`, `AddMechBodies/RemoveMechBodies/SetMechBodies`,
`AddRegions/RemoveRegions/SetRegions`, `CreateGroups/DeleteGroups/SetGroupMembers`,
`SetWorld`. `IBlueprintView` grows read-only faces for each collection plus
`BondLength(bond)`, `ParentGroupOf(kind, id)`.

NOT checked here (queries / launch validator): bond window, overlap, pocket fit.

Drive dof numbering = the engine's (`MECH_DRIVE_X=1, Y=2, THETA=3`); the plan's
JSON example `dof: 2` under mask X|Y is treated as a typo (reported).

## 3. Catalog (E)

`ISubstanceCatalog : ISiteCatalog` adds: `Name(type)`, `TryIndex(name)`,
`SiteLocal(type, site)`, `SiteSigma(type, site)`, `SiteAtom(type, site)`,
`SiteMass(type, site)`, `MoleculeMass(type)`, `Bondable(type)`, `Color(type)`
(RGB floats), `Size(type)`, `AtomCount`, `AtomColor/AtomSize(atom)`.
`SubstancesJsonParser.Parse(string json)` reads schema v2 (`atoms[]`,
`molecules[].sites[]`) through the in-house JSON tree — no `JsonUtility`, so
the parser is Unity-free and testable with a fixture. Unknown fields ignored
(the editor never writes the catalog). Duplicate names = parse error.

Client side (`CatalogLoader`): boot catalog = `StreamingAssets/substances.json`
(already `SetSubstances`'d by `ParticleSimulation`); the editor parses the same
text. **Catalog switch** (owner 2026-10-24): on blueprint load / part insert,
if the file's `catalogFile` names a different file in `StreamingAssets` and no
simulation exists, the client reads it, calls `SimPlugin.SetSubstances`,
invalidates `VisualSettingsHelper`/`SubstanceData` caches, rebuilds the
palette and the render lookups, and the blueprint is loaded against the new
catalog. The current catalog name shows in the editor panel. A blueprint saved
from the editor writes the current catalog's file name.

## 4. JSON (A1/A3/A4) — in-house

Decision (recorded here and in the progress file): no Newtonsoft. `Json/` is
a ~400-line tree: `JsonValue` (object with ORDERED members, array, string,
number, bool, null). Numbers parsed from a file keep their source text, so an
unknown field round-trips byte-identically; numbers we write come from
`JsonNumber.Format(float/double/int)`: integers plainly, floats as the shortest
`G{n}` (n = 1..9, invariant culture) that parses back to the same float — a
runtime-independent rule (no reliance on "R"). Writer: canonical layout, 2-space
indent, one entity object per line inside the entity arrays, `\n` line ends,
UTF-8 without BOM.

Shape = plan §4 (`format`, `formatVersion: 1`, `catalogFile`, `world`,
`layers[2]{molecules, bonds, regions}`, `mech`, `groups`). Load: `format` and
`formatVersion` checked first (loud refusal); every `type` name resolved through
the catalog — ALL missing names collected and refused in one message; ids in the
file are remapped onto fresh blueprint ids (the file's ids only serve
references), and the loader records the mapping so groups/bonds/mech refer
correctly. Save: everything sorted by id; `len` only where an explicit length
exists; `drive` only where present; `typeBack: null` for no payload; unknown
members of the root, of `world`, and of every entity object are preserved
(kept in a side table keyed by entity id during the session, written back on
save). Round-trip test: load(A) → save → B; load(B) → save → C; `B == C`
byte-for-byte, and B equals A for files A written by this writer.
Part file = same shape without `world`; `Insert(part)` = load its content with
fresh ids and wrap it in one group `{Name = file stem, Source = relative path}`
— members = all top-level entities of the part; the part's own groups become
child groups.

## 5. Queries (item 5) — `Queries/`, static, brute force

Inputs: `IBlueprintView` + `ISubstanceCatalog`; outputs are plain structs.
- `SiteWorldPositions(mol)` = `Pos + R(Angle)·local`.
- `FindNearestAtom(layer, pos, maxDist)` → `AtomHit{AtomRef, Pos, Dist}` or none.
- `AtomsInRect(layer, rect)` → atoms (molecule ids too).
- `ConnectedComponent(molId)` → molecule ids through bonds.
- `SnapCandidates(layer, paletteType, cursor, radius)` → points: for every
  existing site S of type/σ_S within `radius`, 12 points at `a_AB(σ_S, σ_P)`
  in directions 30°·k, minus points already occupied (an existing site within
  `0.5·a_AB`); for a multi-site palette type the ring uses the handle site's σ.
- `Conflicts(layer filter?, subset?)` → `ConflictReport{Red[], Amber[], BadBonds[]}`
  where pairs are atoms (molecule sites AND mech payload sites from the
  catalog type at the body pose + θ₀, on the payload's layer); classes by
  §12.4 of the concept: red `r < σ_AB`, amber `σ_AB ≤ r < 1.122462·σ_AB`
  for NON-bonded pairs; bonds outside `σ_AB < r ≤ 2·σ_AB` are bad. Same layer
  only. Gas regions never conflict.
- Mech payload geometry helper `MechPayloadSites(body)` is shared by Conflicts
  and the view.

## 6. Region materialisation (item 6)

`RegionMaterializer.Materialize(region, catalog, occupiedSitesOnLayer) →
List<RegionMolecule{Pos, Velocity, Type}>`. Hex lattice (rows at pitch·√3/2,
odd rows shifted by pitch/2) anchored at the rect's lower-left corner with the
pitch `p`: Count → `p = √(2·A / (√3·n))`; Density (molecules per Å²) →
`p = √(2 / (√3·ρ))`. Nodes inside the rect survive if no existing atom is
closer than `1.122462·σ_avg − ε` (σ_avg = mean of the region type's site σ and
the neighbour's σ, ε = 1% of that). Velocity: direction `2π·hash(i, j, seed)`
over the node's integer lattice indices (position-local, not enumeration
order), speed `EngineUnits.SpeedFromTemperature(T, MoleculeMass(type))`.
The same function feeds the preview (view) and the launch (builder).

## 7. Spawn-call builder (item 7) — one code path

`SpawnCallBuilder.Build(view, catalog) → LaunchPlan{ Calls: List<SimCall> }`.
Records (pure data): `SpawnBatch{Layer, Molecules[]{Type, X, Y, Vx, Vy, Angle}, Bonds[]{A, SA, B, SB}, AutoBonds=false, Origin (what it came from)}`,
`AddMechBody{Key, X, Y, Theta0, Mask, TypeFront, TypeBack, ApertureD}`,
`SetMechDrive{Key, Dof, Target, Gain}`. Order: layer 0 molecule batch (id
order; bonds sorted canonically, indices into the batch), layer 1 batch, then
mech bodies in id order (each followed by its drive), then regions in id order
(layer 0 then 1), each region one bondless batch. Empty batches are skipped.
`SpawnCallText.Render(plan, catalog)` prints it with type NAMES and the
in-house number format → the dry golden. The live launch walks the same plan
through `ISimCallSink`; `SimPluginSink` maps keys to returned mech ids.

## 8. Exporter (item 8, LJPartSim)

`engine export <dir>`: `section_assembly`'s construction with `wall_rows=7`,
`weld_nails=false`, no `run_updates` (zone via `activate_zone_no_tick`).
A recorder in `blueprint_export.h` wraps the spawn and `add_pin` calls of
`engine_blueprint.h` (an `inline` hook pointer, null = plain call), recording
every batch's requests (positions, types, orientation, velocity, layer, batch
label) and every mech body (pose, mask, types, θ₀). Bonds of autoBonds
batches are read back from the LBND/LMOL dumps taken right after the build:
dump molecules are matched to recorded requests by position (same layer,
nearest within 1e-3 Å) and bonds reconstructed through `partner_tag` +
`partner_ord` → (molecule index, site). Gas = the recorded `spawn_gas` call as
ONE region: rect, `count` = requested, `temperature = m·v²/4`, `seed = salt`.
Writer: `ice_assembly.json` (world envelope from the stand's settings),
`substances_engine.json` (the catalog string), and parts split by batch label:
`cylinder` (+6 nails), `piston` (+piston pin), `rod`, `crank` (+axis +crank
pin), `joint_cell` (a 5×5 piston-lattice plate with one bearing cell, built in
the export command only). `gears export <dir>` records the `pair` wheels into
`parts/gears/*.json` + `substances_gears.json`. Verification: the exporter's
JSON loads in `PC.Blueprint`, round-trips, and its builder text equals the
committed golden (recorded once, inspected by eye against the stand's SVG
frame).

## 9. View (B)

`BlueprintRenderer` (Unity): two `SimRenderView`s made with the renderer's
mesh/materials (`ParticleRenderer.CreateCompatibleView` gains a particle-size
argument because no simulation has initialised it in Editor state):
1. **matter view** (ColorMode 0 = type colours): molecules as RawParticles
   (Molecules mode; type = catalog index) and bonds as RawBonds (COM to COM,
   multiplicity grouped per molecule pair, strain from the bonded sites'
   distance). The ACTIVE layer is written with layer bit 0, the inactive with
   bit 1, meta `layerMode = FrontOverBack`, inactive records first → the
   shader dims the inactive layer with the existing path. A layer toggle also
   offers front-only/back-only.
2. **ghost view** (ColorMode 1 = speed gradient, a colour family no type
   uses): mech payload ghosts (payload type's sites at the pose, speed01 =
   0.35) and region preview molecules (speed01 = 0.9). Distinguishable without
   any shader change.
Re-upload when `Version` changed or the layer toggle changed; `PositionOffset
= −camera centre` every `LateUpdate` (origin O = world 0,0; float positions).
Capacities grow by doubling. Draws no selection.

## 10. Tools (C)

`ToolSystem` (one class, legacy `Input`): current `ITool`, routes
pointer/keys/wheel each `Update`, draws overlays in `OnRenderObject` through
`EditorOverlay` (GL lines/triangles, the `MoleculeDrawer.Rendering` idiom).

```csharp
interface ITool {
  string Name { get; }
  void Enter(ToolContext ctx); void Exit();
  void PointerDown(Vec2 w, int button, Mods m); void PointerMove(Vec2 w, Mods m); void PointerUp(Vec2 w, int button, Mods m);
  void Wheel(float delta, Mods m);           // θ / lattice switch
  bool Cancel();                             // Esc: true = consumed (pending state dropped)
  void DrawOverlay(EditorOverlay gl);
}
```
`ToolContext` = `BlueprintSession` (blueprint, history, catalog, selection,
active layer, palette type, weld mode, snap on/off) + camera adapter + the
conflict cache (recomputed when `Version` or the drag state changes).
Tools: `PlaceTool` (snap ring, θ by wheel), `BondTool`, `FillTool`
(rect/hex/circle, lattice switch, single-site only), `SelectTool` (click /
rect / double-click component; move + rotate with the §12.3 drop rule; Shift
= keep as prestress), `WeldTool` (near-rest / everything bondable),
`MechTool` (nail / axis / hinge; drive edited in the properties panel),
`GasRectTool`, `InsertPartTool` (ghost follows the cursor, click = insert as a
group). Group enter/ungroup, substance swap, undo/redo, Launch are panel
buttons on the session. Every gesture = one `history.Begin(label)`
transaction. Esc chain: `PauseMenuController` asks the editor screen first
(`CancelPending()`: sub-panel → tool pending state → tool back to Select),
then `ExitEditor()` to the main menu; the blueprint stays in memory and
re-entering the editor shows it again.

## 11. Launch (D)

`BlueprintLauncher`: (1) `Conflicts` over the whole blueprint — any red pair or
bad bond disables Launch and fills a list panel with jump-to (camera centre);
(2) `SimSettings` from the envelope: `PhysicsSettings{gravity, bond, energy}`,
`general.simulateTwoLayers`, `openBoundary`, world-gen `Empty`;
`ParticleSimulation.StartNewSimulation` (render setup as today) and a new
flag `LaunchedFromEditor`; (3) mark the blueprint bounding box expanded by one
domain constant-active (the frozen skin refuses a bonded batch that touches it
— the stand uses a 4×4 zone for the same reason) and poll until the first
batch is accepted (`SpawnWhenResident` idiom, ≤ 300 frames); (4) walk the
`LaunchPlan` through `SimPluginSink`; (5) `Play`. Stop = a "Stop → Editor"
button in the pause menu (visible only for a world launched from the editor):
`Shutdown`, render teardown as `StopToMenu`, state `Editor` with the blueprint
untouched (nothing is imported back).

## 12. Test strategy

- **Unity-free** (items 2–7): `Tooling/unityfree/run.ps1` copies
  `Assets/Scripts/Blueprint/**/*.cs` (minus `Tests/`) into a scratch
  netstandard2.1 library with `TreatWarningsAsErrors` (no Unity types can
  compile there), builds the tests into a second netstandard2.1 library against
  `Library/PackageCache/com.unity.ext.nunit/net40/unity-custom/nunit.framework.dll`,
  and runs them with a small .NET 9 console runner (reflection over
  `[SetUp]/[Test]/[TearDown]`, catches NUnit's assertion exceptions, prints
  pass/fail counts, exit code). Builds go through `dotnet build` and are never
  run concurrently with MSBuild or Unity batchmode.
- **Client** (items 9–11): mirror clone `<ParticleCraft>_mirror`;
  before each run `robocopy /MIR` of `Assets`, `Packages`, `ProjectSettings`
  from the main checkout (uncommitted work included); `Unity.exe -batchmode
  -nographics -projectPath <mirror> -runTests -testPlatform EditMode
  -testResults <xml> -logFile <log>`; a compile error shows in the log, test
  results in the XML. If M0 fails after the bounded effort of the brief, the
  fallback is building a copy of Unity's generated `Assembly-CSharp.csproj`
  with the VS2022 MSBuild in scratch and marking client items "compiled, never
  run".
- **Owner checklist** grows with every client item.

## 13. Order of items and why

0 design → 1 M0 probe (start the clone and the first import early; while it
imports I write code, never a build in parallel) → 2 A2 growth → 3 catalog →
4 JSON → 5 queries → 6 regions → 7 builder + a small hand-written golden →
8 exporter (needs 2–7 to validate its output; adds the ICE golden) → 9 view →
10 tools → 11 launch → 12 parts folder (content from 8). Pure items first
because they are self-verified and everything Unity-side consumes them; the
exporter before the view so the view has real geometry to show; parts last
because they only package the exporter's output.
