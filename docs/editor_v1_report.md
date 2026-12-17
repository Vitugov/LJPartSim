# Editor v1 — Report (WHAT the executor found)

*Kept from item 0 on. Decisions taken on the way, deviations from the plan or
the design note and why, surprises (where reality differs from the brief),
workarounds and skipped items, owner checklist entries as they appear. The
summary at the end is written when the task ends.*

## Findings and decisions (chronological)

- **2026-10-24, before item 0.** Facts found while reading that the brief did
  not state:
  - `com.unity.nuget.newtonsoft-json` is NOT in the project (manifest or
    package cache) → in-house JSON chosen (owner agreed).
  - The ICE stand's catalog (`engine_build::catalog_json`, 29 types) is a
    different file from the client's `StreamingAssets/substances.json`; names
    do not collide. Plan §4a's "catalogFile is informational" would make the
    exported assembly and the parts unloadable → catalog switch on load
    (owner agreed).
  - `section_assembly` defaults to `wall_rows = 4` with nails WELDED by
    `BondZone` after 40 updates; the export runs without updates and the
    editor has no BondZone → export uses `wall = 7, weld = 0` (owner agreed).
  - The gears stand has its own catalog (GearRim, GearTooth, …) → separate
    part set with its own catalog file (owner agreed).
  - The plan's JSON example has `drive.dof = 2` under `anchorMask = 3` (X|Y);
    the engine numbers drives X=1, Y=2, Θ=3, so that drive would act on an
    anchored axis. Treated as a typo; the editor uses the engine numbering.
  - ParticleCraft had an uncommitted newer `Sim.dll` (byte-identical to
    `LJPartSim/x64/Release/Sim.dll`, 2026-10-23 21:58) and a scene change
    (a `CpuRenderViewExample` object). Committed and pushed as `bdef77c`
    before any work, per the owner.
  - Unity 6 writes two-line `.meta` files for scripts; the executor generates
    them itself for new files (see design §1.1).
  - `ParticleRenderer.CreateCompatibleView` takes the particle size from a
    simulation that was initialised; in Editor state none exists → the view
    code needs a particle-size argument (design §9).

- **2026-10-24, item 1 (M0).** Batchmode on the mirror WORKS: `-runTests
  -testPlatform EditMode` → exit 0, 27/27 passed, ~3 min with the first import.
  The licence log shows a harmless `Code 10 while verifying Licensing Client
  signature … ignoring` followed by a successful entitlement resolve. The
  earlier memory note «batchmode needs a logged-in Hub» is confirmed resolved
  while the Hub runs.

- **2026-10-24, item 7 (mirror run).** Unity's Mono and the .NET 9 scratch
  runner do NOT agree bit for bit on float arithmetic: the region lattice
  positions/velocities differed by 1–2 float ulps (the mini golden failed
  only in Unity). Fixes: the materialiser runs its lattice arithmetic in
  double and casts at the end (one ulp still differed in one coordinate), and
  the dry text now rounds every number to 1e-4 — the golden proves the call
  list and poses to 0.1 mÅ, byte-exactness of stored values is proven by the
  JSON round trip. Consequence for the future: any cross-runtime golden must
  avoid float chains or round. Also found (and understood at the very end):
  `& Unity.exe …` in PowerShell returns AT ONCE — Unity is a GUI-subsystem
  process and PowerShell waits only for console apps — so the script's "exit
  code" was the launcher's 0 and its summary ran before the log existed; the
  bash pipe behind it was what actually waited for Unity (the inherited stdout
  handle). The mirror script now runs Unity with `Start-Process -Wait` and
  judges by the results XML and the last compile pass.

- **2026-10-24, item 8 (gears export).** The `pair` stand's BIRTH pose is
  tip-to-tip: with A at phase 7.5° and B at 22.5° (`PI/12 + PI/24`, "gear B
  phase +15 deg") the two tooth tips facing each other across the centre line
  land 0.47 Å apart (and a second pair 4.15 Å apart, σ_AB = 4.48). The stand
  survives it only because runtime spawns are born with intro-λ (ghost phase
  ~30 updates): the free wheel B rotates into mesh before the repulsion is
  real. The editor's launch gate follows the concept (§12.4: red = explodes at
  launch, "born mature" is trusted) and refuses that pose — correctly by its
  own rule, and a useful reminder that the stands lean on λ-softening the
  editor does not model. The export seats B at A's phase (A's tooth on the
  valley bisector of B, `u = R_tip` → the stand's own "bottom-of-valley"
  arithmetic says seated at rest); the `pair` stand itself is untouched.
- **2026-10-24, item 8 (export mechanics).** Dumps taken right after
  `SimAPI_SpawnMolecules` with NO update already hold the molecules and the
  birth bonds (spawns land synchronously), so the brief's "without updates"
  export works as written. A batch placed inside the zone's frozen skin
  (joint cell at x = 220 in a −75..225 zone) reports accepted but never lands
  — the spawn status is optimistic; the exporter's dump match caught it.
- **2026-10-24, item 8 (ICE launch gate).** The exported assembly passes the
  editor's gate: 0 red pairs, 0 bonds outside the window over 678 molecules,
  9 payload bodies and 1740 bonds — the pocket/pin seats of the stand are
  exact lattice seats, as designed.

## Deviations from the design note

- **Item 4 — load keeps file ids (design §4 said "ids remapped onto fresh ids").**
  With fresh ids the load order (molecules, regions, mech, groups) renumbered
  entities whenever the original had created them in another order, and the
  save → load → save bytes differed (ids are written). Remapping in global
  file-id order would still break on groups whose members were added later
  (member id > group id). So a FULL load requires a pristine blueprint and
  keeps the ids exactly (internal `Import*` paths record ordinary journal
  entries; the counter jumps past the file's maximum); `InsertPart` keeps the
  fresh-id rule. Every valid file now round-trips byte for byte, not only
  contiguous ones.

- **Item 10 — the wheel.** The camera zooms on the plain wheel everywhere in the
  client (`MainControlHandler`), so the concept's "θ by wheel" became Shift+wheel
  (zoom suppressed while Shift is held in the editor) plus Q/E keys; the same
  pair switches the fill lattice and rotates a selection by 30°.
- **Item 10 — selection and mech bodies.** The concept says "the selection
  carries every mech body that has at least one selected payload"; payloads are
  not blueprint molecules, so there is no membership to follow. A body joins
  the selection when its payload site is clicked (Shift+click toggles) or lies
  inside the rect; a body never follows a molecule selection by itself.
- **Item 10 — groups.** No "enter group" mode in v1: Alt+double-click selects
  the whole root group of a molecule, plain double-click the connected body;
  Group wraps loose entities and the ROOT groups of grouped ones (concept §5:
  welding two nodes makes a parent group), Ungroup deletes the root groups the
  selection touches (members survive).
- **Item 10 — A2 grew `SetTypes`** (design note §2 listed no type primitive):
  the substance swap of a single-type group needs it; validated against the
  bonded site ordinals, with its inverse record and tests.

## Skips and workarounds

(none yet)

- **2026-10-24, owner click-through, first finding.** Inserting `parts/cylinder.json`
  on the boot catalog failed with "part needs substances missing from the
  catalog": the design note promised the catalog switch on part insert too, the
  code did it only on blueprint load. Fixed (ParticleCraft, after `34fb87c`): a
  part made on another catalog switches the catalog while the blueprint is
  EMPTY (type indices change meaning with the catalog, so content cannot
  survive a switch); with content present the insert is refused with the reason
  and the way out (open a blueprint of that catalog, or New blueprint and insert
  first). Checklist consequence: insert parts into an empty blueprint or into
  `ice_assembly.json`, not into a Water sketch.

- **2026-10-24, owner click-through, second ruling: ONE catalog.** The owner
  found three catalogs (boot / engine / gears) inconvenient and asked for one.
  Done: `Tooling/catalogmerge` (C#, on the editor's JSON tree) concatenates
  boot → engine → gears, keeping the boot indices (the demo scenes hard-code
  Water = 3, Dimer = 8), renaming the two colliding ATOM names of the gears
  stand (`S`, `G` → `GearsS`, `GearsG`; molecule names never collided), and the
  merged file passed the library's validator (`SimTests.exe catalog validate`,
  a new command). Shipped as `StreamingAssets/substances.json` (22 atoms, 53
  molecules) — whose SOURCE is `LJPartSim/Sim/substances.json`: the Sim
  project's post-build copies it into the Unity StreamingAssets (and into
  `x64/Release` for SimTests) on every build, which silently reverted the
  first attempt that edited the Unity copy directly. The merged file lives at
  the source now; `substances_engine.json` / `substances_gears.json` are no
  longer shipped, the exporters write them only as merge inputs and name
  `substances.json` as the blueprints' catalog (`engine export <dir>
  [catalogFile]`). The catalog-switch mechanism of block E stays (user
  catalogs), but nothing shipped needs it any more. Consequence for the owner
  checklist: the New World form now lists 53 substances; the stand substances
  (Part, Piston, Gas, Gear…) are selectable there too. `SimTests.exe smoke`
  on the merged catalog: 26/26 PASS (the library's gates do not depend on the
  catalog's size; indices 0..8 unchanged).

- **2026-10-24, owner click-through, third finding.** Picking a second part
  always inserted the first: `ToolSystem.SetTool` returned early when the
  chosen tool was already current, so `InsertPartTool.Enter` (which reads the
  part file and builds the ghost) never re-ran. Fixed: selecting the current
  tool re-enters it (Exit → Enter), and the Insert tool also re-prepares when
  `PendingPartPath` changes under it.

## Skipped items

None. Every item of the brief (0–12) is implemented and committed.

## Owner checklist (filled by the executor, done by the owner)

Everything Unity-free is proven by tests (130 EditMode tests, green in the
scratch runner AND in Unity batchmode on the mirror). The client items compile
and their tests pass in batchmode, but nobody has CLICKED them yet — the
items below are the click-through. Expect rough edges in layout (panels are
built blind) rather than in the model.

1. Open ParticleCraft in the Unity Editor (`master`, HEAD `bf7d388`); let it
   import. The executor generated every new `.meta` itself (Unity 6 two-line
   form); if the Editor rewrites any of them, commit the rewrite.
2. Test Runner → EditMode → run all `PC.Blueprint.Tests`: **130 expected**,
   0 failures (the goldens read files under `Assets/`, so run from the project).
3. Menu → **Editor**. Top-left bar: document · catalog · conflict counter;
   left column: tools (hotkeys V P B F Alt+W M G), palette ◀ ▶, Snap toggle,
   per-tool rows, actions; right column: Layer (Tab), View atoms/molecules,
   Blueprints…, Parts…, New; bottom-right: the world form + Launch; bottom-left:
   status line. Camera: WASD + wheel as in the sandbox.
   - **Place** (P): rings appear around existing sites; the molecule snaps to
     the nearest point within ~14 px; Q/E (or Shift+wheel) turn θ by 30°.
   - **Bond** (B): click two sites of different molecules; a stretched pair is
     recorded as prestress and said so in the status line; same pair again
     removes the bond.
   - **Fill** (F): anchor click, far corner click; Shape / Lattice buttons;
     the preview shows the nodes; the body is born bonded.
   - **Select** (V): click / Shift+click / rect; drag a selected molecule to
     move everything selected; bonds to be cut are dashed during the drag;
     Shift held at the drop keeps them as prestress; dbl-click = body,
     Alt+dbl-click = group; Q/E rotate 30°; Delete.
   - **Weld** (Alt+W): body A click, body B click; Shift+click = weld to all.
   - **Mech** (M): Kind button cycles nail / axis / hinge; the payload is the
     palette substance (e.g. `PinSpline` from the engine catalog); select the
     body → the properties panel shows drive target/gain + Set/Clear.
   - **Gas** (G): two clicks; select the region → fill kind / fill /
     temperature + Apply.
   - **Parts…** → `cylinder.json`: a ghost follows the cursor, click inserts a
     group; Group / Ungroup / Retype → palette on a selection.
   - Undo / Redo (Ctrl+Z / Ctrl+Y) through all of it; the counter in the bar
     turns ember when a red pair or a bad bond exists; "Jump to conflict".
4. **Blueprints…** → `ice_assembly.json` (★-less entries are shipped): the
   catalog switches to `substances_engine.json` (status line), the picture
   should match the stand's SVG frames (cylinder with six spline nails, crank
   disc on layer 0, rod on layer 1 dimmed — Tab to swap, piston mid-stroke,
   the red charge region with its preview molecules). `gear_pair.json` the
   same with the gears catalog.
5. **Launch** on the ICE: the status line counts the zone, then
   "launched: 678 molecules, 9 mech bodies — running"; the HUD appears; the
   machine should behave as the `engine assembly` stand with wall 7 / loose
   nails (NO BondZone weld — the thin-wall-4 variant was not exportable, see
   the findings). Esc → pause menu → **Stop → Editor**: the editor returns with
   the blueprint exactly as before. Launch again to check "modify before
   create". A red pair or a bond outside the window must disable Launch with
   the reason in the status line.
6. **Save as** in the Blueprints panel writes to
   `%USERPROFILE%\AppData\LocalLow\<company>\ParticleCraft\blueprints\<name>.json`;
   the entry appears with ★; opening it must reproduce the picture.
7. Known unverified-by-anyone spots to watch: panel overlap at other
   resolutions (anchors assume 1920×1080 reference); the properties panel sits
   under the view column at y −330; the GL overlay in URP (the sandbox's
   `MoleculeDrawer` uses the same `OnRenderObject` path, so it should draw);
   Shift+wheel versus the camera zoom (`MainControlHandler.SuppressZoom`).

## Summary

**M0 verdict: batchmode WORKS** on a mirror clone with the Hub logged in
(`Unity.exe -batchmode -nographics -projectPath <mirror> -runTests
-testPlatform EditMode`), ~3 min with the first import, ~1.5 min afterwards.
Every client item was verified by compile + EditMode tests on the mirror
(`Tooling/unityfree/mirror_test.ps1`); every Unity-free item by the scratch
netstandard build + NUnit reflection runner (`Tooling/unityfree/run.ps1`).
Not pushed (per the brief); the ParticleCraft sync commit `bdef77c` was pushed
before work as the owner asked.

| Item | Status | Commits |
|---|---|---|
| 0 design note | done | LJPartSim `ebb566c` |
| 1 M0 probe | done — works | LJPartSim `e396ae6` |
| 2 A2 growth | done, tested | ParticleCraft `94bd2e7` (+ `SetTypes` in `f3087f5`) |
| 3 catalog E | done, tested | `c8faaab` |
| 4 A3/A4 JSON (in-house) | done, tested | `fd1034e` |
| 5 queries | done, tested | `eb03852` |
| 6 region materialisation | done, tested | `eb03852` |
| 7 spawn-call builder + goldens | done, tested | `1b2d65e`, `e024218` (rounding), `0d675d1` (ICE + gears goldens) |
| 8 exporter (`engine export`, `gears export`) | done, 23/23 + 13/13 checks | LJPartSim `ba1597c`, `ee43ab6`; assets `0d675d1` |
| 9 view | compiled + tests; click-through pending | `dda242d` |
| 10 tools | compiled + tests; click-through pending | `f3087f5` |
| 11 launch / stop | compiled + tests; live run pending | `b9ac348` |
| 12 parts folder / files panel | compiled + tests; click-through pending | `bf7d388` |

Tests: 130 EditMode tests (model, catalog, JSON, queries, regions, builder,
shipped assets), identical results in .NET 9 and in Unity's Mono after the
rounding fix of item 7. Goldens: `Tests/Goldens/mini_plan.txt`,
`ice_assembly_plan.txt`, `gear_pair_plan.txt`. Shipped content:
`StreamingAssets/blueprints/{ice_assembly,gear_pair}.json`,
`StreamingAssets/parts/{cylinder,piston,rod,crank,joint_cell}.json`,
`parts/gears/gear12.json`, `substances_engine.json`, `substances_gears.json`.

Deviations from the design note: load keeps file ids (§4); `SetTypes` added
to A2 (§2); the dry text rounds to 1e-4 (§7); Shift+wheel / Q-E instead of a
plain wheel (§10); mech bodies join a selection only by explicit pick (§10);
no "enter group" mode (Alt+double-click selects the group). Findings worth
keeping: the `pair` gear stand is born tip-to-tip and lives on intro-λ; Mono
and .NET differ by float ulps; Unity's `-runTests` exit code is not a verdict.

Not done by design (out of scope per the brief): sliders/slabs, radial
templates, overlays by temperature/strain, substance editing, catalog sharing,
strict no-overlap mode, spawn API with a temperature, any Sim.dll change.
