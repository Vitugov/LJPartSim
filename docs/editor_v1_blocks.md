# Editor v1 — Blocks (revision 2, 2026-10-24)

*The plan of the first version of the ParticleCraft blueprint editor. Revision 1
(2026-10-21) started the iterative restart after `world_editor_concept.md`; this
revision applies the decisions of `editor_nodes_concept.md` (2026-10-23/24): mech
bodies, gas regions and groups move into v1, the launch envelope appears, the
substances catalog stays read-only, formats are fluid, and the work is delivered as
ONE big task (`editor_v1_task_brief.md`) instead of one block per session.
`world_editor_concept.md` / `world_document_schema.md` remain references, not
contracts.*

---

## 1. Scope v1

In the Editor mode of ParticleCraft the user:

- places molecules on two layers (palette = every substance of the loaded
  `substances.json`), with the 12-point snap ring around every existing site;
- bonds sites by hand (prestress allowed), welds bodies with the weld tool (two
  modes), drags and rotates selections (boundary bonds cut / kept by the 1% rule);
- places **mech bodies** from the fasteners palette (nail, axis, hinge, drive);
- draws **gas regions** (rectangle, substance, fill, temperature);
- inserts **parts** from a folder of blueprint files as **groups** (move, rotate,
  enter-to-edit, ungroup; a single-type part may change its substance);
- edits the **world envelope** (gravity, layers, bonds/formation, energy, boundary);
- saves / loads the blueprint (JSON) and presses **Launch**: an empty world is
  initialised with the envelope, the blueprint is spawned (one atomic bonded batch
  per layer, mech bodies, gas), the simulation runs; **Stop** returns to the editor
  with the blueprint untouched.

Not in v1: sliders / periodic slabs (format fields exist, empty), radial templates,
substance editing, overlays, catalog sharing. See §8.

## 2. Blocks

The centre is **A2 Blueprint** (in memory). Every peripheral block works with A2
and at most ONE external thing; peripheral blocks do not know each other.

```
A1 JSON shape ───┐
                 ├── A3 load ──┐
                 └── A4 save ──┤
                               ▼
                     A2 Blueprint (memory)  ◄── E catalog (read-only)
                     ▲       ▲        ▲
                B view   C tools   D launch
                                      ▲
                         X exporter (SimTests → blueprint JSON, test asset)
```

| Block | Memory | Plus one thing | Acceptance |
|---|---|---|---|
| A1 shape | — | paper (§4) | described; fluid |
| A2 Blueprint | — | nothing (pure C#) | EditMode tests: invariants + undo/redo of every primitive (DONE for molecules/bonds; grows with mech, regions, groups) |
| A3 load | writes (through operations) | JSON (A1) | load→save byte-identical round-trip; missing substance names refused loudly |
| A4 save | reads (view) | JSON (A1) | with A3 |
| E catalog | — | `substances.json` via `SimAPI_GetSubstancesJson` | name ↔ index, sites, σ, bondable, colours; implements `ISiteCatalog` |
| B view | reads (view) | Unity render (`SimRenderView` CPU path, bond buffer, layer modes) | hand-written / exported file → picture; selection overlay is C's |
| C tools | changes through operations | Unity input (mouse, keyboard, camera) | the §1 tool set works; undo works; red/amber overlap live |
| D launch | reads (view) | SimAPI | exported ICE assembly spawns and runs; Stop returns |
| X exporter | — | SimTests + LMOL/LBND dumps | `section_assembly` → blueprint JSON + its `substances.json` |

Two traps where B↔C coupling appears by itself (forbidden): "what is under the
cursor" is asked of MEMORY (`FindNearestAtom` over the view + catalog), never of
the view; selection is tool state, not blueprint state (not in JSON).

## 3. Blueprint (A2) — rules against the God class

**Blueprint stores data and guards invariants — nothing else.** Any function that
can be written through the public API without risking an invariant lives outside.

### Collections (v1)

| Collection | Value type | Notes |
|---|---|---|
| molecules | `Molecule { Type, Pos, Angle, Layer }` | done |
| bonds | `Bond { AtomRef A, AtomRef B }` canonical, optional explicit `Length` (prestress) | done; `Length` is new |
| mech bodies | `MechBody { Pos, Theta0, AnchorMask, TypeFront, TypeBack, ApertureD, Drive?, Spark? }` | entities of their own; payloads are spawned by the library; `Spark { Energy, Updates }` = parameters of an installed spark plug (2026-11-06), never fired by the launch — runtime controllers (the Spark button, ignition cams) call `SimAPI_SetMechSpark` with them |
| regions | `GasRegion { Rect, Type, Fill (count or density), Temperature, Seed }` | rectangle only in v1 |
| groups | `Group { Name, Source (part file / card), Members: molecule ids + mech ids + region ids + child group ids, Parametric: none in v1 }` | a tree; a member has at most one parent |
| world | `WorldEnvelope { gravity, twoLayers, bonds, formation, energy, exchangeBeta, openBoundary }` | one record |

### Invariants (structural; physics stays outside)

- ids unique and never reused (one counter for all collections; undo restores the
  same ids);
- molecule: type exists, layer ∈ {0,1}, finite pose; bond: both exist, `site <
  SiteCount(type)`, different molecules, same layer, no duplicates; removing a
  molecule removes its bonds and its group membership;
- mech body: payload types exist or are `-1`, at least one payload, anchor mask ⊂
  {X,Y,Θ}, aperture ≥ 0, drive dof ∉ anchor mask;
- region: finite rect, type exists, fill > 0, temperature ≥ 0;
- group: all member ids exist, no member in two parents, no cycles; removing a
  member removes it from its group; removing a group does NOT remove members
  (ungroup semantics);
- NOT checked: bond length window, overlap, pocket fit — these are queries and the
  launch validator.

### Primitives = batched, atomic, each with its inverse

`AddMolecules/RemoveMolecules`, `SetPoses`, `AddBonds/RemoveBonds` (done);
`SetBondLengths` (explicit prestress / clear); `AddMechBodies/RemoveMechBodies`,
`SetMechBodies` (pose/drive edits); `AddRegions/RemoveRegions/SetRegions`;
`CreateGroups/DeleteGroups`, `SetGroupMembers`; `SetWorld`. A batch validates
whole, then applies — all or nothing; invalid = exception (caller's bug).
`BlueprintHistory` collects primitives into transactions (done); new primitives
only add inverse pairs, no tool ever writes an undo.

### Queries (outside, over `IBlueprintView` + catalog)

`FindNearestAtom(layer, pos, maxDist)`, `AtomsInRect`, `ConnectedComponent(molId)`
(body), `SnapCandidates(layer, paletteType, cursor)` (the 12-point rings),
`Conflicts(selection)` (overlap classes red/amber + bonds outside the engine
window), `SiteWorldPositions(mol)`. Brute force behind an interface; a 12.5 Å grid
only if a profiler asks.

## 4. JSON shape (A1, fluid)

```json
{
  "format": "pc-blueprint", "formatVersion": 1,
  "catalogFile": "substances.json",
  "world": { "gravity": -0.005, "twoLayers": true, "bonds": true, "formation": false,
             "energy": true, "exchangeBeta": 0.5, "openBoundary": false },
  "layers": [
    { "molecules": [ { "id": 1, "type": "Steel", "x": 0.0, "y": 0.0, "angle": 0.0 } ],
      "bonds":     [ { "a": 1, "sa": 0, "b": 2, "sb": 0 }, { "a": 3, "sa": 0, "b": 4, "sb": 0, "len": 4.61 } ],
      "regions":   [ { "id": 40, "x1": 0, "y1": 0, "x2": 30, "y2": 20, "type": "Fuel", "count": 88, "temperature": 30.0, "seed": 11 } ] },
    { "molecules": [], "bonds": [], "regions": [] }
  ],
  "mech":   [ { "id": 55, "x": 75.0, "y": 38.0, "theta0": 1.5707963, "anchorMask": 3,
                "typeFront": "PinSpline", "typeBack": null, "apertureD": 0.0,
                "drive": { "dof": 2, "target": 0.05, "gain": 40.0 },
                "spark": { "energy": 250.0, "updates": 3 } } ],
  "groups": [ { "id": 70, "name": "cylinder", "source": "parts/cylinder_13.json",
                "members": [1, 2, 3], "mech": [55], "regions": [], "groups": [] } ]
}
```

- `type` by NAME in `substances.json`; a missing name refuses the load with the
  list; `catalogFile` is informational (the client loads the boot catalog);
- `len` only on prestressed bonds; `drive` optional; `spark` optional (`updates`
  absent = 0 = until cleared; any anchor mask — a mobile electrode is fine);
  `typeBack: null` = no payload;
- everything sorted by id on save (byte-identical round-trip);
- `formatVersion` mismatch = refusal with a message; unknown fields preserved; no
  migrations (formats are fluid for now);
- a **part file** is the same shape with `world` omitted; inserting one = add its
  content with fresh ids and wrap it in a group whose `source` is the file.

## 4a. Catalog (block E, read-only)

Reads the substances JSON the client already loads at boot (`StreamingAssets/
substances.json` → `SimAPI_SetSubstances`; or `SimAPI_GetSubstancesJson`), parsed
with `JsonUtility` like `SubstanceData`/`VisualSettingsHelper`. Gives: molecule
name ↔ index, site count and local site positions, σ per site, `bondable`,
colours. Implements `ISiteCatalog` for Blueprint. **The editor never writes the
catalog.** Two temperature scales stay the engine's business; the region's
temperature → spawn speed uses ONE marked helper mirroring the engine formula
(`v = 2·√(T/m)`) until the spawn API takes a temperature (accepted duplication,
owner 2026-10-24).

## 5. Step 0 (DONE 2026-10-21)

`PC.Blueprint` asmdef (`noEngineReferences`), `PC.Blueprint.Tests` (EditMode),
`AppState.Editor`, `BlueprintEditorScreen` with camera and the domain grid. A2
implemented (`2257d1a`): five primitives, `BlueprintHistory`, 26 tests. Ten `.meta`
files of the Blueprint scripts are still uncommitted in ParticleCraft.

## 6. Tools (block C) — the v1 set

As in `editor_nodes_concept.md` §12: palette; place with 12-point snap rings (handle
site + θ by wheel for multi-site); manual bond; fill rect/hex/circle with lattice
switch (single-site types only); selection (click, rect, double-click = body),
move/rotate with the drop rule for boundary bonds; weld tool (near-rest default /
everything bondable); mech palette (nail / axis / hinge / drive); gas rectangle;
insert part (group); enter group / ungroup; substance swap on single-type groups;
live red/amber overlap and the conflict counter; undo/redo; the world form; Launch /
Stop. Esc discipline as in the client (sub-panels → tool → menu).

## 7. Delivery

One big task (`editor_v1_task_brief.md`): all blocks, in the executor's order.
Verification: Unity-free parts by the scratch netstandard build + NUnit runner (the
A2 method); the client by Unity batchmode on a mirror checkout if it works (first
step of the task), otherwise the owner's checklist. Live launch and screenshots are
the owner's.

## 8. Deferred (each a future block)

Sliders / periodic slabs and radial templates (format fields exist, empty); node
authoring UI; snap to a reference body's lattice (dropped: prepare separately, drag,
snap, weld); overlays (temperature / strain); substance and reaction editors;
namespaced ids, frozen substances, user substances embedded in blueprints; catalog
sharing and cards; big worlds; aperture/tunnel bodies in the palette; strict
"no overlap on drop" mode; format crystallisation and migrations.
