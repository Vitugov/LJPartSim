# Substances Editor — Brief (handoff for a separate session)

*Starting document for the session building the SUBSTANCE CATALOG EDITOR
(atoms + molecules) — the first module of the ParticleCraft world editor.
Written by the parent design session on 2026-09-14. Parent documents:
`docs/world_editor_concept.md` (concept), `docs/world_document_schema.md`
(document contract, v2). This session reads THIS brief instead of the whole of their
correspondence.*

---

## 0. Task and working mode

The prototype goes **straight into ParticleCraft** (Unity client).
The module is loosely coupled to the rest of the system: one hard interface (the engine)
and one soft one (the future world document). Later — a reaction editor by the same
pattern (`reactions.json` v1 + `SimAPI_ValidateReactions`).

**Mode: the owner leads, with FULL FREEDOM over UX and the model.** Decisions
are divided into three layers:

- **Layer 1 — pinned down by physics and the existing engine** (§2): not
  revisited here; engine changes are possible, but they are separate tasks
  in LJPartSim.
- **Layer 2 — soft contracts with the future world editor** (§4):
  revisiting is ALLOWED; the change is brought to the parent session and
  made in `world_document_schema.md` (that is the point of agreement).
- **Layer 3 — everything else = freedom without reservations** (§5): all earlier
  UX discussions are downgraded to recommendations.

The owner takes the results to the parent session for review; the review is against
layer 1, layer 2 discrepancies are simply flagged for agreement. Old
layer 3 decisions are NOT defended in review.

## 1. Root concept (agreed 2026-09-14)

**One record, one container, three roles.**

- **Substance record** — one for the whole system: a substances.json
  schema v2 record + `uid` (GUID) + `meta`. uid — for atoms AND molecules.
- **Container** — the substances.json structure file (an atoms section + a
  molecules section). Roles of the container:
  1. **Shelf** (common storage) — SET limits do not apply; any number of
     shelves (a shelf = a file; "monatomic/polyatomic/gases/…" is
     user organization, not schema; the UI filters by kind);
  2. **Working set** — the same structure with the set
     limits applied ("a shelf that fits into the engine"); a role, not a new file type;
  3. **Export to the engine** — derived from the working set: the order is fixed here and only
     here (= type identity for the engine).
- **Two kinds of validation**: validity of a RECORD (caps §2.2) — everywhere,
  including shelves (garbage in the cabinet is unacceptable); validity of a SET (capacities,
  compatibility) — only when assembling a working set / exporting.
- **A molecule pulls in its atoms**: moving a molecule shelf→set drags its
  atoms along, deduplicated by uid. Merge rules: uid+parameters match →
  reuse; uid matches, parameters do not → dialog (update /
  keep / fork); parameters match, uid does not → offer to merge.
  References molecule→atom inside the file (v2 style or by uid) — a decision of this
  session; the export builds the indices itself in any case.
- Storage synchronization is ONLY explicit (copies with uid, merge points);
  no live references between files.

## 2. Layer 1 — the hard part (engine)

**The authority on exact constants is the code, not this brief**:
`Sim/core/substances/substance_validator.cpp` (+ `substance_types.h`,
`substance_catalog.cpp`) in the LJPartSim repository.
Format design doc: `docs/f10_substances_api_plan.md` (schema v2).

### 2.1 API (already exported, bindings exist in the client)

- `SimAPI_ValidateSubstances(json, buf, bufSize)` — the authoritative validator
  of a SET, pure host, no Initialize; the two-call buffer pattern.
  Binding: `Assets/Scripts/Plugins/SimPlugin.cs:467` (not called from the UI
  — this module will be the first consumer).
- `SimAPI_SetSubstances(json)` — strictly BEFORE Initialize, the catalog is fixed
  for the lifetime of the instance. `SimAPI_GetSubstancesJson` — reads the current one.
- Client-side name parsing: `SubstanceData.cs`, `VisualSettingsHelper.cs`.

### 2.2 RECORD caps (guidelines; check against the validator)

- ≤16 sites per molecule; site radius ≤12.5 Å (RADIUS_LIMIT);
- σ ∈ [SIGMA_MIN=2.556, SIGMA_MAX≈4.4888];
- heat capacity c ≤ 100 PER MOLECULE — for multi-site ones, multiply by the number of
  sites by hand (the classic trap);
- eps_B > ε_LJ strictly; the melting window {T_lo, T_hi} is MANDATORY for
  bondable and forbidden otherwise; floor of ᾱ (currently 2.5, after 5ce7c93).

### 2.3 SET capacities

16 atoms × 64 molecule types — **current constants, subject to revision** while
preserving the product budget ~1024 (the budget sits in the lookup tables /
the type word; a "sites×types" trade has already been discussed as byte-neutral).
A revision = a library change, a separate task.

### 2.4 Physics the editor must reflect

- Bond rest length = `1.122462·σ_AB`, σ_AB = half-sum of the σ (σ-theorem,
  `Sim/physics/bond/bond_book_math.cuh:49`).
- **The molecule center = the engine's rotation axis** → show the COM (by atom
  masses), auto-center on save (anything else — explicitly, with an indicator);
  compute the moment of inertia I = Σ mᵢrᵢ², do not enter it.
- **Two temperature scales**: thermostats/spawn = velocities, melting
  windows = T_buf; equipartition T_buf ≈ ¼·m·v_rms², conversion
  v = 2·√(T/m) — the ENGINE's formula, do not hardcode it in the UI and do not mix the scales.
- Order in the engine file = type identity (inside the editor this trap
  is closed by uids; outward — it is fixed at export).

## 3. What the rest of the system expects from the module

1. **Immediately**: export of a valid substances.json — it feeds the current
   client (the New Simulation form) and the SimTests stands. First-stage acceptance
   benchmark: a catalog assembled in the editor passes
   ValidateSubstances and launches a world in the current client.
2. **Later**: shelves/sets with uid = the substance library for world documents
   (`world_document_schema.md` §6) — embedded document catalogs live
   on the same records and uid rules.
3. **Architecturally**: this is the first exercise of the assembly boundaries from concept §7
   (a PC.Document analog for substances / view / PC.SimBridge = the only
   DllImport). The assembly structure is also freedom, but flag a deviation
   for agreement.

## 4. Layer 2 — soft contracts (can be changed, agree back)

- uid = GUID string; on atoms and molecules; editing parameters preserves the uid.
- Record = v2 + uid + meta; `meta` — an arbitrary editor block, the engine
  ignores it.
- **Core × behavior**: core = atom σ + site layout (what the blueprint
  geometry depends on); the rest is behavior. Stub slots
  (a record with the core only, binding when a part is inserted, a slot at the level of an
  ATOM) — from schema §6.2; the substances editor v1 most likely does NOT
  need them — all that matters is not to close the door on them with the format.
- Canonical serialization (OrderBy id) — for diffs/goldens.

## 5. Layer 3 — freedom (earlier discussions = recommendations)

Atom forms and their validation UX; the shelf↔set↔export workflow; the layout of
shelf files; the molecule canvas and all helpers (discussed: free
site placement, a polar copy with angles 15/30/45/60/75/90°, an N-fold
array 360/K, H/V mirrors, group+shift, manual entry of (x,y) AND (r,φ),
a 12.5 Å limit circle on the canvas, live caps) — all of this is a recommendation, not
a requirement. The only hard elements of the canvas are from §2.4 (COM, I,
physical caps).

## 6. Pointers

| What | Where |
|---|---|
| Validator/format v2 | `LJPartSim/Sim/core/substances/`, `docs/f10_substances_api_plan.md` |
| API | `LJPartSim/Sim/orchestration/api/sim_api.h` (~lines 282–311) |
| Client bindings | `ParticleCraft/Assets/Scripts/Plugins/SimPlugin.cs` (:340–349, :467) |
| Consumers of substance names | `ParticleCraft/Assets/Scripts/.../SubstanceData.cs`, `VisualSettingsHelper.cs`, `NewSimulationForm.cs` |
| World editor concept | `docs/world_editor_concept.md` (§5 — molecule editor, §7 — assemblies/compiler) |
| Document contract | `docs/world_document_schema.md` (§6 — substances, §9 — decision log) |
| Interop codegen | new interop structs — via `.sdef` + `SharedStructGenerator`, not by hand |
