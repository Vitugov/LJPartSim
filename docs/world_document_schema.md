# World Document — Schema Contract (DRAFT v2)

*Cross-language contract of the world document: C# (editor, PC.Document)
writes, C++ (Sim.dll: ValidateDocument / MaterializeRegion / CompileDocument)
reads. Parent: `docs/world_editor_concept.md`. Status: DRAFT v2 — updated
2026-09-14 with the decisions of the 2026-08 rounds: bodies are not stored
(flat molecules+bonds with ids), substance = core × behaviour + stubs, the
spawn rule of regions, layer on the part, temperature as temperature, meta
blocks, OrderBy on serialization. The longest-lived artifact of the project —
format changes only through edits of THIS file.*

---

## 1. Principles (norms, not wishes)

1. **`schemaVersion` from day one.** An integer, grows on incompatible
   changes. A reader must accept all versions ≤ its own (forward migration on
   load). A writer writes only its own current version.
2. **Unknown fields are preserved.** A reader does not fail on an unfamiliar
   field and rewrites it as is on save (an old editor does not corrupt the
   document of a new one). Unknown entity TYPES likewise: preserve, do not
   execute, warn.
3. **Stable ids for everything**: molecules, bonds, parts, regions, mech
   objects. Ids are unique within a document and never reused after deletion
   (monotonic counter `nextId`). References are by id only.
4. **Named fields, not positional arrays** — the only exception: the columnar
   molecule arrays (§5.2), deliberately, for size.
5. **Self-sufficiency**: the document contains the definitions of all
   substances used (embedded catalog; stubs — §6.2). No external references.
6. **Explicit seeds**: any stochastics (fills) is deterministic and carries
   its seed in the document.
7. **Domain-agnosticism**: coordinates are an unbounded world (double, Å).
   The format does NOT know about domains, active generation zones, pages.
   Decomposition into domains is the concern of the library's preprocessor.
8. **Position-local determinism**: every deterministic materialization must be
   a pure function of the WORLD POSITION (+ seed), not of the traversal
   order. The norm for fills: a hash of the integer lattice indices of the
   node in the region's world grid, NOT of the ordinal number in the
   enumeration. Consequence: any rectangle of a region materializes
   independently (lazy domains, future procedural generation).
9. **Molecule identity = its id** (document-unique, survives any edits). The
   library derives `bond_tag` (host-hash) from it; cross-domain bonds
   converge by tags, "dictionary miss → sleep" is the standard semantics of
   half-materialized bodies.
10. **The document travels with the world save** (as substances.json does
    today): a late-activated domain must be able to ask the document at any
    moment of the world's life.
11. **Serialization is canonical**: the writer emits all entity arrays sorted
    by id (a single operation in the serializer). Consequence: documents with
    the same content produce byte-identical files regardless of the edit
    history (diffs, goldens). The reader does NOT rely on the order.

## 2. Conventions

| What | Norm |
|---|---|
| Encoding | UTF-8, JSON |
| Field names | camelCase |
| Length units | Å (simulation units), double |
| Coordinate system | world, the same as in SimAPI (X to the right; 1 domain = 75×75) |
| Angles | radians, double, CCW; a molecule's `orientation` is the angle of its local frame. Stored for singletons too (retype to a multisite molecule, future torsions) |
| Layers | integer: 0 = front, 1 = back; **the layer is an attribute of the PART** (inherited downwards, a subpart may override; the root = 0). Bonds ONLY within a layer; cross-layer connectivity — only mech |
| Bond rest length | `1.122462·σ_AB`, σ_AB = half-sum of the σ of the types (σ theorem) — NOT stored, computed |
| Id | integer u64, the document's monotonic counter (`nextId` in the root) |
| Substance uid | GUID string (stable between documents; concept §2.4) |
| Temperature | **regions are specified by temperature** (the T_buf scale, the same as the melting windows); conversion into spawn velocities is an ENGINE FORMULA, lives only in the library (today v = 2·√(T/m), may change). The editor does not convert temperatures |
| meta | ANY entity may carry a `meta` object — the editor's property (notes, colours, groups); the library ignores but preserves it |

## 3. File root

One format for the world and for a library part; the difference is the
envelope.

```jsonc
{
  "schemaVersion": 1,
  "kind": "world" | "part",        // a part = a document without the world envelope
  "nextId": 1234,                  // id counter (never decreases)
  "world": { ... },                // only when kind=world (§4)
  "substances": [ ... ],           // embedded catalog (§6)
  "content": { ... }               // root part (§5)
}
```

A library part file (`kind:"part"`): coordinates are in its own local frame
(the origin is arbitrary, chosen on save). Insertion into a document stamps
absolute coordinates. There are NO stored transforms anywhere; **stamps
(slab/disc/ring/gear) are NOT entities of the format**: a stamp is a tool that
emits ordinary molecules+bonds at the moment of application ("a vector lives
for one second", concept §1).

## 4. World envelope (launch parameters)

```jsonc
"world": {
  "name": "engine assembly v3",
  "gravity": -0.005,
  "twoLayers": true,
  "openBoundary": false,
  "activeZone": { "x1": 0, "y1": 0, "x2": 300, "y2": 300 },  // initial
  "bond":   { "enabled": true, "formation": false },
  "energy": { "enabled": true, "exchangeBeta": 0.5 }
  // other SimSettings fields — as needed, in the same style
}
```

The fields repeat the semantics of `SimSettings`/`PhysicsSettings` and are
validated by the library. `activeZone` is the INITIAL zone (long-term: the
document = a content provider, domains beyond the zone are materialized lazily
per §1.7–1.9).

## 5. Content: part (a recursive fragment)

**There are NO bodies in the format.** A body = a connected component of the
bond graph — a computed representation (the editor's cache), not a storage
unit. A part stores molecules and bonds flat:

```jsonc
{
  "id": 17, "name": "pneumatic piston",      // name/meta — optional
  "layer": 0,                              // optional; absent = inherited
  "meta": { ... },
  "parts":     [ { ...part... }, ... ],    // recursion
  "molecules": { ... },                    // §5.2
  "bonds":     [ ... ],                    // §5.3
  "regions":   [ { ...region... }, ... ],  // §5.4
  "mech":      [ { ...mech object... }, ... ]
}
```

Ownership invariant: every molecule, bond, region, mech object has exactly one
home. A bond lives in the part that is the lowest common ancestor of its ends
(gluing children = the parent's own content).

### 5.2 Molecules (columnar, with ids)

```jsonc
"molecules": {
  "id":   [ 501, 502, 503, ... ],   // u64, stable (§1.3, §1.9)
  "x":    [ 100.0, 101.9, ... ],    // double, Å
  "y":    [ 50.0,  50.0,  ... ],
  "type": [ 0, 0, 2, ... ],         // index into document.substances
  "orientation": [ 0.0, ... ]       // optional; absent = all 0
}
```

`type` is an index into the DOCUMENT's `substances` array (not a uid:
compactness); the uids live in the substance definitions themselves.
Molecules have no velocities (a solid is born at rest; gas velocities come
from the region's temperature).

### 5.3 Bonds (per site, references by molecule id)

```jsonc
"bonds": [
  { "a": 501, "sa": 0, "b": 502, "sb": 0 },              // length = rest
  { "a": 504, "sa": 0, "b": 509, "sb": 0, "len": 4.61 }  // len = tension
]
```

- `len` is present ONLY on prestressed bonds; absence = the rest length of the
  type pair (computed, "retargeted" when the substance is edited — visible
  stress; an explicit `len` survives a substance edit as is).
- Tension is created only by bonding existing geometry (concept §2.3, two
  gestures); a substance edit touches NEITHER coordinates NOR bonds — only the
  stress highlighting; healing (scale/rupture/anneal) are explicit operations.

### 5.4 Region (gas/liquid)

```jsonc
{
  "id": 40,
  "shape": { "kind": "rect", "x1":..., "y1":..., "x2":..., "y2":... },
        //  { "kind": "circle", "cx":..., "cy":..., "r":... }
        //  { "kind": "hex" | "triangle", ... }
        //  { "kind": "flood", "px":..., "py":... }   // fill a cavity from a point
  "mix": [ { "type": 3, "fraction": 0.8 },            // fractions are normalized
           { "type": 4, "fraction": 0.2 } ],
  "fill": { "count": 88 } | { "density": 0.22 },      // count = the part's pressure
  "temperature": 1200.0,      // T_buf scale; conversion into velocities — engine (§2)
  "flow": { "vx": 0.0, "vy": 0.0 },
  "seed": 11
}
```

**Materialization — the spawn rule (decision 2026-08):** no special boundary
math. The nodes are the region's world hex grid (step from the mean density
of the mix), clipped by the shape; a node is alive if there is NOBODY closer
than `1.122·σ_avg − δ` in its neighbourhood — the check is against ALL
already existing particles (the document's molecules + previously
materialized regions). Spawn is safe by construction: a region inside a
lattice, an intersection of two regions — everything works. Regions
materialize in id order (determinism of intersections); within a region the
choice of substance by fractions and the velocity direction =
hash(the integer indices of the node in the world grid, seed) — norm §1.8.
There is ONE reference implementation, in the library (`MaterializeRegion`);
the editor's preview must call that very one.

### 5.5 Mech object

```jsonc
{
  "id": 55, "x": 75.0, "y": 38.0,
  "anchorMask": 3,                  // bit mask: X=1, Y=2, THETA=4
  "typeFront": 7, "typeBack": -1,   // substance index | -1 = no payload
  "theta0": 1.5707963,
  "apertureD": 0.0,
  "drive": { "dof": 2, "target": 0.05, "gain": 40.0 }   // optional
}
```
The field semantics = `SimAPI_AddMechBody` / `SetMechDrive`. Mech is
cross-layer by nature (payloads are per-layer), it does not inherit the
part's layer.

## 6. Substances: core × behaviour

**Substance = geometric core × behaviour.** The core is what the blueprint's
geometry depends on: the σ of the atoms + the layout of the sites. The
behaviour is everything else (ε, mass, eps_B, ᾱ, melting windows, c, colour).
Swapping a substance with the same core does not change the blueprint.

### 6.1 Full definition

The format = a substances.json record **schema v2** (atoms, sites,
bondable parameters, windows, c, colours) + a mandatory `uid` (GUID) +
`name`. The order in the array carries NO meaning (the `type` indices are
local references of this document; the library builds the catalog itself at
compile time — the "order = identity" trap is closed by uids).

### 6.2 Stub (material slot)

A catalog record may be marked as a stub — then it carries ONLY the core
(the reference σ of the atoms; for multisite ones — the layout of the sites)
without behaviour. A document with stubs (typically a library part) does not
compile; on insertion/use the editor asks to bind each stub to a concrete
substance, filtering by core compatibility:

- a single-atom stub, one slot in the part → ANY single-atom substance fits;
  a σ mismatch = honest scaling ×(σ_new/σ_ref);
- several stubs → a check of the RATIO of the reference σ (within tolerance —
  clean, otherwise a warning + stress highlighting);
- the slot lives at the level of the ATOM: a wall singleton and a mech ring
  of the same atom reference one slot — binding reassembles both consistently.

The binding scale: stub ↔ stub with a recommended substance (the part's
passport is valid for the recommendation) ↔ fixed substance. Stubs NEVER get
into the user's substance collection.

### 6.3 Catalogs and synchronization

- **The document is self-sufficient and the single truth for itself**: editing
  a substance in the document is local (the uid is preserved — "the same
  substance, edited").
- **The user's substance library** is a separate stock of files; insertion = a
  copy of the definition (the uid travels along); back — only by an explicit
  button.
- **A part inherits the document's definitions as of the moment of saving.**
- Synchronization is ONLY explicit, at merge points (insertion): uid+parameters
  match → reuse; uid matches, parameters do not → dialog
  (update/keep/fork); parameters match, uid does not → offer to merge. No live
  references between catalogs.

## 7. Library↔document contract (API surface)

| Function | Role | Context |
|---|---|---|
| `ValidateSubstances` (exists) | catalog validator — the first consumer from the substance editor | pure host |
| `ValidateDocument(json) → report` | authoritative validation of the document | pure host, without Initialize |
| `MaterializeRegion(json, regionId, clipRect?) → molecules` | preview = compilation; accepts TEMPERATURE, conversion into velocities inside | pure host |
| `CompileDocument(json) → live world` | launch; mature birth is internal mechanics, the public API is not extended | creates an instance |
| future: `add_substances` | insertion of a part into a LIVE world (append-only, indices do not move) | live world |
| future: `update_substances` | editing live types (physical jump — deferred) | live world |
| future: the document as a content provider | lazy materialization of domains (`generate_domains` hook) | large worlds |

`clipRect` of MaterializeRegion is a consequence of §1.8: any piece of a
region materializes independently (preview of the visible area; lazy
domains).

## 8. Versioning and compatibility

- `schemaVersion=1` — this document.
- An incompatible change (renaming/reinterpreting a field) → +1 and migration
  code in the READERS (both languages).
- Adding an optional field / a new entity kind — WITHOUT a version change
  (principle 2 covers it).
- The canonical file: arrays sorted by id (§1.11) — goldens and round-trip
  (load→save is byte-identical) stand on this.
- Compatibility goldens live in SimTests (the `document` command): reference
  json → reference materialization/validator report.

## 9. Log of resolved questions (formerly §9 "open")

| Question | Decision (2026-08/09) |
|---|---|
| orientation on singletons | STORE it and allow rotating it (retype to multisite, future torsions) |
| region temperature | AS TEMPERATURE (T_buf scale); the conversion formula — only in the engine |
| uid | GUID string |
| meta | an arbitrary block on any entity, right away |
| layer | on the PART (inherited, overridable); bodies/regions have no layer |
| bodies | NOT stored — computed connected components |
| tension | only by bonding existing geometry (pair / chain) |
| substance stubs | core×behaviour, slot at the atom level (§6.2) |
| serialization | canonical, OrderBy(id) in the serializer (§1.11) |
| the editor's spatial grid cell | 12.5 Å (= the engine's chunk; an implementation detail, not of the format) |
