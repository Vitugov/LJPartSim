# Solid Authoring — creating and stitching bond solids (concept)

Status: **FULLY IMPLEMENTED 2026-07-28** (plan `docs/solid_authoring_plan.md`,
steps 1-5, living report with revisions `docs/solid_authoring_report.md`;
commits `1111a83..`). The document remains the conceptual authority; in case of
divergence from the code, the report records the revisions (two load-bearing ones: rect removal
does NOT exclude mech payloads — a loss = the regular DYING detector; the tail of the row
space = MAX over spans, not the span of the last molecule).
Context: assembly of an ICE from bond solid parts (docs/mech_v2_design.md §12 —
mech primitives; here — the bond side: how to obtain the bodies themselves).
The formula authority on bonds — `docs/bond_physics_spec.md`; the machinery —
`docs/bond_links_design.md`. This doc does NOT change the bond physics — only the tools
of their creation and removal.

---

## 1. Motivation

The current way of getting a bond solid is crystallization of a liquid
(cooling through the formation window). As a *game* process (casting) it remains;
as a *scene-development tool* it is inconvenient: slow, the shape is
controlled indirectly, reproducibility of the bond topology is not
guaranteed. Direct tools are needed: spawn of a ready solid and
stitching of already existing bodies (incl. algorithmic scene construction).

## 2. Reference point: "being born bonded" is already legal

The precedent — worldgen's `bondLatticeFill`: a lattice with tags and bonds is
stamped AT THE BIRTH of a domain. Which means:
- spawn-time bonds are deterministic (a pure function of positions + CPU ordinals;
  tags = hash(birth position bits, ordinal, layer));
- **birth is not an event**: the bonds enter the state baseline, the energy
  ledger is silent (there is no formation booking). This is the load-bearing fact for §5.

## 3. The toolset — summary

The principle of stitching with the existing API (owner's decision): do NOT introduce new
methods where extendable old ones exist.

| Tool | Nature | Niche |
|---|---|---|
| **SimAPI_SpawnMolecules** + optional bonds (§4) | birth (baseline, thermodynamically silent) | authoring of bodies, prefabs |
| **BondZone** (region, §6) | event (weld, heats — honestly) | stitching of the existing, seams |
| **SimAPI_RemoveMolecules** + bond discipline (§7) | removal of matter | symmetry of the toolset |
| **Annealing** (heating a zone → natural formation → cooling) | world physics | the game way of welding |
| ~~CreateBond(A, B)~~ | — | REJECTED (§8) |

## 4. SpawnMolecules — an extension of the existing export

Today's signature:

```c
SimAPI_SpawnMolecules(const SpawnMoleculeRequest* requests, int count,
                      SpawnResult* results, int layer)
```

The extended form (extern "C" cannot do overloads — the signature breaks,
the PC wrapper is updated; precedent = mech v2 Q&A, AddAxis/AddPin/AddTunnel):

```c
SimAPI_SpawnMolecules(const SpawnMoleculeRequest* requests, int count,
                      SpawnResult* results, int layer,
                      const SpawnBondRequest* bonds, int bondCount,
                      int autoBonds)
// (nullptr, 0, 0) = today's behavior bit-for-bit
// autoBonds != 0 is mutually exclusive with an explicit list (both given -> loud reject)
```

**Two separate structures** (owner's decision): SpawnMoleculeRequest is not
bloated with fields needed by 2% of batches; the bonds go in their own array:

```
STRUCT(SpawnBondRequest,
    FIELD(int, moleculeIndexA)   // index into the requests array of THIS SAME call
    FIELD(int, siteOrdinalA)     // site within the type of molecule A
    FIELD(int, moleculeIndexB)
    FIELD(int, siteOrdinalB)
)
```

**ONE record per bond; both halves are materialized by the library** (owner's
decision). Reasons, in decreasing weight:
1. The API expresses intent, storage is an engine detail (symmetric
   per-molecule catalog records with tags are an internal layout, the client does not
   know it).
2. A mirrored pair of records (x→y and y→x) creates a class of invalid states
   "halves out of sync" and validation code for it; one record makes
   inconsistency UNREPRESENTABLE.
3. Dedup is simpler: normalization to the canonical order (indexA < indexB) +
   rejection of a duplicate.

Materialization: the tags of both molecules are known on the host before the write (hash of
the birth position + ordinal + layer) → the library writes both halves
with mutual tags in a single pass.

**Bond modes**: explicit list | auto (host-side r² formation window over all
pairs of SITES of the batch; site positions = a pure function of {type, pose}
through the catalog; the batch is small — tens to hundreds of molecules, a CPU loop). The GPU machinery is not
touched in either mode.

**Validation of the explicit list (loud rejects)**: indices within the batch range;
site ordinals valid for the type; both types bondable (catalog v3); the r² of the pair
of sites within the survival window (> 4σ² — reject: the bond will die at the very first prune;
< σ² — reject: an under-extended bond = a force shock); capacity
≤ BOND_PER_SITE_LIMIT per site; the layer is the same for the whole batch (the layer parameter —
the bonds are intra-layer by construction).

**Energy**: bonds at birth = baseline, no booking (§2). The body is solid
from the first simulated instant.

**Maturity (a plan-time checkpoint, not decided silently)**: the bond system has
the invariant "bonded ⇒ mature" (the bond kernel does not read intro-λ). A batch with
bonds bypasses it. The expected decision — batches with bonds are born
MATURE (like the worldgen lattice; the spawn shock that intro-λ damps is
absent for a relaxed body at r_e — the forces are zero by construction).
Confirm when writing the plan.

## 5. The thermodynamic boundary "birth vs event" (load-bearing)

| | SpawnMolecules with bonds | BondZone |
|---|---|---|
| Nature | birth: baseline | event: formation |
| Heat | none by construction | booked (a feature for a seam, a bomb for a body) |
| Maturity | born mature (checkpoint §4) | required (not overridden) |
| Topology reproducibility | exact (explicit graph) | derived from the state at the moment of the zone |

Consequence for prefabs: the dump of a body contains the bond graph → a respawn by an explicit
list reproduces it EXACTLY. "Respawn + re-zoning" of a deformed
body would produce a DIFFERENT graph — prefabs would stop being prefabs. Therefore the
prefab cycle runs only on SpawnMolecules with explicit bonds.

The path "spawn a cold body → BondZone on top" as a replacement for spawn bonds
was REJECTED by the owner after analysis: a heat bomb of latent heat (all
the bonds of the body book heat at once → self-heating, possibly back past the melting
window) + waiting for maturity + a heat-extraction step = "many extra
actions" against a single call.

## 6. BondZone — forced formation in a region

A one-shot operation "bond everything bondable in the region": the formation kernel with
an overridden liq gate (temperature gate), the rest of the validation remains in force —
the distance window, the capacity of both sides, bondable types, maturity (NOT
overridden). The machinery — the existing formation executor
(F13 pattern: canonical propose + serial per-domain commit); the zone
command — modeled on the thermostat zones.

- **Energy: books as formation** (the latent heat of the bond → buffers, per
  the current energy ledger of bond_physics_spec.md). This is a ROLE BOUNDARY, not a
  defect: for a seam the heat is small and local ("welding heats the seam" —
  physically honest); for a whole body it is a bomb (§5). A silent mode without booking is
  REJECTED — it breaks the ledger.
- **Precision cases are covered by a degenerate zone**: a tiny zone ⌀~σ
  at a single joint = a single bond; a line of beads under the zone = a chain (into the formation
  window at step r_e only consecutive pairs fall — a clump
  does not form); a hinge of a single bond = a small zone at the touch point.
- Algorithmic scene construction: the generator places the bodies end to end and calls
  BondZone over the seam region — without enumerating pairs and exact coordinates.

## 7. Single death channel + obituaries (AMENDMENT 2026-07-28, supersedes
## the original edition of the section)

A cross-check against the code showed: (1) the "reaction precedent of half cleaning"
referred to by the first edition DOES NOT EXIST — bonds×reactions are
mutually exclusive at init ("compaction does not maintain the catalog",
simulation_initializer.cu); (2) the owner's suspicion is confirmed —
in prune a drop happens only by geometry or non-mutuality, ANY
dictionary miss = sleep → a removed molecule leaves eternal
zombie halves; (3) the old removal kernel (swap-with-last) does not
maintain the catalog at all — an instant desync of the planes.

**Agreed concept (owner, 2026-07-28) — "death of a bonded
molecule" as a single event:**

> Death has one channel (leave_flags → the regular prep/scatter) and one
> duty (to publish an obituary — published by the KILLER at the point of death).
> The partner half lives by the rule of three outcomes: resolve → alive;
> partner death → DROP IN THE SAME UPDATE (BondDeathDrop after each
> ring consolidation); dictionary miss → SLEEP (the clean semantics of the
> paging seam).
> **REVISION-1 2026-07-28 (part B, found by bondinherit D): the obituary =
> the deceased's OWN tag** (one record per death). The first edition published
> the PARTNERS' tags — this worked only for CLUSTER deaths (rect demolition of a
> half-body: the dead neighbors publish each other) and left a single
> death (a reaction, a welded-on mech payload) with eternal zombie halves,
> and a living partner's tag in the list was a latent false drop upon its
> simultaneous page-out.
> **REVISION-2 2026-07-28 (owner, "variant 1"): consumption — IN THE SAME
> UPDATE.** The first edition carried the obituaries of Tail/trailing prep across the
> update boundary in BondWorkspace until the next update's prune — but the
> workspace is constitutionally intra-update: ANY camera movement (a rebuild of the
> active set) shifts the slots and breaks the attribution of the lists. Now the
> lists are consumed and cleared by the BondDeathDropPhase pass right after EACH
> ring consolidation (Settle — closes the publishers of prep No. 1, including
> pause refreshes; TrailingSettle — reaction deaths of Tail and
> trailing hooks). The Obituary branch of prune and the Stage clear-rider are REMOVED; across the
> update boundary nothing is carried.

- The geometric classification ("own outside the skin ∧ miss → drop")
  was REJECTED by the owner: the skin holds bonds into unloaded domains, plus
  page-in transients would give false drops (a cut cold body).
- The points of death are enumerable, the publication helper is one: rect removal,
  mech removals (the common point ApplyRemovals after О9 was lifted, 1e8938e),
  overflow on arrival, open boundary. Future clients of the channel —
  reaction deaths (lifting the init prohibition of bonds×reactions — a separate
  package) and the cluster tunnel; the obituary API is generic.
  **NOTE 2026-07-28 (lifting of В7, bond_reactions_plan.md):** reaction
  deaths are NOT CONNECTED to the channel — not needed: the minimal patch gates
  reactivity on bond_degree ("bonded ⇒ non-reactive", K2 both sides),
  only degree-0 molecules die — obituaries in Tail are not needed thanks to the
  mirror invariant (the safeguard = the tripwire BOND_REACT_BONDED_DEATH).
  The channel waits for the INHERITANCE package (part B of the plan): there the dying sides of
  solid reactions will become its regular client.
- The timing closes the ring: publication in prep → the prune of the same Stage
  drops; for trailing-prep deaths — the prune of the next update, and forces
  on a dead partner are impossible (packs are built after prune).
- Death in the skin with an unloaded partner is a vacuum class (nobody dies in the skin:
  rect removal excludes the skin, there is no transfer in the skin, mech payloads are
  dormant); the backstop is a log marker.
- RemoveMolecules moves onto this channel ENTIRELY (owner's decision:
  a single path for all worlds; +1 update of latency accepted). Closes the
  long-standing bond-storage tail "brush-remove discipline".
- **The test is mandatory**: same-update drop of halves + capacity freed;
  the control branch — paging of the same body still SLEEPS and
  recovers.

Energy: removal of matter is an external event for the ledger (mass/energy
leave the world together with the bond U); the partners' deposits remain; no separate
booking is required.

## 8. Rejected

- **CreateBond(A, B) by coordinates** — absorbed by the degenerate small zone
  (§6); a separate per-pair method gives nothing extra. (A side argument
  why coordinate addressing would be tolerable here but not needed: the targets are
  molecules of a solid, a miss onto a neighbor of the same body is harmless to the intent
  "stitch the bodies".)
- **Coordinate addressing of existing molecules as a general technique** — a gesture,
  not an address (see the client/library boundary in mech_v2_design.md §9).
- **Tiling metadata ("layout") in the engine/catalog** — never needed:
  the auto mode is blind to "single-/multi-site-ness", it sees sites and distances.
  The layout = the spawn list itself, and lives in the client (§10).
- **A silent (non-booking) mode of BondZone** — the ledger matters more than convenience.
- **A separate SpawnBatch method** — the existing
  SimAPI_SpawnMolecules is extended (owner's decision: stitching with what exists).
- **A mirrored pair of bond records (x,y + y,x) in the API** — one record per
  bond (§4).

## 9. Multi-site solids — deferred, the deferral is free

Decision: engine v1 is built from **monoliths** (load-bearing/point-loaded —
piston, crank: constraint stiffness) + **single-site bond bodies**
(housing/walls/distributed masses). Mechanical rationale:

- **a triangulated lattice of central forces is shear-rigid** (hex: 6
  neighbors ≈ 3N bonds per 2N DOF — rigidity by Maxwell with a margin);
- **a square lattice is a mechanism** (folds into a parallelogram) →
  the generator rule: spawn hex, not square;
- the formation window itself gives the right coordination of the hex lattice at step r_e:
  the nearest in the window, the second shell (√3·r_e) outside; 6 bonds/site at
  BOND_PER_SITE_LIMIT=12 — a twofold margin.

The deferral is free BY THE FORM OF THE API: pairs are site-addressed, the auto mode works on
sites from day one → enabling multi-site bond bodies later = zero engine
edits, only client authoring (the list {type, pos, θ} is composed by the
tool/author).

## 10. Client side (the engine does not know this)

- **Fill generators** ("fill a shape with a hex lattice of substance S") —
  client code, emits a SpawnMolecules batch; trivial for single-site.
- **Prefab capture**: grew/assembled a part on the "workbench" → dump of the region
  (molecules + bonds) → a template → stamped by a spawn batch with explicit bonds.
- **The jig as assembly tooling** (mech v2): spawn of parts held in full
  anchors {X,Y,Θ}, welding the seams by BondZone/annealing, removing the anchors.
- **Casting** (crystallization in a mold made of anchored walls) — a game way,
  not a development tool.

## 11. Status of decisions (updated 2026-07-28; plan = docs/solid_authoring_plan.md)

Decided by the owner during planning:
- the tag — to ALL runtime spawns in a bond world (spawned gas is bondable;
  unblocks "weld a pin into a crank" — an order of the О9 commit 1e8938e);
- batches with bonds are born mature (λ=1);
- BondZone = RECTANGLE (the thermo-zone pattern), duration =
  `BOND_ZONE_UPDATES = 30` constexpr (formation gives 1 bond/molecule/round —
  one update is too little for a seam, found by phase analysis);
- pair membership in the zone: BOTH molecules in the rect (symmetrically computable);
- atomicity of a batch with bonds: any molecule's failure = failure of the whole batch;
- death/obituaries — §7 (amendment).

Tails that went into step-0 of the plan: allocation of bond rows for spawn slots;
the liq/birth rule of a newborn; the open-boundary death point; confirmation of the
zero tail of spawn slots; SpawnResult on atomic reject.
