# Phase contracts v2 — state machine, caches, protocols

Status: **v2.5** (2026-10-22). v2 (2026-07-09) — a full replacement of v1:
consolidation of the decisions of the tracked-molecule packages, the collision pipeline and
the energy buffer amendment; v2.1 — E2-era amendments (X1/X2 in the Staged window,
the load-bearing IEEE line); v2.2 — the vocabulary of package 4 (§0a: Transition / groups /
the PairList family) + the structural corollary of the two kinds of edges in §0.1;
v2.3 — the canon of core 4A (spec v3): the **Prepared** state in part A, snapshot =
gather on Prepared, ring without Head (tunnel and λ-tick are in the tail), a
begin/complete bracket with the pause invariant; v2.4 — core 4A IMPLEMENTED, §4
synchronized with the code (the ring is executable, banner removed); v2.5 — snapshot
on **Staged** (before the narrow loop), the **Viewable** state and the pause table of
StageView (Stage without writers of persistent state), a three-part bracket
begin/stage/finish + view_update, the pause invariant is checkable
byte-wise (`pauseinv`); §4 re-synchronized with the code tables
(loop rotation (ж), bond block, energy meter). Plan/report:
`docs/snapshot_staged_plan.md`.
Companion: `docs/spatial_system_reference.md` (space: domains, chunks,
windows, references — not duplicated here). This is the constitution of behavior; where it
disagrees with the code — find out who is right, rather than silently trusting either of the two.

---

## 0. Principles (the constitution of behavior)

1. **Order matters only at transitions between states; inside
   a state/phase all participants commute.** Every ordering edge is
   either a state machine transition (§1) or a declared intersection of
   Reads/Writes. "By memory" dependencies do not exist; commutativity
   is checkable by a permute test (reverse the launch list → bit-for-bit cmp).
   Structural corollary (package 4): two kinds of edges = two kinds of boundaries —
   a state machine transition = the boundary of the driver's `Transition` construct,
   a declared Reads/Writes edge = the boundary of GROUPS inside a transition;
   inside a group the participants only commute (vocabulary — §0a).
2. **The rule for admitting contracts into a core phase.** A core phase (prep, sort,
   integrator) may take on an obligation only if it is: (а) expressed in
   terms of data the phase owns, and blind to features; (б) cost-neutral
   at rest; (в) locally testable by a separate tripwire;
   (г) recorded as a line in this document. If any item fails — a separate
   phase. Precedents: the tracked table in the scatter (passed), the reaction
   queue of twins in the scatter (failed → RegistryRefresh).
3. **State copies — only for a consumer that cannot be
   serialized** (render thread → visual triple buffer). For everyone
   inside an update — a barrier (kernel boundary) or proven immobility.
   Precedent: the E1 tail snapshot was removed by a proof of immobility.
4. **Cross-domain/cross-layer writes are enumerated, declared (§5) and
   necessarily order-indifferent** (int atomicAdd, atomicMin,
   a serialized stream).
5. **Writer-owns-init — only for persistent fields** (tracked_id,
   e_int: every creation/copy path initializes). Transient
   per-prep fields — a centralized blanket reset (leave flags).
   Do not trade a strong unconditional contract for a distributed discipline
   for the sake of microseconds.
6. **Prove before machinery**: run a hypothetical race through the
   recorded invariants BEFORE building protective code; flag any deviation
   from the letter of the plan immediately. (Paid for twice: the phantom race
   of E1 / the real transfer hole.)

### 0a. Glossary of terms (canon since package 4, owner 2026-07-14)

- **Transition** — a driver construct executing a part A
  state machine transition: {Requires, Guarantees, ordered groups}.
  Six ring ones: Settle, Prepare, Stage, Loop, Tail, TrailingSettle
  (Head died — the tunnel is in the tail; spec 4A §2.2) + a seventh, the pause-ONLY one:
  StageView (v2.5). The bracket of a live update is
  `begin_update(domains_count, Update)` / `stage_update(activity)` /
  `finish_update()`: cuts at Prepared and at Staged; the snapshot is on
  Staged, between stage and finish. **Pause invariant** (v2.5): pause/
  refresh/PauseLive = `view_update(domains_count)` = Settle + Prepare +
  StageView → Viewable (+snapshot); the signature has no activity, the StageView
  table has not a single writer of persistent state — a pause
  creates no physics and does not change a single byte of the content blocks (the witness is
  `pauseinv`, a byte dump via `SimAPI_DebugDumpContent`).
- **Group** — a permutable set of gated phases between two barriers;
  group boundaries = declared Reads/Writes edges. A data
  structure, not a named entity; a multi-member group is allowed a name
  (SystemsPreparationPhase).
- **Phase / pipeline** — code values: a subsystem unit / a sequential
  chain of operations inside it. The historical `*Phase` names of units are
  a legacy, renamed opportunistically (except for the PairList wave).
- **PairList family** — "who interacts with whom" structures:
  `BasePairList` (per-SITE, all cut+skin contacts; formerly the
  Verlet list), `SystemsPairList` (per-MOLECULE, ONE candidate — it
  becomes a pair only after the consumer checks reciprocity; formerly the
  K1 "notes"), `ChargePairList` (formerly charge-Verlet). The PURPOSE is
  unified, not the structure. `PARTNERS_LIMIT` keeps its name.
- "Systems" = gateable subsystems on top of the core (systems preparation /
  event-driven exchange and chemistry systems).

---

## 1. Part A — world states (per-layer, authoritative data only)

The global state = the state of the molecular SoA. Caches and subsystem
views are NOT part of it (§2).

| State | Definition | Legal only here |
|---|---|---|
| **Raw** | data valid, positions within bounds, order arbitrary (after worldgen/load/spawn/tunnel arrivals) | — |
| **Settled** | canonical layout (D1: slot = a pure function of the state bits), positions within bounds, chunk grid+IW built, the set is stable | save/page-out, RegistryRefresh, staging builds |
| **Prepared** (since 4A) | Settled + site VIEWS built (today: LJ windows; charge windows — by the charge render trigger, spec 4A §8.2); NO writer of authoritative state of this update has run yet | the begin_update / stage_update cut; entry of Stage (live update) or StageView (pause) |
| **Staged** | Prepared + the window of once-per-update mutations is CLOSED. The window (= the Stage transition) contains the declared writers of velocities: the thermostat and the X2 exchange (between K1 and K2); catalog mutations of the bond block (prune/cut/formation) and the liq bake. Declared edges: K2 and the loop see POST-exchange velocities (the gate does not care — it is buffer-inclusive). Positions = the positions of Prepared (Stage moves nothing) | **production snapshot** (gather, v2.5: after the window — sees fresh bond packs, the liq plane, field grids, K2 verdicts and post-thermostat/post-exchange velocities; v2.3–v2.4 — on Prepared, before v2.3 — inside the window); the stage_update / finish_update cut; entry to the narrow loop |
| **Viewable** (v2.5) | Prepared + ALL PURE Stage builders have run (StageView), NO writer of persistent state has. The content for the visual = the content of Staged; the authoritative bytes = the bytes of Settled | **pause snapshot** (gather on pause). Loop requires Staged — the loop does not start from Viewable |
| **Drifted** | positions shifted by the loop, going out of bounds is possible; slots were NOT reordered since the prep (handles are alive, the layout is stale relative to the positions) | tail executor |
| **Mutated** | the set has changed (reactions/compaction); nothing derived can be trusted. **Exists only in the tail** | — |

Transitions (canon 4A + v2.5; code — §4):
`Settle (MolPrep): Raw|Drifted|Mutated → Settled` (kills all
slot-addressed caches; the bracket's Settle also accepts the inter-update inputs
Settled and Viewable — after a pause); `Prepare (lj prep):
Settled → Prepared`; the pause-only `StageView: Prepared → Viewable` (Stage
minus writers — §4);
`Stage window ({thermostat, fields prep} → PairList chain → X1/X2 → K2):
Prepared → Staged` (inside — a declaration: participants do not read velocities,
except the thermostat itself; the first future v-reader splits the window into
write→build); `Loop: Staged → Drifted`; `Tail (E2′→E3 → λ-tick → tunnel):
Drifted → Mutated`; `TrailingSettle: Mutated → Settled` (settles
tunnel arrivals too — the update boundary is always Settled, with no
pending state). There is NO reaction sandwich in the middle of an update
(INV-P3 of v1 died together with prep #1b).

### 1a. The mech-body registry state machine (the second state domain, cross-layer)

A body (axis/pin) = a pair of twins with a shared pair-id in the tracked table.
Classification by the PAIR of entry staleness values (validation in RegistryRefresh,
finalized only after the preps of BOTH layers):

- both fresh → **ACTIVE**;
- exactly one stale → **DYING** (a real loss: parity rules out
  double eating per update, the tunnel does not take twins, paging
  takes only as a pair — the igw contract of identical active lists);
- both stale → **DORMANT** (unloading; resurrection by the first prep after
  page-in). Zombie cases (both destroyed while resident) are benign,
  a log marker, cured by RemoveMechObject. The canonical example: a paired exit
  of bound twins across an OPEN boundary (they move bit-identically —
  the boundary takes both within an update; a counterexample to "nothing takes
  both" in open worlds; the full list of cases — tracked spec §3;
  confirmed by the stop-and-review of 4A step 8);
- deletion in DORMANT → **tombstone**: the ID is quarantined until scrubbing at
  page-in (ghosts from disk). ID recycling — only on observed death.

Bit A (REACTION_BLOCKED, MolType 15+1) is an independent capability flag;
the only writer is RegistryRefresh; idempotent; λ never touches it.
**E-era (energy design §8b, v1): twins are chemically AND buffer-wise
inert — bit A for twins is the CONSTANT TRUE, the parity queue is not needed
(mothballed as a mechanism for future "chemistry on twins"), the cross-layer
E4 race is absent in v1 as a class. The loss detector remains for
despawn/boundary.**

---

## 2. Part B — derived data (the validity table)

The rule for reading the table: the consumer of a row must require its validity;
"refresh after the prep" is a consequence of slot addressing, not a rule by memory.

| Cache | Built by | Killed by | Consumers |
|---|---|---|---|
| Chunk grid + IW windows (H2) | MolPrep (IWBuild) | any exit from Settled | LJ prep, charge windows, fold |
| LJ site windows + indices | lj prep (from H2) | re-sort/mutation; drift is tolerated (UpdateLJPositions refreshes) | verlet, force pass, K1 |
| **BasePairList** (formerly Verlet lists) | BasePairListBuildPhase (before wave 1b — VerletBuildPhase) | re-sort; survives Drifted (GUARD-skin) | force pass ×10, **SystemsPairList fold of K1** (the second consumer of the packing format!) |
| **Tracked table** (front/back, pair-id → {domain,slot,epoch}, 8 B) | **scatter as a schema side effect** (a unique writer per id — determinism for free) | the epoch goes stale at prep; reading is legal only prep→mutation | AccelExchange, RegistryRefresh, mirroring (E2-era) |
| **SystemsPairList** (formerly "notes"; u32/molecule: (dist²_q16<<16)|ref16, sentinel 0xFFFFFFFF; an entry = a CANDIDATE, it becomes a pair by reciprocity at the consumer) | K1 (atomicMin, fused form) | trailing prep; live for one update | K2 (reciprocity), X1 (exchange reciprocity — an independent re-check, the price of isolation), fission-impact |
| **Exchange scratch X1** (dv/e/apply — permanent fields of LJWorkspace; one writer per slot, zero atomics) | X1 (read-only over bodies) | consumed by X2 within the same update | X2 |
| **Verdicts** (slot array, ≤1 event/molecule, kind incl. THERMAL_FISSION — NOT a compact list: arrival order is forbidden by D1) | K2 | trailing prep | E2′ (serial scan in ascending order) |
| `dead[]` (a permanent workspace field) | E2′ (marks) | consumed by E3 compaction | E3 |
| Field caches (gravity/coulomb, slot-addressed aux sections) | fields prep (once per update) | trailing prep | FieldsApply ×10 |
| **Bond catalog** (Domain: rows+tags+mappings — NOT a cache, authoritative state; a row = the BAKE invariant of design §4) | worldgen stamp; consolidation on BOTH preps (the same permutation as molecules); **Stage bond block** (fused: prune + formation append; dirty rows, stable order, canonical bytes) | the write window = Settle consolidation + Stage bond block + (future) tail reaction kills — with NO overlaps by construction of the ring: a mutation is always strictly before the reader in launch order | **fused resolve — the ONLY reader (it is also the prune)**; notes pass (peer count/tags/site_to_mol); LBND dump |
| **Bond bake** (dictionary + notes → BondPairList packs, WallList, WCAList; order В1: dictionary(+notes-init) → notes → fused → WCA; WallList — its own record BEFORE K0/K1) | Stage bond block (bond-gated, type-1) | trailing prep (the next Settle); live for one update | today dormant + LBNP dump; force package: WCA/Bond kernels ×10 (bake → end of the narrow loop) |
| **liq snapshot** (BondWorkspace.liq[H1], byte/site) | liq bake RIGHT AFTER X1/X2 — born here ONCE, frozen until the end of the update (tail E_buf deposits arrive with a lag of one update — accepted) | the next bake | WCA filter, notes cascade §0; force package: all three list kernels |
| Removal buffers (obj/tunnel, slot-addressed) | CollectDying / tunnel commit | any re-sort; **the narrowest window**: consume via the hook of the NEAREST prep (PostTransferHook: after Transfer, before ChunkSort) | MolPrep hook |
| Visual snapshot | gather on **Staged** (live update) / **Viewable** (pause) — v2.5; v2.3–v2.4 on Prepared, earlier inside the stage window | read-only copy | render (the non-serializable consumer — the only legitimate snapshot) |

Died (for archaeology): B6 mech handles via Rebind, B8 protected-list,
the reaction staged snapshot, the E1 tail snapshot, EncounterPass.

---

## 3. Part C — substep protocols

**The acceleration bus** (×N inside Staged→Drifted; int32 fixed-point, all contributions
via `encode_accel`):
`Accumulate` (LJ, force-hand, fields — commute bit-for-bit: integer atomics)
→ `Couple` (mech AccelExchange — the reader of the full sum, the only one)
→ `Consume` (integrator: decode+clamp+kick/drift; **zeroing moved to the START
of the iteration** — the accumulators are boundary-persistent, the next head's tunnel
reads them). There is NO special case for the last iteration (F1 died: the tunnel is in the head).

**The "notes" pattern** for two-sided questions — see reference §6
(compute your own → barrier → read the other's by reference; do NOT compute the other's
choice from your own window).

**The compute/apply split** for paired records — implemented as X1/X2: both
sides deterministically compute one transaction from identical immobile
reads (bit identity rests on the IEEE grouping, §6), X1 writes only its own
scratch → barrier → X2 applies only to its own. Zero atomics.

---

## 4. The update pipeline (ring 4A — THE CODE MATCHES PART A)

Synchronized with the code by the final step of core 4A (2026-07-14; banner
removed) and again in v2.5 (2026-10-22, from the code tables: loop rotation (ж),
bond block, energy meter, StageView). The ring is EXECUTABLE: static transition
tables in `world_simulation_manager.cu` (`RING_BEGIN` / `RING_STAGE` /
`RING_FINISH` + the pause `RING_VIEW`), a driver with Requires/Guarantees
asserts; groups are permutable lists of entries {gate, launch,
cardinality}; ordering edges are only at group boundaries. The bracket:
`begin_update(domains_count, Update)` / `stage_update(activity)` /
`finish_update()`; the snapshot is on Staged, on the driver side (the assert
`world_state()`); pause/refresh = `view_update(domains_count)` →
Viewable, the snapshot on Viewable.

```
begin_update(domains_count, kind):                // Update | Refresh (pause)
  Settle:  MoleculesPrep#1 (+obj-removals + content rect-removals hook)
           [+ BondConsolidation + BondDeathDrop]  (per-layer, f→b)
           → MechRefresh (once, mech latch)       // finalize both layers; bit A
  Prepare: LJPrep (per-layer, f→b)                // -> Prepared
stage_update(activity):                           // update context: salts ++
  Stage:   {thermostat, fields prep} (record-inner, per-layer)
           → BasePairListBuild (per-layer)
           → [measurement Zero→M→P→fields] (per-layer; energy meter)
           → [BondWallList] (per-layer; bonds)
           → SystemsPairListBuild K0/K1 (per-layer; catalog ∨ exchange)
           → Exchange X1→X2 (per-layer; exchange, β > 0)
           → [BondPreparation: dictionary → prune → notes → fused] (bonds)
           → [BondLiqBake + WcaList] (bonds; liq latch)
           → [measure.bond] (energy meter ∧ bonds)
           → ReactionsDecision K2 (per-layer; catalog)   // -> Staged
[driver: snapshot gather on Staged]
finish_update():
  Loop ×10 (rotated, (ж)): Couple {BodyResolve} (once, mech latch)
           → Consume {integrate} (per-layer)
           → Zero (per-layer)
           → Accumulate {lj, hand, fields, [exchange narrow]} (record-inner)
                                                  // -> Drifted; bus §3
  Tail:    ReactionsExecution E2'→E3 (per-layer; catalog)
           → λ-tick (per-layer; ramp latch)
           → Tunnel weigh f/b + commit (once; latch ∧ tunnels)  // -> Mutated
  TrailingSettle: TailMoleculesPrep (+tunnel-removals hook)
           [+ BondConsolidation + BondDeathDrop] (per-layer)
           → MechRefresh (once) → PoseStamp → CollectDying (once)
           → [measure.finalize] (energy meter)    // -> Settled
  [gpu-log flush; iteration++]
[driver: tools/mech readbacks]

view_update(domains_count):                       // PAUSE (v2.5)
  begin_update(domains_count, Refresh)            // stamp of the LAST mech update
  StageView: fields prep → BasePairListBuild → [BondWallList]
           → K0/K1 (catalog ∨ exchange) → [BondPreparation on the view set:
             dictionary + packs; prune/cut/formation/zones OFF]
           → [BondLiqDistribute + WcaList] → K2 (catalog)  // -> Viewable
[driver: snapshot gather on Viewable]
```

**The StageView pause table** = Stage in the live group order with the writers
of persistent state struck out: the thermostat (velocities), the X1/X2 exchange
(velocities + e_buf), the energy meter group and measure.bond (producers of
ledger records — a pause produces no records), the liq bake (liq + booking of
e_int; replaced by a read-only distributor), catalog mutations of the bond block
(the view data set `make_view_data_set`: `bond_cut = 0`,
`bond_formation = 0`, zones 0 — the only place where the guarantee rests
on a value rather than on structure: the fused resolve is a single kernel). Only
writers of work buffers inside an update remain. A writer added to
the live Stage does NOT get into the pause until it is entered explicitly — the structural
half of the invariant. The StageView gates are only the presence of wiring
(`make_view_context`: reactions = a runtime block exists = the catalog is non-empty; exchange
with β > 0 enables only K0/K1; fields — as in live), without activity, the salts
do not move (a stamp without a shift). The witness: `pauseinv` (smoke) — K pauses
leave the raw content blocks bit-for-bit (plain / bond / mech /
twolayer), continuation after a pause = a run without it.

Write gates: activity POD (thermostat/hand per layer, reactions,
tunnels), the WSM latch of mech content (§2.5 v3.1 — the pause needs it), the latch of the
λ ramp; fields/exchange — presence of wiring (type-1). Counter-salts
(reactions update_index, mech draw-salt) are inside WSM; only
`stage_update` moves them (once per update; the context lives until the paired
`finish_update`); an idempotent begin does NOT move the counters (invariant
§2.5 spec v3.3), and the pause begin (Refresh) sets the mech index of the LAST
completed update — bit A is overwritten with the same value that the final refresh
already wrote (v2.5; an unshifted counter = the parity of the NEXT
update, the pause wrote it in advance — caught by `pauseinv`). The exchange runs
in Stage (X1/X2 between K1 and K2 — it does not mutate the layout, Δv takes part in
the dynamics of the same update; gate protection — by the buffer-inclusive gate of
K2: rel_ke + E_i + E_j).

---

## 5. Sanctioned exceptions to the "I write/read only my own" seam

All are order-indifferent or barrier-ordered; the list is closed,
additions go through the admission rule of §0.2:

1. The force bus: int atomicAdd into the accumulators of the molecule's owner (fused LJ,
   fields, hand, mech AccelExchange).
2. Notes: atomicMin into the field of the owner molecule (K1).
3. Cross-domain READS by reference: snapshot gather, K2 (the partner's note),
   the E2′ placer (partner attributes — under the proof of immobility).
4. Mirroring of tracked twins — RESERVED, not implemented
   (v1: twins are buffer-wise and chemically inert, energy design §8b).

## 6. Load-bearing lines (load-bearing: if you touch one, revisit the design)

- **The tunnel exception `tracked_id != 0`** = the unique writer of the
  tracked table (a twin cannot change layer by any path).
- **The igw contract of identical active lists of the layers** = the correctness of the
  DORMANT classification (and "the whole simulation" — owner).
- **The GUARD constitution** (reach ≤ chunk, molecule radius < chunk) =
  the 3×3 scan, Verlet for the whole update, the scales of the notes — reference §1.
- **"There are neither sorts nor deletions in the loop"** = the validity of all
  slot-addressed artifacts of an update (notes, verdicts, removal buffers).
- **One event per molecule** (mutual + fusion-first) = the immobility of the
  partner in E2′ (the death of the E1 snapshot).
- **Do not move compaction from E3 into the prep** (transfer hole: an eaten
  drifted reagent would leave as a live duplicate — plan §6).
- **The grouping of the float expressions of the cross-domain exchange transaction (X1)**:
  the axis is strictly `(partner_local − self_local) + dir·(W,H)` — the bit identity of
  both sides of the seam rests on the exact IEEE negation of precisely this grouping;
  "simplifying" the expression = a silent desynchronization of seams (E2, 2026-07-10).
