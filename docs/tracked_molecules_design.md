# Tracked Molecules & Reaction Eligibility — Design Spec

**Status: APPROVED** (owner review 2026-07-09; the pair-id table scheme and the
tracking/mech responsibility boundary corrections are folded in below). This is
the technical specification for the data-format work package that PRECEDES the phase-system
restructure. Companion document: `docs/phase_contracts.md` (state/contract map —
will be updated after this lands).

## 1. Goals

- Kill the Rebind/PoseCapture/BuildProtected machinery: mech twin addressing
  becomes O(1) via a handle table maintained by the sort itself.
- Make the mech↔reactions coupling data-format-shaped (strongest contract class)
  instead of temporal (weakest): reactions become completely mech-blind.
- Resolve E4 (cross-layer ordering) by alternating twin eligibility — order-free
  by construction.
- Move the tunnel to the update head: the sub-step protocol loses its
  last-iteration special case (footnote F1 in phase_contracts.md dies).

Non-goals: phase-system restructure (separate, later package); decay mechanism
redesign (suspended, see §11); energy buffers.

## 2. Data format changes

### 2.1 MolType: 15-bit index + 1 flag bit

`molecule_type_id` stays 16-bit, reinterpreted as:

- bits 0..14 — type index (32k types; `static_assert` catalog fits).
- bit 15 — **REACTION_BLOCKED** ("bit A"): molecule excluded from reactions
  while set. Default 0 = participates (so plain molecules and pre-existing
  data are reactive by default).

Semantics of bit A: a standalone capability flag, **not derived from anything**.
The λ lifecycle NEVER touches it. Ownership rule: **one bit — one writer
domain**. Current sole writer: `mech::RegistryRefresh` (§4), and only for
tracked molecules. Non-tracked molecules: no writer today (bit stays 0).

Mechanism: strong type `MolType` (private `uint16_t`, accessors `.index()`,
`.reaction_blocked()`, mutators; NO implicit conversion to integer). Every
consumer that indexes a lookup table (`mass_table`, `charge_count`, rule
matrix, LJ type gather, snapshot render type, worldgen/spawn, dumps) is fixed
compiler-driven: introduce the type, chase compile errors until green.
Suggested home: `Sim/data_set/primitives/mol_type.h`.

### 2.2 tracked_id: new per-molecule SoA field

`tracked_id_t tracked_id` in `Domain::molecules`, with
`using tracked_id_t = uint16_t;` in `data_set/structures/
base_types_declaration.h` (next to `accel_accum_t`; the alias is used
EVERYWHERE so the underlying type can be swapped later):

- 0 = not tracked (the overwhelming default).
- ≠0 = **pair id** into the tracked table (§3): both twins of a body carry
  the SAME id; the layer is disambiguated by which per-layer array the entry
  lives in. IDs are allocated from the tracking pool by the mech registry on
  object creation (host-side, deterministic); WHEN they return to the pool is
  mech policy (§3).

The field travels with the molecule like any SoA column:
- **ChunkSort scatter** permutes it (and uses it, §3).
- **Inter-domain transfer** (CollectLeaving → BuildTransferData →
  TransferMolecules) carries it.
- **Spawn / worldgen / reaction products** write 0.
- **Save/load**: field persisted; save format **version bump; old versions
  are loudly rejected** (no migration — owner decision).

### 2.3 e_int: passive per-molecule energy buffer (data only)

`e_int_t e_int` in `Domain::molecules`, with
`using e_int_t = uint32_t;` alongside `tracked_id_t` (alias used
everywhere — the type is expected to change when the energy physics
arrives; naming is canonical with `docs/energy_buffers_design.md`).
Scope in THIS package: **data and its valid movement only** —
no kernel reads it, no kernel writes semantics into it:

- carried by the chunk-sort scatter, inter-domain transfer, and the
  inter-layer tunnel `copy_from` — the same plumbing wave as `tracked_id`;
- **zero-initialized by every creation path** (spawn, worldgen, reaction
  products) — hygiene against stale-slot garbage, NOT semantics; energy
  semantics (who writes, conservation on reactions) are deliberately out
  of scope;
- persisted in the same save version bump as `tracked_id` (old saves are
  rejected anyway; the product has no users besides the owner);
- included in the determinism dump format (catches movement bugs — energy
  design §2) — the dump format bump and the golden regeneration are ONE
  event shared with `tracked_id`, not two.

### 2.4 Acceleration accumulators become boundary-persistent

The accumulators (int32 fixed-point) stop being "always zero outside the
narrow loop": the last narrow iteration's values now survive to the next
update's head (consumed by tunnel weigh, §6). Sort/transfer already carry
them and saves already include them (owner-confirmed) — no format work, only
the semantics note.

## 3. The tracked table

**Pair-id scheme (owner/architect-corrected)**: TWO device arrays
`front_entries[]` / `back_entries[]` indexed by the SHARED pair id; entry
`{ domain_idx : u16, slot : u16, epoch : u32 }` = 8 B — **no layer field**
(the array itself selects the layer). Capacity
`TRACKED_POOL_CAPACITY = 4096` → 4096 pairs × 2 × 8 B = 64 KB device
memory, headroom for thousands of objects. Id 0 is reserved as "not
tracked" → working range 1..4095; `static_assert` the capacity fits
`tracked_id_t`. Epoch u32: wraps after ~2³² preps (hundreds of days of
continuous simulation at 60 upd/s × 3 preps) — accepted and documented,
no wrap logic.

Home (owner-confirmed): `Sim/physics/tracking/` — `tracked_table.h` +
`tracked_table.cuh` (the scatter's device-side table write needs a
`__device__` helper, hence the `.cuh`). **Feature-blindness boundary
(owner-set)**: tracking/ owns the ID POOL (host LIFO stack + high-water
mark, `allocate()`/`free()`), the table storage and the epoch anchors —
and knows NOTHING about bodies. WHEN to call `free()` (observed death →
immediately; tombstone → only after orphan scrubbing) is mech-registry
policy and lives in mech. The mech registry references the table; the
table itself stays feature-blind infrastructure.

Maintenance — **by the sort, as a schema-level side effect**:
`ScatterMoleculesByChunks`, when scattering a molecule with `tracked_id != 0`,
also writes its layer's array: `entries[id] = {domain, new_slot,
current_epoch}` (the layer's array pointer is a per-launch parameter — the
sort runs per layer). Properties:

- **Deterministic for free**: each ID is written by exactly one molecule —
  unique-index writes are order-free. No ranking discipline needed.
- **Neutral when dormant**: all ids are 0 → the branch never fires, the table
  is untouched, plain-pipeline bit-exactness intact.
- **Cross-domain migration is automatic**: the molecule carries its ID through
  transfer; the receiving domain's sort writes the new address.
- **Admission-rule compliance** (phase_contracts.md): the scatter's new
  contract is "molecules may carry a tracked_id; the sort maintains the
  address table" — expressed in the data schema it owns, feature-blind,
  neutral-cost, locally testable (tripwire test, §10).

**Epoch granularity — per PREP, not per update.** The epoch is a monotonic
counter incremented on EVERY PreparationPhase execution (a per-update stamp
cannot detect a twin eaten between prep #1 and prep #1b — the entry would
still carry this update's stamp from prep #1 and look fresh to the post-#1b
validation). Liveness criterion: an entry of layer L is fresh ⇔ its epoch
equals the epoch of layer L's LAST prep. Mechanics: the host increments the
global counter per prep launch and passes the two per-layer "last prep
epoch" anchors as plain kernel parameters into the classification kernel —
no extra arrays, no extra launches. (Considered alternative — a "roll-call"
clear pass invalidating a layer's entries before its prep, freshness = a
validity bit; rejected: an extra launch + table walk per prep for the same
result.)

Loss detection (in RegistryRefresh, §4): an entry of the just-prepped layer
whose epoch was not refreshed = the molecule is gone (eaten by a reaction,
dropped, despawned) → the body flips DYING. **Layer mismatch does not exist
in the pair scheme**: a tracked molecule cannot change layer at all (the
tunnel weigh excludes `tracked_id != 0`, inter-domain transfer is
intra-layer), so each (id, layer-array) entry has exactly ONE possible
writer — the earlier draft's "unexpected layer → DYING" check is removed as
structurally impossible, not merely unnecessary.

**Paged-out domains are NOT losses — bodies go DORMANT** (owner decision).
No residency lookup is needed: the classification reads the TWO entries'
staleness alone (owner simplification, verified by construction):

- **exactly one twin stale** (the other fresh) → a real loss → **DYING**.
  Airtight because nothing can take BOTH twins in one update: reactions
  cannot (parity — only one layer's twins are eligible per update), the
  tunnel cannot (twins are excluded), and paging cannot take one (twins
  stand at the same world position → same-coord domains of both layers page
  together under the shared active rect).
- **both twins stale** → the domains paged out → the body is **DORMANT**:
  excluded from AccelExchange, no eligibility writes, NOT drained by
  CollectDying. It waits. A gpu-log marker is emitted on the transition.
- both fresh → ACTIVE.

**Classification timing**: after only the FIRST layer's prep, "one stale"
cannot be told apart from "the other layer simply has not prepped yet" —
the DYING/DORMANT classification finalizes only in refreshes that follow
BOTH layers' preps. Safe: paging happens between updates (residency cannot
change mid-update), and same-update survivor protection is not load-bearing
(parity gives a zero-size exposure window). Bit A materialization stays in
every refresh as before.

**Known benign misclassification**: events that destroy BOTH twins in one
update while resident (owner area-despawn covering both layers, a double
capacity drop, both twins crossing an open boundary together) read as
"both stale" → DORMANT zombie: the body waits forever, ids stay quarantined.
No corruption, determinism intact; visible via the log marker; fixed by
`RemoveMechObject`. Accepted — not worth a residency machinery.

**Resurrection is automatic**: the domain pages back in with `tracked_id`
baked into its content → the first prep re-stamps the table → the entries
are fresh → the body is ACTIVE again. Zero special code.

**ID allocator (host-side free-slot directory).** Allocation is host-only
(Add*/Remove* arrive as inbox commands; death observations reach the host
via registry sync), so the free-slot directory is a plain host LIFO stack of
free ids + a high-water mark: allocate = pop (or ++high_water), free = push.
Table rows are NEVER compacted or moved — row index = id, forever (owner
rule: delete clears the row in place). Determinism is free: host allocation
lives inside the fixed command schedule, LIFO is reproducible.

**Gates for pushing an id onto the free stack** (mech-side policy — tracking/
only exposes `free()`; because ids persist inside domain pages, the pool
lifetime is tied to STORAGE content, not the registry):

- **Observed death → free immediately**: the loss was seen resident (one
  entry stale while the other is fresh — the molecule provably exists
  nowhere, including disk).
- A body removed via API while DORMANT becomes a **tombstone** (global
  rule): the row is marked, ids quarantined until its domains page back in
  and RegistryRefresh SCRUBS the orphans (reset the molecule's
  `tracked_id` to 0 via the table address); only then are the ids pushed.
  Without this, a re-issued id could collide with a disk ghost paging back
  in — two writers of one table index, breaking correctness AND determinism.
- **Orphan scrubbing rule** (RegistryRefresh): a fresh entry whose id is not
  assigned to any live body (or assigned to a different expected twin) →
  schedule `tracked_id = 0` for that molecule.
- Known bounded leak: a zombie-DORMANT tombstone (§ misclassification note)
  never receives its scrub events — its id stays quarantined forever.
  Accepted (one pair id per pathological event, 4k pool).

**Load-bearing InfiniteGpuWorld contract (owner-confirmed)**: the two
layers' active domain SETS coincide — not rects: arbitrary per-update lists
including constant-active domains, but IDENTICAL between the layers. Both
twins of a body stand at the same world position → same-coord domains of
both layers, so under this contract twins page in/out only TOGETHER and
split residency cannot occur. This is what makes "both stale ⇔ paged out"
true. If the contract ever weakens (per-layer divergent active sets), the
rule breaks (a split reads as "one stale" → false DYING) and a residency
check returns to the design.

**Table read-validity window**: table entries are legal to read ONLY between
the current update's prep and the next set mutation (all current consumers —
AccelExchange inside the loop, RegistryRefresh after the prep — satisfy
this). Host pool discipline: an ID freed in update U is not re-issued before
U+1 (on top of the observed-death rule above).

## 4. mech::RegistryRefresh (replaces Rebind + BuildProtected + PoseCapture-identity)

One micro-kernel (dozens of threads — one per registry body), mech-gated
(dormant = zero launches), running **after every molecules preparation, once
the scatter has refreshed the table** (owner requirement: strictly after the
sort restores the molecule references). Per body it:

1. **Validates** (pair-staleness rule, see §3): both fresh → ACTIVE. Exactly
   one stale → DYING. Both stale → DORMANT (auto-resurrects on page-in).
   No layer check — layer mismatch is structurally impossible in the pair
   scheme (§3). The DYING/DORMANT classification finalizes only in refreshes
   following BOTH layers' preps (§3 timing note).
2. **Materializes eligibility**: writes bit A of each live twin as the
   composition of ALL mech-side blocking reasons:
   `blocked = not_my_turn(update_index, layer) OR body_is_DYING`.
   - `not_my_turn` — the alternation rule (E4 resolution): on even updates
     front-layer twins are reaction-eligible, on odd updates back-layer twins
     (twins react at half rate; accepted).
   - RegistryRefresh is the **single writer** of bit A for tracked molecules —
     no aliasing, reasons composed in one place.
   - **Idempotence contract**: the bit is a PURE FUNCTION of
     (update_index, layer, body state) — NEVER a toggle. The kernel runs 2-3×
     per update (after every prep) and MUST write identical bits within one
     update and the opposite parity bits on the next.

**Decision note (owner question: why not stamp bit A inside the scatter?)**
The scatter does hold the type word and already writes the table, so the
stamp would be bandwidth-free there. Rejected for two reasons: (1) loss
validation is only possible against the COMPLETED table, i.e. strictly
post-scatter — the post-prep micro-kernel cannot be eliminated, so stamping
in the scatter saves zero launches and merely duplicates work into a hot core
kernel; (2) freshness — a loss can be created by the prep itself (e.g. an
owner-issued removal of a twin consumed by prep #1's hook): the survivor
must be blocked before THIS update's reactions, which only a post-prep pass
knows about. In-scatter stamping would therefore still need a touch-up
writer — two writers of bit A, violating the ownership rule. Documented
fallback: if RegistryRefresh ever shows up in a profile (it will not —
dozens of threads), the parity component alone is movable into the scatter
as one bool kernel parameter.

Pipeline placement (per layer, replacing the old rebind call sites):
prep #1 → RegistryRefresh → ReactionPhase → prep #1b → RegistryRefresh →
… → trailing prep → RegistryRefresh → CollectDying.

CollectDying stays as-is: drains DYING bodies at the update boundary into the
object-removal buffers consumed by the next prep #1 hook.

## 5. Reactions: read-side filters, zero mech knowledge

The propose kernel skips a candidate molecule when:

- `MolType.reaction_blocked()` — bit A, staged with the type it already loads
  (free); OR
- `λ is ticking && !config::reactions::IMMATURE_MOLECULES_REACT` — compile
  time constexpr. **Default: `false`** (owner correction 2026-07-09, option
  (б) — the earlier draft misread the shipped code): the R10 refractoriness
  gate (λ maturity required to propose/accept) IS the current behavior, so
  `false` preserves it and stages the λ maturity bit as today. Setting it
  to `true` compiles the maturity gate out (immature molecules react) and
  the λ staging goes with it.

Nothing else. No parity logic, no tracked_id staging, no registry lookups —
the reactions module contains zero mech references. The protected-list
machinery (BuildProtected, `reactions_state` protected fields, list storage)
is deleted.

Deliberate semantic shifts to confirm at the gate (§9 step 7):
1. Twins react only on their layer's parity turn.
2. DYING survivors are blocked via bit A from the first RegistryRefresh after
   the loss is visible (with parity this leaves a zero-size exposure window —
   see the timeline analysis in the session notes; protection is
   defense-in-depth, not load-bearing).
(With the `false` default above, newborn behavior does NOT change — the R10
maturity gate stays live; the constexpr merely adds the option to lift it.)

## 6. Tunnel relocation to the update head

### 6.1 Accumulator zeroing moves to the iteration start

The three zero-stores move OUT of the molecules integrator (end of Consume)
INTO the start of each narrow iteration — before any force writer. Either a
dedicated micro-kernel or folded into the per-iteration position-refresh
slot; MUST cover frozen-skin molecules (external writers atomicAdd into them
every iteration; the old integrator zeroed them unconditionally).

Bit-exactness: within the loop, zero-at-start ≡ zero-at-end (same values seen
by every reader). Across the boundary the last iteration's accels now persist
— in the plain pipeline nothing reads them before the next zero, so plain
stays bit-exact; determinism dumps do not include accumulators.

The integrator loses 3 stores per molecule per iteration.

### 6.2 Tunnel = head phase

Both weigh AND commit move to the head of the update, BEFORE prep #1,
operating on the previous update's final accelerations (lying in the
accumulators, attached to the right molecules — sort/transfer carry them).
The head tunnel phase runs ONCE per update at the drive level, before the
FIRST layer's run_preparation (mech is two-layer-only, so the slot exists in
the two-layer drive): jump_counts memset → weigh(front) → weigh(back) →
commit (both directions). The relative order of head mutations (inbox
spawns vs tunnel arrivals) is FIXED by the drive — it is part of the "fixed
command schedule" precondition of the determinism guarantee. All head
mutations before prep #1 are append-only or flag-only, so every
slot-addressed buffer filled since the last sort stays valid until the prep
consumes it.

- **Weigh**: p(|a|) per molecule from the persisted accumulators. Molecules
  spawned between updates have accel = 0 → cannot jump (correct).
  **Verified against current code** (`tunnel_weigh_operation.cuh`): the kernel
  has NO sorted-layout dependency — iteration is a flat stride over
  `molecules_count`, the frozen-skin test derives chunk coords ARITHMETICALLY
  from the position (`pos_to_chunk_coords_raw`), and the draw hashes position
  bits + update_index. The only slot-handle-based piece (twin exclusion via a
  registry loop) is replaced by reading `tracked_id[i] != 0` — simpler and
  layout-free.
- **Commit** (serial, sorted — determinism discipline unchanged): accepted
  jumps mark sources into the removal buffer consumed by prep #1's
  post-transfer hook (the SAME seam as object removals), and append arrivals
  to the target domain's tail DEVICE-SIDE, exactly as the current kernel does
  (one thread owns one domain pair — serial, deterministic; no spawn path
  involved). Prep #1 then sorts everything in.
  **Verified against current code** (`tunnel_commit_operation.cuh`): appends
  to the destination tail, no spatial structures used. The `is_outside` skip
  ("final position drifted out — transfer owns it") becomes vacuous at the
  head (positions are canonical from the last trailing prep) — kept as a
  harmless guard. `jump_counts` zeroing moves BEFORE the weigh (it currently
  sits after the tail commit).

Consequences:
- The narrow loop's mech slot is AccelExchange ONLY; TunnelWeigh/TunnelCommit
  disappear from the loop and tail. Footnote F1 (last-iteration special case
  — macro knowledge inside the sub-step protocol) is deleted from the model.
- The tail becomes mutation-free: Drifted → Settled, pure canonicalization.
  ALL set mutations (tunnel arrivals, tunnel/object removals, reactions,
  content spawn) now live in the head region.
- **No in-flight state across the boundary**: the jump decision and execution
  both happen at the next head; between updates the molecule simply sits in
  its source layer with its accumulators. Save/load at the boundary is
  automatically consistent (accels are persisted) — `saveloadeq` holds with
  no flush logic.
- Twin tunneling does not exist: the weigh excludes `tracked_id != 0`, so a
  tracked molecule can never change layer. (This exclusion is also what makes
  the no-layer-field pair table sound — §3.)

## 7. Deletions (final state)

| Deleted | Replaced by |
|---|---|
| `mech::RebindLaunch` + all 4+ call sites | table addressing (§3) + RegistryRefresh (§4) |
| `mech::PoseCaptureLaunch` (identity role) | nothing — no position matching exists. Axis anchor (creation-time pose, physics) is registry data and stays |
| `mech::BuildProtectedLaunch` + protected list storage + `reactions_state` fields | bit A via RegistryRefresh |
| In-loop `TunnelWeigh` + tail `TunnelCommit` + jump-counter memset in the tail | head tunnel phase (§6.2) |
| Position-bit twin matching on load | tracked_id persisted; first prep populates the table; mech.json stores body → pair id |

`mech.json` schema: each body references its pair tracked_id (+ anchors) and
persists its state (ACTIVE / DORMANT / DYING / tombstone). Old saves / old
mech.json: rejected by version.

## 8. Determinism

- All new writes are deterministic: table writes are unique-index; bit A is a
  pure function of (update_index, registry state); tunnel commit stays serial
  sorted; spawn stays ordinal-based.
- The plain-pipeline guarantee is untouched at EVERY step: all new launches
  are mech-gated (dormant = zero), tracked_id = 0 makes the scatter branch
  dead, stale accumulators are never read in plain.
- Steps 2–4 and 6.1 of the plan are bit-exact for ALL scenarios (including
  mech goldens where applicable); steps 5/6.2 change mech/reactions behavior
  deliberately — mech/tunnel goldens are regenerated with an explanatory
  commit per the goldens policy.

## 9. Implementation plan

Perf budget (gate for step 8, owner-set): **scatter ≤ +25% Duration** vs the
step-1 baseline (+6 B/molecule both ways: 2 B tracked_id + 4 B mol_energy);
the whole molecules prep is measured and REPORTED (informational, no hard
gate). Methodology: ncu Duration, ≥4 runs, same world/scenario/binary
settings, per-kernel across the whole molecules::PreparationPhase.
Pinned scenario (owner-confirmed): `kernelbench` **water, density 0.30**
(the practical engine density ceiling — Verlet 10-bit limit ~0.33 — i.e.
worst-case bytes/molecule for the scatter); driver
`bench.ps1 -Substance water -Density 0.30 -Phase molecular_preparation
-Runs 4`, GPU clock locked at 1800 MHz per `docs/kernel_bench_spec.md`.
The SAME pin is used for step 1 and step 8.

| # | Step | Gate |
|---|---|---|
| 1 | ncu baseline of molecules prep per-kernel | recorded |
| 2 | `MolType` strong type (15+1) + compiler-driven consumer fix; bits unused | build green; goldens + determinism bit-exact |
| 3 | New SoA columns `tracked_id[]` + `e_int[]` (aliases `tracked_id_t`/`e_int_t`): scatter carry, transfer carry, creation-path zeros, save + dump version bump (ONE event) + loud old-version reject, golden regen (format) | bit-exact modulo dump-format bump (all ids 0, energy dormant) |
| 4 | Global table + scatter maintenance + epoch | NEW tripwire smoke (§10) + plain bit-exact |
| 5 | Mech reads via table (AccelExchange, CollectDying, load path); RegistryRefresh replaces Rebind; in-loop TunnelWeigh twin-exclusion switched to `tracked_id != 0` HERE (the old registry-handle loop dies with Rebind — nothing would maintain the handles it reads); DELETE Rebind/PoseCapture | mech gates green (`mech 5`, mechsoak, self-variance); mech behavior expected identical (same addresses via different mechanism) |
| 6 | Accumulator zeroing → iteration start (frozen skin covered) | bit-exact ALL scenarios incl. mech |
| 7 | Tunnel → head; DELETE in-loop weigh / tail commit. Reactions filters (bit A + λ constexpr); DELETE BuildProtected | mech/tunnel scenarios re-validated; semantic shifts (§5) explicitly confirmed; plain bit-exact |
| 8 | ncu re-measure vs budget | within budget or stop-and-discuss |

Each step is a separate commit; deletions are their own commits (cheap
rollback). Build discipline: any `.cuh` edit → touch instantiating `.cu`
(stale-kernel trap); new files → vcxproj + filters.

## 10. New tests

- **Tracked-table tripwire** (enters SMOKE_SET at step 4 — owner-confirmed):
  world with tracked
  molecules; after every prep, every `id ≠ 0` molecule is addressed by its
  table entry; includes (a) cross-domain migration of a tracked molecule —
  the table follows; (b) loss detection — despawn a tracked molecule, entry
  goes stale, validation flags it; (c) dormancy — page the domain out (move
  the zone), body goes DORMANT not DYING; page it back in, body resurrects
  ACTIVE with valid addresses.
  MANDATORY scenarios (each is a known silent-failure mode of a naive
  implementation):
  1. *Eaten between preps*: twin consumed by the reaction phase → the
     post-#1b classification must see it stale (per-PREP epoch, not
     per-update) — otherwise AccelExchange couples a stranger in the reused
     slot.
  2. *Second-layer false loss*: after the front prep, back entries carry
     older epochs legitimately — must NOT read as losses (per-layer
     anchors).
  3. *Paging vs verdict timing*: domain pair paged out — no DYING verdict
     may be issued from the refresh that runs between the two layers' preps.
  4. *Disk ghost*: page out a body's domains → remove the body via API
     (tombstone) → allocate new objects until the id would be re-issued
     (must NOT be while quarantined) → page the old domains back in →
     orphans scrubbed to `tracked_id = 0`, ids freed, exactly one owner per
     table row throughout.
- Reaction eligibility test: bit A blocks propose; λ + constexpr behaves per
  config.
- Tunnel-at-head: jump executes at the head from persisted accels;
  `saveloadeq` across a boundary with pending-jump conditions.
- Existing mech smoke (`mech 5`, mechsoak) adapted where semantics shifted.

## 11. Open / deferred (deliberately NOT in this package)

1. **Loop-averaged \|a\| for tunnel weighing** — the last-step sample is
   aliasing-prone but is the CURRENT semantics; revisit only if the pending
   TUNNEL_K feel-test shows noise. The zero-at-start change makes the upgrade
   easier later.
2. **Kind column in the tracked table** — when a second tracked kind appears
   (energy probes, player pins). Until then `id ≠ 0` ⇔ twin.

Resolved during review: decay of DYING survivors stays as-is (prompt removal
via CollectDying — the package does not change it; slow-fade decay would be
a separate future feature). `IMMATURE_MOLECULES_REACT` default = `false` =
current behavior (owner correction 2026-07-09, option (б); §5).

## 12. Implementation checklist (details that bite)

- [ ] Zero-at-start covers frozen-skin molecules (integrator's unconditional
      zeroing is the current guarantee).
- [ ] Reaction window staging gains the λ byte.
- [ ] Pair scheme: front/back entry arrays, no layer field; the scatter gets
      its layer's array pointer per launch.
- [ ] Worldgen fillers and content spawn write `tracked_id = 0`.
- [ ] **EVERY molecule-copy/creation path carries BOTH new columns**
      (`tracked_id`, `e_int`) — in particular `molecules.copy_from`
      (tunnel commit copies "the whole molecule" into a tail slot that may
      hold a STALE id / stale energy from a previous occupant → ghost table
      entry / garbage energy). Audit: copy_from, transfer pack/unpack,
      spawn kernels, reaction product placement (zero-init both).
      NOT in this audit: the transient `leave` flag — its contract stays the
      strong one (blanket full-limit zeroing in prep stage 1, unconditional;
      owner decision 2026-07-09: a distributed writer-owns discipline for a
      per-prep transient field is a weak contract bought for microseconds —
      rejected). Writer-owns-init applies to PERSISTENT columns only.
- [ ] Tunnel twin-exclusion switched from the registry handle loop to
      `tracked_id != 0`; the registry loop is deleted with the rest.
- [ ] Snapshot/render type packing masks to `.index()` (bit A must not leak
      into visuals).
- [ ] `debugZeroAccelKernel` / self-variance harness reviewed (manual zeroing
      now mirrors production's start-of-iteration zero).
- [ ] Save version constants bumped in ONE place; loader rejects with a clear
      message.
- [ ] `mech.json` schema versioned alongside.
