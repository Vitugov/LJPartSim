# Collision pipeline v2 — chemistry by Verlet contacts, decision before the loop, commit in the tail

**Status: IN EXECUTION** (2026-07-09; the plan was read through by the owner, 4 amendments
by the executor were incorporated; step 1 = e2c103d, step 2 swap = 42f3164, step 2 removals —
the next commit; v1 with a separate EncounterPass scan has been replaced entirely). It restructures the reaction pipeline;
it PRECEDES energy buffers E1+ (exchange = the else branch of the collision handler,
deposit = a replacement of R7 in the tail executor — `docs/energy_buffers_design.md`,
§5 will be rewritten after this plan lands). It FOLLOWS the package
of tracked molecules (`docs/tracked_molecules_design.md`, in execution) — it uses
bit A, the tracked table, RegistryRefresh and the tunnel-at-head.

## 1. Goals

1. **Chemistry by actual contacts, not by COM distance.** Collision candidates
   are derived from the LJ Verlet lists: "reacts" = "the sites
   feel each other". This is the upgrade path recorded in the F13 plan
   (site-proximity, orientation-dependent chemistry) — now free:
   the contact infrastructure is already built and paid for by the force pass.
2. **A one-collision model**: a molecule has at most one partner per update
   (the minimal site-site distance, mutual match). A collision
   always exchanges heat (E2, later) and sometimes reacts (if the pair is
   rule-compatible and has passed the gates). DSMC style.
3. **Decision after the verlet build, physics and commit in the tail.** The DECISION
   (pairing, rule matrix, rel-KE gate, draws) — on the fresh canonical
   state right after the Verlet build, before the first iteration. The PHYSICS
   of the event (pool, kicks, spin, placement, capacity) — after the loop, from the
   actual post-loop state; the set mutation is absorbed by the trailing prep.
4. **Cutting out prep #1b** and all the private spatial infrastructure
   of reactions (the staged snapshot of the reaction window, the 3×3 ring scan).

Non-goals: energy physics (E1+); phase restructuring (a separate package — this
plan simplifies its goal).

## 2. Why deferred execution is now MANDATORY (economics)

Since the decision is made from Verlet lists, it lives AFTER the verlet build.
Immediate execution of reactions at this point would require:

- re-building the molecules (prep: ~0.3–0.4 ms by fresh measurements), AND
- re-building the Verlet list (~1 ms on a loaded scene),

a total of +1.3–1.4 ms per update — economically forbidden. With deferred
execution both rebuilds ride on already existing phases: the mutation is absorbed by the
trailing prep, the new Verlet is built by the next update as usual. What in
v1 was an architectural preference is in v2 a forced consequence of the choice of the
contact source.

The package's bet against today's sandwich: minus prep #1b (~0.3–0.4 ms),
minus the entire reaction spatial (staging + ring scan, not measured — removed
entirely), plus the cost of the Verlet reduction (§4; estimated at about a tenth of one
force pass — distances without force math, ×1 instead of ×10).

## 3. The pipeline (per layer, reactions active)

```
[tunnel weigh+commit]                // tracked package, head, before prep
molecules prep #1 (+removals hook)    // * -> Settled
RegistryRefresh                       // the table is fresh, bit A materialized
[thermostat] -> lj prep -> [fields prep]   // Stage window, unchanged
(snapshot)
verlet build                          // as today, once per update
CollisionPass:                        // NEW; gate: the catalog is non-empty (later: OR energy)
  Verlet reduction: site -> molecule, argmin of the site-site distance
  mutual match -> collision pairs
  decision: rule matrix + bit A + rel-KE gate + draw
  passed -> EVENT LIST                // (later, E2: else -> energy exchange)
narrow loop x10                       // Settled -> Drifted
TailExecutor:                         // today's executor, moved
  event physics from the CURRENT (post-loop) state:
  P1 spin, R7 kicks (before E1), P2 placement, P3 capacity-cancel
  consume reactants (dead marks), append products (intro-λ)
trailing prep                         // Mutated -> Settled (absorbs everything)
RegistryRefresh -> CollectDying       // tracked package, unchanged
```

Removed: `molecules prep #1b`, the sandwich `ReactionPhase`, the reaction
staged snapshot and the ring scan. The gate hack "(reactions OR energy) start the
reaction phase" dies: CollisionPass is gated in its own place,
TailExecutor — by a non-empty event list.

Two-layer: CollisionPass per layer, after the verlet build of its layer (in the
interleaved path — after the corresponding build, before the loop); the event lists are
per-layer.

## 4. Pairing: the "notes" scheme — two passes across a barrier

The principle (agreed 2026-07-09): **windows are needed only for DETECTING
neighbourhood; after that, direct references work**. Nobody computes someone else's choice
from their own (edge, truncated) picture of the world — each computes only their own
choice, for which their windows give complete data, and READS someone else's choice
as already made, by reference. There are precedents in the system of directly reading another domain:
the snapshot gather (the COM velocity of a neighbour's source via a pointer table),
the reaction executor (`source->molecules`).

**Pass 1 — "everyone writes a note"** (a kernel; each domain only for
ITS OWN molecules, which have complete neighbour lists by the construction of the windows):
from the Verlet lists of the molecule's sites find the nearest foreign site (the distance is
recomputed — it is not in the list; single-molecule pairs are already
excluded from the lists; tie-break by stable identity), fold into the partner's
molecule via mol refs + `chunks_loading_info` → write into one's own workspace a
"note": `{partner's domain, partner's slot, distance}`. The partner
may lie up to **3 chunks deep into the neighbour** (a site of one's own molecule ≤ 1 chunk beyond
the region + reach of 1 chunk + the partner molecule's radius of 1 chunk) — the reference
addresses it exactly, wherever it is.

The organization of pass 1 (agreed 2026-07-09, from the mechanics of the fused kernel):
sites are processed by the **owner of the region** (only it has the full Verlet list
of the site — the window of the molecule's owner is truncated for sites that stick out into a foreign
region), the molecule collects contributions from **up to 4 domains** + possible
warp cuts. For a SUM of forces an int atomic (D2) solves this; for a MINIMUM it is simpler —
the minimum is commutative AND idempotent, the order and number of writers are irrelevant
bit-for-bit:

- **one packed 32-bit atomicMin per molecule** (owner, 2026-07-09):
  `(dist²_q16 << 16) | ref16`, where dist²_q16 is the floor-quantized SQUARE of the
  distance. The scale of the type — with a margin for drift (owner, 2026-07-09):
  `PAIR_DIST_SQ_MAX = (CHUNK + GUARD)² ≈ 189.8 Ų` (constexpr, derived) —
  so that a future consumer measuring DIVERGING pairs after drift does not
  overflow the type; the quantum ≈ 0.0029 Ų — physically indistinguishable; no sqrt needed,
  the scan computes the square anyway; floor is monotonic → min over the packed = min
  over the distance; the quantization is SATURATING (beyond the maximum → 0xFFFF = "the
  farthest", the order stays intact). ref16 = 4 bits of direction + 12 bits of the
  molecule index (**static_assert `PER_DOMAIN_LIMIT ≤ 4095`**, currently 1792).
  Tie-break = the reference, built into the low bits. The sentinel 0xFFFFFFFF does not alias
  with real values by construction: the direction nibble ≤ 8 → a real
  ref16 < 0xFFFF → a real record never equals the sentinel. The note
  is ready right at the end of pass 1 — no counters, no fields, no reduction.
  Details: (а) the direction in the reference — in the coordinate system of the molecule's OWNER
  (the reader of the note): the writer re-bases
  `dir(M→N) = offset(a→N) − offset(a→M)`; the geometry guarantees the result
  is in 3×3 (N within reach of M's site ⇒ D_N in 3×3 of D_M);
  (б) an empty note = the sentinel `0xFFFFFFFF` (initialization before the pass;
  under min semantics any record wins, zero is not reserved);
- **an in-warp segmented minimum** over the molecule's adjacent sites (D1b) before the
  atomic — a pressure optimization, not a correctness condition (the mechanics of the
  fused aggregation); a per-block shared filter — the second tier, by measurement;
- the inter-domain write into the owner molecule's field — the same sanctioned
  seam category as the force atomics (add to the exceptions list);
- an alternative without RMW (documented, not v1): 4 fields/molecule +
  an atomic index counter + a final choice from the fields. The "read-compare-write"
  variant WITHOUT an atomic is incorrect (lost update between
  blocks).

In total pairing = **two kernels** (+memset): (K0) init of sentinels; (K1)
the fused form: scan of the Verlet lists of one's own region sites → in-warp min →
atomicMin note; barrier; (K2) reading the notes + gates + the event list.

### 4a. Kernel specification (for the executor — agreed down to the details)

**Data.** `notes: uint32[PER_DOMAIN_LIMIT]` — one note per molecule,
in DomainWorkspace (scratch, lives one update; a candidate location — the sections
freed by the death of the reaction staging). The note format — §4
(`(dist²_q16 << 16) | ref16`, sentinel 0xFFFFFFFF).

**K0 — init**: `cudaMemsetAsync(notes, 0xFF)` over all domains BEFORE K1.
It must be a separate launch: FOREIGN domains write into a molecule's note —
the initialization must complete globally before the first write (kernel
boundaries on the stream provide this).

**K1 — notes** (a block per domain; **take `LJInteractionOperation` as the basis**
— the owner's advice: copy its skeleton whole — the window staging, the
decoder of packed lists, the in-warp aggregation over a molecule's adjacent sites —
and replace the force math with minimum-distance tracking, and the acceleration write
with an atomicMin note):
1. Iteration: the sites of ITS OWN REGION = the site chunks of the domain (the inner 6×6
   of the window grid), by a stride loop over chunk ranges. The sites of the halo ring are NOT
   processed (their owner will process them).
2. For a site: decode the packed Verlet list (6/word, 10-bit deltas),
   for each partner — dist² from the window positions (single-molecule
   pairs are already excluded from the lists at build time), track the minimum
   (dist², the slot of the partner site).
3. The partner site → its molecule: the mol ref of the window data; molecule → the owner's
   address: `chunks_loading_info` (the win_src pattern) → (offset_a→N, slot N).
   The site's own molecule M → (offset_a→M, slot M) the same way.
4. Re-basing the direction: `dir(M→N) = offset(a→N) − offset(a→M)`
   (the result is guaranteed to be in 3×3, encoded in 4 bits; M and N in the same
   domain → DIR_SELF). Pack the note.
5. An in-warp segmented min over the adjacent sites of one molecule (D1b —
   the molecule's sites in the window are adjacent; the mechanics of the fused aggregation, min instead of
   sum) → one `atomicMin(&notes_of_owner_of_M[slot M], note)` per
   warp fragment. The inter-domain write — via the table of neighbour pointers
   (a sanctioned seam exception, order-insensitive).

**Barrier** = a launch boundary on the stream.

**K2 — decision** (a block per domain, stride over ITS OWN molecules):
1. Read one's own note. Sentinel → no partner → (fission check,
   see below) → exit.
2. Dereference: D_N = the neighbour by dir from the note; read the note of molecule
   N from the workspace of domain D_N (an inter-domain READ — the snapshot precedent).
3. **Reciprocity check**: `slot in ref(N) == my slot` AND
   `dir in ref(N) == invert(my dir)` (inversion of the 3×3 offset;
   invert(DIR_SELF)=DIR_SELF). Not reciprocal → the molecule waits an update.
4. Reciprocal → gates by the CURRENT authoritative data (mine — locally, the partner's
   — by reference): **distance** — `min(dist² from MY note, dist² from
   the PARTNER's note)` ≤ the rule threshold, quantized by the same floor scheme
   at catalog load (an integer comparison — bit-consistent on both sides
   automatically). The min of the two notes is MANDATORY (executor's amendment,
   2026-07-09): for a pair whose nearest sites lie in DIFFERENT scan
   regions, the distance is measured by two different region owners — each
   by the `lj_pos_t` of ITS window, and the int16 quantization is window-local and
   the domain shift of 75 Å is not a multiple of the quantum step → the same physical pair
   is rounded differently in the two windows (up to several quanta of dist_q).
   A rule threshold between the two values → the sides would diverge in the verdict
   (consumption without placement = a silent mass drift). The pair min = both sides
   take the minimum of THE SAME two numbers — bit-identical by construction,
   and it is the true minimum of the pair (the union of both scans). A secondary
   motive: the symmetry of the pair sets of the two scans ("s sees t ⇔ t sees s")
   is declared nowhere (cap 132, the asymmetric range of the 10-bit
   deltas −512..+511) — the min removes the dependence of the chemistry on this class of
   invariants entirely. The cost is zero: the partner's note is already loaded for
   reciprocity. The other inputs of the verdict are frame-insensitive: rel-KE — from
   velocities (they do not shift between frames; the expression is symmetric — squares
   of differences, a commutative μ), the draw — from owner-local position bits.
   A divergence of the argmin WINNERS due to the same low bits is harmless — reciprocity
   will not converge, there is no pair, the molecule waits an update (a normal outcome);
   the rule matrix by MolType.index(), bit A of both (`reaction_blocked()`),
   rel-KE ≥ max(Ea, −ΔE), the constexpr λ filter, the symmetric draw pair_draw
   by stable identities (the bits of canonical positions — as today).
5. Passed → the verdict into `verdict[my slot]` (a slot array, §5 — NOT a compact
   list). Both owners each write to the slot of THEIR molecule
   (byte-consistent verdicts from identical notes); the tail
   executor executes its own half (§5a), the placer — by the §5 canon.
   The contact radius of fission-impact is the global constexpr
   `REACTION_CONTACT_RADIUS` (decision R5), quantized at compile time.
6. Fusion-first: a molecule with a fusion event that has occurred does not check
   fission (§5a).

**Fission — DECIDED (owner, 2026-07-09)**:
- impact channel: rel-KE **with the collision partner from the note** (if
  the distance from the note ≤ the contact radius) ≥ E_diss. A semantic
  shift: the impactor = only the collision partner, not "any neighbour"
  (the per-collision philosophy of §7; a rare "fast second neighbour" does not lose the
  split, but delays it by an update or two — it will itself become the nearest).
  It is checked in K2 also for NON-RECIPROCAL notes — the impact physically took place, even
  if the partner "chose another"; reciprocity is needed only for events that occupy
  each other (fusion/exchange);
- stochastic channel: as today (a hash draw by identity), no partner
  needed — unconditional in K2;
- fusion-first: as today (§5a).

A deferred question (NOT of this package, for the E4 epoch): with energy buffers the
decay hook will become ONE — self-decay from internal energy; but the buffers are an
option, and the behaviour of the chemistry WITHOUT them requires unification (what the decay
looks like at a buffer share of 0). Think about it when designing E4; for now — the nearest
partner as the initiator, as written above.

**Barrier** — a kernel boundary on the stream: by the start of pass 2 all the notes
of all domains are written.

**Pass 2 — "everyone reads the chosen one's note"** (a kernel; again only one's
own molecules): follow the address from one's own note into the workspace of the
partner's owner domain, read ITS note. It points back →
reciprocity → the pair has formed → chemical gates (rule matrix, bit A,
rel-KE, draw by the bits of canonical positions) → an event into the list (later,
E2: else → exchange). It points at another → no pair, the molecule waits for the
next update.

Properties:
- **Symmetry without communication**: the owners of both molecules read THE SAME
  two notes → a byte-identical verdict; each executes its own
  half ("I consume my own, the COM domain places the products").
- **Each choice is computed exactly once** — by its owner (fewer
  redundant computations than in the current propose, which computes the whole window).
- **Determinism for free**: a note is written by one master (no races), the read
  strictly after the write (barrier), the verdict is a pure function of two notes.
- **No distance constraints on visibility** (the early formulas of the form
  `2·R ≤ halo` were artifacts of the wrong model "compute someone else's choice from
  one's own window"; in the notes scheme the question does not arise).
- **FORBIDDEN**: making `BuildVerletList` heavier (perf goal No. 1 — no
  side outputs) and the fused LJ kernel (register ceiling 40/0). The reduction is
  strictly our own light kernels.
- Filters: valid + non-frozen. Bit A and the rule matrix — at the decision stage,
  not in the reduction (a molecule blocked for reactions still collides
  and will exchange heat when E2 arrives).
- Output: a packed reference to the partner + the distance, a per-molecule
  workspace scratch (lives one update).

## 5. The decision and the event list

For each matched pair: rule matrix → bit A → rel-KE gate
(`½μ|v_rel|² ≥ max(Ea, −ΔE)`; the velocities at this point are post-thermostat,
Stage has already passed — declared) → draw (bits of CANONICAL positions +
the update number — the identity discipline as today). Passed → an event record.

- **Storage — a SLOT ARRAY of verdicts, NOT a compact list** (executor's
  amendment, 2026-07-09: a compact list with an atomic counter =
  arrival-order compaction, forbidden by the D1 class): `verdict[slot]` —
  a packed u32 `(kind << 24) | (rule_id << 16) | ref16(partner)`
  (implementation: `collision_format.cuh`; ref16 = the same mol_ref format as
  in the note; fission → ref16 = 0xFFFF; NONE = 0xFFFFFFFF); fusion-first
  guarantees ≤1 event per molecule. The tail executor scans the slots
  SERIALLY in ascending order (like today's `proposal[]`). Determinism and
  symmetry by construction; the capacity/drop/asymmetric overflow of the list
  disappear as a class. Notes+verdicts = 2×u32×PER_DOMAIN_LIMIT = 14 KB/
  domain; they CANNOT go into the union of the dying staging (they live simultaneously with the
  Verlet list) — permanent LJWorkspace fields outside the union. Draws are not
  stored — a verdict exists only for decisions that TOOK PLACE; the entire physics
  of the event — from the tail state.
- **The product placer — a canon**: the owner of the molecule with the SMALLER stable
  identity (the positional hashes of pair_draw are frame-independent, both
  owners compute them identically; a hash collision → lexicographically by the
  position bits). A product is written into the tail of the placer, even if its COM is
  beyond its boundary (the trailing transfer will carry it over, §6). There is NO third COM domain
  in the scheme. Consequence: the placer always owns one of the reactants →
  a 1-product fusion ALWAYS reuses a slot (zero appends).
- **A pair within one domain**: verdicts lie on both slots; the serial
  scan handles the pair once, at the SMALLER slot (partner is mine ∧ its slot
  < mine → skip — today's `j <= w` device).
- **Validity invariant** (a new row of part B for phase_contracts):
  slot-addressed, built on Settled, consumed in the tail BEFORE the trailing prep.
  It holds by construction: inside the loop there are no sorts and no deletions
  (removals live in the preps; the tunnel — at the head BEFORE the decision; inbox commands
  are drained between updates).

## 5a. Reservation: "one molecule — one reaction per update" (the guarantee is preserved)

The owner's requirement: the structural guarantee of the current scheme must survive
the restructuring. How it is arranged today (all devices without atomics, F13-R9) and
where it moves:

| Device | Today | In v2 |
|---|---|---|
| One proposal slot per molecule | `proposal[w]` in propose | the argmin of the reduction — unchanged |
| Reciprocity + handled once (from the side of the smaller slot) | checked in the EXECUTOR (Pass 1) | checked at the DECISION (CollisionPass) → the event list is conflict-free BY CONSTRUCTION; the executor does not re-check reciprocity |
| Fusion-first (a merged one will not split) | suppression of the fission rule at commit | applied at the decision when writing the list |
| Dead marks (a consumed one does not participate further; a reused slot is alive) | Pass 1/2 of the executor; deletion — by inline compaction of the executor itself | unchanged in essence: marks in E2′, compaction in E3 (a separate serial launch, §6); the prep receives a compact set, as always. (The early wording "consumed by the trailing prep" was INACCURATE — the source of the reading that led to the E1 workaround) |
| A serial thread-0 pass, P3 reservation before mutations | the executor | unchanged, in the tail |
| Inter-domain agreement | a symmetric redundant decision over the staged window | the same, by the Verlet reduction (canonical windows D1b) |

The guarantee is thereby STRENGTHENED: the set of events is frozen before the loop, within
an update nobody adds events. The per-slot array `proposal[]`
(for each window slot) dies together with the staging — it is replaced by
the slot array of verdicts `verdict[molecule slot]` (§5).

An accepted micro-difference: today a capacity-cancelled (P3) fusion pair
retains its fission chance (the cancellation happens before the rule suppression); in v2
fusion-first is applied at the decision — a pair cancelled in the tail loses the
fission too. It shows up only when a domain saturates, where the
drop signals are already firing.

## 6. The tail executor

**Structure (refined after execution, 2026-07-09): two serial
kernels across a barrier.**
- **E2′ — events**: dead marks + writes only into the slots of ITS OWN events
  (the placer's reuse), WITHOUT compaction. The partner immobility invariant:
  only the placer reads inter-domain, and only the partner of its own event;
  consumption = a mark (the body is not touched); overwrites — only by its own
  domain on the slots of its own events; a molecule ≤ 1 event (mutual +
  fusion-first) → the partner's data is immobile throughout E2′ → live inter-domain
  reads are safe, snapshots are not needed.
- **Barrier** (kernel boundary) → **E3 — compaction**: a serial
  swap-with-last by dead marks, a separate launch; zero inter-domain reads —
  there is no race by construction. Nobody holds slot references across E3
  (verdicts are consumed in E2′; the tunnel is at the head; obj-removals are filled
  in after the trailing prep; the tracked table is re-stamped by the trailing prep before its
  next reader). The prep receives an already-compact set — the contract
  does not change.
- `dead[]` — a permanent workspace field (1792 B/domain, next to
  notes/verdict); no time-sharing of other people's scratches.
- **Considered and REJECTED — "dropping the dead by a trailing-prep hook"**
  (do not move the compaction into the prep!): a consumed reactant that drifted beyond the
  boundary during the loop (up to GUARD/2 at the seam — a regular case) is recognized by
  PrepareTransfer as leaving BEFORE the hook sets the flag (the reassign
  of the first stage erases early flags) → a live duplicate at the neighbour =
  mass multiplication. Mech removals have no hole (the tunnel is at the head, the victims are
  in-bounds). The cure would require a flag channel surviving reassign, +
  a gated read of the collision scratch in the plain transport — a seam worse than
  the one being burned out. Return to it only if a future feature needs mid-update
  removals with drift.

Event physics — from the post-loop state:

- the pool/kicks/spin/placement from the CURRENT velocities and poses (physically: the gate
  measured the approach energy at contact — classic collision theory;
  the collisional dynamics played out over the loop; the merge sums up);
- products are appended to the tail of the domain (a proven T2 pattern), possibly
  beyond the domain boundary (the parents drifted) — the trailing transfer carries them;
  overlaps at placement are softened by intro-λ (the mechanism exists);
- **merge-at-distance accepted** (owner's decision): a rebounded pair is
  committed anyway, the product at the pair's COM; the separation is bounded by GUARD, intro-λ
  damps the overlap. There is no tail re-check of the distance;
- capacity-cancel (P3) per domain at execution (the set counters do not
  change during the loop);
- **the known P3 limit across the seam carries over, but NARROWS** (confirmed
  2026-07-09): with the placer canon (§5) a capacity drop is possible only
  for the SECOND product of a two-product fusion with a saturated placer
  (the first always goes into the reactant's reused slot). The consumer side does not learn of
  the placer's failure (an inter-domain two-phase commit does not pay off
  — the same owner-accepted justification as today: the loss only occurs at
  saturation, where the drop signals are already firing). Fission is fully local —
  whole-event cancel works as today;
- **the tail structure — TWO kernels across a stream barrier** (owner's verdict
  2026-07-09 on the "phantom race" incident): E2 = a serial event
  pass (marks + writes ONLY into the slots of its own events; the partner is
  read LIVE across the seam — immobile by proof: consumption = a
  mark, overwrite = only the reuse of its own reactant by its own event, a molecule
  ≤ 1 event) → barrier → E3 = a serial swap-with-last compaction (the only
  mutation that moves other people's readable slots — zero inter-domain reads in it).
  The partner snapshot scratch and the time-sharing of the Verlet slot are NOT NEEDED; dead[] is
  a permanent LJWorkspace field (1792 B/domain).
  **BURIED (a record): the variant "no compaction in the tail, dead marks
  are consumed by the trailing prep"** — a consumed reactant that drifted beyond the boundary
  during the loop (≤ GUARD/2) goes by transfer to the neighbour as a live duplicate BEFORE
  the post-transfer removal hook (`leave_flags` is reassigned by the first
  stage of PrepareTransfer; the mech precedent is safe only at the canonical
  positions of the head). Return to the variant ONLY if there is a future need for
  mid-update removals of drifting molecules — then design a
  flag channel surviving reassign, or transfer suppression of the dead.

## 7. Semantic shifts (deliberate, confirmed at the gate)

1. **Per-collision probabilities**: a rule's `probability` applies per
   collision (the nearest-any partner), not per "eligible pair per update".
   In mixtures the reaction rate ∝ the local share of reactive neighbours — honest
   first-order kinetics; the catalog constants will probably require
   recalibration.
2. **Catalog radii change semantics**: from COM distances to site distances
   (the contact scale — the numbers will become smaller). A new validator rule:
   `reactionRadius ≤ LJ cut` — reactions beyond LJ contact are inexpressible
   (a narrowing of capabilities; physically correct: chemistry = contact).
   The recalibration of radii goes in the same wave as that of probabilities.
3. **A new capability**: orientation-dependent chemistry — the sides of molecules
   turned toward each other react (contact of sites, not of centres).
4. Products are visible on the snapshot an update later and are integrated for the first time on the
   next update (intro-λ makes it immaterial).
5. The gate sees post-thermostat velocities (the decision is after Stage).

The goldens of the reaction scenarios are regenerated with an explanatory commit
(a deliberately changed behaviour = a legal regeneration). An empty catalog ⇒
zero new launches ⇒ the plain pipeline is bit-for-bit — the determinism smoke is not
affected.

## 8. Junction with the tracked package

- It goes strictly AFTER it (bit A and RegistryRefresh are inputs). The epoch logic does not
  change: losses from tail reactions are caught by the refresh after the trailing prep —
  the same per-prep stamps.
- Bit A is materialized after prep #1 and has survived to CollisionPass untouched
  (Stage and verlet build do not write it) — declared.
- A twin in an event that took place legitimately survives the loop (participates in
  AccelExchange), is consumed in the tail → a stale entry → DYING in the same
  update. Parity has already limited its reaction availability at the decision.
- Products are born with zero accumulators → they do not get into the tunnel of the next head
  — self-consistent.
- **A new format coupling (declare it in the map)**: the packed format
  of Verlet partners (10-bit deltas, 6 per word) gets a second
  consumer — the reduction. The evolution of the packing now affects the chemistry.

## 9. Commit plan

| # | Step | Gate |
|---|-----|------|
| 1 | Verlet reduction + mutual match + decision + event list — as a NEW pass next to the old propose, the list is not consumed yet | plain bit-for-bit; ncu of the reduction cost on dense benzene (the package baseline) |
| 2 | TailExecutor consumes the list; REMOVAL of prep #1b, the sandwich ReactionPhase, the reaction staging and the ring scan (the swap — one commit, the removals — a separate one) | the reactions/reactval/combust scenarios adapted + the §7 shifts confirmed + catalog recalibration; determinism (empty catalog) bit-for-bit; `mech 5` green |
| 3 | Counters: events committed/dropped; markers into the smoke scan | the tripwire is green |
| 4 | Final ncu: one prep fewer, the reduction within the §2 estimate | within it, or stop-and-discuss |

The measurement of the OLD propose (step 0 in v1) is taken off the agenda: the old scan is removed
entirely, there is nothing to measure; the package baseline becomes the cost of the reduction
(step 1). Idea B (the one-chunk scan) from v1 died together with the scan — the grid
artifact no longer exists.

**Step 4 EXECUTED (2026-07-09, ncu, dense benzene ~1M sites, 4 runs,
spread <3%; a loaded layer):** K0 init 16.5 µs, K1 notes ~196 µs,
K2 decision ~18 µs, E2 tail events ~58 µs, E3 compaction ~17 µs —
**a total of ~305 µs/update per layer** against the removed prep #1b
(0.3–0.4 ms) WITHOUT counting the removed sandwich spatial (staging + ring scan) —
the package is at break-even-plus at the lower bound and strictly in the plus, honestly counted.
End-to-end on a fully reacting dense scene (combust): all the chemistry
costs ~10% of an update (1.93 vs the 1.75 ms baseline). A deviation from the
under-estimate of §2 "the reduction ~0.1 of a force pass": K1 = ~0.45 of a pass
(bandwidth-bound: the same lists/positions, light math does not save from
the reads) — recorded as an optimization reserve, it does not break the package's bet.

Build discipline as always: edit a `.cuh` → touch the instantiating `.cu`;
new files → vcxproj + filters.

## 10. What energy buffers get for free after this

- The exchange partner = the same collision partner from the reduction; heat flows along
  the force network (physically more honest than a radius; `EXCHANGE_RADIUS` is not needed).
- ~~The else-branch slot of the decision ("no reaction → exchange")~~ **AMENDMENT (owner,
  2026-07-09, the energy buffers discussion)... — PARTLY SUPERSEDED by the final of the
  energy design** (`energy_buffers_design.md` §5.1/§10): the unconditionality
  of the exchange for all mutual pairs REMAINED, but the home of execution was revised once
  more — the exchange is executed AT THE HEAD (X1 decision → X2 apply, between K1 and K2,
  as an isolated system), NOT in the tail; the protection of the gates is not by order, but by a
  buffer-inclusive gate. The tail executes only reactions (E2′→E3).
  The text below is historical: the exchange is
  UNCONDITIONAL for every mutual pair, INCLUDING reacting ones (every
  collision exchanges heat, some in addition react). For a
  reacting pair the exchange is mathematically neutral: fusion sweeps into the pool the
  SUM (buffers + rel-KE), the exchange merely pours between accounts before the
  accounts merge — the pool/momentum/product are the same. The verdict encodes only chemistry.
  The worry "absorption on approach would choke the Ea gate" is closed NOT by order
  (intra-update order does not protect — a collision lives several
  updates, the exchanges of past updates have already shaved the approach), but by a
  BUFFER-INCLUSIVE gate: `rel_ke + E_i + E_j ≥ max(Ea, −ΔE)` —
  the sum that the exchange conserves is examined, the gate is invariant to the exchange
  by construction (E_int ≡ 0 ⇒ today's gate). The exchange execution — AT THE HEAD,
  BEFORE the reaction decision, as an ISOLATED system (owner, 2026-07-09):
  the exchange does not change the layout (only values: velocity/e_int) — the deferral
  that protects the mutation of the SET is not needed by it. Structure: X1 (reciprocity → δ,
  read-only) → X2 (apply to own molecules) → K2 (the reaction decision, sees the
  POST-exchange world) → loop → tail (reactions only, the E1 deposit is there).
  The exchange and chemistry systems are isolated — an owner requirement: what they
  share is only the K1 notes substrate; buffers off ⇒ X1/X2 do not launch, the catalog
  is empty ⇒ K2 does not launch. Reciprocity is checked by each system
  independently (the price of isolation, ~µs). Details:
  `docs/energy_buffers_design.md`, banner §5.
- The tail executor as the home of the deposit (E1 replaces the R7 kicks there).
