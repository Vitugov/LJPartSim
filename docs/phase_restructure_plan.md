# Phase restructuring — spec (package 4A: core; package 4B: add-on)

**Status: package 4A COMPLETED IN FULL (2026-07-14, steps 0–9, all gates
green; final commit c648926; constitution → v2.4 — the ring is executable,
the §4 banner removed). Package 4B — NOT STARTED, a separate pass (§4: three
parked questions to the owner). The executor's worklog —
`phase_restructure_4a_worklog.md` (two exemplary stop-and-reviews: steps 3
and 8).** History: v1 (2026-07-10) — the original spec; v2 (2026-07-14) —
a three-level structure, phase names, the PairList vocabulary; v3 (same session) —
the final model: a ring of six transitions with the **Prepared** state, the
`begin_update`/`complete_update` bracket, the pause invariant, separation of lifetimes
(wiring / lookup channels / activity), the moves of the thermostat, λ-tick
and tunnel, the split of scope into **4A (core)** and **4B (add-on)**; v3.1 —
answers to the executor's questions, round 1 (step 0: baseline goldens;
the WSM latch of the mech leg of Settle; the executor's worklog —
`phase_restructure_4a_worklog.md`).

Basis — the constitution `docs/phase_contracts.md` (v2.3): the package turns
it from a document into a code structure. Mandatory reading for the executor:
the constitution + `docs/spatial_system_reference.md`.

**Main principle: zero unplanned behavioral changes.**
Every step is bit-exact, except for the DECLARED shifts (summary — §5).
Regenerations of the core goldens — steps 3 (λ shifts §5.2, refined by
the executor's stop-and-review) and 4 (tunnel §5.3); d0_star — never.

Context of the benefit: over three condensation packages the orchestration debt was
partly paid off, but what remains is: TWO hand-written completion paths (features are wired in
2–3×), per-update reassembly of ticks and references (prepare_tick chains,
6 literal assemblies of KernelDataSet, nullptr encoding of enablement),
growing signatures, phase order as the order of lines in 400-line functions,
bypassable by `encode_accel`, and not a single machine proof
of commutativity. 4A closes everything except the last two (they are in 4B).

---

## 1. Goals of the core (4A)

1. **The transition ring** (§2.2): a single N-layer driver — a walk over the six
   transitions of the part A state machine; the death of the pair
   `run_completion`/`run_completion_interleaved` and of the layer-major prep.
   A feature is wired in ONCE.
2. **A three-level structure "transition → groups → phases"** (§2.1):
   constitution §0.1 distinguishes TWO kinds of edges — the structure gives each its own
   level; the bodies of transitions are DATA, not code.
3. **Separation of lifetimes** (§2.5): stable references — into WSM once
   at init (the layers INSIDE WSM); device-readable handles and parameters —
   lookup channels; there are exactly two per-update arguments:
   `begin_update(domains_count)` / `complete_update(activity)`. The `prepare_tick`
   chains, nullable signature tails and 6 `KernelDataSet` assemblies
   die.
4. **The pause invariant** (§2.5): "begin_update creates no new physics";
   pause/refresh/PauseLive = begin_update, without masks and special modes;
   the snapshot is on the Prepared state (the Prepare/Stage boundary = the API cut).
5. **Phase moves** (§2.7): thermostat + fields prep → Stage; λ-tick →
   tail; tunnel → tail (the Head transition dies).
6. **The vocabulary wave** (steps 1a/1b): `lj::ForcesPhase`; the PairList
   family (§2.3); canonical phase names (§2.2).

Non-goals of 4A (go to 4B, §4): `AccelAccum`, the permute gate, promotion of
cap markers. Non-goals of the package in general: typestate tokens (§8; the option is recorded),
kernel optimizations, new physics, Phase F determinization of gated features.

## 2. Target structure

### 2.1 Three levels

```
UpdateDriver                  — the ring of transitions of the part A state machine
  Transition[6]               — a NEW construct (the only one in the package):
                                a state transition, {Requires, Guarantees, body}
    groups (ordered)          — slots between barriers; order = data,
                                at group boundaries — declared edges
      {phase, gate, cardinality}[] — a permutable set of references to
                                EXISTING subsystem phases; their internal
                                pipelines/operations are NOT touched
```

The vocabulary (fixed in constitution §0a): **Transition** — a state machine
transition; **group** — a permutable set of gated phases between two
barriers (a data structure, not a named entity; a multi-member group is allowed
a name); **phase** / **pipeline** — today's code values (a subsystem
unit / a sequential chain of operations); **PairList** — a family of
"who interacts with whom" structures (§2.3).

### 2.2 The transition ring

| Transition | States | Body (groups in order; edges — at group boundaries) |
|---|---|---|
| `Settle` | Raw\|Settled → Settled | MoleculesPreparationPhase +obj-removals hook (per-layer) → MechRefreshPhase (once, mech) |
| `Prepare` | Settled → **Prepared** | LJPreparationPhase (per-layer) |
| `Stage` | Prepared → Staged | SystemsPreparationPhase {thermostat (tools), fields prep (fields) — permutable} → BasePairListBuildPhase → SystemsPairListBuildPhase (K0→K1; catalog ∨ energy) → EnergyExchangePhase (X1→X2; energy) → ReactionsDecisionPhase (K2; catalog) |
| `Loop` | Staged → Drifted | ×NARROW: Accumulate {lj forces, force-hand (tools), fields apply (fields)} → Couple {AccelExchange (mech)} → Consume {integrate} |
| `Tail` | Drifted → Mutated | ReactionsExecutionPhase (E2′ → barrier → E3) → LambdaTickPhase (molecules) → MechTunnelPhase (weigh f/b + commit; once, mech) |
| `TrailingSettle` | Mutated → Settled | TailMoleculesPreparationPhase +tunnel-removals hook (per-layer) → MechRefreshPhase (once) → MechCollectPhase (once, mech) |

**Prepared** — a new state of part A: "Settled + SITE VIEWS
built (today — LJ windows by lj prep; charge windows move here
by the charge-render trigger — the recorded option §8.2); NO writer of
authoritative state of this update has run yet". Legal only
here: the production snapshot (gather); the begin/complete cut
also passes here (§2.5). The definition is legitimate for part A: Settled already
refers to the built state of derived data (chunk grid+IW).

Notes:

- **The Head transition is dead** (v2 had it): the tunnel executes in the tail
  (§2.7c). Raw at the input of Settle is created only by inter-update events
  (inbox spawns, worldgen/load/page-in); tunnel arrivals are settled by
  the TrailingSettle of the same update — the update boundary is always Settled, with no
  pending state.
- **Phase names are orchestration entries.** MoleculesPreparationPhase and
  TailMoleculesPreparationPhase are two instances of ONE code unit
  (`molecules::PreparationPhase`); the removal hooks are the same seam, two points
  of instantiation (the obj-removals from MechCollect are consumed by the Settle
  of the NEXT update; the tunnel-removals — by the TrailingSettle of the CURRENT one).
  The code units of subsystems keep their historical names (except for the vocabulary
  wave 1b), renamed opportunistically.
- **MechRefreshPhase** (once): legal only after the preps of ALL layers —
  the group boundary in a group-major driver gives this for free.
- **SystemsPreparationPhase** — the name of the multi-member group {thermostat,
  fields prep} (after the move of §2.7a lj prep left it for Prepare);
  the participants commute: the thermostat writes velocities, fields prep reads
  only positions (the edge "fields after lj prep" was verified as
  accidental back at the v2 revision of the constitution).
- The word "Systems" does double duty (subsystem preparation / the pair list
  of event systems) — the common meaning is "gateable systems on top of the core".

### 2.3 The PairList family

The owner's unification (2026-07-14): "who interacts with whom" is one
family of structures; the term Verlet leaves the project vocabulary (precedent
of the name — pair lists in GROMACS):

| Structure | Was | Granularity | Entry semantics |
|---|---|---|---|
| `BasePairList` | the Verlet list | per-SITE, up to PARTNERS_LIMIT partners | every entry = a real interacting pair (forces are computed over all) |
| `SystemsPairList` | K1 "notes" | per-MOLECULE, ONE candidate | it becomes a pair only after the CONSUMER checks reciprocity (X1, K2) |
| `ChargePairList` | charge-Verlet | per-charge-site | the Coulomb analog of base |

The PURPOSE is unified, not the structure. `lj_config::PARTNERS_LIMIT` KEEPS its
name (the owner's decision: it accurately reflects the essence and contains no
Verlet notion).

### 2.4 The N-layer driver: layers inside WSM, group-major everywhere

The layers are WSM's internal business (the owner's decision): it holds per-layer
contexts with init, the driver knows nothing of layers. Each group executes for
all layers before moving on to the next (`for transition: for group: for phase:
for layer`); cardinality is an attribute of an entry (per-layer / once). Consequences:

- a single layer = the same driver at N=1 — trivially bit-exact;
- interleaved compatibility at N=2 — bit-exact by construction
  (the intra-layer order is preserved, the mech slots are the same);
- **the prep moves from layer-major to group-major** — the last of the core
  reorderings (step 8; the others are the moves of §2.7, steps 2–4) and
  the only cross-layer one: for plain it is bit-exact (the layers are independent), for
  mech it simplifies MechRefreshPhase (the classification "after the preps of BOTH
  layers" becomes natural) — verified by the mech gates.

### 2.5 Lifetimes, the bracket and activity

**The principle (owner): every unit of kernel data falls into exactly one
of two boxes.** A third category ("reassembled every update just in case" — today's
prepare_tick chains, 6 assemblies of KernelDataSet, nullptr encoding
of enablement) does not exist.

**Box 1 — stable references.** Passed to WSM ONCE at
initialization (the layers inside — one context per layer), they never require
updates: the slot tables and aux bases of the layers, offsets, neighbors (igw allocations
of fixed capacity: a rebuild on overflow returns −1 and is NOT
applied — verified), lookup tables, the section offsets of the fields, the arrays of
the tracked table, the device buffers of ALL systems. The rule "data is always
ready": the structures of every system are allocated at start regardless of
enablement — ONLY the kernel launch is gated. "Asleep = zero launches"
remains the law (always-launch was considered and rejected — §7.1).

**Box 2a — per-update arguments. There are exactly two:**

```
begin_update(domains_count)   — Settle + Prepare; latches count for the whole update
   [driver: snapshot on Prepared]
complete_update(activity)     — Stage + Loop + Tail + TrailingSettle
                                (+ the end_update tail: gpu-log flush, iteration++)
   [driver: tools/mech readbacks]
```

- `activity` — an explicit POD by value (NOT a shared structure — §7.5).
  The fields are recomputed ONLY at event points (inbox drain,
  the rebuild hook) — dumb disjunctions of the controllers' host fields; the driver owns the
  structure and hands out a copy. It is consumed entirely inside complete —
  a torn gate of multi-kernel systems is excluded by construction.
- `tracked_epoch` and the gpu_log descriptor — WSM's INTERNAL business (already today).
- **The update counters advance ONLY in complete** (the end_update tail);
  begin stamps the CURRENT value of update_index WITHOUT advancing —
  the idempotence of the pause and the stability of the E4 parity. (The invariant was recorded after
  a bug found along the way in step 6: a begin context with update_index=0 pinned
  the parity of bit A to "front always", and no gate saw it —
  the goldens do not combine mech with reactions, the parity-agnostic scene F
  is insensitive to a CONSTANT parity. The hole is closed by the tripwire
  of E4 alternation: bit A of a live twin MUST differ on adjacent
  updates — a direct test, with no dependence on the stochastics of reactions.)
- Debug handles (`debug_flags` atomics: exchange sync_frame /
  narrow_placement, SetLJInteraction, SetThermalFission, etc.) — OUTSIDE the
  model: debug paths read them as today, they do not travel in activity/lookups.

**A census of "exists × has work"** (every system has two independent
dimensions; each uses only those that actually change for it —
there are no dead flags by construction):

| System | Presence (init → materialization of entries) | Field in activity (runtime) |
|---|---|---|
| Fields: gravity / Coulomb | world-settings (+ has_charges of the catalog) | — (present ⇒ works every update) |
| Energy / exchange | EnergySettings.enabled | — |
| Mech as a class | two-layer | tunnels > 0 (MechTunnelPhase); "registry non-empty" — NOT in activity but a WSM latch (see below) |
| Thermostat | always present (tools) | monitoring ∨ zones ∨ brush (per-layer) |
| Hand | always present | hand.active ∧ anchor ≠ −1 (per-layer) |
| Reactions | the controller is always present | catalog non-empty |
| λ-tick | core, always | latch ramp_possible |

The POD layout is fixed at compile time (one type for all worlds): in a
single-layer world the mech fields of the structure are read by no one — their entries are not
materialized (unused fields of a unified type, not gates).

**A sanctioned exception: the mech latch "registry non-empty" inside WSM**
(the executor's question, round 1). The mech leg of Settle/TrailingSettle
(MechRefresh, the removal hooks, MechCollect) must execute ALSO ON PAUSE
(a re-sort kills the slot references of the removal buffers; twins are re-bound) —
so its gate cannot live in activity, which begin does not accept.
The criterion for placing gates: **needed by the pause → WSM latch; not needed →
activity.** The latch is one bit inside WSM; the writer is the driver, at the same two
event points (the end of the drain, the rebuild hook); a precedent of the kind —
tracked_epoch/gpu_log as "WSM's internal business". The latch is the ONLY
source for ALL registry-gated entries (MechRefresh ×2, both
removal hooks, MechCollect, AccelExchange) — the "registry non-empty" field has been
REMOVED from activity: two sources of one truth = desynchronization. The semantics of the
latch are CONSERVATIVE: true ⇔ there is host-known mech content — bodies
in ANY state (including DYING and tombstone) ∨ unfinished removals;
NOT "there are ACTIVE bodies": otherwise the death of the last body (CollectDying
filled the removal buffers → the registry emptied → latch false) would orphan the
buffers. The case "the last body died → the next begin consumed its
removals" is a MANDATORY item of the mech tripwire.

**How WSM learns about presence at init: there is NO list of booleans —
presence = the stable wiring itself.** The WSM init signature accepts
per-system wiring blocks OPTIONALLY: a block is passed → the system exists →
the wiring is kept AND the entries are materialized in the transition bodies; a block is not
passed → neither wiring nor entries. Presence and wiring are one decision,
a desynchronization is impossible by construction. (A symmetry: the nullable pattern,
which was a disease at the per-update level, moves to the init level —
where optionality is honest and one-time.)

**System controllers: a new profile.** They were "tick assemblers every
update", they become resource owners + event transformers of
commands. WHAT REMAINS: ownership of device buffers (allocation in the constructors —
already so), processing of commands from the drain, validation, the readback machinery,
reaction to a rebuild. WHAT DIES: `prepare_tick`/`hand_tick` and the whole protocol
"assemble a structure → hand out a pointer → nullptr if asleep" — the controller
does not take part in the update at all. WHAT IS ADDED: (1) `wiring()` —
a one-time init accessor of the const block of the system's stable references
(the initializer takes it and passes it to WSM; a consequence — controllers
are built BEFORE WSM, or a two-phase `WSM::wire()`; the tracked table stays
inside WSM — there is no circular dependency); (2) dumb activity accessors —
pure functions of host state (`hand_active(layer) = active ∧ anchor≠−1`,
`has_catalog()`, `registry_non_empty()`).

**The owner of activity is the driver, the only writer**: it recomputes the fields
at two event points (the end of the drain; the rebuild hook) by polling the accessors of the
controllers, and hands out a copy in complete_update. Controllers do not write
to activity (the push variant was rejected: extra coupling without benefit).

The canonical lifecycle (the hand): init — the controller allocates,
wiring → WSM, the slot `ToolsLookup.hand[2]` in the lookup block; a command —
drain → `set_hand`: latching host state + ONE `domain_index(center)` +
writing the anchor payload to the channel; the driver refreshes `activity.hand[layer]`;
rebuild — re-resolving the anchor + rewriting the channel + refreshing activity;
an update — the Accumulate group's entry is gated by `activity.hand[layer]`,
the kernel reads `ToolsLookup.hand[launch layer]`; the pause — begin_update,
the hand does not exist for it.

**The pause invariant (owner): begin_update creates no new physics** —
does not write velocities/λ, does not generate events; it completes deferred mutations
(spawns, removal hooks — that is the work of Settle) and builds views;
idempotent on a settled world. Pause, refresh and PauseLive =
`begin_update` (+gather), without masks: the signature does NOT accept activity —
the pause physically cannot enable any system. Today's `refresh()`
is literally this body (mol prep + lj prep): the model has converged with the code.
The snapshot and readbacks are on the driver's side between/after the parts (hook slots
inside WSM were rejected — §7.6).

**Box 2b — the lookup pattern.** Runtime data read by kernels from
the device: the value lives in the lookup block, its channel updates it by the template of
`PhysicsConstantsChannel` (physics_constants_lookup.h) — pinned staging →
`cudaMemcpyAsync` on the sim stream from the drain point. Race analysis
(2026-07-14): the copy is stream-ordered — it lands strictly BETWEEN updates for
any number of in-flight ticks; "did not arrive before the update" and "arrived in the middle of the
update" are excluded; determinism is intact (an update's value is a pure function of the
command schedule). A subtlety: a reused staging slot on a
double set — latest-wins (documented in the channel, accepted for scalars); a MULTI-WORD
payload must event-guard the staging (precedent —
`refresh_stamps`). Also here — bulk device stores with variable
content (the stamp list, catalogs): the content is served by the controller on
ITS OWN events (command / the rebuild hook `on_rebuild_applied` — exists).

The placement rule: device-readable variable → 2b; host-deciding
(activity, the domain counter) → arguments 2a.

### 2.6 Tools: the anchor in ToolsLookup

The brush/hand parameters move to **`ToolsLookup` — a new DeviceSpan member
of `LookupTables`** (the owner's decision: lookup, not a separate device block —
`LookupTables` already reaches every kernel inside KernelDataSet, zero
new wiring); the writer is the tools channel by the template of §2.5-2b (event guard of
staging — the payload is multi-word).

- The entries are layer-indexed: `ToolsLookup { hand[2], brush[2] }`
  (+ a device counter of stamps); the kernel picks an entry by the launch layer —
  a standard parameter of the group-major driver.
- **The anchor payload** (owner): `{State, anchor_slot, center_local}` —
  the host makes ONE `domain_index(center)` on an event (a user command;
  the rebuild hook — the slot index goes stale on a rebuild of the set); the kernel —
  a fixed 9 blocks (the anchor + 8 neighbors via `DomainNeighbors`,
  rebasing the center ±W/H). `ToolFootprint` and the resolve of ≤9 slots die.
- A DECLARED shift (§5.4): a center in an inactive domain = a no-op WITHOUT
  a fallback search of active neighbors (owner: the situation is absurd).
- The zone stamp list is not touched (it is already a live sample of 2b); the grid of its
  kernel is capacity-sized with an early exit on the device counter. The activity of the
  thermostat (monitoring ∨ zones ∨ brush) — a bit in activity: the value is given by the
  controller's accessor, the field is written by the driver (the only writer, §2.5).

### 2.7 Phase moves

The three moves are the load-bearing part of the model: without them the Prepared cut
and the pause invariant do not exist. Each is a separate commit with its own gate (§3).

**(a) Thermostat + fields prep → Stage** (from today's prep window into
the head of the completion part). The constraints were checked: the K2 gate and the exchange
still see post-thermostat velocities (the declared edge
is preserved — the thermostat stands as the first group of Stage, before the PairList chain
and the decisions); lj prep does not read velocities; measure needs Settled. Shift §5.1: the snapshot sees
PRE-thermostat velocities (the measurement of zones/records — of the previous update).

**(b) λ-tick → tail, after E2′/E3** (writes of products). The hidden edge that
determined the position: `BuildLJTypeLambda` stages λ into the LJ windows INSIDE
lj prep (Prepare/begin) — the tick must precede staging, and it cannot go into begin
(pause). The tail position gives all readers (forces — through the
staged copy of the next update, K2, X1 — directly) the same values as
today; newborn products — the same tick counter before the first force
action. Shift §5.2: inbox spawns get their first tick one update
later. The order with the tunnel is immaterial (copy_from carries λ; the executor
fixes the chosen order with a comment). The alternative "tick in Stage"
is recorded with a trigger (§7.3). The pause quirk "the camera on pause matures λ"
dies structurally.

**(c) Tunnel → tail: between E3 compaction and trailing prep.**
The Head transition dies. The verification list:

- the accumulators for weigh are alive (boundary-persistent: zeroing is at the start of the
  loop iteration; the tail holds the final values of this update — the same
  ones the head read, before the sort re-homes them to domains);
- positions are DRIFTED → the `is_outside` guard in commit is load-bearing again
  (historical behavior, the code was kept);
- a position AFTER E3 removes both collisions: "a molecule with a verdict jumps
  before being eaten" (the eaten are compacted before weigh) and "weigh slots go stale
  from compaction";
- arrivals are sorted by the trailing prep of THE SAME update → the update boundary
  stays Settled, WITHOUT a pending state (the legality of save/page-out is not
  touched; the variant "after trailing prep" was rejected — §7.2);
- tunnel-removals — a hook of the trailing prep (the same seam as obj-removals);
- the F1 footnote does not resurrect (the tunnel is not in the loop).

Shift §5.3: the weigh lottery hashes the position bits — drifted bits ≠
canonical ones (+ the update_index shift) → a different sequence of
draws → the mech/tunnel goldens are regenerated with an explanatory commit
(the only regeneration of the core).

### 2.8 A transition as data

`Transition` declares {the Requires state, the Guarantees state,
a list of groups}; a group is a permutable list of entries `{launch functor, gate,
cardinality}`. The gate of an entry is a read of `activity` fields, a constant for
core phases, or the WSM latch for the mech leg (§2.5 — the only
sanctioned exception); ordering edges are declared ONLY at
group boundaries;
two entries with an edge between them cannot stand in one group. The expectation
for the current composition: two multi-member groups (SystemsPreparationPhase and
Accumulate), both permutable in full.

Requires/Guarantees are debug asserts of the driver: it tracks the current state of
the world, and the part A state machine becomes EXECUTABLE ("save/page-out is legal
only in Settled", "gather only on Prepared" — checks, not lines of the
doc).

## 3. The commit plan of the core (4A)

| # | Step | Gate |
|---|-----|------|
| 0 | **Baseline goldens BEFORE any edits** (executor's finding, round 1: before this step the mech/tunnel gates of the ladder referred to nonexistent goldens — only the plain d0_star existed): (а) a mech/tunnel scene — two-layer, a tunnel with NONZERO jump traffic per run (otherwise the regeneration of step 4 proves nothing), axis + pin, both layers populated; (б) a reactions+energy scene — catalog + buffers ON, events that took place in the middle of the run, LIVE λ ramps on the final dump (otherwise the claim of step 3 "products unchanged" is not examined). Composition/length — at the executor's taste within these requirements; `golden record` with an explanatory commit | both recordings are reproducible (record ×2 → bit-for-bit cmp); (а) green on 1–2 and between 3→4, regenerations in steps 3 and 4 (§5.2/§5.3, both with explanatory commits — the scene's spawn population falls into the λ class §5.2а); (б) green on 1–2, regeneration in step 3 (§5.2б: the requirement "live ramps on the dump" guarantees the λ column — the golden MUST catch it), further without regeneration; d0_star — without regeneration for the whole package |
| 1a | Renaming `lj::IntegrationPhase` → `lj::ForcesPhase` (structure+file+directory+vcxproj/filters+includes) | build + smoke (bit-for-bit trivially) |
| 1b | The PairList vocabulary, as a separate commit: `physics/lj/verlet/` → pairlist names (`VerletBuildPhase` → `BasePairListBuildPhase`, `BuildVerletListOperation` → `BuildBasePairListOperation` + files), `CollisionNotesPass` → `SystemsPairListBuildPhase`, `CollisionDecidePass` → `ReactionsDecisionPhase` (collision_pass.cuh and siblings), charge-Verlet → ChargePairList; DO NOT touch `PARTNERS_LIMIT`; **in sync** kernel_bench_spec.md + bench.ps1 (the ncu filters are hardwired to the kernel name) | build + smoke; bench.ps1 finds the renamed kernels |
| 2 | Move §2.7a: thermostat + fields prep → the head of the completion part (in the old code, before verlet) | bit-for-bit plain (both are gated); shift §5.1 declared |
| 3 | Move §2.7b: λ-tick → tail (after the tail executor, before trailing prep) | bit-for-bit EVERYTHING except the λ class §5.2: (а) spawn-populated scenes — force history; (б) the λ column of inter-update dumps with live ramps. Goldens (а)+(б) of step 0 are regenerated with an explanation; parity-/timing-dependent expectations of tests are adapted (mech 5 scene F → a parity-agnostic formulation) |
| 4 | Move §2.7c: tunnel → tail; `run_tunnel_head` dies; the tunnel-removals hook — onto trailing prep | plain bit-for-bit; mech/tunnel scenes and goldens — REGENERATION with an explanatory commit (shift §5.3) |
| 5 | Tools → the ToolsLookup channel + anchor (§2.6): the tool kernels read parameters from the lookup; the rebuild hook is extended to anchors; ToolFootprint is cut out. The tool ticks temporarily live ONLY as gates (the order is mandatory: step 6 kills ticks — the source of parameters must move BEFORE that) | bit-for-bit EVERYTHING (the tools are outside smoke coverage); shift §5.4 declared |
| 6 | Stable wiring + the bracket (§2.5): layers into WSM, `begin_update(domains_count)` / `complete_update(activity)`, the activity POD, the new profile of controllers; the death of prepare_tick chains, nullable signatures, 6 KernelDataSet assemblies; refresh/pause = begin_update | bit-for-bit EVERYTHING |
| 7 | Re-binning into six transitions + groups WITHOUT changing order (§2.2/2.8); a single driver N=1/N=2 | bit-for-bit EVERYTHING (the main gate of the core) + the sanity check "the number of launches per update has not changed" (a log count in a debug run) |
| 8 | Prep group-major + consolidation of MechRefreshPhase (§2.4) | plain bit-for-bit; mech scenes/goldens — the expectation "green without regeneration"; a discrepancy = stop-and-review. OUTCOME of the review (2026-07-14): goldens green without regeneration ✓; mech scene E2 brought to the letter of the contracts (shift §5.5 — the former auto-drain was an artifact of stepped anchors); + a leg of E4 alternation in the mech tripwire (§2.5, closing the coverage hole of the bug found along the way in step 6) |
| 9 | Cutting out dead orchestration (obsolete signatures, branches, PHASE comments); synchronizing constitution §4 and CLAUDE.md with the code | build + full smoke |

**Definition of the gates.** "bit-for-bit EVERYTHING" ≡ `SimTests.exe smoke` (the full
set, including determinism/mech 5/tracked/reactions/energyledger) +
`golden check` over ALL goldens without regeneration + `saveloadeq`.
"bit-for-bit plain" ≡ the same with the gated features asleep (smoke+goldens of
plain scenarios); the step's feature scenes — per its row. Regeneration of goldens
is legal ONLY in step 4 (mech/tunnel, with an explanatory commit).

Discipline: every step is a separate commit, deletions are separate ones;
a `.cuh` edit → touch the instantiating `.cu`; new files → vcxproj+filters.
Perf measurements are not required (zero changes of kernel math), except for the sanity check
of step 7. The concrete implementation of entries/transition bodies (functors, tables,
statics vs init vectors) — at the executor's discretion within the declarations of
§2.8 and the gates; a deviation from the LETTER of the plan — flag immediately (process §4 of the
handoff doc).

## 4. Package 4B (after the core; the steps are mutually independent)

### 4.1 AccelAccum

`physics/helpers/acceleration_helpers.cuh`: a wrapper type over the pointers of the
accumulators; the only public write method `add(float2)` /
`add_ang(float)` = clamp → encode → atomicAdd. Raw pointers are private.
The writers migrated: fused LJ, force-hand, fields apply, coulomb pair,
mech AccelExchange. Gates: bit-for-bit EVERYTHING + `ptxas -v` with no regressions of
registers/spills (fused LJ at the ceiling of 40/0 — any worsening = stop).
**A parked question to the owner — the friend list** (who, besides add, touches the
accumulators): the integrator (Consume/decode), the zeroing kernel of the
iteration head (`reset()`), tunnel weigh (decode |a|), dump utilities and the
self-variance harness.

### 4.2 Permute gate

A debug mode of the driver: reversing the composition of each multi-member group (a reversal
inverts the relative order of every pair — it catches any pairwise
dependency) + a front/back swap variant at N=2. Smoke command `permute`:
scenario forward + reversed → bit-for-bit `cmp`. **A parked question — the composition
of the legs**: in the plain pipeline both multi-member groups degenerate
into singletons (the gated participants are asleep) — meaningful coverage requires scenes with
features enabled, and that runs into their run-reproducibility (Phase F;
the main suspect — the float reduction of the thermostat measurement). The decision on the
composition of the legs and the dependence on Phase F — at the start of 4B.

### 4.3 Promotion of cap markers

Harness: after a smoke scenario, scan the gpu_log for loss markers
(`CAP_OVERFLOW_*`, `REACTION_DROP_CAPACITY`, `TUNNEL_JUMP_CAP`,
`E_INT_SATURATED`, `E_INT_POOL_NEGATIVE`, `MOL_LEAVE_NO_RECEIVER`) → FAIL,
except for scenarios with an annotated expectation. **A parked question —
a census of caps BEFORE the scan**: the list above is not closed; candidates without markers —
truncation of BasePairList by `PARTNERS_LIMIT` (a direct loss of physics), the cap of the
IW window in build_molecules_iw; velocity/force clamps — decide
"marker / not a marker, why" for each.

## 5. Declared shifts of the core (summary)

1. **The snapshot sees pre-thermostat velocities** (step 2): the F4 coloring and
   records lag by an update. Visually nothing; touches no tests/goldens.
2. **λ shifts of the tick move** (step 3; refined by the executor's
   stop-and-review at step 3, all three discrepancies understood down to the mechanism):
   (а) **inbox spawns** — the first tick one update later: the ramp shifts,
   the force history of SPAWN-POPULATED scenes changes; a consequence — timing- and
   parity-dependent expectations of tests break legitimately (scene F of mech 5
   was reformulated parity-agnostically: the invariant of the mechanism instead of
   the hardcoded "front first");
   (б) **inter-update observers** (dump/save/golden) see the λ of ANY
   live ramp one tick further (the tick moved from the head of the next
   update to the tail of the current one) — the PHYSICS is bit-exact meanwhile: the exposure
   before each loop is equal. The machine proof — react_energy:
   3671 events / 260 updates, pos/vel/type/e_int are bit-identical,
   exactly the λ column diverged (214 elements = the number of live ramps).
   Both goldens of step 0 are regenerated in step 3 with explanatory commits.
3. **Tunnel lotteries on drifted position bits** (step 4):
   a physics-equivalent sequence of draws; the mech/tunnel goldens
   are regenerated with an explanation — the only regeneration of the core.
4. **Tools anchor: a center in an inactive domain = a no-op** (step 5), with no
   fallback search of active neighbors (owner: the situation is absurd;
   the tools are outside smoke coverage).
5. **Paired loss of twins within an update (an open boundary) →
   a DORMANT zombie by the letter of the contracts** (step 8, stop-and-review):
   bound twins move bit-identically — an open boundary takes
   BOTH in one update; the consolidated once-refresh honestly sees
   "both are stale" → parking + a log marker, cured by RemoveMechObject
   (the id pair is a documented bounded leak, tracked spec §3;
   the case "both across the boundary" is listed there EXPLICITLY). The former auto-drain was an
   artifact of the stepped refresh: the asymmetry of anchors (front — already
   trailing, back — still prep#1) read the transient "exactly one is stale" —
   a misclassification of a paired loss as a single one. Mech scene E2
   was adapted to the contract ("RemoveMechObject == 1 cures"; WITHOUT an assert of
   id reuse — the leak of the pair is accepted).

## 6. Risks and their closure

- **The biggest risk — step 7** (re-binning of 400-line functions): the gate
  "bit-for-bit everything" makes any ordering error loud before merge; the rule for the
  executor — on a discrepancy do NOT fudge, but look for the missed edge
  (a discrepancy = either a re-binning bug or an undeclared edge,
  which must get into the constitution).
- **Step 8** — a potential mech delta; the expectation of "zero delta" is justified
  (inert twins, post-prep classification), the gate — stop-and-review.
- **Steps 3–4** — regenerations of goldens (declared, §5.2/§5.3);
  the golden rule to the letter: only with an explanatory commit. OUTSIDE these steps
  a discrepancy of any golden = a regression, stop.
- **Step 6** — the biggest mechanical one (ownership, signatures, the profile of
  controllers); the gate "bit-for-bit everything" covers it.

## 7. Considered and REJECTED (session of 2026-07-14; do not reinvent)

1. **Always-launch of type-2 systems** (kernels always launch, early exit
   on device state): proposed by the owner, withdrawn after the arithmetic
   — the residents of the narrow loop (the hand, AccelExchange) give ×10 idle launches,
   in total ~20–40/update ≈ 2–4% in an eternally idle interactive session; plus
   a weakening of the rest contract "zero launches" → "zero writes"
   (enforcement by construction → by goldens).
2. **The tunnel AFTER trailing prep**: the removal marks (a slot-addressed scratch,
   the "narrowest window" of part B) would cross the update boundary, where
   the drain, rebuild (page-out!) and save live — losing a mark = a molecule in both
   layers (obj-removals have self-healing through the persistent registry, the
   tunnel has no source of truth). Repairs break the load-bearing lines: compaction
   outside the prep moves tracked molecules / a second writer of the tracked table;
   a flag channel surviving reassign is buried by the collision plan.
3. **λ-tick in Stage/Pairing**: requires extracting `BuildLJTypeLambda` from
   lj prep (λ staging must go after the tick) — a split of the internal
   chain of the core pipeline for the sake of cosmetics. The trigger for revisiting: a need to
   tick λ before the loop — the path through moving the staging, the analysis is recorded.
4. **Snapshot before the loop** (post-exchange velocities): killed by the pause
   criterion — begin would include the verlet build (~1 ms) and the collision
   head, which the pause does not need.
5. **Activity via a shared structure** (not as an argument): a dependency
   "by memory" (constitution §0.1), a torn gate of multi-kernel systems
   (X1→X2, K1→K2→tail) on a mutation between reads, ugly
   refresh semantics (a temporary mutation + restoration).
6. **Snapshot/readback hook slots inside WSM**: an orchestration seam
   in the physical executor; the two-part bracket solves everything without callbacks.
7. **LayerTicks / UpdateParams** (the v1/v2 revisions of this spec): per-update
   assembly of a bundle of pointers — it improved today's reassembly instead of
   eliminating it.

## 8. Recorded options (triggers; do NOT do in advance)

### 8.1 Typestate tokens

The transition ring makes linear witness tokens cheap: a token =
a witness of a STATE; begin_update returns a Prepared token,
complete_update consumes it — an illegal bypass of the state machine
does not compile. The trigger for introducing them — the first feature adding a NEW transition
or a new group with edges, or the first bug of phase order caught
post factum.

### 8.2 Charge window → Prepare (charge rendering on the snapshot)

The snapshot may need the positions/characteristics of Coulomb charges
(as today the LJ sites: gather reads them as a DIRECT COPY from win_spatial —
it does not recompute). The charge window already exists (`build_charge_window_kernel`,
the H1 window of charge sites), but lives in fields prep = Stage, BEHIND the snapshot.
The trigger — the first display mode with charges; the action — moving
charge-window-build from fields prep into Prepare, as a second entry of the permutable
group next to lj prep (both are views from H2, independent; the reference
taxonomy §4). The gate is MATERIALIZATION, not activity (Coulomb = type-1, verified in the code:
`coulomb_on = enabled(constructor world-setting) && has_charges(init catalog)` — FieldsController; D8: "charges do not enable
Coulomb by themselves"), i.e.
activity does NOT appear in begin, the signature begin(domains_count) and the pause
invariant are not touched (a pure build). If Coulomb ever becomes
runtime-switchable — the path is NOT through activity in begin, but through
RE-materialization of the transition bodies on a configuration event of the drain
(a rebuild of static lists — a rare host event of a fixed
command schedule). The grid machinery and the ChargePairList build stay
in Stage (force derivatives, the snapshot does not consume them). The alternative "gather itself computes charges from molecule poses"
is REJECTED: a second instance of the site math in the visual module +
breaking the symmetry with the LJ path.

## 9. What remains after the package

Orchestration = the constitution, executed literally: the state machine in
the driver (transitions with Requires/Guarantees asserts), the edges of part B —
the group boundaries, the lifetimes of data — in types and signatures (two arguments,
lookup channels, stable wiring), the pause — a prefix of the ring by construction.
For the following features (ICE scenes, thermal mech, chemistry on twins) adding
to the pipeline costs one entry in a transition group (it commutes) or a new
group (if there are edges) + their own module — by the admission rule of §0.2;
a new world STATE — an event of redesign level. After 4B there are added
the machine proof of commutativity (permute), the format contract of the bus
(AccelAccum) and loud caps.
