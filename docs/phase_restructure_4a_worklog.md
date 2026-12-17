# Worklog: package 4A — phase restructure (core)

Executor of package 4A. Spec (ТЗ): `docs/phase_restructure_plan.md` (v3.1,
AGREED); constitution: `docs/phase_contracts.md` (v2.3); task:
`docs/phase_restructure_4a_task.md`. Format modeled on
`energy_e0_e5_worklog.md`: one entry per ladder step §3 + separate
entries for deviations/findings.

## Executor's decisions within the given freedom (fixed by the owner 2026-07-14)

- **Step 2, two-layer path**: the thermostat + fields prep of both layers go
  BEFORE verlet(front) in the order f→b (mirrors the target group-major §2.2;
  the intra-layer relative order is preserved).
- **Readbacks** (`enqueue_readback` of tools/mech) move following the
  measure: until step 6 — per completion call, after — to the drive side after
  `complete_update` (§2.5).
- **The order of λ-tick ↔ tunnel in the tail** — chosen at steps 3/4,
  fixed by a comment in the code (spec: indifferent, copy_from carries λ).
- **Debug knobs** (`debug_flags` of the exchange etc.) after the death of the ticks
  are read at the launch point inside WSM ("as today, outside the model", §2.5).

A separate assignment OUTSIDE the ladder (owner, 2026-07-14): the energy tail —
an IEEE comment at the axis grouping in `exchange_phase.cuh` STRICTLY before entering
steps 6–7; the energyledger seam leg — at a convenient moment.

---

## Step 0 — baseline goldens (before any edits)

Requirements (spec §3, row 0): (а) mech/tunnel — two-layer mode, a tunnel with
nonzero jump traffic, axis + pin, both layers populated; (б)
reactions+energy — catalog + buffers ON, events in the middle of the run,
live λ ramps on the final dump. Gate: record ×2 → cmp bit-for-bit
(the first machine probe of the run-reproducibility of the enabled features); (а) green
at steps 1–3, regeneration ONLY in 4, green at 5–9; (б) and d0_star —
without regeneration for the whole package.

Scene design (implementation — `SimTests/scenarios/golden_test.cu`, the GOLDENS
registry gets a runner field instead of a hard binding to the determinism scene):

- **`mech_tunnel`** (320 updates): a two-layer empty world, camera
  (0,0)×300; tunnel (8,8)–(67,67), axis-rotor (58,25), pin (58,48);
  gas: front 14×14 @ (12,12)/3.0/v2.5 (the dense side), back 6×6 @
  (20,20)/4.0/v2.0 (populated but sparser — a clean net flow f→b).
  Scene validation (both on record and on check): net inflow into back
  (count_A(back) > 36), the twins are alive in both layers. The golden =
  the CONCATENATION of the LMOL dumps L0+L1 (jumps change both layers).
- **`react_energy`** (260 updates): a SINGLE-LAYER world (complements the
  mech golden: that one covers the interleaved path, this one — run_completion),
  uniform-fill A @ density 0.5 / T 1.0, camera (0,0)×450 (36 domains);
  catalog A+A→C (radius 4, p=0.05, ΔE=50 — exo deposits), energy
  enabled (β=0.5, c=10 — production defaults). Scene validation: C>0 in the middle
  of the run (events took place) and the final dump has lambda_raw≠0
  (a live ramp: births in the last ~33 updates — TOTAL_STEPS of the λ ramp).
  The golden = LMOL L0.

Activation in both scenes — WITHOUT ticks (poll by dump, the F13-R9 pattern):
the number of make_steps until a valid world must not depend on timing.
All mutations (adds/spawns) — before the first update; the commands of one inbox are
ordered, the schedule is fixed.

**Result (2026-07-14): STEP 0 GREEN.**

- `mech_tunnel` record → check: **BIT-EXACT/PASS**; traffic: back gas
  108/232 after 320 updates (36 seeded → net inflow 72), the twins
  are alive in both layers.
- `react_energy` record → check: **BIT-EXACT/PASS**; C in the middle 913,
  at the end 3671, live λ ramps on the final dump 214 — both requirements of
  row 0 with a margin.
- `d0_star` check: PASS (sanity — the goldens registry was changed, the physics was not).

Finding (positive): record ×2 → cmp — the first machine probe of the
run-reproducibility of the ENABLED features (mech+tunnel on the interleaved path;
reactions+exchange+λ on the run_completion path) — both converged bit for bit,
as designed (hash draws, int bus, canonical layout).
The design expectation "enabled features are run-reproducible at a fixed
schedule" was confirmed for the first time by execution, not only by design.

Commit: `63f8d2d`.

---

## Step 1a — `lj::IntegrationPhase` → `lj::ForcesPhase`

Mechanics: the directory `physics/lj/integration/` → `physics/lj/forces/`
(the namespace mirrors the directory — a CLAUDE.md rule), files
`lj_integration_phase.cuh` → `lj_forces_phase.cuh`,
`lj_integration_pipeline.cuh` → `lj_forces_pipeline.cuh`
(`LJIntegrationPipeline` → `LJForcesPipeline` — opportunistically, together
with the directory); `lj_force_math.cuh` / `lj_interaction_operation.cuh` kept
their names (the op `LJInteractionOperation` is not touched per the spec), namespace
`lj::integration` → `lj::forces`. Consumers: WSM (.h/.cu), shmem_test;
vcxproj + filters (the filter GUID is preserved).

**Flag of a mini-extension of the letter of the step**: the phase's NVTX range
(`"lj_integration"`) is the `-Phase` key in bench.ps1 and §3/§7 of
kernel_bench_spec.md — a trap of the same kind that the spec describes for step
1b (ncu filters). Renamed SYNCHRONOUSLY to `"lj_forces"` + bench.ps1
ValidateSet + the spec, in the same commit. The alternative (leave the old NVTX
key) would give a dishonest name on a live tool.

Touch of the instantiating `.cu` before the build was performed; the ptxas lines
confirm the recompilation (`lj::forces::LJInteractionOperation` in the
mangling, Sim.dll and SimTests).

Gates: build OK; smoke 16/16 PASS; goldens d0_star / mech_tunnel /
react_energy — BIT-EXACT. Commit: `c9e2e53`.

---

## Step 1b — PairList vocabulary

By the letter of the spec: `physics/lj/verlet/` → `physics/lj/pairlist/`
(namespace `lj::verlet_build` → `lj::pairlist_build`);
`VerletBuildPhase` → `BasePairListBuildPhase` (file
`base_pairlist_build_phase.cuh`), `BuildVerletListOperation` →
`BuildBasePairListOperation` (file `build_base_pairlist_operation.cuh`),
the pipeline → `BasePairListBuildPipeline`; `CollisionNotesPass` →
`SystemsPairListBuildPhase`, `CollisionDecidePass` →
`ReactionsDecisionPhase` (the structs in collision_pass.cuh; the collision_* files
themselves and the collision_*_kernel kernel names were NOT renamed —
the letter of the spec names phases, the module home `collisions` remains);
charge-Verlet → ChargePairList (`build_charge_verlet_kernel` →
`build_charge_pairlist_kernel`, `CHARGE_VERLET_SKIN` →
`CHARGE_PAIRLIST_SKIN`); `PARTNERS_LIMIT` NOT touched; synchronously
bench.ps1 (the -Kernel example) + kernel_bench_spec.md (§7 kernel list,
examples).

**Flag of extending the letter (§2.3 obliges)**: the carrier structs
themselves were renamed too, otherwise the term Verlet does not leave the vocabulary:
`LJVerletList` → `BasePairList` (+ member `lj_verlet_list` →
`base_pairlist`, `verlet_partners` → `partners`), `VerletPartners6` →
`PairListPartners6` (file `pairlist_partners_6.h`), the alias
`lj_verlet_info` → `lj_pairlist_info`, the local limit
`LJ_VERLET_LIST_LIMIT` → `BASE_PAIRLIST_PACKS_LIMIT`; comments
mentioning Verlet were swept across all sources (only a
historical spec line about the removed alias VelocityVerlet… remained).
The NVTX range `"verlet_build"` → `"pairlist_build"` (is not a
bench.ps1 -Phase key — synchronization is not required);
`"collision.notes"`/`"collision.decide"` → `"systems_pairlist.build"`/
`"reactions.decision"`.

Gates: a full Rebuild (the wave touched widely included headers —
lj_workspace/base_types_declaration); smoke 16/16 PASS; goldens
d0_star / mech_tunnel / react_energy — BIT-EXACT. "bench.ps1 finds the
renamed kernels" is closed by an equivalent check of symbols:
`BuildBasePairListOperation` and `build_charge_pairlist_kernel` ARE in
Sim.dll, the old names are NOT (the ncu selector `-k regex:<имя>` matches the
demangled name from the binary; a live ncu run was not performed — it requires an
admin lock of GPU clocks and is not a measurement). In the Sim/SimTests sources
not a single "Verlet" remains, except the historical spec line about the
removed alias. Commit: `2a624df`.

---

## Step 2 — thermostat + fields prep → head of completion (§2.7a)

Mechanics: both launches were removed from `run_preparation` (the signature loses
`offsets`/`tools_input`/`fields_input` — in the prep nobody needs them anymore;
prep = literally the future body of begin_update) and put at the
HEAD of `run_completion` (a new parameter `tools_input` at the end of the
signature; fields_input was already there for FieldsApply) and
`run_completion_interleaved` (`LayerCompletionInput` gets
`tools_input`; the head f→b BEFORE the pairlist build of both layers — the decision
given by the owner: mirrors the target group-major §2.2). The gate conditions of the
move are preserved literally: the thermostat before the PairList chain → K2/X1
see post-thermostat velocities; measure runs over Settled positions.
`enqueue_readback` of tools moves past the completion call (the D2H is
FIFO-ordered after the measure kernel on the same stream — the semantics of
readback do not change). The header comments of thermostat_phase.cuh /
fields_preparation_phase.cuh are synchronized with the new position.
The §5.1 shift (the snapshot sees PRE-thermostat velocities, the coloring of
zones/records lags by an update) — declared in the spec, visually nothing.

Gates: smoke 16/16 PASS; all three goldens BIT-EXACT (both feature scenes
do not include the moved windows — the move is bit-exact even beyond the
plain gate); feature scenes thermo 60 / selfgrav / fieldcore / coulomb —
PASS. Commit: `2ba5130`.

---

## Step 3 — λ-tick → tail (§2.7b) — IMPLEMENTED, COMMIT HELD BACK (stop-and-analyze)

Mechanics: the tick was removed from the head of `run_preparation`, placed in the tail of
`run_completion` (after CollisionTailPhase, before the trailing prep) and
`run_completion_interleaved` (after the executors of both layers, f→b, before the
trailing preps). The pause quirk "the camera on pause matures λ" died
structurally (refresh = prep = no tick). The run of the full gate gave THREE
divergences — all three were analyzed down to the mechanism, none of them is a
bug of the move:

1. **mech_tunnel golden: a physical divergence (PREDICTED)** —
   the scene population = inbox spawns (an empty two-layer world cannot
   be populated otherwise), and that is exactly the class of exclusion of the step 3 gate (§5.2:
   the first tick one update later → the gas λ ramps are shifted → a different
   force history → a different jump history; structural mismatch by
   domain counts). CONFLICT with the stretch row of step 0 "(а) green at 1–3,
   regeneration ONLY in 4".
2. **react_energy golden: ONLY the λ column diverges** — exactly 214
   mismatched elements = exactly the number of live ramps of the scene; pos/vel/type/
   e_int are bit-identical over all 260 updates at 3671 events. This is an
   UNDECLARED shift of the OBSERVATION POINT: a product born in tail k
   has, by the inter-update boundary N, N−k ticks in the old code
   (ticks in heads k+1..N), N−k+1 in the new (ticks in tails k..N).
   The λ exposure before EACH cycle is equal (proven by the bit-identity of
   the physics — stronger than the spec's argument), but the inter-update
   OBSERVER (dump/save) sees the ramp one tick further. It must
   get into §5 of the spec as a sub-shift of §5.2.
3. **Smoke: mech 5, scene F (reaction decay) — a parity flip.**
   Bit A of the twins alternates with the parity of the update; the shift of the λ maturity of
   the inbox spawns by one update moved the update of the first possible
   reaction by 1 → the unblocked one in that update turned out to be the BACK twin:
   the product was born in back, back-A was eaten, front-A is alive (the scene rigidly
   expects "front first"). The invariant of the mechanism is INTACT: exactly one product,
   the second twin is protected, the body is drained. What breaks is not the mechanism
   but the parity hard-coded in the test.

The rest is green: d0_star BIT-EXACT, saveloadeq BIT-EXACT, smoke
15/16 (all determinism legs are green).

**Owner's verdicts (2026-07-14, the spec amended by the architect → v3.2,
`b278e76`):** all three proposals accepted. §5.2 reformulated into a
λ class of two sub-shifts: §5.2а (spawn scenes — force history), §5.2б
(inter-update observers see the λ of a live ramp +1 tick at
bit-exact physics; the machine proof is in the text of the spec). The stretch of
golden (а): green at 1–2 and between 3→4, regenerations in 3 and 4; outside
steps 3–4 a divergence of any golden = a regression, stop. Scene F
reformulated parity-agnostically (the E4-parity invariant: in total
one product, the second twin is protected, the body is drained, the registry is clean) —
"front first" was an accident of phase. The owner's remark: the step 0
requirement "live ramps on the final dump" itself caught §5.2б — the golden
worked as intended.

Execution of the verdicts: scene F adapted; both goldens
regenerated by separate explanatory commits (§5.2а / §5.2б);
step 3 committed. Commits: `47fb09f` (step 3 + scene F), `511f00c`
(mech_tunnel, §5.2а), `5a9d9cd` (react_energy, §5.2б). Post-regeneration
checks: both record→check BIT-EXACT, d0_star BIT-EXACT.

---

## Step 4 — tunnel → tail (§2.7c); the Head transition is dead

Mechanics: `run_tunnel_head` is no longer called (removal of the corpse — in a
separate commit per discipline); memset jump_counts → weigh(f) →
weigh(b) → commit were placed in the tail of the interleaved path BETWEEN the λ-tick and the
trailing prep (the λ↔tunnel order is free per the spec — fixed as
tick→tunnel, mirroring the Tail row §2.2, by a comment in the code);
tunnel-removals moved from the prep#1 hook to the hooks of the trailing preps of THE SAME
update (obj-removals stayed on prep#1 — they are produced by CollectDying
of the previous update). The verification list of §2.7c was passed item
by item and entered as a comment at the tail block: the accumulators are alive
(zeroing at the start of the iteration, §6.1), the is_outside guard of the commit is
load-bearing again (drift positions; the code did not change), the position after the executors
resolves both collisions (the eaten ones are compacted; there is no compaction before the trailing
prep — the slots are valid), the arrivals are settled by the trailing prep of the same
update (the Settled boundary, no pending), F1 did not resurrect (the tunnel is not in
the cycle). The slot validity of marks through Transfer holds on is_outside:
marked molecules within bounds → Transfer does not touch them → the marks are alive until
ChunkSort (the same argument as for the head position). The header comments of
tunnel_weigh/mech_state are synchronized (the tunnel_commit header already
described the tail semantics — it is the pre-head text that became true again).

The §5.3 shift: the weigh draw hashes the DRIFT position bits + the unshifted
update_index → a different sequence of draws → physics-equivalent;
mech_tunnel is regenerated (sanctioned).

Gates: smoke 16/16 PASS (the mech 5 tolerance scenes are green on the new
sequence of draws), saveloadeq / d0_star / react_energy —
BIT-EXACT (exceeding the plain gate), mech_tunnel diverged EXACTLY per the
declaration → regenerated (record→check BIT-EXACT, traffic 97/232).
From this point ANY divergence of any golden until the end of the package =
a regression, stop. Commits: `9add7f1` (step 4), `5b97074` (golden §5.3),
`0efd696` (removal of the corpse run_tunnel_head).

Incidentally, BEFORE steps 5–7 the question of the energy tail was closed: all three items
(the IEEE comment with a §6 reference, the energyledger seam leg, the acceptance of
fissioncal) turned out to be ALREADY done by the energy executor
(`68c6990`, `789369a`) — handoff §3 was outdated, synchronized by
commit `2341e9c`. There was nothing to write.

---

## Step 5 — Tools → ToolsLookup channel + anchor (§2.6)

New: `data_set::ToolsLookup { hand[2], brush[2], stamp_count[2] }` —
a DeviceSpan member of LookupTables (an empty builder in the lookup block);
`ToolsLookupChannel` — a writer on the PhysicsConstantsChannel template +
event-guard staging (a multiword payload, the precedent refresh_stamps);
`tool_anchor.cuh` — the mapping "anchor → 9 fixed blocks" (the anchor slot + 8
neighbors through DomainNeighbors, rebase of the center −dir·(W,H); radius ≤
domain ⇒ 3×3 always covers the disk).

Mechanics:
- the anchor is resolved ONCE on an event: set_hand/set_brush (command) and
  on_rebuild_applied (the slot index goes stale on rebuild); the channel is
  flushed at the drain point (prepare_tick when dirty; latest-wins);
- kernels (zone_apply / brush_measure / brush_apply / force_hand)
  read parameters from `lookups.tools` by the launch layer; the signatures
  get `layer`; ToolFootprint and the resolve of ≤9 slots are CUT OUT (by the
  letter of the step);
- the grid of the zone kernel is capacity-sized with an early exit on the
  device counter `stamp_count[layer]` (the stamp list itself is untouched —
  a live sample of 2б);
- ticks became GATES: ThermostatTickInput = {measure, zones, brush} +
  stable device pointers (accum/records/stamps/brush_accum —
  will move into the WSM wiring at step 6); HandTickInput = an empty POD gate
  (presence = active ∧ anchor alive).

The §5.4 shift is declared: the center in an inactive domain = an inactive
anchor = a no-op of the whole tool, WITHOUT fallback search of active neighbors.
A subtle difference from the old resolve: the old footprint included active
neighbors even with an inactive center — exactly this corner is covered by §5.4.

Gates: smoke 16/16, saveloadeq + all three goldens BIT-EXACT, thermo 60 —
2/2 PASS (after the analysis of the flake below). Commit: `b5f89c8`.

**The hunt for the convection "regression" (a full analysis, important for future
executors).** The first run of thermo 60 after step 5 failed on the leg "floor
stays hotter than ceiling" (ceiling 5.45 > floor 4.97). The dissection by
host+device diagnostics: the stamp list/channels/kernel — ALL correct
(device print: cnt=12, targets 25/0.25, λ<1, apply=1); the ceiling zone
cools the THERMAL temperature exactly to the target (t_th≈0.3 at target
0.25), but the domain carried a bulk flow v̄y≈−7, and the measure record counts
the FULL KE (bulk included) → √49.8=7.06 — exactly the readback reading.
An A/B experiment (stash of step 5): baseline 60s — 2/2 PASS (ceiling
~3.0); the step 5 build 60s — FAIL(5.45), then PASS(2.45), PASS(−1) on
THE SAME binary. Verdict: NOT a regression of step 5 — the leg is flaky: it
asserts a chaotic bulk observable at a wall-clock-dependent
moment (the number of soak updates floats), and any rebuild of a kernel under
--use_fast_math legitimately shifts the trajectory by a ULP (the D1/D2 guarantee —
same binary; cross-build bitness of feature kernels was never
promised). The thermostat CONTRACT (thermal-only rescale, F5-R4)
is fulfilled exactly. A candidate for a future tightening of the test (outside 4A):
assert the thermal T, not the full KE, or fix the number of updates.

---

## Step 6 — stable wiring + bracket (DESIGN, chosen before implementation)

Decisions within the freedom of §2.8 (a load-bearing entry for continuing the work):

1. **Wiring blocks = const pointers to the event-updated PODs of the controllers**
   (the tick types are PRESERVED as carriers, what changes is the LIFETIME): the controller
   updates its POD only at event points, WSM reads at launch.
   `WSM::wire(SystemsWiring)` — two-phase initialization (sanction of spec §2.5);
   block not passed → no system (neither wiring nor writes).
   SystemsWiring: accessor/workspace[2] + neighbors + offsets + layer_count
   (stable igw views) + tools[2]/fields[2]/reactions/mech (pointers) +
   exchange by value {present, c, β}.
2. **Activity POD** (`physics/update_activity.h`): thermostat[2], hand[2],
   reactions, tunnels. The λ-tick remains on the existing global latch
   lambda_state (the equivalent of the field from the §2.5 table — already a latch). The fields =
   dumb disjunctions of controller accessors; the only writer —
   the drive; recomputation at the END OF EACH DRAIN (drain_all in run_iteration —
   this is the "event point": all mutators arrive only through the drain
   or the rebuild hook, which is inside the same iteration) → a copy in
   complete_update.
3. **Mech latch** (§2.5 v3.1): `WSM::set_mech_content(bool)` — conservatively
   body_count>0 ∨ tunnel_cells>0 ∨ removals_pending ∨ tombstones —
   the accessor `MechController::has_content()`; the drive writes it at the same points.
   Gates ALL registry-gated writes (RegistryRefresh ×2, both
   removal hooks, CollectDying, AccelExchange); the tunnel phase — latch ∧
   activity.tunnels.
4. **Per-update remnants move into WSM**: reactions update_index →
   a WSM counter (incremented exactly on a live launch — preserves the old
   sequence bit for bit; precedent tracked_epoch); thermal_* and
   exchange sync_frame/narrow_placement — WSM reads debug_flags at the launch
   point ("as today, outside the model"); ExchangeTickInput is assembled in
   WSM in place (4 fields, not a "bundle of pointers").
5. **Per-update works of mech prepare_tick are split apart**: the footprint of
   tunnels + m_tick fields → refresh_runtime() on events (add/remove/
   rebuild/load); publish_mirror + cooldown-flush → enqueue_readback
   (update boundary). A shift within the freedom: an id from cooldown becomes
   allocatable one drain earlier (the semantics "not in the same update"
   is preserved; tests/goldens are untouched — fixed command schemes).
6. **Tools**: mirror-publish → enqueue_readback; refresh_stamps + the flush of the
   channel → event points (add_zone/clear/set_*/rebuild hook — all on the
   owner thread with the applied set).
7. **Fields**: lazy rebind of the rect from prepare_tick → accessor/event
   (rect check on the rebuild hook and command events); gravity.active/
   coulomb.active are updated on events (SetGravityG — an event);
   the launch gate in WSM = presence of wiring ∧ (gravity.active ∨ coulomb.active)
   — read from the POD on the owner thread (the schedule is fixed).
8. **KernelDataSet**: per-layer instances are latched in WSM at wire();
   per-update ONLY the fields gpu_log (the iteration descriptor) and
   tracked_epoch are mutated — six literal assemblies die.
9. **begin_update(domains_count)** = the bodies of the current run_preparation by
   layers WITHOUT changing the order; **complete_update(activity)** = the current
   run_completion / run_completion_interleaved + the end_update tail.
   The snapshot and readbacks — on the drive side between/after (as now).
   refresh()/pause = begin_update (+gather). Re-binning of the order — step 7.
10. **Mandatory mech tripwire** (verdict v3.1): "the last body died
    → the next begin consumed its removals" — a leg in the mech scenario.

## Step 6 — IMPLEMENTATION (outcome)

Implemented per the design above, with refinements:

- `SystemsWiring` + `WSM::wire()` (two-phase init: controllers after
  WSM — sanction §2.5); the per-layer KernelDataSets are latched in wire(),
  per-update only the gpu_log descriptor and tracked_epoch mutate (six
  literal assemblies are dead). `begin_update(domains_count)` /
  `complete_update(activity)`; the end_update tail is merged into complete.
  The old run_preparation/run_completion*/end_update are REMOVED from the API
  (the bodies are kept as privates prepare_layer/complete_single/
  complete_interleaved — the phase order is not touched, re-binning = step 7).
- **A refinement against the letter of "two event points" (flag)**:
  refresh_activity() is called at the TICK BOUNDARY (head of update()/
  refresh()), and not at the end of the drain — a command and a step in ONE
  drain snapshot would otherwise give a tick on a stale gate. The recomputation is
  idempotent (a pure function of the host state, mutators — only
  events), the POD is fixed for the whole update; the heavy parts are gated by
  dirty flags (mech footprint — residency_dirty, fields — rect
  comparison, tools — event-driven refresh_layer_runtime).
- Salt counters moved into WSM: reactions update_index and mech
  update_index are incremented exactly on a live launch (the old
  sequences bit for bit; precedent tracked_epoch). A semantic
  nuance: the old mech counter ticked on graphics-refresh as well — the tests are
  headless, the golden is green; the new semantics "the salt grows with updates" is
  more honest.
- Mech: prepare_tick was split apart — the footprint/tick fields →
  refresh_runtime() (event-driven, residency_dirty); cooldown-flush +
  publish_mirror → enqueue_readback (update boundary; flush BEFORE
  publish preserves "not in the same update"); the drain-only decision became the
  conservative latch has_content() (bodies in any state ∨
  removals_pending ∨ tombstones); mark_removals_consumed() after
  begin (replaces reset-at-issue). Scene G of the mech scenario is marked as the
  MANDATORY v3.1 tripwire (the last body died → the next begin
  consumed the removals) — it is exactly this case, green.
- Fields: the lazy rebind from prepare_tick → refresh_runtime()
  (deactivation of both planes = the old nullptr protocol); the report
  blocked-once is preserved. A trap caught by fieldcore: a refresh in the
  drive's CONSTRUCTOR fired the report before the client's ClearLastError —
  the ctor-refresh is removed (the tick boundary covers it).
- Tools: mirror-publish → enqueue_readback; the runtime block
  is materialized in the ctor and refreshed only by mutators/the rebuild hook.
- Reactions: the catalog is init-fixed — the runtime block is assembled once
  in the constructor; active/update_index/thermal knobs are stamped by WSM
  on its per-update COPY.
- Exchange: wiring = {present, c, β} by value; ExchangeTickInput
  is assembled in WSM in place, debug atomics are read at the launch point.
- refresh()/pause = begin_update(+gather) literally; the begin signature
  does not accept activity — a pause physically cannot enable a system.

Step 6 gates: smoke 16/16, saveloadeq + all three goldens BIT-EXACT,
feature scenes thermo/selfgrav/fieldcore/coulomb/gravity/mech — PASS.
Commit: `236bf4e`.

---

## Step 7 — re-binning into six transitions (DESIGN, chosen before implementation)

Decisions within §2.8:

1. **Transition as data**: static tables in WSM —
   `TransitionDesc { name, requires, guarantees, groups[], repeat,
   layer_major }`; a group = an array `PhaseRecord { name, card
   (Once/PerLayer), gate method, launch method }` (WSM pointer-to-methods;
   per-update local PODs — in UpdateContext, assembled once per
   complete_update). Requires/Guarantees — debug asserts of the driver
   (m_world_state is tracked; "gather only on Prepared" becomes
   checkable — the snapshot is outside WSM, the assert by the state at the boundary
   begin/complete).
2. **repeat** — an attribute of a transition (Loop ×NARROW_PHASE_ITERATIONS).
3. **layer_major** — a TEMPORARY attribute of step 7 for Settle/Prepare
   (preserves today's order "the whole prep of layer 0 → the whole prep of layer
   1"); step 8 lifts it (group-major everywhere) + consolidates
   MechRefresh into a once record. Stage/Loop/Tail/TrailingSettle already
   execute in an order coinciding with group-major by the construction of the
   interleaved path (checked by the code at step 6).
4. **Ring**: Settle{[molprep+hook, RegistryRefresh+Scrub](per-layer)} →
   Prepare{ljprep(per-layer)} → Stage{SystemsPrep{thermostat,fieldsprep}
   (per-layer) → BasePairListBuild(per-layer)+SystemsPairListBuild+
   Exchange+Decision(by layers, as today)} → Loop×N{Zero(per-layer) →
   Accumulate{lj,hand,fieldsapply}(per-layer) → Couple{AccelExchange}
   (once) → Consume{integrate}(per-layer)} → Tail{Executor(per-layer) →
   λ-tick(per-layer) → Tunnel(once)} → TrailingSettle{[trailing prep+
   tunnel-hook](per-layer) → RegistryRefresh(once after both in the
   two-layer mode — as today: f-refresh after f-prep...) — verify the exact breakdown
   against the code at implementation, do NOT change the order}.
5. **Sanity "the number of launches did not change"**: a debug count — a counter
   at the PHASE_SYNC points or a CUDA hook; practical implementation: a local
   counter of launch records in the driver, printed in a debug run and
   compared with the pre-step reference on the same scenes (a log count).

## Step 7 — IMPLEMENTATION (outcome)

The ring — data: static tables `TransitionDesc { name, requires,
guarantees, groups[], repeat_narrow, layer_major }`; a group =
`GroupDesc { records[], count, sweep }`; a record = `PhaseRecord { name,
card, gate(ctx, layer), launch(ctx, layer) }`. The driver run_transition
with Requires/Guarantees asserts (m_world_state is tracked — the automaton
of part A is executable); UpdateContext is assembled once per complete_update
(the salt counters of reactions/mech also advance there); the begin context is
light (a mech copy without counters — a pause refresh does not eat salts).

Sweep modes of groups (both are legal linearizations of a permutable group;
the bit equivalence of each choice was confirmed by the gate):
- Loop: Zero(LayerInner) → Accumulate{lj,hand,fields,x-narrow-debug}
  (RecordInner — a per-layer chain, as before the ring) → Couple(Once) →
  Consume(LayerInner) — coincides with the interleaved order by construction;
- Stage: SystemsPrep{thermostat,fields prep}(RecordInner) → then the
  TARGET group-major §2.2: pairlist f,b → K1 f,b → X f,b → K2 f,b
  (was a per-layer chain; the layers are independent — bit for bit, the gate
  confirmed);
- Tail: Executor(LayerInner) → λ(LayerInner) → Tunnel(Once).

Two temporary scaffolds until step 8 (marked in the code):
- Settle+Prepare execute LAYER-MAJOR fused (the order "molprep L,
  refresh L, ljprep L" per layer — as before the ring; RegistryRefresh
  finalize=layer==1);
- TrailingSettle layer_major: the pair "prep L, refresh L" is preserved —
  the finalize-refresh reads the epochs of BOTH layers, a reorder here is NOT proven
  safe (exactly the case of an "undeclared edge" that
  step 8 must resolve when consolidating MechRefresh into once).

Sanity finding: the first variant of the gates (activity checks in the BODIES of the
hand/fields/thermostat records) gave records "firing" idle —
the gate got a layer parameter, the checks moved into the table; the counter
now counts only truly firing records. The counts matched the
analytical ones from the pre-ring structure: d0_star 68/update,
mech_tunnel 86, react_energy 39 — constant across updates.

Step 7 gates: smoke 16/16, saveloadeq + all three goldens BIT-EXACT
(the main gate of the core), fieldcore/coulomb PASS. Commit: `e80041c`.

---

## Step 8 — group-major prep + MechRefresh consolidation — STOP-AND-ANALYZE

Implemented (working copy, NOT committed): scaffolds removed, Settle =
molprep f,b → MechRefresh(once, finalize both layers), Prepare = ljprep
f,b, TrailingSettle = prep f,b → MechRefresh(once) → CollectDying(once).

**Gate result**: plain bit for bit ✓ (the rest of smoke, saveloadeq,
d0_star); the MAIN expectation of the step is met — the mech_tunnel and react_energy
goldens are green WITHOUT regeneration ✓✓. One divergence: mech scene E2
(the pin dies beyond the OPEN boundary), the assert "registry slot cleaned
(remove → 0)".

**Mechanism (uncovered to the bottom)**: the coupled twins move
bit-identically → the open boundary takes BOTH in one update →
after the consolidation the refresh honestly sees "both went stale" → DORMANT
(parking), not DYING → there is no auto-drain → remove(pid) returns 1,
the test expects 0. BEFORE step 8 this pair was detected BY ACCIDENT: the staggered
trailing (refresh f BETWEEN prep f and prep b) saw an asymmetric snapshot of
epochs (the front record went stale against the trailing anchor, the back record is still
fresh against the prep#1 anchor) → "exactly one went stale" → DYING. This is exactly
the "undeclared edge" from the step's rule. Meanwhile the constitution §1a
ALREADY declares the class: "zombie cases (both destroyed while resident) are
benign, a log marker, cured by RemoveMechObject" — the design argument
"nothing takes both twins in one update" is false precisely in open
worlds, and E2 is its counterexample.

**An incidental finding (MY bug of step 6, fixed in the working copy)**:
the begin context carried mech.update_index = 0 → the E4 parity of bit A in
the Settle-refresh was nailed to "front always" since step 6. NOT ONE gate
saw this (the goldens have no reactions+mech together; scene F after the
parity-agnostic reformulation is insensitive to a constant parity — the event is
single). The fix: begin stamps the CURRENT value of the
counter without advancing; complete stamps the same and advances — the parity is
consistent within an update, a pause refresh does not eat salts. A coverage hole
(the E4 half-speed is not tested) — a tripwire candidate.

**Question to the owner** (the step 8 commit held back): the fate of the E2 assert —
(а) bring the test to the letter of constitution §1a: the zombie is parked DORMANT,
the assert changes to "remove(pid) == 1 cures" (+ optionally a check of the
MECH_OBJ_DORMANT marker in the gpu log); or (б) declare the staggered
refresh a load-bearing edge (preserves the auto-drain of the boundary pair, but
blocks the §2.2 consolidation of MechRefresh-once forever). Recommendation —
(а): the consolidation brings the behavior TO the already recorded contract of the
constitution, the auto-drain was an accidental amplification; for open worlds
"energy/matter is not conserved by design" — and an orphaned registry
slot there is cured manually, as the constitution says.

**Owner's verdict (2026-07-14, spec → v3.3, `69cb1c6`)**: variant (а),
with a strengthened rationale — the case "both twins crossing an open boundary
together" is listed verbatim in tracked-spec §3 as a known benign
misclassification: the staggered anchors read the
TRANSIENT "exactly one went stale" and classified a PAIR loss as a
single one (DYING by definition — the loss of one); the auto-drain was a
side effect of the wrong classification. Step 8 does not weaken but
RESTORES the recorded contract. Variant (б) rejected (to perpetuate an artifact of
order). The §5.5 shift is entered in the spec; §1a of the constitution
received a canonical zombie example. E2 adapted WITHOUT the assert of id
reuse (a pair id is in quarantine forever — a documented
bounded leak, a 4k pool).

The parity fix of step 6 is raised to the INVARIANT §2.5 ("an idempotent begin does not
advance counters" — a consequence of the pause invariant, now recorded).
The E4 tripwire is approved: the leg "bit A of a live twin differs on
updates N and N+1" — the alternation is the very mechanism of the half-speed, without
reaction statistics; a separate commit within step 8. The insensitivity
of scene F to a constant parity — the price of the parity-agnostic
reformulation of step 3, the tripwire compensates it pointwise.

Step 8 gates: smoke 16/16 (E2 on the letter of contract §1a/tracked-§3),
saveloadeq + all three goldens BIT-EXACT WITHOUT regeneration. Commits:
`17c1df7` (step 8), `efbdd4c` (E4 tripwire, scene C2: front 1→0→1,
back 0→1, mech 102/102).

---

## Step 9 — cut-out of dead orchestration + synchronization of docs

- Comments mentioning prepare_tick/run_preparation/run_completion/
  hand_tick were swept across all sources (tick era → wiring era;
  snapshot_publisher, thermostat/fields phases, controllers, mech_state).
- Constitution → **v2.4**: §4 rewritten for the EXECUTABLE ring (the banner
  removed — the code matches part A); header updated.
- CLAUDE.md: the pipeline section rewritten for the ring/bracket/gates;
  the mech block (tunnel in the tail, the zombie class §1a), the reactions block
  (collision v2: decision in Stage, physics in Tail), the PairList vocabulary in
  structure/conventions; the lj/{prep,pairlist,forces} directories.

## PACKAGE 4A OUTCOME

The §3 ladder is passed in full (steps 0–9), all gates green. The orchestration
= the constitution, executed literally: the part A automaton — in the driver with
Requires/Guarantees asserts; the part B edges — group boundaries; lifetimes —
in types and signatures (two per-update arguments, lookup channels,
stable wiring); pause — a prefix of the ring by construction. Two
stop-and-analyzes (steps 3 and 8) uncovered and documented three
undeclared edges (§5.2а/§5.2б/§5.5) and one hidden executor bug (counters in
begin — now the §2.5 invariant). Tails left to the owner: push, Editor run. 4B — a separate
pass (parked questions in spec §4).
