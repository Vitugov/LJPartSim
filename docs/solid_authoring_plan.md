# Solid Authoring — implementation plan (assignment)

Status: **EXECUTED IN FULL 2026-07-28** (steps 1-5 = commits `1111a83`,
`02204bf`, `4c31678`, `b837b3d` + finalization; the report with gates and
revisions — `docs/solid_authoring_report.md`). Below is the original assignment.
The concept is agreed and recorded in
`docs/solid_authoring_design.md` (2026-07-28) — this plan IMPLEMENTS it,
do not revisit the architecture. The plan was checked against the code on 2026-07-28 (maps
of the spawn path and the bond machinery, reading BondRowScatter/WSM, the commit lifting О9
`1e8938e` — mech+bond already get along: the T1 gate "bonded ones do not jump",
ApplyRemovals = the common point of death).

**Step 0 (code reading + checks а-д) was DONE by the planning session
2026-07-28** — the results are folded into S1–S3 and into the step 0 block; no questions
for the owner arose, the executor's question window — only for mismatches with the live code.

The owner's Q&A is closed (2026-07-28):
- **Partner cleanup = OBITUARIES** (a single channel of death); the geometric
  classification "outside the skin → drop" is REJECTED (the skin holds bonds into
  unloaded domains; page-in transients).
- **A fresh bond_tag — for ALL runtime spawns in a bond world** (a behavioural
  change: spawned gas becomes bondable; it also unblocks
  "welding a pin into a crank" — a finding of the О9 commit).
- **RemoveMolecules moves to the leave_flags path ENTIRELY** (a single path
  for all worlds; +1 update of latency — accepted).
- **Batches with bonds are born MATURE** (λ=1, no intro ramp).
- **BondZone = a rectangle** (the thermo-zone pattern).
- **Zone duration = a constant**: `BOND_ZONE_UPDATES = 30` (constexpr in
  the bond config) — the zone is active for 30 updates from placement (formation gives one
  bond/molecule/round — one update is too little for a seam).
- CreateBond(A,B) does NOT exist; a separate SpawnBatch does NOT exist
  (SimAPI_SpawnMolecules is extended); one record per bond.
- The bonds×reactions friendship is the NEXT package; obituaries are designed
  GENERICALLY (future clients: reaction deaths, cluster tunnel).

---

## Working mode

- **The question window is at the start.** After reading the assignment the executor asks
  the owner questions; after the command "Go" («Поехали») — autonomous mode.
- **Does not match the code — revise it yourself**, recording it in the report
  (what did not match, files/lines, options, the choice, why).
- **Does not block — defer** (mark it, come back at the end).
- **A living report** `docs/solid_authoring_report.md` — from step 0.
- Micro-details (names, order of fields, private helpers) — decide yourself, note them.

## Goal

Tools for creating/removing bond solids (solid_authoring_design.md):

1. **Birth hygiene**: a fresh tag for all spawns in a bond world.
2. **Spawn with bonds**: `SimAPI_SpawnMolecules(..., bonds, bondCount,
   autoBonds)` — the body is solid from birth, thermodynamically quiet.
3. **A single channel of death + obituaries**: the three-outcome rule for
   the partner half (resolve → alive; miss+obituary → drop in the same
   update; miss without an obituary → sleep). RemoveMolecules is the first client.
4. **BondZone**: forced formation in a rect region, 30 updates
   (welding seams; booking is standard — "welding heats").

## Key decisions (S1..S5; a conflict with the code → a revision with a justification)

### S1. Birth hygiene: a tag for all spawns in a bond world

- **Today**: the spawn kernel (`Sim/domains/content/spawn_molecules_kernel.cuh:40-91`)
  does not write bond planes; the inductive invariant of the scatter's zero tail
  (`Sim/physics/bond/prep/1_bond_row_scatter_operation.cuh:139-168`)
  leaves spawn slots with tag=0 → "formation requires tags, spawn does not set them"
  (an О9 finding). There is NO stale garbage (CONFIRMED, step 0 item г) — S1 = a pure
  stamp, not a cure.
- **The tag is computed on the HOST** (a single code path with S2, where tags must be
  known before rows are written): a pure function
  `hash(bits of the birth position, world position of the domain, CPU ordinal, layer)`,
  0→1 remap — by the recipe of `birth_tag`
  (`Sim/domains/worldgen/bond_lattice_fill_strategy.cu:29-40`; move the hash
  out of the anonymous namespace into a common header `Sim/physics/bond/bond_birth_tag.cuh`,
  worldgen switches to it — bit for bit for worldgen is mandatory).
  The tag travels as a new plane of `SpawnBuffer` (`Sim/data_set/structures/spawn_buffer.h`),
  the kernel writes ONLY `catalog->bond_tag[slot]`. **liq is NOT written** (step 0
  item б: the zero tail is correct, the bake's birth rule initializes the anchor
  itself; `bond_birth_guard` is not touched — e_int=0 does not wake it).
- **mol_to_sites/site_to_mol/rows are NOT written by a spawn WITHOUT bonds**: Phase W of the
  scatter rebuilds the mappings wholesale for all `[0, n_post)`
  (`1_bond_row_scatter:171-181`) — by the time of the first resolve they are fresh.
- The gate `accessor.m_bond_off != 0` — plain worlds bit for bit (zero writes).
- mech payloads are spawned by the same editor (`mech_controller.cu` →
  `spawn_molecules(..., pair_id)`) → they get tags automatically;
  the tripwire "mech weld" from О9 stays (lifting it is up to the mech side).

### S2. Spawn with bonds: an extension of SimAPI_SpawnMolecules

- **Signature** (extern "C" has no overloads — it breaks, the PC wrapper is updated):
  ```c
  SimAPI_SpawnMolecules(const SpawnMoleculeRequest* requests, int count,
                        SpawnResult* results, int layer,
                        const SpawnBondRequest* bonds, int bondCount,
                        int autoBonds)
  // (nullptr, 0, 0) = today's behaviour bit for bit
  ```
- **`SpawnBondRequest`** in `Sim/SharedDefs/SpawnStructures.sdef`
  (regeneration + a new Sim.dll):
  `{int moleculeIndexA; int siteOrdinalA; int moleculeIndexB; int siteOrdinalB}`
  — indices into the requests array of THIS call; ONE record per bond, both
  halves are materialized by the library (normalization A<B, a duplicate = reject).
- **Validation** (host, API stage, before the inbox — SYNCHRONOUS, positions are known
  from the requests): indices in range; sites valid for the type; both types
  `bondable`; `σ_AB² < r² ≤ 4σ_AB²` (site positions = a pure function of
  {type, pose} through the substance catalog); capacity ≤ `BOND_PER_SITE_LIMIT`
  per site; dedup. `autoBonds` is mutually exclusive with an explicit list. Any
  error → **rejection of the WHOLE call**: status `SPAWN_INVALID_BOND` (a new code of
  `SpawnStatus`) to all results + a sticky error + return 0.
- **Atomicity of a batch with bonds (A NEW CONTRACT, document in
  sim_api.h)**: if at the owner stage ANY molecule of such a batch is not
  spawned — rejection of the WHOLE batch with a loud log (a half-body with dangling
  halves is unacceptable). Implementation (step 0 items а, д):
  - OOB / frozen skin — the editor's existing host checks
    (`domain_content_editor.cu:65-109`) → rejection BEFORE any kernels;
  - device-side capacities (the molecule pool `MOLECULES_LIMIT` + the row
    space: the tail of rows past the span of the last molecule + Σ of the batch's sites ≤ `SITE_ROWS`) — a **pre-flight kernel** for bond batches
    (per-domain flags, a synchronous readback on the owner thread — a cold
    path) → rejection before writing;
  - an atomic owner rejection is not visible to the client (statuses are optimistic
    as today), but is logged loudly.
  Ordinary batches (without bonds) keep per-molecule optimism
  and the quiet clamp as today.
- **auto mode**: the host runs the formation window `σ_AB² ≤ r² ≤ 2σ_AB²` over
  all pairs of SITES of the batch (N is small — a flat loop), emits the same list of pairs.
- **Maturity**: a batch with bonds is born mature — a flag in SpawnBuffer,
  the kernel writes λ=1 instead of intro (`spawn_molecules_kernel.cuh:81-85`);
  the invariant "bonded ⇒ mature" is preserved. Do not raise the `ramp_possible` latch
  for such batches.
- **Writing rows** (batches with bonds only): the kernel writes partner rows +
  `mol_to_sites`/`site_to_mol` of the OLD layout for spawn slots (otherwise the
  next preparation phase's scatter will not carry them away — it stages by
  `site_to_mol[r] → owner`, `1_bond_row_scatter:115-120`). The row allocation
  is DECIDED (step 0 item а): the layout is packed in slot order → the tail =
  `mol_to_sites[n_prev−1].start + .length` (a device fact, an empty domain → 0),
  the batch appends rows sequentially by CPU ordinals (determinism);
  capacity is guaranteed by the pre-flight.
- **Energy**: birth = baseline, NO booking (the worldgen precedent);
  `bond_birth_guard` is deliberately bypassed for batches with bonds (e_int=0 +
  bonds = a legal birth) — to be reconciled with the tripwire (step 0 item б).

### S3. A single channel of death + obituaries + RemoveMolecules

- **The channel**: any departure from the world = leave_flags → the standard preparation phase/scatter.
  The old kernel `remove_molecules_kernel.cuh` (swap-with-last,
  bond-unaware) is DELETED; `RemoveCommand` is no longer executed
  on the drain — the owner accumulates pending rects (cap `REMOVE_RECTS_PER_UPDATE`,
  constexpr) and feeds them to the preparation phase.
- **The rect-remove op** — at the common point of death: an ApplyRemovals-class hook
  inside `molecules::PreparationPhase` (AFTER Transfer, BEFORE the chunk sort —
  `world_simulation_manager.cu:194-205`; CollectLeaving reassigns
  the flags, so earlier is impossible). The predicate: COM in rect ∧ NOT frozen skin
  (the existing rule) ∧ NOT a mech payload (tracked_id != 0 — mech matter
  is removed only by mech). It sets leave_flags + publishes obituaries.
- **Obituary**: a per-domain transient buffer of tags in `BondWorkspace`
  (`BOND_OBITUARY_CAPACITY` constexpr, generous). The publication order is
  an atomic append (the order in the buffer is NON-deterministic, this is legal:
  consumption is only a membership test). **Overflow determinism**:
  on overflow a per-domain flag is set + a loud gpu_log marker
  `BOND_OBITUARY_CAP`, and the prune of this update IGNORES the domain's list
  entirely (all misses → sleep) — the degradation is soft and deterministic
  regardless of whose tags made it into the buffer.
  The helper `bond::publish_obituaries(domain, mol)` reads the rows of the dying one
  by the OLD layout (`mol_to_sites` is valid until the scatter) and puts
  the partner tags. Publication points (all points of death; step 0 item в):
  1. the rect-remove op (this package);
  2. mech `ApplyRemovals` (`Sim/physics/mech/apply_removals_operation.cuh` —
     the `MECH_BONDED_REMOVAL` point from О9; the energy mark stays);
  3. `0_prepare_transfer_operation.cuh` — THREE branches: open-boundary exit
     (`:112-115`), the loss "a direction without a receiver" in a closed world
     (`:165-180`, MOL_LEAVE_NO_RECEIVER — publication in the same cold
     branch), overflow of the source's leave list (`:118-126`,
     CAP_OVERFLOW_LEAVE_LIST);
  4. the drop of an arrival on overflow of the receiver's pool
     (`1_bond_row_scatter:219-226`, the `presort >= MOLECULES_LIMIT` branch —
     rows in the peer out-buffer);
  5. (future clients, NOT this package: reaction deaths, cluster
     tunnel — keep the helper's API generic).
- **Consumption**: mutual prune MARK, the dictionary-miss branch
  (`2_bond_mutual_prune_operation.cuh:145-147`, `resolve_tag < 0`):
  the tag is in the obituaries of its OWN + 8 neighbouring domains → DROP (into the prune mask);
  otherwise — sleep, as today. The phantom branch (`:153-155`) stays sleep
  (paging). The lookup is a linear scan of small lists (the miss branch is rare).
- **Buffer lifecycle**: the append window = after prune(N) until prune(N+1)
  (the publications of Settle(N+1) AND TrailingSettle(N) accumulate together); prune
  reads and RESETS. Forces by a dead partner are impossible by the construction
  of the ring (packs are built after prune).
- **Energy**: death = an external event, the partners' deposits stay
  (design doc §7); there is no separate booking.
- **Semantics of RemoveMolecules** (document in sim_api.h): the removal
  fires in the preparation phase of the NEXT update (+1 update versus the old
  "between ticks"); it removes the bonds too; partners are cleaned in the same update.

### S4. BondZone: forced formation in a region

- **API**: `SimAPI_AddBondZone(x1, y1, x2, y2, layer) → 1|0` (sticky
  reject: not a bond world, outside the active zone). The command `BondZoneCommand` in
  the inbox (the `ThermoZoneCommand` pattern, `command_inbox.h:75-86`).
- **Host state**: modelled on `ToolsController::LayerState`
  (`tools_controller.h:112-150`): rect + `remaining = BOND_ZONE_UPDATES`
  (constexpr in `bond_wca_config.h`, **default 30**); the owner decrements
  once per update, zero → the zone dies. Resolved into a per-domain device list
  of zone stamps (event-updated + re-resolve on rebuild of the active set —
  a subscription like the thermostat's). Where to put the state — ToolsController next to
  the thermostat zones OR a mini-controller of bond zones: decide on the spot, note it.
- **Action** (two touches of formation):
  1. the launch gate of the notes kernel: `bond_formation != 0 OR the zone stamps
     are non-empty` (`world_simulation_manager.cu` REC_BOND_PREP + the gate
     `data.bond_formation`, `bond_preparation_phase.cuh:57-60`);
  2. in `1_bond_formation_notes_operation.cuh` the zone override disables
     ONLY the liq gates (`:148`, `:196`, `:197`) for pairs whose **both
     molecules are in the zone** (computable symmetrically by both sides — both
     positions are in the kernel). Maturity, the r² window, capacity, bondable, dedup,
     mutual-argmin — IN FORCE.
- **Energy**: booking is STANDARD (the δ deposit `3_bond_resolve_fused:401-409`,
  the symmetric δ<0 refusal is kept) — welding heats the seam, this is a feature.
- One bond/molecule/round × 30 updates = the seam gets fully welded; an under-welded
  seam in exotic cases — a repeated command (document it).

### S5. Cross-cutting gates

- **Determinism**: tags = pure functions; zone stamps = the command
  schedule; obituaries — set semantics of consumption + a canonical order
  of publication; spawn — CPU ordinals. The determinism smoke is green after
  EVERY step; bondstorage determinism (bonds in the D1 scope) is mandatory.
- **Energy**: NVE closure by the meter on spawn scenes (birth is free —
  zero drift) and on zones (deposits are visible, the closure converges).
- **The save does not change**: obituaries/zones/pending rects are transient and
  host state, no persistence; goldens are not under threat (check `golden
  check` + `saveloadeq` anyway).

## Order of steps (= order of commits; the tree is green after each)

0. **Code reading + checks — DONE 2026-07-28 by the planning session**
   (the owner's decision: do not leave it to the executor). Results (folded into
   S1–S3 above; the executor MUST read this block before step 1):
   - (а) **Rows are packed in the order of molecule slots** — Phase P of the scatter
     builds spans by an exclusive scan of the sites of the SORTED content
     (`1_bond_row_scatter:79-95`, `lj_counts->get_lj_count`), Phase W
     writes `mol_to_sites[j] = sh_new_rows[j]` → the old layout is also
     packed. The tail of the row space = the span of the last molecule
     (an empty domain → 0), computable device-side; spawn rows are appended
     to the tail in the order of CPU ordinals (determinism). The capacity mirrors
     the domain's existing LJ site budget (`SITE_ROWS =
     lj::PER_DOMAIN_LIMIT`) — checked by the pre-flight (see S2).
   - (б) **A spawn does NOT write liq** — liq₈ has no unborn state, birth
     is detected by the bake via "e_int == 0 ⇔ birth ledger"
     (`bond_birth_guard.cuh:8-24`): a spawn writes e_int=0, the zero liq from
     the zeroed tail is correct, the anchor is initialized in the first bake
     honestly (a cold bonded body → liq=0 = the bottom, semantically right).
     **`bond_birth_guard` IS NOT TOUCHED**: it catches only a HOT birth
     (e_raw != 0), our batches with e_int=0 do not wake it — there is NO conflict
     "birth with bonds vs the tripwire" by construction.
   - (в) **THREE points of death in transport, all in one kernel** —
     `0_prepare_transfer_operation.cuh`: (1) open-boundary exit (`:112-115`,
     the flag is set, the slot is not reserved → the sort throws it out); (2) the closed-world
     loss "a direction without a receiver" (`:165-180`, MOL_LEAVE_NO_RECEIVER,
     diagonal corners); (3) overflow of the source's leave list
     (`:118-126`, CAP_OVERFLOW_LEAVE_LIST — the flag is set, there is no slot →
     the molecule is LOST). Plus a fourth — the drop of an arrival in the scatter
     (`1_bond_row_scatter:219-226`). The list of publication points in S3 is updated.
   - (г) **There is NO stale garbage in spawn slots — confirmed**: the inductive
     invariant of the zero tail (`1_bond_row_scatter:139-168`, comment
     (b)) + a spawn appends at `molecules_count = n_post` of the last
     scatter; T2 arrivals are sorted by the trailing preparation phase BEFORE the next
     inbox drain. S1 = a pure stamp, there is no garbage cure.
   - (д) **SpawnResult**: statuses are optimistic, owner-side results are
     scratch (`Sim.cu:334-355`, `main_controller.cu:448-456`). The contract
     of a batch with bonds: full bond validation — SYNCHRONOUSLY at the API stage
     (positions are known from the requests) → an error = the new status
     `SPAWN_INVALID_BOND` to all + a sticky error + return 0; owner stage:
     OOB/frozen-skin are checked host-side BEFORE the kernels
     (`domain_content_editor.cu:65-109`) → an atomic rejection of the batch is cheap;
     device-only capacities (the molecule pool + the row space) — a PRE-FLIGHT
     kernel (see S2) with a synchronous readback on the owner thread (a cold path);
     an atomic owner rejection is NOT visible to the client (optimism as today),
     but is logged loudly.
1. **S1 birth hygiene**: the hash into a common header (worldgen bit for bit!),
   the tag plane in SpawnBuffer, writing tag(+liq) in the spawn kernel.
   GATE: smoke; bondstorage; plain worlds self-variance bit for bit; a new
   test section — spawned gas in a bond world condenses by formation
   (it used to be dead); worldgen goldens/fixtures bit for bit.
2. **S2 spawn with bonds**: SpawnBondRequest.sdef + signature + validation +
   atomicity + auto + a mature batch + writing rows; the PC wrapper.
   GATE: scene solidauth: a hex body — the bond graph by dump (LBND) EQUALS
   the requested one; the body does not fall apart cold for ≥1000 updates; stiffness
   (the hex does not fold); NVE closure (birth is free); a reject matrix
   (window, capacity, bondable, duplicates, atomicity); determinism ×2;
   C# compilation.
3. **S3 the death channel**: the rect-remove op + obituaries (buffer, helper, 4 points
   of publication) + the prune branch + deleting the old kernel + the +1 update semantics.
   GATE (the test is MANDATORY — the owner's decision): removal of bonded molecules
   in an active zone → the partners' halves vanish in THE SAME update
   (partner_count, capacity freed — LBND dump), the catalog is consistent;
   **a control branch**: paging of the same body → the halves SLEEP and
   are restored on return (the existing bondstorage scenarios
   are green); mech-decay of a welded payload → the obituary cleans (the marker
   MECH_BONDED_REMOVAL stays); obituary overflow → a log, no
   non-determinism; smoke + determinism ×2; plain worlds: removal works
   (+1 update), self-variance bit for bit.
4. **S4 BondZone**: the command + host state (30 updates) + resolving stamps +
   the launch gate + the zone override + API + the PC wrapper.
   GATE: a welding scene — two spawned bodies butt-joined, a zone on the seam → the seam
   is welded in ≤30 updates (bond count), the heat is deposited (the meter
   sees it, the NVE closure converges); the zone works at formation=0; outside
   the zone formation is NOT forced; the zone survives a rebuild (a camera pan);
   determinism ×2; smoke.
5. **Finalization**: CLAUDE.md (the ring: the formation gate "|| zones", the prune branch
   of obituaries, the death channel; the API list), amendments to the design docs,
   a proposal on SMOKE_SET (solidauth?) to the owner, a return to the deferred items,
   the final of the report.

## Verification

- **Smoke set** (the full current SMOKE_SET, from `x64\Release`) — after
  steps 1, 2, 3, 4.
- **Determinism**: the determinism triple + bondstorage determinism after
  every step with physics (1-4); plain self-variance after 1 and 3.
- **Goldens**: `golden check` of all names after 1 and 3 (spawn/removal do not take part
  in goldens — a delta = a regression; the save format does not change).
- **Perf**: ncu is not required (spawn/zone/obituaries — off the hot path);
  the disabled-delta of the scatter/prune (a bond world without deaths/zones) — ncu Duration
  ≥4 runs, expectation ≤ noise; wall-clock of scenes S2/S3 into the report.
- **Soak**: ≥1 min wall-clock — spawning bodies + zones + removals in a loop +
  compute-sanitizer on top.

## Files

```
Creation (= registration in Sim.vcxproj + .filters, mirroring the directories):
Sim/physics/bond/bond_birth_tag.cuh            # tag hash (moved out of worldgen)
Sim/physics/bond/bond_obituary.cuh             # buffer + publish/lookup helpers
Sim/domains/content/remove_flag_operation.cuh  # rect → leave_flags (+obituary)
SimTests/scenarios/solidauth_test.cu           # scenes S1-S4
docs/solid_authoring_report.md                 # living report

Edits:
Sim/core/configs/bond_wca_config.h             # BOND_ZONE_UPDATES=30, OBITUARY_CAPACITY, REMOVE_RECTS_PER_UPDATE
Sim/SharedDefs/SpawnStructures.sdef            # SpawnBondRequest (regeneration!)
Sim/data_set/structures/spawn_buffer.h         # planes: tag, mature, bond rows
Sim/data_set/structures/bond_workspace.h       # obituary buffer
Sim/domains/content/spawn_molecules_kernel.cuh # tag/liq/λ=1/rows
Sim/domains/content/domain_content_editor.h/.cu# staging, atomicity, hash
Sim/domains/content/remove_molecules_kernel.cuh# DELETED (single channel)
Sim/domains/worldgen/bond_lattice_fill_strategy.cu # switch to the common hash (bit for bit)
Sim/physics/bond/resolve/1_bond_formation_notes_operation.cuh # zone override
Sim/physics/bond/resolve/2_bond_mutual_prune_operation.cuh    # obituary branch
Sim/physics/bond/prep/1_bond_row_scatter_operation.cuh        # obituary on dropping an arrival
Sim/physics/bond/bond_preparation_phase.cuh    # formation gate "|| zones"
Sim/physics/mech/apply_removals_operation.cuh  # obituary publication
Sim/physics/kernel_data_set.h                  # zone stamps / obituary inputs
Sim/physics/world_simulation_manager.cu        # hooks: rect-remove, gates
Sim/orchestration/controllers/command_inbox.h  # BondZoneCommand, spawn extension
Sim/orchestration/controllers/main_controller.h/.cu # dispatch, pending rects, zones
Sim/orchestration/controllers/tools_controller.*    # (if zones are here) stamps
Sim/orchestration/api/sim_api.h/.cpp, Sim.h/.cu     # signature of SpawnMolecules, AddBondZone
SimTests/main.cpp                              # the solidauth command
ParticleCraft (companion)                      # wrappers SpawnMolecules/AddBondZone
```

## ⚠️ Build — firmly confirmed pitfalls

- **Stale kernels**: ANY edit of a `.cuh`/header → touch the instantiating `.cu` files
  (`Sim/physics/world_simulation_manager.cu` + `SimTests/kernel.cu` /
  `solidauth_test.cu`) BEFORE `/t:Build`; verify by `ptxas -v`.
  An edit of `.sdef` / `spawn_buffer.h` / `bond_workspace.h` /
  KernelDataSet — a full Rebuild.
- MSBuild strictly VS2022 (NOT vswhere/VS18):
  `"C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release /p:Platform=x64`
- Smokes — from `x64\Release`. Remove-Item separately from Program-Files paths;
  do not kill other people's processes.

## Executor's report (mandatory, kept as you go)

`docs/solid_authoring_report.md`: a chronology by steps (commit, the actual
outputs of the gates — what failed, as it is); ALL forks/revisions against S1–S5 and
the design doc (files/lines, options, the choice); the step-0 checks (а)-(д) with
results; deferred items; micro-details; the final block — status of steps,
the perf measurement, the list of commits, the acceptor's checklist.

## Commits

Directly into master, by steps, short messages following the pattern of the history
(`bond: authoring step N — ...`), WITHOUT Co-Authored-By and attribution trailers.
Do not push without the owner's command.
