# Energy meter — implementation plan

**Status: v1 + v1.5 FULLY IMPLEMENTED** — v1 on 2026-07-15 (6 commits
ee64957..calibration, stock chemistry 2a5c4e2+, variant B 2045597), v1.5
on 2026-07-16 for BOTH systems (4 commits f565a31/2637a8c/d1c5509/1.5d —
u_grav and u_coulomb are live, the floors are measured, the field NVE bars are calibrated,
see §C). All gates green, `energymeter` is in SMOKE_SET.
Next, per the owner's frame: **v2 (sources: thermostat/hand/mech)**.

Step 0 (2026-07-15): the §13 checklist was passed BY THE CODE, the field items (v1.5)
were laid out according to the actual structure of `Sim/physics/fields/`, the questions to the owner
are closed (§D). The frame (owner): v1 → v1.5 → v2, the v1 gates are green before v1.5 starts.

Basis: `docs/energy_meter_design.md` (the registry of 20 decisions §11 — not
revisited by this plan). Here — only the facts of the code, the decisions that follow from them
and a detailed ladder.

---

## A. Checklist §13 — verdicts by the code

### П.1 — Insertion point in ring 4A

The ring (`world_simulation_manager.cu`): `RING_COMPLETE` = Stage → Loop → Tail →
TrailingSettle; Stage = the groups `{thermostat, fields.prep}` → `base_pairlist` →
`systems_pairlist` → `exchange` → `decision` (STAGE_GROUPS,
world_simulation_manager.cu:470). The Verlet build = group 2 of Stage; narrow = Loop.

**Plan decision**: the energy meter = a NEW group in STAGE_GROUPS **right after
`REC_BASE_PAIRLIST`** (before systems_pairlist/exchange/decision),
**Sweep::RecordInner** (the full M→P→Finalize chain of a layer, then the next
layer — a per-layer separation, owner 2026-07-15), PerLayer records:
`{M-pass, P-pass, Finalize}`. NOT ONE energy meter kernel works with two
layers at once (Card::Once is not used); the Finalize of a layer pushes the W record of
ITS OWN layer. This is literally "between the Verlet build and narrow", the P-pass gets
a fresh BasePairList, K0/K1/X/K2 are not needed by the energy meter.

**A fact that is not in the doc**: the thermostat goes at the HEAD of Stage — EARLIER than the Verlet
build (STAGE_GROUPS group 1). It is impossible to stand before it (the point must be after the
build). So with the thermostat on, the measured KE = the start of the update + the thermostat kick of this update.
In plain (the main gate mode) — exactly the canonical state. The exchange X1/X2 and decision
have NOT YET run at the chosen point.
→ question to the owner Q2 (§D).

Gating on the model of reactions: `SystemsWiring` receives
`const energymeter::EnergymeterTickInput*` (wired once), the drive gate =
`wiring != nullptr && activity.energymeter` — the stride counter lives at the
controller, the drive receives a ready bit in `UpdateActivity`. False = zero
launches (a type-2 record, bit-for-bit).

### П.2 — Freshness of the LJ sites at the point ✅

Between the tail of the lj prep (`UpdateLJPositions`) and Loop NOBODY writes positions:
the thermostat writes only velocity/angular_velocity (`thermostat_apply.cuh:75-76`,
confirmed also by the comment at REC_SYSTEMS_PREP: "fields prep reads only
positions"), the fields prep writes only its own grids/caches, the exchange — velocities and
e_int, the decision — verdicts. The UpdateLJPositions substep is NOT needed — the 3rd revision
of the point is confirmed.

### П.3 — P-pass and the frozen skin ✅ (no special handling needed)

The LJ path does not know about the skin at all: BuildBasePairList and LJInteraction walk ALL
dom sites as owners (`build_base_pairlist_operation.cuh:101`,
`lj_interaction_operation.cuh:161-236`), there is no Newton-3rd-law scatter — each
pair is visited FROM BOTH SIDES (the comment :228-231). So ½ from each
side gives a weight of 1 automatically, including active–frozen and inter-domain pairs.
The P-pass copies the LJInteraction walk unchanged.

**A related fact**: the freeze is a pure predicate (`frozen_skin.cuh`), the molecule's
state is NOT touched: v stays in the data, the integrator simply skips
(`molecules_integration_operation.cuh:103`). The design doc in §4.1 says
"(v=0 — the contribution is potential only)" — this is WRONG and contradicts its own §9.2
("the velocity stays in the data"). The M-pass by the §2.4 rule (no neighbour topology
at all) reads the stored v for everyone → the frozen ones carry a CONSTANT phantom
KE (v is frozen, the contribution does not change in time, the drift gate is indifferent).
→ a doc fix, Q3 (§D).

### П.4 — inverse_moment of single-site ones ✅

Exactly `0.0f` ("0 disables torque",
`molecule_type_inverse_moment_of_inertia_builder.h:9-13`). The e_kin_rot column:
`inv > 0 ? 0.5f*ω²/inv : 0` — the guard is mandatory, there is no division by zero.

### П.5 — The source of min(λi,λj) ✅

`LjTypeLambda{lj_type, lambda}` is written ONLY by the lj prep
(`4_build_lj_type_lambda_operation.cuh:87,98`), valid for the whole update; it is read also by
the force kernel (`lj_force_math.cuh:42`, `fminf(λi,λj)`). At the measurement point the
P-pass reads THE SAME bytes that the first LJ pass of Loop will read — a perfect
match with the applied force. (The λ tick goes in Tail — already after the point; the prep snapshot
is correct.)

### П.6 — The capacity of the active set ✅

`igw::config::ACTIVE_DOMAINS_MAX_COUNT = 8192` (igw_config.h:17) = the per-layer
ceiling; the runtime number is `domains_count`, an argument of the phase. Storage — PER-DOMAIN
in DomainWorkspace (the C0 constraint item 2, no separate buffers): ~10×int64 per
slot ≈ 80 bytes — negligible. Zeroing the stock fields — at the head of the M-pass
(one block per domain zeroes its fields before accumulation) or by a micro-kernel
before M/P on the sim stream — the executor decides.

### П.7 — A channel on the gpu_log rails ✅ (+ 2 decisions)

The machinery (`gpu_log_session.{h,cu}`, `gpu_log_desc.cuh`): a device buffer of
32 B records (code/tick/block/thread + 4×u32 payload) + tail/dropped, push =
atomicAdd+drop-new; its own non-blocking stream; an ordering event on the sim stream
(L11, D2-proof); ping-pong detection without a per-frame stall; a pinned copy on
drain.

- **(а) Format**: 4×u32 payload = 2×int64 per record. A layer's W record ≈ 21
  int64 values (7 stock + de_rules/n_events/saturations + context) →
  ~11-14 entries per layer per tick; `code` encodes (the W type + the part index),
  `tick` = update; the decoder assembles per the contract. Finalize — one block per
  layer, the push from thread 0 serially → the order in the buffer is deterministic (both
  finalizes are sequential on the sim stream) → the file is byte-for-byte reproducible.
- **(б) Drain/order**: detection lags by a frame (by design, without a stall) —
  records are not lost (the tail is reset only in do_flush); the drain takes the
  buffer WHOLE behind the ordering event → ticks get into the file whole and in
  order. The final flush — in SetEnergyMeter(0) and in shutdown. Drop-new on
  overflow WOULD KILL a record — the channel capacity is set with a margin
  (64K entries ≈ 2 MB ≈ >2000 ticks at stride=1 between drains, given an actual drain
  every ~2 ticks) + a loud marker into the file when dropped>0.
- **(в) Cost**: the buffer+pinned mirror+stream — a trifle. The configuration path:
  `SimAPI_SetEnergyMeter` → inbox (the SetGravity precedent: sim_api.cpp:294 →
  main_controller drain :468-486) → `EnergymeterController` applies at the
  update boundary (open/close the file, stride, flow reset).
- **An interpretive decision on registry No. 18**: do_flush is hard-wired to the CPU logger →
  we parametrize the SINK of GpuLogSession (default = the CPU logger, the energy meter's
  instance = a file writer of W lines). The whole delivery path
  (buffer/ordering/detection/drain) is reused without duplication. → Q1 (§D).
- **Flag**: `PC_GPU_LOG_ENABLED` = 1 in both Debug AND Release (a stub only with
  an external /D=0). With the stub SetEnergyMeter(stride>0) is rejected loudly. → Q1.

### П.8 — u_ext and the skin ✅

The kick: `acc += gravity` at FULL force, WITHOUT λ (molecules_integration_operation.cuh:118-121)
— bypassing clamp_acceleration, this is an acceleration (mass-independent) → the force m·g,
the potential −m·(g·r) is correct. The frozen ones are not integrated at all → their u_ext is
a constant offset. The formula of column 4 is confirmed as is.
### П.9 — The P-pass contribution clip ✅ (+ a refinement of the antiderivative)

There is no clip of the RAW pair force — there is a distance floor `tech_min_distance = 0.3σ`
(`lj_force_math.cuh:51-62`); the acceleration clips live in encode_accel
(on the SUM per molecule, not per pair). By the §4 rule u_lj must mirror the floor:
at r < 0.3σ the force is constant → the antiderivative continues LINEARLY
(`u(0.3σ) + F(0.3σ)·(0.3σ−r)`), not by the textbook 1/r¹². U(0.3σ) ~ 8.6e6·ε —
int64 at a quantum of 2⁻²⁴ holds it with a margin. Plus a safety clip of the pair
contribution (the constant `METER_PAIR_U_CLIP` in `energy_config.h`, at the level of the family
DELTA_E_LIMIT/E_EVENT_MAX_BOUND) + a gpu_log saturation marker — not silently.

### П.10 — Reaction counters ✅

The commit point was found exactly: `collision_tail_execute_kernel` (serial, one block
per domain, thread 0), `++committed` at :272 (fusion) and :425 (fission);
`rule.delta_e` is in scope (:213/:413); `domain_idx = blockIdx.x` (:152) — no new
plumbing is needed. The final flush pattern already exists: atomicAdd into
`tick.event_counters` (:531-534). Storage — the meter section of the workspace (the executor
already has KernelDataSet → `data.workspaces`, C0 item 3); only a gate flag "the energy meter is on"
is added to `ReactionsTickInput` (the flag precedent —
`energy_enabled` reactions_state.h:61), not pointers. ΔE is a float in
energy units (`DELTA_E_LIMIT = 1e6`), quantized to 2⁻²⁴ on the spot.

### П.11 — Thermal fission (E4) ✅ (+ a booking rule)

The same executor: `VERDICT_KIND_FISSION_THERMAL` goes through Pass 2 together with
ordinary fission (:409-411), the commit is in the same place (:425). BUT: the thermal channel pays
`e_cost = rule.dissociation_energy` from the parent's buffer (:470-471, the pool
:490-492) — e_cost leaves E_total and delta_e arrives. **Booking**:
`de_rules += delta_e − e_cost` (e_cost≠0 only for thermal) — otherwise the balance with
thermal fission is open. → Q6 (§D, confirmation).

### П.12 — Universality of §2.4 ✅

The energy meter kernels read: the Domain SoA (position, velocity, angular_velocity,
type, e_int), the win arrays of the lj prep (LjTypeLambda, site positions, BasePairList),
lookups (mass, inv_moment, σ/ε). Not one field of the optional systems; (gx,gy)
for u_ext travel as host arguments of the kernel. The scenario configurations of §10.1:
plain = bit tests (the observer is invisible + files byte-for-byte); +exchange E2 /
+reactions E1 = column sanity (the E_total invariant of the exchange, the de_rules reconciliation);
fields/thermostat/hand = a map + a fingerprint, without a balance.

### П.13 — Context fields of the record ✅

**Decision: as arguments of the finalize kernel** (not mixed in at drain): the drain
is deferred/asynchronous — the association "context↔tick" on the host would require
ring booking by ticks; arguments make the record self-sufficient in the buffer.
The sources of the values: sys_flags — a host snapshot of the drive's gates (activity + wiring
presence, as make_context:623-659 collects them); β/c — the exchange settings of the
wiring; G — FieldsController (m_g); (gx,gy) — PhysicsConstantsChannel;
stride — its own; the zone rectangle + n_domains — constant_active_bounds
(the precedent fields_controller.cu:258); n_molecules — summed by finalize on the
device. Float scalars in an integer file — a bit-cast to u32 (exact,
byte-comparable). → Q4 (§D).

---

## B. Field potentials (v1.5) — a map by the code

The force path is laid out; the load-bearing anti-double-counting rule holds
automatically if the φ builders reuse THE SAME split functions and constants:

| Seam | Near | Far | Shared constants |
|---|---|---|---|
| Coulomb pair↔grid | pair kernel ×S(r) (coulomb_pair.cuh:140) | table ×(1−S(r)), zeros at r<r_switch (field_kernel_table.h:102-103) | r_pair (6.0 default), SWITCH_START 0.6 |
| Gravity grid↔COM | table ×T(r) (field_kernel_table.h:58) | quarter-far ×(1−T(r)) (gravity_domain_com.cuh:139) | GRID_CUT_RADIUS 75, TAPER_START 0.85 |

Facts:
- The `field_kernel_table.h` tables are indexed by the cell OFFSET Δ (not by the radius),
  (2K+1)², the self-cell = 0 in the table itself; softening/taper/switch are baked into F.
  Both p=1/p=2 of gravity are built in the FieldsController constructor
  (fields_controller.cu:86-97), Coulomb :154-158 — the φ tables are built IN THE SAME PLACE.
- φ(Δ) = a numerical radial integral of the force law WITH the taper (the same
  helpers `table_outer_taper`/`coulomb_pair_switch`), a scalar float table.
- **Grid energy**: a second (scalar) convolution of the sources with the φ table →
  the φ grid; the molecule's U contribution = ½·m(or q)·bilinear(φ grid) — the sample kernels
  mirror sample_gravity/sample_coulomb; ½ removes the double counting, self-cell=0
  is consistent. It runs only on a stride tick.
- **Coulomb near**: a U walk over ChargePairList (NOT the LJ lists!) — a separate part of the
  P-pass modelled on coulomb_pair_kernel, the antiderivative of the capped law ×S(r).
- **Gravity**: there is NO pair tier AT ALL (LJ owns the near field, F11-R4)
  — the formula of column 6 in the doc ("near-pair + grid + COM-tier") shrinks
  to "grid + COM-tier". → a doc fix, Q5 (§D).
- **COM tier**: the antiderivative of the window function (1−T(r)) of the softened law —
  the same numerical baking; the eval point = the COM of the quarter (the same as for the force).
- A caveat: CIC splat + bilinear sample ⇒ discretely the E grid ≠ −∇(φ grid)
  exactly; the remainder = grid noise, it enters the calibrated floor of the gate (fields are
  outside the bit guarantee anyway).

---

## C0. Hard constraints on the executor (owner, 2026-07-15)

The plan is a contract for the executor (this thread or a separate task). A violation
of any item without a report is a review-stopping factor.

1. **Pair-walk kernels — modelled on `lj_interaction_operation.cuh`**: staging
   of the window arrays into shared (site positions, LjTypeLambda, partner words),
   a walk over the ready lists, a scalar output via a block shared reduction →
   one int64 record per block. For LJ (the P-pass) the scheme fits perfectly — this is a
   REQUIREMENT. For Coulomb (v1.5, a walk over ChargePairList) — harder (a different
   window structure; the model is the fused refresh in `coulomb_pair.cuh:90-118`):
   try to keep the same approach; if it does not come out clean — a report to the owner
   before implementation.
2. **DO NOT breed separate GPU buffers** (hard). All intermediate
   per-domain data — per-domain in DomainWorkspace: fields in `DomainWorkspace`
   itself (offset 0, always exists — ideal for §2.4) or a separate section
   by the precedent of `workspace_layout.h` (D4b). This includes:
   the stock accumulators (7×int64), the flow counters (de_rules/n_events),
   the molecule count for finalize. THE ONLY exception (approved by decision
   No. 18 + Q1): the device buffer of the CHANNEL of the second gpu_log session (this is the delivery
   path, not intermediate data). If something does not fit this rule — a
   MANDATORY report of the situation and a question to the owner, no improvisation.
3. **Make do with the existing `KernelDataSet`s** — do not breed new datasets.
   The accumulators in the workspace are reachable via `data.workspaces` without new
   plumbing (this is what makes item 2 natural). The host scalars of the tick (the flag of
   the measurement tick, (gx,gy), the finalize context) — a by-value tick POD
   as a kernel argument, by the precedent of `ReactionsTickInput`
   (`collision_tail_execute_kernel(KernelDataSet, ReactionsTickInput, ...)`).
   Reaction counters: the executor already has KernelDataSet → writes into the
   meter section of the workspace directly, only a gate flag is added to `ReactionsTickInput`
   (not pointers).
4. **File placement**: ALL measurement kernels — in
   `Sim/physics/measurement/` with the filter `physics\measurement` in
   `.vcxproj.filters` (owner, 2026-07-15; future measurement kernels
   settle in the same place). The state/phase files of the energy meter live there, and not in
   a separate energymeter/ directory (a fix of §9.1 of the design doc — commit 6).
5. **The overwrite-before-aggregation rule** (owner, 2026-07-15): all
   stock fields of the meter section of the workspace are COMPLETELY rewritten on the
   measurement tick (zeroing at the head of the M-pass + recomputation from the current data) BEFORE
   Finalize aggregates over domains — freshly arrived domains give fresh
   values, the adequacy of the per-tick measurement under paging
   is preserved. The flow counters are the only class that cannot be
   rewritten (cumulative, written by event kernels at the moment of the event);
   their garbage in paging scenes is covered by the owner's verdict "paging
   breaks the overall energy balance — this is normal" (the balance gates live
   on const-active). Flow is zeroed at SetEnergyMeter. A recorded option
   (do not do without a decision): zeroing the slot's flow fields when a domain arrives.

## C. The ladder

### v1 (6 commits, the gates from the design doc §12 refined)

| # | Commit | Content | Gate |
|---|--------|-----------|------|
| 1 | Skeleton | meter fields in DomainWorkspace (stock 7×int64 + flow + count; item 2 of C0 — WITHOUT separate buffers) + `Sim/physics/measurement/energymeter_state.h` (tick POD: host scalars, v2 slots) + `Sim/physics/measurement/energymeter_phase.cuh` (skeleton: zeroing of the stock fields + Finalize with zeros); `orchestration/controllers/energymeter_controller.{h,cu}` (channel+file, stride counter, apply from the inbox); the sink parametrization of GpuLogSession + a second instance with a file writer; `SimAPI_SetEnergyMeter(stride, layers, path)` → inbox → drain; SystemsWiring += energymeter, UpdateActivity += per-layer bits, a new Stage group after base_pairlist (a RecordInner sweep); vcxproj + the filter `physics\measurement` | dormant bit-for-bit (the smoke is green); stride>0 → a file with a schema header and W records of zeros; switching off closes the file |
| 2 | M-pass + Finalize | columns 1–4 (e_kin_trans, e_kin_rot with an inv==0 guard, e_buf, u_ext by the (gx,gy) arguments); Finalize: the layer sums + n_molecules/n_domains + the context as arguments + the push of W parts; a decoder-reader in `SimTests/common` | e_buf from the file == a CPU count from the dump (integers, exact); the files of two runs are byte-identical |
| 3 | P-pass | u_lj truncated-shifted ×min(λi,λj), ½ per side, a mirror of the 0.3σ floor (a linear continuation), a pair clip + a saturation marker; the walk = a copy of LJInteraction with a scalar output (reduction in shared → atomicAdd int64 per-domain) | a micro-scene of 2–3 molecules: U analytically per §4.1; an invisibility bit test; files byte-for-byte |
| 4 | Reaction counters | `ReactionsTickInput` += the energy meter gate flag; booking at :272/:425 into per-domain locals, a flush into the meter section of the workspace next to the event_counters flush (:531); thermal fission: += delta_e − e_cost | a reaction scene: de_rules == Σ ΔE of the catalog × the event counters (with the thermal correction) |
| 5 | Scenario + smoke | `SimTests/scenarios/energymeter` (3 sections of §10.1: invisibility bit-cmp, files byte-for-byte, a balance sanity via `energy_drift_gate`) + SMOKE_SET; an NVE CSV mode (raw arrays in test_out/ — the owner's rule) | the smoke is green as a whole |
| 6 | Calibration + docs | a nightly/manual NVE run ≥1 min (better an hour): the floor of r_c crossings + the O(dt²) ripple → the `energy_drift_gate` bar; the golden class; syncing CLAUDE.md + fixes of the design doc (§4.1 v of the skin, column 6, the §13 results) | — |

**Calibration DONE (2026-07-15, `energymeter nve 10000`, the standard
determinism scene, E_total ≈ 1.57e5):** the net drift over 10000 updates
−29.8 units (−0.019%); the maximum excursion |E−E0| = 172 units (0.11%);
by windows of 1000 updates — an alternating-sign noise of ±15–30 units WITHOUT a linear
trend (the floor of r_c crossings with the shifted textbook form is indeed
sign-indefinite, as §4.1 of the design doc predicted). **The bar of the
NVE gate (golden format: an exceedance without an explanatory commit =
a regression):** on the standard scene — |net drift| < 150 units per 10000
updates (~5× the measured) AND max|E−E0| < 500 units (~3× the measured);
the driver is `SimTests.exe energymeter nve [updates]`, the raw CSV always in
`test_out/energymeter_nve.csv`. The smoke section holds a coarse sanity bar of
2% on its own short window.

Build: the new .cuh files are instantiated by `world_simulation_manager.cu` → any edit of
the headers = touch WSM.cu + Build (the stale-kernels rule).

### v1.5 — FULLY IMPLEMENTED 2026-07-16 (both systems)

**Scope history**: on 2026-07-15 Coulomb was TAKEN OUT of v1.5 (owner: the system
is to be rewritten first). On 2026-07-16 the owner rewrote pair Coulomb himself (the series
e8a0b58..19325eb: ChargePairList = BasicPairList on the shared walk_pairlist,
ChargeSpDataH1, lj_pos_t+ChargeLambda, intro-λ by the min rule) and RETURNED Coulomb
to the scope. Before the start 6 items were approved: (1) compute_coulomb_pair_
potential in coulomb_pair.cuh (the precedent b9b4341 P2 — a mirror next to the force);
(2) the antiderivative = ANALYTICS (closed form, not a table); (3) the Coulomb grid U =
the φ_c table + a scalar convolution + ½·q·bilinear PER SITE, the charge RAW
(a mirror of "λ = the pair-zone rule"); (4) a floor test for Coulomb too; (5) the order of the
ladder a(tables of both)→b(grav)→c(Coulomb)→d(NVE+docs); (6) the list of
additive edits to other people's files (field_kernel_table.h, fields_state.h,
fields_controller.{h,cu}, coulomb_pair.cuh).

**Owner's decisions (2026-07-15, in force)**: (1) the frame "the grid floor = its own
bar of the field gate" + a floor test is MANDATORY; (2) the φ grids/tables in
FieldsController/FieldPlane next to the force ones — an EXPLICIT exception to the rule
"no separate memory" (derivatives of the same geometry G13).

**Hard constraints on the executor (confirmed by the owner before the start)**:
- do NOT breed variants of KernelDataSet (kernels: KernelDataSet + by-value
  args/tick POD);
- do NOT allocate memory — DomainWorkspace; exceptions: the φ grids in FieldPlane
  (sanctioned above) and the φ tables there too (the same d_array members of
  FieldsController, the class of the force tables);
- do NOT touch existing kernels of OTHER systems without EXPLICIT permission —
  the φ convolution and the U sample = NEW kernels in `physics/measurement` (the filter),
  a skeleton modelled on field_convolve/gravity_sample WITHOUT editing the originals;
- the planned additive edits of other people's FILES (not kernels) — present them to the
  owner at the start: `field_kernel_table.h` (+builder functions of the φ tables),
  `fields_state.h` (+2 fields in GravityTickInput: phi_table, phi_grid),
  `fields_controller.{h,cu}` (φ allocations + stamping in refresh_plane_runtime).

**A refinement of universality (§2.4) for v1.5**: the rule "kernels read
only what always exists" is about the ALWAYS-running kernels of the meter (M/P/
Finalize, they do not change). The field U kernels are themselves gated by
`fields_on && energymeter` (a double gate) — with fields off there are zero
launches, the fields POD comes as a by-value launch argument (the pattern of
rec_fields_prep), optional state is still not read from the always-running kernels.

**Physics/technical background**:
- u_grav = the grid tier + the COM tier, there is NO near pair tier (F11-R4).
- φ_grid(Δ) = a numerical radial integral of the force law WITH the taper:
  φ(r) = ∫_r^cutoff F_soft(s)·T(s) ds (the force beyond cutoff is zero → φ(cutoff)=0,
  continuously). The molecule's U_grid contribution = ½·G·m_i·bilinear(φ grid);
  the φ grid = a scalar convolution of the same splats ρ with the φ table; ½ removes the double
  counting; self-cell=0 in the table (in-cell pairs are excluded — consistent with
  the force path, the near field belongs to LJ).
- The COM tier: φ_far[tq] = Σ_quarters M_b·φ_soft(|Δ|)·(1−T(|Δ|)) at the same
  eval points (the quarter's COM); u += ½·G·m_i·φ_far(quarter i).
  **NOTE p=1**: the logarithmic potential — ∫^∞ diverges; the reference of the
  antiderivative of the window part = a finite R_ref (the diagonal of the active rect);
  the constant is irrelevant to the gate, but the reference must be fixed in the code explicitly.
- The grid remainder: E grid ≠ −∇(φ grid) discretely (CIC splat + independent
  bilinear interpolation of the force and the potential) — a fundamental floor.

**The floor test (owner's requirement)**: a small-N scene (a few heavy
molecules at known positions, G>0, LJ-inert distances) → the meter's u_grav
vs the CPU "ideal" = the direct pair Σ ½·G·m_i·m_j·φ_soft(r_ij)
(the same numerical integrator of the law as the φ builder, a HOST version, without the
grid/COM split) → the difference = the grid sin, printed + a coarse bar.

**Data freshness**: the splats ρ and the quarter COM are built by the fields prep at the head of
Stage — fresh by the time of the measurement group of the same update; the φ convolution +
the U sample stand as RECORDS of the measurement group of Stage (after the P-pass), the cost
only on the measurement tick.

**The code map (checked at step 0 against the code, file:line)**:
- `field_kernel_table.h`: build_gravity_kernel_table(K, law_p, eps_soft)
  :37-65; the table is indexed by the cell OFFSET Δ, (2K+1)² row-major
  [(dy+k)·span+(dx+k)], the self-cell skip :49; the law E(Δ)=−Δ/(|Δ|²+ε²)^((p+1)/2)
  ·T(|Δ|), p=1→soft, p=2→soft^1.5 (:55-61); table_outer_taper(r,cutoff)
  :24-31 = 1 up to 0.85·cutoff, smoothstep→0 at cutoff=GRID_CUT_RADIUS=75.
- `fields_controller.cu`: the tables are built in the ctor :86-97 (both p resident,
  d_array<float2> m_gravity_table_p1/p2), max_cells=m_capacity·K² :167,
  FieldPlane (fields_controller.h:130-141): grid_source float[cells],
  grid_field float2[cells], domain_com float4[cap·4], domain_far
  float2[cap·4], tick; refresh_plane_runtime :277-307 stamps the pointers.
- `fields_preparation_phase.cuh` gravity :56-91: memset-clear → 
  splat_mass_kernel (field_splat.cuh:27-76, CIC into 4 corners, atomicAdd,
  mass_table[type], the skin is splatted) → convolve_field_kernel
  (field_convolve.cuh:32-130: one block = a K×K tile of the domain, a 3K×3K neighbourhood
  in shared, paired-column by 2 x-adjacent cells per thread, a DIRECT convolution) →
  quarter_com_kernel (gravity_domain_com.cuh:51-92, float4 (Σm,Σmx,Σmy))
  → quarter_far_kernel (:99-163, window w=1−far_taper(r), far_taper :33-41 =
  the same smoothstep; an empty quarter = the geometric centre :114-128) →
  sample_gravity_kernel (gravity_sample.cuh:57-86: bilinear + far_q[quarter]
  → mol_cache).
- `fields_state.h`: GravityTickInput :64-76 (active, g — multiplied at APPLY,
  kernel_table, grid_source, grid_field, domain_com, domain_far, mass_table,
  law_p, eps_soft); FieldGridDesc :29-61 (origin/size/K/cells, 
  contains_domain, tile_index, cell_coord); CELLS_PER_DOMAIN default 24,
  even [8..32].

**The v1.5 ladder — PASSED (4 commits f565a31 → 2637a8c → d1c5509 → 1.5d)**:

| # | Commit | Result |
|---|--------|------|
| 1.5a f565a31 | φ tables p1/p2 + φ_c (the plateau inside r_switch is NOT zeroed!) + the far profile (R_ref = the rect diagonal, rebuild at rebind) + a host unit (30 checks: independent integrals, mirrors of the derivatives, restated-law==force tables, the SEAM grid-φ+far-φ==the antiderivative of the non-windowed law) + FieldPlane/POD/stamping | the host test is green; the smoke is untouched; FieldsTickInput changed its SIZE → a full Rebuild |
| 1.5b 2637a8c | the measure.fields record (Stage, double gate meter&&fields): a scalar φ convolution (generic, a float twin of convolve_field_kernel — the ring clip is valid, φ=0 outside the ring) + quarter-φ-far (ALL quarters incl. its own: the plateau = an honest antiderivative, continuity under migration; the price = a self-plateau constant) + the U sample ½Gm(bilinear+φ_far) | the floor: centred 3e-6 (the machinery is exact — a commensurate scene), generic 0.0072% with the CIC self-term ANALYTICALLY subtracted (−40.6 units over 6 molecules — a first-class discretization artifact, it has no continuum analogue) |
| 1.5c d1c5509 | compute_coulomb_pair_potential (closed form: the switch cubic → rational-log terms; the cap zone linearly; host-callable) + meter_coulomb_ppass (staging of ChargeSpDataH1 DIRECTLY from win_spatial — П.2, walk_pairlist, ×min(λᵢ,λⱼ), ½, no clip needed — the law is bounded) + meter_coulomb_usample (½q·bilinear(φ_c) per site, the raw charge) | the floor of the ionic live scene: the DISCRETE mirror (pair closed form + cross-CIC sums) 0.0010% of the scale 909 — the kernels are exact; the continuum ideal: +43.5 units = 4.78% of the scale — FUNDAMENTALLY: the grid share of a sub-cell pair ≠ the plateau (the Δ=0 cell is zero), a bound dimer falls short of the plateau |
| 1.5d | NVE scenes `energymeter nve <upd> [plain\|grav\|grav0\|coulomb]` (CSV += u_grav/u_coulomb; warmup 100 before the meter is switched on) + calibration + docs | see the bars below |

**Calibration of the field NVE gate (2026-07-16, 10000 updates)**:
- **A LESSON OF THE SCENE CLASS**: the first attempt (substances.json type 1, 0.5/1.0)
  ran away by +222k units/2000 with the fields COMPLETELY asleep (the G=0 control) —
  the gas condenses below the boiling point, dense LJ clusters are dt-unstable.
  The scene's fault, not the meter's. The gate scenes are built on the v1-stable pair
  (ε=40/σ=3, 0.85/2.0, a mono catalog) and soft ions (|q|=0.3 — the Coulomb
  well is comparable to LJ ε=60).
- **grav** (G=0.02, a 3×3 zone): drift +22.2 units/10k, max|E−E0| = 238;
  the control **grav0** (G=0, the same scene): −11.9 / 227 → the contribution of the fields to the drift is
  UNMEASURABLE against the scene background (E_base ≈ 2.2e6, relative drift ~1e-5).
- **coulomb** (salt 15×15, step 6 Å, |q|=0.3): drift +429 units/10k (most
  of it in the first 2000 — lattice relaxation), max|E−E0| = 503. The source — the
  class of plateau steps of bound pairs + grid non-conservativeness
  (E grid ≠ −∇φ grid discretely).
- **THE BARS (golden format — an exceedance without an explanatory commit =
  a regression)**: the grav scene |drift| < 150 units/10k AND max|E−E0| < 800;
  the coulomb scene |drift| < 1500 units/10k AND max|E−E0| < 1800. The raw CSVs always
  in test_out/energymeter_nve_<scene>.csv.
- Byte-identity of the files is NOT part of the field gates: the splat is float atomics
  (the Phase-F catalogue), field scenes are outside the bit guarantee.

**A semantics note**: WFLAG_LAMBDA_RAMP is a ONE-WAY MAY latch (any
spawn sets it until the end of the instance); λ maturity in the tests is proven by
the discrete mirror (its pair terms assume λ=1), not by a bit.

### v2 — THERMOSTAT IMPLEMENTED 2026-07-16 (the owner's scheme)

**w_thermostat IMPLEMENTED** by the owner's hard scheme: (1) WITHOUT boolean flags
in kernel arguments — the gate `flow_on` = a FIELD of MeasurementWorkspace (the slots are not
paged → it does not go stale; stamped by a reset kernel over the whole capacity
on SetEnergyMeter events); (2) the flow slot `meter_w_thermostat` — in the Domain
ITSELF (survives paging and saves; a caveat: a domain from an OLD measured
session may bring a stale flow — the gates live on const-active, accepted); (3) the intervention into the thermostat = ONE
inline wrapper `rescale_and_book`
(thermostat_apply.cuh): it reads the written v/ω BEFORE and AFTER the untouched
rescale_molecule (the velocity caps are included — the booking mirrors what was APPLIED),
ΔKE through the ledger door `meter_book_flow` (measurement_workspace.h, §E.5:
quantization double→int64 BEFORE the integer atomic — order-independent,
D2) — both rescale calls are replaced by the wrapper, a workspace accessor is added
to the arguments of the apply kernels (approved). Finalize: kind 10 sums
the DOMAIN flow slots → W_W_THERMOSTAT (a cumulative column).
UpdateActivity is NOT touched — the booking rides on the thermostat's own launches.

**Gate (an NVT scene in the smoke scenario)**: an equilibrated mono gas (300 upd
— the fill transient would otherwise sink the measurement: 90% of the raw remainder sat in the
first 100 records), a cooling zone 2.0→1.4 @ 0.02: **ledger closure
|Δ(E_total) − w_thermostat| = 67 units over 16 444 booked (0.4%)**, the bar
100; the windowed drift gate — a SCENE-CLASS bar of 400 (a condensing gas:
kin/u_lj wander ±10k per segment, the O(dt²) window noise ~250 alternating in sign;
the strict detector of booking systematics = the full-run closure).

The remaining v2 flows (through the same door + a kind in finalize):
- `w_forcehand`: F·v·dt in place (force_hand_operation.cuh:88-90; add
  a read of velocity + dt).
- `w_mech`/`de_tunnel`: AccelExchange (accel_exchange_operation.cuh:78-102) and
  the T2 commit (tunnel_commit_operation.cuh:66-81 — a full slot copy, e_int and
  velocity in scope) — the inter-layer transfer is booked between the ledgers of the layers.

---

## E. Post-v1 revision: stock chemistry (owner, 2026-07-15, IMPLEMENTED)

A discussion of inter-system connectivity (the owner's objection to the booking of step 4 in
the reaction executor) ended with replacing the flow model of reactions with a
STOCK one — commits 2a5c4e2 (A) + 8ba3666 (B):

1. **Chemical energy is a property of the substance**: `chemicalEnergy` of a molecule
   in substances.json (optional, default 0), the init lookup
   `molecule_chemical_energy`; the reaction validator requires the consistency of the
   fusion rules: `deltaE == E(a)+E(b) − ΣE(products)`
   (CHEM_ENERGY_MISMATCH).
2. **e_chem = a stock column of the M-pass** (Σ E_form(type)): the energy of reactions is
   a state; the records are full snapshots at ANY stride, the caveat "what
   we lose at stride>1" is not needed. Contract v1.1: e_chem after e_buf,
   de_rules REMOVED, n_events = a v2 slot with zeros.
3. **A full revert of step 4**: the reaction executor again contains not a single byte
   of a counter (the meter_flow flag, the bookings, the flush — burned out). The workspace section is
   a pure per-update scratch, the paging caveat on flow is dead.
4. **Finalize — at the end of the update** (a group in the tail of TrailingSettle): a single
   point of collection of all measurements; the v2 flows will come there too. The layer sums
   are invariant to rearrangements of the trailing prep; the files are byte-for-byte the same.
5. **The ledger door** (a device helper at measurement_workspace.h) = the approved
   pattern for the v2 flows (thermostat/hand/mech/n_events) — WITHOUT a client in v1 it is not written.
6. **The first measurement of R_composition**: the reaction scene of the smoke catches a jump of
   E_total at the moment of the reaction = +629.574 against the analytic +629.6 (16 pairs at the
   LJ minimum); the run as a whole is net-0 — the intro-λ ramp is confirmed as a
   by-design non-conservative mechanism (it pumps the well depth, fusion
   returns it).

**OPEN (awaiting the owner): the fission equation of the validator** — in E1 two
channels with different balance live (thermal pays E_diss, rate does not pay; a step-0
finding). Variants: A = full unification (legacy impact pays E_diss from
rel_ke on the spot, rate only net-exothermic; legacy loses
bit-exactness), B = minimal (rate in E1 gets a guard and pays from the
buffer; legacy is open as before; the executor's recommendation),
C = a ban on rate>0+E_diss>0. The equation in any outcome:
`E_form(C) − ΣE_form(products) = ΔE − E_diss`.

## D. Questions to the owner — ANSWERED 2026-07-15

1. **The channel sink + the flag** — YES (owner): parametrization of the GpuLogSession sink
   (the default as before; the energy meter = a file writer); with an external
   `PC_GPU_LOG_ENABLED=0` SetEnergyMeter(stride>0) is rejected loudly.
2. **The point inside Stage** — a group right after the Verlet build. The owner's
   remark "Coulomb pairs are built in systems_pairlist" was checked against the code and
   was not confirmed: ChargePairList is built in FieldsPreparationPhase
   (fields_preparation_phase.cuh:100-105) — the head of Stage, EARLIER than the Verlet
   build; systems_pairlist = K0/K1 of collisions. At the recommended point
   ChargePairList is already built and valid (the positions do not move until Loop) —
   there are no obstacles for v1.5. The point is fixed: after base_pairlist,
   before systems_pairlist/exchange/decision.
3. **The KE of the skin** — AGREED: the M-pass reads the stored v for everyone; §4.1 of the doc
   is fixed (commit 6).
4. **Float context** — OK: a bit-cast to u32.
5. **The u_grav column** — OK: grid + COM tier, without near-pair (a doc fix).
6. **Thermal fission** — OK: `de_rules += delta_e − dissociation_energy`.
7. **The measurement filter** (owner, 2026-07-15): all measurement kernels —
   `Sim/physics/measurement/` + the filter `physics\measurement` (C0 item 4).
8. **Flow under paging** (owner, 2026-07-15): the question is split — (1)
   paging breaks the overall energy balance, this is normal; (2) the adequacy of the
   per-tick measurement is preserved IF all the stock fields of the workspace
   are rewritten before aggregation (C0 item 5 — holds by construction).
9. **Per-layer separation** — DECIDED (the owner confirmed the triple,
   2026-07-15): all operations and publication — strictly
   per-layer (a RecordInner sweep, not a single kernel over both layers — already so by
   construction, the energy meter has no Once records); the API gets a layer selector
   `SimAPI_SetEnergyMeter(stride, layers, path)`: 0 = front only,
   1 = back only, 2 = front+back; the gate = a per-layer bit in UpdateActivity
   (one stride counter, the layer bits by a mask); a single-layer world: layers=0
   is valid, 1/2 — a loud refusal (the mech precedent). The file contract does not
   change (layer is a column of the record; a layer that is not selected simply writes no
   records, the decoder is self-sufficient). A semantic caveat:
   the inter-layer E_total (mech scenes, v2) is meaningful only at layers=2.
