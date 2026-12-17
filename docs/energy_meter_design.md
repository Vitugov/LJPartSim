# Energy meter (energymeter) — the standard energy accounting per domain

Status (2026-07-15, 2nd revision of the same day): the design is agreed with the
owner — column taxonomy, optionality + stride, advection (v1 =
stock, balance on the global sum of const-active), U_ext, reaction
counters. The 2nd/3rd revisions = the basis for the implementation plan: the shifted
book u_lj (§4.1), the measurement point FINAL (§2.3 — between Verlet build and
the narrow-phase loop, the owner's decision), UNIVERSALITY across optional
systems + config fingerprint (§2.4 — the main difficulty, the owner's
requirement), data lifecycle and API v1 (§9), the plan author's checklist
(§13). **4A CLOSED (another branch) — the energy meter is
first in the work queue; after it comes the force-split pre-stage (bond doc §7 0.5).**
The decision registry — §11; there are no open questions blocking the start. Field
potentials (φ tables) — stage v1.5, §4.3.

**IMPLEMENTATION OF v1 COMPLETED 2026-07-15** (6 commits along the ladder of
`docs/energy_meter_plan.md`; the smoke scenario `energymeter` in SMOKE_SET,
the NVE bar calibrated). Corrections made after the code are marked "CORRECTION FROM CODE"
(§3.1 column 6, §4.1 skin, §9.1 path, §9.2 layers parameter).

**POST-v1 REVISION (owner, 2026-07-15): SINK CHEMISTRY — replaces §3.2 for
reactions.** Chemical energy = a property of the substance (`chemicalEnergy` in
substances.json, default 0; the validator requires consistency of deltaE);
the column `e_chem` = Σ E_form(type) in the M-pass — reaction energy became
STATE, records are full snapshots at any stride. The column
`de_rules` is NOT in the contract (v1.1: e_chem after e_buf; n_events = a v2 slot);
event booking in the reaction executor is CUT OUT — no source system
contains counter lines. Finalize collects the measurements AT THE END of the update
(the TrailingSettle tail) — a single collection point; the v2 streams (work of the thermostat/
hand/mech) will come there through the ledger door (a device helper in
measurement_workspace.h) + per-update deltas. R_composition measured for the first time
(+629.574 vs analytic +629.6 on the smoke reaction scene). Details and
the open item (the fission equation of the validator, E1 channels) —
`docs/energy_meter_plan.md` §E.

Related docs: `docs/energy_buffers_design.md` (the e_int ledger, the E1 mode
of reactions), `docs/phase_contracts.md` (the constitution — the merged result of 4A;
the state machine in which the point of §2.3 is sought), `docs/bond_links_design.md`
(pre-stage 0.5 — the force split, the three-weights rule; u_lj will split into
u_wall + u_attr), `docs/qa_determinism_plan.md` (D1/D2, reduction rules).

---

## 1. Goal and motivation

The engine has no notion of total energy. The tests (energyledger, betascan,
fissioncal) count ½mv² and e_int on the CPU from dumps, each in its own way;
nobody counts potential energy — the main global invariant
of an MD simulation (E_total in NVE) has never been measured. All energy conclusions
of July 2026 (the floor A·β of the exchange, +0.52%/hour) were made from kinetics+buffers, without U.

The standard energy meter solves four tasks:

1. **NVE gate**: a long run of the plain pipeline without a thermostat → the curve
   E_total(t) → the numerical drift of the integrator/quantization becomes a measurable
   and gateable quantity (golden class, trend).
2. **Thermometer/scene budget**: a per-component map of "where the energy lies"
   (kinetics/rotation/buffers/potentials) per-domain, once per stride updates.
3. **Audit of sources**: the thermostat, reactions, ForceHand, mech exchange get
   a single balance frame — "is this a leak or a source?" ceases to be
   a matter of faith.
4. **Replacement of test crutches**: the CPU counts in scenarios converge on one
   tool with one semantics.

## 2. Place in the system

### 2.1 Form: host-gated observer (F5 pattern)

One more optional system on the model of the thermostat: POD state
(`energymeter_state.h`), a raw-launch phase, **dormant = zero launches = bit for bit
with plain** (the project's gating standard). The energy meter is a pure observer:
it does NOT write anything into the simulation state, ever; switching it on does not change
the trajectory by a single bit (this is checked by a test, §10.1).

### 2.2 Stride

A single parameter `stride`: `0` = off (default), `N` = measure every N-th
update. We do NOT make separate gating of the cheap/expensive halves (the owner's
decision 2026-07-15): both kernels run together on one stride. The consistency
rule: ALL columns of one report — from one update; half-sums from
different ticks are forbidden (E_total from the U and KE of different updates is meaningless).

### 2.3 Measurement point (3rd revision — the owner's decision, FINAL)

The point: **between the construction of the Verlet lists and the first narrow-phase loop**.

History of the revisions (both traps — as a lesson to the plan author): the 1st revision
("after the tail prep") — the preparation phase invalidates the Verlet/LJ layout
by chunk sort, the P-pass cannot walk there. The 2nd revision ("after narrow,
before the preparation phase") — valid, but the lists had drifted by 10 iterations and the window
LJ positions lag by a drift → an extra launch of
UpdateLJPositions was required. The 3rd point (the owner) is strictly better: the lists have JUST been
built (zero drift), the LJ sites are fresh — UpdateLJPositions is the
tail of the LJ preparation phase, and between the preparation phase and Verlet build the molecules do not move
(to be confirmed — §13 item 2); extra launches ZERO. The pairing is the same
canonical one: U(x_t) + KE(v_{t−dt/2}) — the velocities have not changed since the last
integration of the previous update (§5).

Tick semantics: the measurement sees the canonical state of the start of the update;
the entire integration and all event commits (the reaction tail, the exchange) between
two adjacent measurements fall into the balance difference exactly once
— the flow counters are cumulative, the alignment is automatic.

Two-layer: both phases per-layer after verlet(f/b), before narrow
(the interleaved path), the reports are separate. The exact name of the slot in the ring of the merged
4A — checklist §13 item 1.

### 2.4 Universality across optional systems (the owner's requirement —
### the MAIN difficulty of the implementation)

The energy meter must be correct under ANY combination of enabled
host-gated systems. Two load-bearing rules:

**The kernel rule**: the M-pass and P-pass read ONLY always-existing
fields (position, velocity, ω, type, e_int, λ) and tables (mass, inertia,
σ/ε, λ bytes). No energy-meter kernel reads the state of any
optional system — they compile and run under any configuration
without a single "is X enabled" branch.

**The report rule — config fingerprint**: the host writes into every report
a snapshot of the tick's configuration (flags: thermostat / fields-gravity / Coulomb /
reactions + E1-vs-legacy mode / exchange / ForceHand / mech objects; scalars:
β, G, (gx, gy), stride). Without the fingerprint the consumer cannot tell a leak
from a not-enabled v1/v2 source; with it every CSV row is
self-sufficient.

The balance matrix (what drift of E_total means when a system is enabled):

| System | OFF | ON — v1 interpretation |
|---|---|---|
| Exchange E2 | e_buf is static | KE↔e_buf — internal reshufflings, E_total is invariant; the known half-step pump of the exchange is VISIBLE as drift — this is the first standard measurement, not a leak of the energy meter |
| Reactions E1 | de_rules=0 | de_rules = a source; the remainder = R_composition (§6) |
| Reactions legacy R7 | — | the balance is open by construction (§6); n_events marks the moments |
| Thermostat F5 | — | w_thermostat=0 in v1 → drift = the thermostat's work (expected); the fingerprint distinguishes it from a leak |
| Fields F11/F12 | — | **v1.5 IMPLEMENTED (2026-07-16)**: u_grav/u_coulomb are live → E_total is closed down to the grid floor (gravity: the fields' contribution to drift is unmeasurable against the scene background; Coulomb: ~+430 units/10k on a bonded ionic scene — plateau steps of sub-cell pairs, calibrated in plan §C) |
| ForceHand | — | w=0 in v1 → drift = the hand's work |
| Directional gravity F6 | u_ext≡0 at g=0 | u_ext CLOSES the balance already in v1 |
| Mech / two-layer | — | per-layer E is not closed under an active coupling (AccelExchange, tunnel) — v2 |

Test consequence (§10.1): the bit test "the observer is invisible" is valid only in
the plain configuration (the gated systems themselves are outside the D1/D2 bit guarantee);
for them invisibility is by construction (the energy meter does not write), and
the scenario's configuration runs check the sanity of columns, not bits.

## 3. Column table

All accumulators are int64 fixed-point per-domain (the reduction rule — §8).
The report to the host is converted to double, in simulation energy units.

### 3.1 Stock columns (state)

| # | Column | Formula | Kernel | Subtleties |
|---|---------|---------|--------|----------|
| 1 | `e_kin_trans` | Σ ½m·v² | M-pass | v is half-step (§5) |
| 2 | `e_kin_rot` | Σ ½I·ω² | M-pass | I = 1/lookup(inv_moment); ω is stored in half — the column's resolution is limited by the quantization of ω (sufficient for a thermometer; documented) |
| 3 | `e_buf` | Σ e_int | M-pass | e_int is already integer (quantum 2⁻⁷) — summed in int64 WITHOUT loss, the most exact column |
| 4 | `u_ext` | −Σ m·(g·r) | M-pass | directional gravity F6 (a constant acceleration vector in the kick); the reference point = the world origin (§4.2) |
| 5 | `u_lj` | Σ_pairs [U_LJ(r)−U_LJ(r_c)]·min(λi,λj), r<r_c | P-pass | truncated-SHIFTED — the shift = the antiderivative of the applied force (§4.1, correction 2026-07-15); the λ factor is mandatory; ½ per side of the pair |
| 6 | `u_grav` | Σ ½·G·m·(bilinear(φ-grid) + φ_far[quarter]) | measure.fields (v1.5, IMPLEMENTED 2026-07-16) | gravity has NO pair tier (F11-R4); φ-grid = a scalar convolution of the same ρ-splats with the φ table; the far profile with finite R_ref (rect diagonal, the p=1 trap); includes the CIC self-term of the smeared splat and the self-quarter plateau (composition constants — see plan §C, floor tests) |
| 7 | `u_coulomb` | Σ_pairs λ·PREF·qᵢqⱼ·U_unit(r) (pair) + Σ ½·q·bilinear(φ_c-grid) (grid, RAW charge) | measure.fields (v1.5, IMPLEMENTED 2026-07-16) | the pair antiderivative = the closed form of the applied capped/switched law (the mirror LIVES next to the force, coulomb_pair.cuh); λ only in the pair zone (the force's mirror); FUNDAMENTALLY: the grid share of a sub-cell pair ≠ the φ_c plateau (the Δ=0 cell is zero) — a bonded pair falls short of the plateau, steps at cell crossings (measured: 4.78% of the scale on the ionic scene) |

### 3.2 Flow columns (cumulative sources/sinks)

Cumulative counters since the energy meter was switched on (reset at
`SetEnergyMeter`); written at the site of the event, NOT by the energy-meter kernels.

| Column | Who writes | Version | Note |
|---------|-----------|---------|------------|
| `de_rules` | reaction executor (tail execute), at the site of event commit | **v1** | Σ rule ΔE over the events performed — the only external source of the E1 ledger (§6) |
| `n_events` | reaction executor | **v1** | per-domain event counter — a correlation mark for jumps |
| `w_thermostat` | F5 apply (rescale_and_book — the ΔKE of the applied rescale, caps included) | **v2 IMPLEMENTED 2026-07-16** | a flow slot in Domain (survives everything), gate = a workspace field, ledger door §E.5; NVT gate: closure 0.4% |
| `w_forcehand` | ForceHand | v2 | F·v·dt at the site of application |
| `w_mech` / `de_tunnel` | AccelExchange / T2 commit | v2 | two-layer |
| `u_fade_shortfall` | HomeBake of the bond block, the clamp branch Д10 (the same sum as the payload of the marker BOND_FADE_FLOOR_CLAMP) | **Ф′ IMPLEMENTED 2026-07-22, schema 2** | a flow slot in Domain (the w_thermostat pattern), gate = flow_on; an EXACT int door (see below); injection-source: the decoder puts it into de_sources(), the NVE closure is identical |

The v2 slots are present in the POD and the report with zeros from the very beginning — the report format
does not change when they are instrumented.

**The family of ledger doors (§E.5, two named)**: the float door
`meter_book_flow` — ROUNDING, for physical float flows (the work of the
thermostat/hand/mech); the int door `meter_book_flow_quanta` — EXACT, for
already-quantized flows (a payload in e_int quanta 2⁻⁷ → a shift <<17 into
2⁻²⁴ at the call site). A new flow chooses a door by the column's promise:
"the closure is identical" is attainable only by the integer path.

## 4. The principle of consistency of U with the force

**The load-bearing rule: every U term is the exact antiderivative of the ACTUALLY applied
force**, with all its cutoffs, softenings, tapers and switches.
A "textbook" potential next to a modified force gives false drift by
construction — the gate must leak only where the integrator leaks.

### 4.1 LJ (v1) — CORRECTION 2026-07-15 (the owner's question about the tail at 2.5σ)

The force in the kernel is truncated: F_LJ(r) at r < r_c, zero outside. Its
antiderivative (U(∞)=0) is the **SHIFTED potential**:

```
u_lj(r) = [U_LJ(r) − U_LJ(r_c)] · min(λi,λj),  r < r_c;   0 outside
          U_LJ(r_c) = −0.0163·ε  (tail at 2.5σ)
```

It is continuous at r_c (a kink, not a step). The first revision of the doc prescribed
the unshifted U_trunc — this VIOLATED the rule §4 itself: a step
of −0.0163ε at r_c corresponds to no applied force → a phantom
jump of E_total at every boundary crossing by a pair (the "cutoff-noise floor"
of the first revision was an artifact of this error). With the shifted book the remainder is
only the sign-indefinite noise of passing the FORCE discontinuity (−0.039 ε/σ → 0)
by a discrete step; it does not accumulate linearly. Nothing changes in the kernels:
the shift is a constant, the gradient is zero, the dynamics is bit for bit the same.

The status of the force discontinuity (the owner's decision 2026-07-15, details — the D3 amendment
of bond_links_design): the MAIN direction — the cutoff stays as it is
(the force kernel at ~70%/70% mem/compute, the cure is not free, the purchase
is purely metrological) → the shifted book above is the OPERATING rule, and
the crossing noise is the standard floor of the NVE gate, measured by the calibration
run §10.2. The recorded fallback (a smoothstep-switch on the
attraction kernel of Variant Б) upon implementation SUPERSEDES the shift: U·T
goes continuously to zero at r_c, the book loses the constant, the gate floor → ~0.

With the two-pass split of the force kernel (the bond doc, pre-stage §7 0.5)
the column u_lj splits into u_wall + u_attr by the antiderivative rule
for each pass; BOTH halves carry the factor min(λi,λj) — λ
scales the whole applied force, including the wall (intro-λ damps precisely the
repulsive impact of spawn; see the table of three weights in the bond doc).

The pass is over the ready Verlet lists (the same walk as LJInteraction): each
pair is counted twice → the factor ½; inter-domain pairs get ½ on each
side — the global sum is exact, the per-domain breakdown is honest. Frozen
(skin) molecules enter the U of their domain. CORRECTION FROM CODE (step 0, the owner
agreed): freezing is a pure predicate, the velocity REMAINS in the data
(byte-identical to storage) — the M-pass reads the stored v for all, the frozen
carry CONSTANT kinetics (v is frozen; the drift gate does not care, there are no
steps — consistent with decision №20 on dropping N_frozen).

### 4.2 Directional gravity (v1)

The kick adds a constant acceleration (gx, gy) → force m·g, potential
U_ext = −Σ m·(gx·x + gy·y) by the absolute position of the molecule. The reference point is
the world origin; U_ext is defined up to a constant, for the drift gate
only differences matter. An infinite world: the column grows linearly as the
scene moves away from the origin — int64 with quantum 2⁻²⁴ holds |U| up to ~5·10¹¹ units, for
real scenes the margin is orders of magnitude. With this column the NVE gate is valid with
directional gravity enabled.

### 4.3 Field potentials (v1.5 — a separate stage)

A fact of the code: `field_kernel_table.h` stores the FORCE kernel (an acceleration vector per
cell); there is no potential φ in the tables. For u_grav/u_coulomb we need:

1. **φ tables**: the same generator at init builds a scalar table φ(Δ) as
   the antiderivative of the applied force — a numerical radial integral
   ∫F(r)dr from r to cutoff (softening and the outer taper enter F, so
   there is no analytic form — the law is integrated WITH THE TAPER, not the "pure"
   law with a taper on top). Both gravity laws (p=1/p=2), Coulomb with its
   switch radius.
2. **Grid energy**: U_grid = ½ Σ_targets m_target·φ_convolution (the convolution of the masses/charges
   of sources with the φ table × G) — the same splat/convolution framework as the force
   path; ½ kills the source/target double counting; self-cell = 0 is consistent.
3. **Pair and COM tiers**: the near-pair by formula (the antiderivative of the softened
   law), the COM tier — the antiderivative of its radial window function
   (the complement of the grid taper) — both numerically baked into the same 1D tables.

The split radii are STRICTLY the same as in the force path — otherwise double counting at the seams of
the tiers. The v1.5 stage does not block v1: the NVE gates live in plain scenes (fields
are anyway outside the determinism guarantee for now), and balance scenes with fields will appear
after the v2 sources are instrumented.

## 5. Half-step kinetics (leapfrog)

Velocities live at t±dt/2 → ½mv² is half-step, and the naive sum
U(t) + KE(t−dt/2) oscillates at O(dt²). The v1 solution: ALWAYS measure at one
point of the pipeline (§2.3) — the offset is constant, the drift trend is clean. The exact
on-step variant (v̄ = (v⁻+v⁺)/2) we do NOT make (a recorded option): it is more expensive,
not needed for a trend gate. In the doc of the NVE gate test — a mandatory
caveat so that the O(dt²) ripple is not taken for drift.

## 6. Reactions and balance

In the E1 mode (`energy_enabled` ON) a reaction is internally ledgered (tail
deposit, energy design §4.1): the pool = the reactants' buffers + the rule ΔE + the exact
difference [T+R] before/after, split 1:c:c, kinetics — by an impulse-exact kick,
the buffer shares — into e_int. Exactly two things drop out of the balance:

- **rule ΔE** — a declared source; instrumented trivially
  (the column `de_rules` at the commit site, v1).
- **The U jump of the composition change**: reactants→products instantly change
  the LJ interactions with the entire surroundings (other σ/ε/geometry, P2 placement) —
  U jumps by an amount depending on the surroundings, which is not in the rule.
  An exact count at the moment = a pair-pass before/after over the neighborhood — we do NOT do it
  (a recorded option). The design position: the energy meter turns this unknown into
  a measurable. The balance equation of a reaction scene:

  `ΔE_total = de_rules + (v2 sources) + R_composition + numerical drift`

  R_composition is a physically meaningful remainder ("latent heat" of an instant
  change of species); measured on calibrated scenes (the precedent — fissioncal) and,
  if desired, rolled into a correction to the rule ΔE of the catalog.

A caveat: at `energy_enabled` OFF (legacy R7 kicks) reactions drop out of the balance entirely — balance gates with reactions make sense only in the E1 mode;
`n_events` in the legacy mode merely shows WHEN it jumped.

## 7. Balance boundaries (advection, skin, paging)

**Decision (owner, 2026-07-15): v1 = stock columns only; the per-domain
balance is NOT closed.** Molecules carry energy between domains during
Transfer — the per-domain E(t) "flows" because of migration, and that is fine: the per-domain
values are a diagnostic map of "where the energy lies", with no claim to
a per-domain balance. The balance NVE gate is formulated on the GLOBAL sum over the
const-active zone: advection cancels identically, there is no paging.
Advective counters of the Transfer directions — a recorded option (do not do).

Skin: the frozen boundary of the active zone is non-conserving by construction;
NVE scenes live in the const-active zone, where the skin is static and its contribution to U
is constant. Scenes with paging are not gated by the energy meter (map only).

## 8. Determinism

- The energy meter does not write into the simulation state → switching it on does NOT break D1/D2 and
  does not change the trajectory (the test §10.1 — a bit comparison of dumps with/without).
- The readings are by themselves bit-reproducible: every per-molecule/per-pair
  contribution is quantized into int (round-to-nearest, a fixed quantum) and
  summed by atomicAdd into int64 — integer addition is associative,
  the order is irrelevant (the D2 philosophy, the encode_accel pattern). **Float atomics
  into the accumulators are forbidden** (a project rule).
- Quanta: e_buf — native 2⁻⁷ (lossless); the other columns — 2⁻²⁴
  (the int64 range ±5.5·10¹¹ units; saturation with a gpu_log marker on the model of
  E_INT_SATURATED — not silently).
- Readings in scenes with fields/reactions inherit the non-determinism of those very
  systems (Phase F of the qa plan) — the energy meter measures physics, not bits.

## 9. Implementation

### 9.1 Files and structure

```
Sim/physics/measurement/           # AS IMPLEMENTED (the owner's decision at
  energymeter_state.h              # the start of implementation): all measurement
  energymeter_phase.cuh            # kernels — in the filter physics\measurement;
                                   # the accumulators are NOT here — they are per-domain
                                   # fields DomainWorkspace.measurement (a hard
                                   # constraint of the executor: no separate
                                   # GPU buffers; see plan C0 item 2)
```

(+ registration in `Sim.vcxproj` / `.filters` — a project rule.)

Three kernels:

- **M-pass** (molecule-pass): one pass over the molecules of a domain —
  columns 1–4 (§3.1). The cost of a Cleaning-kernel level, negligible.
- **P-pass** (pair-pass): a walk over the Verlet lists like LJInteraction, but with a
  scalar output (no forces/moments/warp aggregation of two components) —
  column 5 (v1.5: + the near-pair part of 6–7). Estimate: ≲ one force
  pass = ≲ 1 narrow iteration; on an update of ~10 iterations + preparation phases —
  a few percent end-to-end at stride=1, ~0 at stride=100.
- **Finalize** (one block, after M/P): sums the per-domain accumulators
  into the layer totals, completes the molecule/domain count and pushes the tick's W record into the
  channel buffer (§9.2). The context fields of the record (sys_flags, β, G, g,
  the zone rectangle) are host quantities: they get into the record either as
  arguments of the finalize kernel, or by mixing in at drain — the plan author's
  decision (checklist §13 item 13).

**Data lifecycle**:
- Stock accumulators (§3.1): int64, layout (layer × domain-slot × column),
  size = the capacity of the layer's active set; ZEROED on every
  stride tick before the phases are launched.
- Flow counters (§3.2): a SEPARATE array — cumulative since
  SetEnergyMeter, NOT zeroed by stride ticks; reset ONLY by the call
  SetEnergyMeter. The energy meter is NOT persisted by save/load (a runtime setting,
  like gravity); flow counters lose meaning through load — a caveat to
  the consumer in the API doc.
- Delivery and file (owner's decision 2026-07-15): **a second session on the
  rails of gpu_log** — its own buffer on the device, its own drain, its own file.
  The finishing kernel of the energy meter (one block, after the M/P-pass) sums
  the per-domain accumulators into the layer totals and pushes the tick record into the
  channel buffer (the push_fields mechanics, like the E_INT_SATURATED markers). Everything
  further — when it is safe to read the buffer, the drain to the host, the write to
  the file — is the already existing, proven machinery of gpu_log; NEW
  delivery code is not written. (A rejected alternative: its own path:
  a pinned mirror + synchronization — duplicating the most failure-prone
  class of code in the project.) 64-bit values travel as pairs of 32-bit
  fields, the decoder reassembles them by the contract (§9.2).

A separate kernel, NOT a fusion into LJInteraction (decision 2026-07-15): the force
kernel is at the ceiling of 40 regs/0 spills, and the energy is needed once per update, while a fusion
would pay ×NARROW_PHASE_ITERATIONS. Revision — only on ncu data
(Duration, ≥4 runs), if stride=1 in production becomes the norm.

`de_rules`/`n_events`: two integration points in the tail execute (int64
atomicAdd at the site of event commit; the rule ΔE is quantized by the same quantum 2⁻²⁴).

### 9.2 API

```c
API_EXPORT int SimAPI_SetEnergyMeter(int stride, int layers, const char* path);
// layers — ADDED during implementation (per-layer separation, owner
// 2026-07-15): 0 = front only, 1 = back only, 2 = front+back; in a
// single-layer world 1/2 = a loud refusal (the mech precedent). All operations
// and publication are strictly per-layer (the RecordInner chain Zero→M→P→Finalize
// per layer; no kernel touches both layers).
// path — the FULL path to the file (including the name), NOT a directory (the owner's question
// 2026-07-15): tests name the files themselves (a byte-wise comparison of two
// runs requires explicit names; a naming policy does not belong in the DLL);
// the convention of the dump knobs (SimAPI_DebugDumpMolecules) is the same. One file
// per world (the layer is a column of the record). An existing file is overwritten.
// stride = 0 — switch off and close the file; a repeated call = reset of
// the flow counters and a new file. There is NO getter knob in v1 at all — the file
// suffices for tests; a knob for Unity will appear when needed
// (a recorded option).
```

**The record contract (the file is text, ALL numbers are integers):** one W line per
layer per tick. Integer quanta → the files of two identical runs coincide
BYTE FOR BYTE (bit test №2 = file comparison), the check of e_buf against the
CPU count is an exact comparison of integers. The first line is a header:
the schema version, the values of the quanta (2⁻²⁴, 2⁻⁷), the column names — the file is
self-sufficient.

The content of the file is ENTIRELY in English (header, column names,
record types) — the owner's decision 2026-07-15; the file is an artifact of code:

```
# schema=1; e_quantum=2^-24; buf_quantum=2^-7; columns=<names below>
W; update; layer; sys_flags; beta; G; gx; gy;
   n_molecules; n_domains; zone_x0; zone_y0; zone_x1; zone_y1;
   e_kin_trans; e_kin_rot; e_buf; u_ext; u_lj; u_grav; u_coulomb;
   de_rules; n_events; saturations
D; ...   (RESERVED: per-domain rows — domain coords + the same columns;
          v1 does not write them; enabling = a future handle flag; the
          record-type field keeps the decoder forward-compatible)
```

(The block above is the v1 design sketch; the OPERATING contract is **schema 2**
(Ф′ 2026-07-22): the v1.1 columns (e_chem instead of de_rules) + the v2 slots +
`u_fade_shortfall` at the tail; the normative list is the file header and the
decoder `SimTests/common/meter_file.h`, which loudly rejects an
unfamiliar schema.)

Context fields (the outcome of the discussion 2026-07-15): N_molecules — without it
an energy jump is indistinguishable from a change of count (reactions 2→1, spawn,
paging), for the NVE gate the constancy of N is a checkable condition;
the zone rectangle — a zone shift = a legitimate jump of the map, without coordinates
it looks like a leak. N_frozen we do NOT write (the owner's decision):
crossing the skin produces no steps in the columns (the velocity stays in
the data, the position freezes smoothly), the zone shift is visible from the rectangle, and
the frozenness predicate drags neighbor topology into the M-pass — against
the rule §2.4.

**Decoder**: one file reader in `SimTests/common` + on top of it
`energy_drift_gate(file, window, tolerance)` → balance held/not. The judgment is in
one place, and that place is the tests, not the engine: the bar depends on the scene,
the duration and the configuration (§2.4), a policy does not belong in the DLL. It is used by
smoke section №3, the nightly NVE golden and future physical
tests.

Config: an `energymeter` section in `core/configs/` is NOT needed — the quantum and limits
live in `energy_config.h` next to E_INT (one family).

### 9.3 Saturation and overflow

An int64 accumulator at quantum 2⁻²⁴ overflows at ~5.5·10¹¹ units —
unreachable for valid scenes (the caps on velocities/masses/density give
orders of magnitude less), but the P-pass of a close contact (r→σ·small) is formally not
bounded → a clip of the pair contribution at a level consistent with the force
clip (the FORCE/VELOCITY_LIMIT family), + a gpu_log marker. Not silently.

## 10. Tests

### 10.1 The smoke scenario `energymeter` (in SMOKE_SET)

Short, three sections:

1. **The observer is invisible**: a scene of N updates with stride=1 vs without the energy meter —
   the dumps are bit-for-bit identical (switching on does not touch the trajectory).
2. **Readings are reproducible**: two runs with the energy meter — the FILES of
   the channels coincide byte for byte (integer quanta + deterministic
   int64 reduction).
3. **Balance sanity**: a plain NVE scene, k updates — `energy_drift_gate`
   on the file with a coarse bar (sanity — not a drift gate); e_buf from the file
   converges with the CPU count from the dump exactly (a cross-check of the ledger).

### 10.2 NVE drift (golden class, nightly/manual)

A long run (≥1 min by the stress-test rule; better — an hourly nightly)
of the plain pipeline: the curve E_total(t) → CSV in `test_out/` (raw arrays
are always persisted — the owner's rule). At implementation — a calibration
run: the residual noise of r_c crossings (a FORCE discontinuity × a discrete step —
with the shifted book §4.1 there are no phantom U jumps, the expected floor is small and
sign-indefinite) + the O(dt²) ripple of the half-step → the gate bar. The gate format —
like golden: a trend above the bar without an explaining commit = a regression.

### 10.3 The future (after v1, does not block)

- Equipartition: e_kin_rot/e_kin_trans under a thermostat → 1/2 (2D:
  2 translational + 1 rotational degree) — a ready physical gate of two columns.
- A reaction scene: R_composition on a calibrated scene (the fissioncal class).
- NVT balance with `w_thermostat` (a v2 source).

## 11. Decision registry

| # | Decision | Who/when |
|---|---------|-----------|
| 1 | The energy meter = an optional host-gated system, F5 pattern, dormant = bit for bit | owner, 2026-07-15 |
| 2 | Stride mode; there is NO separate gating of the cheap/expensive halves | owner, 2026-07-15 |
| 3 | Breakdown: kinetics (trans/rot), heat (e_int), potentials SEPARATELY, directional gravity separately from the field one | owner, 2026-07-15 |
| 4 | v1 = stock columns; the per-domain balance is not closed; the gate = the global sum of const-active | owner, 2026-07-15 |
| 5 | Reaction counters de_rules/n_events in v1; R_composition = a measurable remainder, not a column | owner, 2026-07-15 |
| 6 | A separate P-pass kernel, not a fusion into LJInteraction | session, 2026-07-15 |
| 7 | U terms = the antiderivative of the applied force (the load-bearing rule §4) | session, 2026-07-15 |
| 8 | Field potentials (φ tables) = stage v1.5, does not block v1 | session, 2026-07-15 |
| 9 | int64 fixed-point reductions, quantum 2⁻²⁴ (e_buf — native 2⁻⁷), saturation with a marker | session, 2026-07-15 |
| 10 | Measurement point: after the tail prep, against the target structure of the v3 specification | session, 2026-07-15 |
| 11 | CORRECTION: u_lj is booked truncated-SHIFTED (the shift −U_LJ(r_c) = the antiderivative of the applied force; the unshifted book of the first revision gave phantom jumps at r_c); nothing changes in the force kernels | the owner's question, 2026-07-15 |
| 12 | CORRECTION of the point: after the narrow loop, BEFORE the tail prep (the preparation phase invalidates the Verlet/LJ layout by chunk sort); the P-pass is preceded by UpdateLJPositions on a stride tick → the canonical pairing U(x_t)+KE(v_{t−dt/2}) | 2nd revision, 2026-07-15 |
| 13 | v1 API: global sums per-layer, a C struct in sim_api.h (NOT .sdef); the per-domain map is not exported | 2nd revision, 2026-07-15 |
| 14 | Stock is zeroed every tick; flow is cumulative, reset only by SetEnergyMeter; the energy meter is not persisted by save/load | 2nd revision, 2026-07-15 |
| 15 | 4A closed → the work order: energy meter v1 → the split pre-stage (u_lj → u_wall+u_attr) → bonds stage 1 | owner, 2026-07-15 |
| 16 | The point (3rd revision, FINAL): between Verlet build and the narrow loop — lists of zero drift, LJ sites fresh from the tail of the preparation phase, the UpdateLJPositions substep is NOT needed | owner, 2026-07-15 |
| 17 | Universality (§2.4): kernels read only always-existing fields; the report carries a config fingerprint; a balance matrix by systems; the invisibility bit test only in plain | owner, 2026-07-15 |
| 18 | Delivery = a SECOND SESSION on the rails of gpu_log (its own buffer/drain/file; the finishing kernel sums and pushes the record; a new delivery path is NOT written); no getter knob in v1 — the API = one knob SetEnergyMeter(stride, path) | owner, 2026-07-15 |
| 19 | The file contract: text, ALL numbers are integers (byte-wise comparability of runs), a header with quanta, a W record per layer per tick with context (N_molecules, zone), the record type as the first field — D per-domain rows are reserved, v1 does not write them; the decoder + energy_drift_gate in SimTests/common, the judgment outside the engine | owner, 2026-07-15 |
| 20 | There is NO N_frozen in the record: crossing the skin gives no steps in the columns, the zone shift is visible from the rectangle, and the predicate drags topology into the M-pass against §2.4 | owner, 2026-07-15 |

Recorded options (do NOT do without a new decision): on-step kinetics
(v̄ = (v⁻+v⁺)/2); advective Transfer counters; an exact per-event ΔU of reactions;
a fusion of the P-pass into the force kernel; coloring of the visual snapshot by columns.

## 12. Commit ladder (v1)

| # | Commit | Gate |
|---|--------|------|
| 0 | The executor's step 0 (WITHOUT code): reading the docs (this doc → the constitution phase_contracts after 4A → spatial_system_reference → CLAUDE.md) + going through the checklist §13 AGAINST THE CODE + ALL questions to the owner in one list (the 4A Q&A pattern) | the list of questions closed before the first commit |
| 1 | Skeleton: state POD + phase skeleton + API(stride, path) + a channel on the rails of gpu_log + vcxproj | dormant bit for bit (smoke green); stride>0 → a file with a header and W records of zeros, does not crash |
| 2 | M-pass + finalize: columns 1–4 and the context in the file | e_buf from the file == the CPU count from the dump (exact, integers); the files of two runs are byte-wise identical |
| 3 | P-pass: u_lj | manual check on a micro-scene (2-3 molecules, U analytically per §4.1); the observer is invisible (bit test) |
| 4 | Reaction counters de_rules/n_events | a reaction scene: de_rules == Σ ΔE of the catalog × the counter |
| 5 | The scenario `energymeter` in SimTests + SMOKE_SET + NVE CSV mode | the smoke is green as a whole |
| 6 | The calibration NVE run, the drift-gate bar, synchronization of CLAUDE.md/docs | — |

v1.5 (a separate pass, after the field sources or on demand):
φ tables + grid/pair/COM energies of gravity and Coulomb (§4.3).

## 13. Checklist of the implementation plan author (verify IN THE CODE, do not trust the doc)

1. **The insertion point** in WSM::update() / run_completion_interleaved AFTER the
   merged 4A (the transition ring, the current constitution): the slot "Verlet
   built, narrow loop not started", per-layer in the interleaved path.
2. **Freshness of LJ sites at the point**: confirm that between the tail of the
   LJ preparation phase (UpdateLJPositions) and Verlet build NOTHING writes the positions
   of molecules/sites (otherwise bring back the UpdateLJPositions substep of the 2nd revision).
3. **P-pass and the frozen skin**: the rule "each pair = a total weight of 1".
   If skin molecules are not owners of the walk, active–frozen pairs
   will get only ½ → either weight 1 from the active side (a check of the
   partner's frozen bit), or the skin owners are included in the walk. Decide
   by the actual layout of the lists/walk.
4. **inverse_moment_of_inertia of single-site molecules**: what lies in the lookup (0?
   huge?) — a division guard in the column e_kin_rot.
5. **The source of min(λi,λj)** at the measurement point: the same window bytes
   LjTypeLambda that the force kernel reads — confirm validity after the
   end of the narrow loop.
6. **The capacity of the active set** per-layer for sizing the accumulators.
7. **The channel on the rails of gpu_log**: (а) the format of the channel records — 64-bit
   values as pairs of 32-bit fields, the buffer capacity for the tick's W record
   (~25 values × 2 layers); (б) the drain point: the tick record gets into
   the file whole and in tick order — confirm that the gpu_log guarantees
   are inherited by the second channel; (в) the cost of setting up a second
   instance of the channel (buffer, drain, file sink) and the file path from
   SetEnergyMeter to the sink.
8. **u_ext and the skin**: gravity does not act on pinned molecules
   (the integrator does not move them) → their contribution to u_ext is a constant offset
   (constant in a const-active scene, the gate does not care). Confirm: the kick
   does not λ-scale gravity and is not applied to the skin.
9. **The clip of the P-pass contribution** (§9.3): agree the level with the force
   clip (physics_config), the constant — in energy_config.h.
10. **Reaction counters**: the event commit point in the tail execute +
    the host gate of the write (we write only when the energy meter is enabled; a pointer
    in the tick struct — the precedent tick.energy_enabled).
11. **Thermo-fission (E4)**: does the fission event go through the same executor
    and does its rule ΔE / E_diss get into de_rules — spell out the path.
12. **Universality (§2.4)**: compose a list of configurations for
    the scenario §10.1 (plain = bit tests; +exchange/+E1 reactions = sanity
    of columns; fields = a map without balance) and confirm that the energy-meter kernels
    read no optional state at all.
13. **The context fields of the record** (sys_flags, β, G, g, zone): arguments of the
    finalize kernel OR mixing in at drain — choose by the layout of the
    channel; name the sources of the values (settings/tick/active view)
    explicitly in the plan.
