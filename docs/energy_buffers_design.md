# Molecule energy buffers (E_int) — design

Status (2026-07-09): the design is agreed with the owner in full — physics, representation,
placement in the pipeline (rebased onto collision pipeline v2, which is already landed),
a two-stage plan. E0 (the field in the data) is being introduced as a separate work item in
the wave of the tracked package. All decisions taken are in the register §10; there are no
open questions blocking the start.

Notation (to avoid collisions): `K0/K1/K2` — the CollisionPass kernels of plan v2
(init/notes/decision); `X1/X2` — the exchange kernels of this plan (decision/apply);
`E2′/E3` — the tail kernels of plan v2 (events/compaction); `E0..E5` — the COMMITS
of this plan (§9); "stage 1/2" — the commit groups E1–E3 / E4–E5.

---

## 1. Goal and motivation

The project's end goal is scenes with complex mechanisms, the flagship is an internal
combustion engine. An ICE by definition converts chemical energy into mechanical work, so
the energetics of reactions (the pressure rise from combustion) is the central mechanism of the scene.

An internal energy buffer `E_int` per molecule solves three problems:

1. **Stability.** Realistic combustion energy injected into the kinetics in a single step
   runs into `VELOCITY_LIMIT` and breaks the physics (fly-aways, wrecked Verlet neighbourhoods).
   The buffer bleeds the energy off at a bounded rate over many updates — the same logic as
   the intro-λ for spawning products.
2. **Heat capacity.** In 2D a molecule has 2 translational + 1 rotational degree of freedom —
   reaction products overheat instantly. The buffer = internal degrees of freedom, a damper
   of the scene temperature.
3. **An honest energy ledger.** Right now fusion is inelastic: the relative kinetic energy of a pair
   `½μ|v_rel|²` silently disappears on merging (the "inelastic sink"), and the exo `ΔE` is splashed out
   as an instantaneous kick (R7), and for a single product the kick is hash-directed, which violates
   momentum per event. With the buffer energy is conserved through reactions, and momentum is always exact.

### Cross-check with the industry (validation of the approach)

- **LAMMPS DPD-E** (`pair dpd/fdt/energy` + `fix eos/cv`): internal energy per
  mesoparticle, heat capacity Cv **per-species**, pairwise antisymmetric exchange along the line
  of centres, the exchange part moved into a separate sweep (Shardlow splitting). An optional
  package.
- **DSMC (SPARTA), Larsen–Borgnakke model**: translational ↔ internal energy exchange
  **only in collision events**, the rate is set by the collision number Z (our `β`), the split is
  statistical by the number of degrees of freedom (our `c`). The canonical scheme used to compute
  real gas dynamics with combustion.
- **LAMMPS `fix bond/react`**: reactions without a buffer, the energy jump is damped with a crutch
  (`nve/limit` around the event). Our scheme is more honest.
- **GROMACS**: no buffers — all internal modes are explicit atomic ones, no chemistry; not a source
  of patterns.

Conclusion: optionality, event-based exchange and heat-capacity-as-a-knob are the industry norm.

---

## 2. INPUT REQUIREMENT: the E_int field in the data (already being introduced — verify)

Before building the physics, the field must travel through **everything that copies a molecule**.
A checklist for verifying the current work; whatever is missing — finish within its scope.

Field: `e_int` of type `e_int_t` in `Domain::molecules` (an SoA array next to `lambda`), init `0`.
`using e_int_t = uint32_t;` — in `data_set/structures/base_types_declaration.h`, next to
`accel_accum_t` and `tracked_id_t`; only the using is threaded through everywhere (the type is replaceable).
**Synchronization**: the field is introduced by step 3 of the tracked package
(`docs/tracked_molecules_design.md`) — in ONE wave with `tracked_id`; the name `e_int`/`e_int_t`
is canonical for both documents (the former working name `mol_energy_t` in the tracked spec has been renamed).

| # | Path | Place | Check |
|---|------|-------|-------|
| 1 | Compaction / remove | `molecules.copy_from` (reaction executor, remove machinery) | the field is part of copy_from |
| 2 | Transfer between domains | molecules prep → Transfer (CollectLeaving → BuildTransferData → TransferMolecules) | the field is in the transfer packet |
| 3 | Chunk sort | ScatterMoleculesByChunks | the field is in the scatter |
| 4 | Save/load | serialization of the domain content (igw pages; the byte size of the content changes!) | **bump the format version**, `saveloadeq` green |
| 5 | Two-layer: tunnel | mech T2 commit (transfer of a molecule between layers) | the field is carried away with the molecule (otherwise the tunnel = a refrigerator) |
| 6 | Spawn / worldgen | content edit spawn, worldgen fillers, `prepare_template` | init 0 |
| 7 | Reaction products | `write_product` (reaction_execute.cuh) | init 0 (the deposit will appear in commit E1) |
| 8 | Determinism dump | `determinism dump` / `cmp` formats | the field is in the dump (catches relocation bugs). **In ONE format bump with `tracked_id`** (step 3 of the tracked package) |
| 9 | Goldens | lz4 dumps include the field → goldens must be regenerated | in one commit with an explanation (format, not physics); **one regeneration for both fields, not two** |

NOT required: H1/H2 windows (the v2 kernels read `source->molecules` through direct references),
the visual snapshot (optional later — colouring by temperature), mech.json.

**Plumbing acceptance test** (may be done within the same work item, or as the first step of E1):
seed the field with a deterministic non-zero pattern (a debug hook modelled on
`SimAPI_DebugPrepareLJ` or a worldgen stub), run a transfer-heavy scenario for
N updates. Invariant: `Σ e_int` over the world is **bit-for-bit** constant (integers, no
writers), the values move across domain/layer/save boundaries without distortion.
**Synchronization**: implemented as a scenario inside the tripwire test of the tracked table
(step 4 of the tracked package) — the same infrastructure and the same test world.

---

## 3. Representation: uint32 fixed-point

### 3.1 Quantum and cap

Scales from the configs: `VELOCITY_LIMIT = GUARD/(2·NARROW)/TIME_STEP = 1.278/20/0.001 ≈ 63.9`,
`MASS_LIMIT = 500`, `ANGULAR_VELOCITY_LIMIT = 10`.

The worst single deposit (two maximal molecules at head-on caps):
- translational part: `½·μ_max·(2·V_LIM)² = ½·250·127.8² ≈ 2.0e6` energy units;
- rotational: `½Iω²` with I ~ 500·R², R~5 Å → ~1e6 per pair;
- plus `ΔE_rule` — requires **`DELTA_E_LIMIT` in reaction_validator** (currently `delta_e`
  is unbounded; proposal: 1e6, modelled on GRAVITY_LIMIT — to cut off absurd inputs).

In total `E_EVENT_MAX ≈ 4e6`. The thermal scale of a "cool" molecule is ~1–100 units,
the transfers of interest start from ~0.05.

```cpp
// core/configs/energy_config.h (new), the D2-accumulators pattern:
static constexpr float E_INT_QUANTUM = 1.0f / 128.0f;              // 2^-7, exact conversions
static constexpr float E_INT_CAP     = E_INT_QUANTUM * 4294967295.0f;   // ≈ 3.36e7
static_assert(E_INT_CAP >= 8.0f * E_EVENT_MAX_BOUND, ">=8 saturated deposits must fit");
```

Dynamic range: ~2^29 is needed, 2^32 is available — three bits of headroom. Roomier than for
ACCEL_FIXED_BITS (the quantity is unsigned, no signed cancellations).

### 3.2 Mandatory guards (unsigned specifics)

1. **Saturating add** on deposit: clamp to `E_INT_CAP` + a gpu_log signal
   (`E_INT_SATURATED`) — overflow means that deposits stack up faster than the drain.
2. **Clamp before subtraction**: `δ = min(δ, e_int)` before `e_int -= δ` — an underflow gives
   +4 billion (a noticeable canary, but it has to be caught by a guard, not by eye).

### 3.3 Exact ledger (the profit of integers)

An exchange transfer is an integer δ of quanta: "subtract from one, add to the other" preserves
the sum **bit-for-bit**, with no float drift over millions of events. δ is computed in float,
quantized to an integer, and both sides — the buffer and the velocity recomputation — use the same
integer δ. The same philosophy as D2 (int accumulators), but the profit here is bookkeeping,
not determinism (the exchange is deterministic even without integers: one writer per molecule,
δ is a pure function of the immobile reads of X1).

**Field contract**: `e_int ≥ 0` always (see §4.4), the unit = `E_INT_QUANTUM`.

---

## 4. Physical model

A single energy-sharing rule across the whole system — **weighted equipartition**:
the radial kinetic mode = weight 1, the molecule's buffer = weight `c` (heat capacity).
It is applied both in the exchange (§4.2) and in the deposit (§4.1). The physical justification is
the RRKM statistical limit: in a long-lived collision complex the energy is shared
by the density of states ≈ by the number of internal modes; an atom-like substance (`c = 0`)
carries no internal energy. (Direct fast reactions in nature share by Polanyi's
rules — wildly asymmetric and specific to each reaction; modelling that per-rule
makes no sense, the statistical limit is the right default.)

### 4.1 Deposit in reactions (replacing the R7 kicks)

With the gate on, the existing R7 kicks (an instantaneous `ΔE` kick, including the hash-directed
one for a single product) are **replaced** by the deposit. With the gate off — the old path, bit-for-bit.

The event pool (the full ledger, including rotation):

```
POOL = E_A + E_B + ΔE_rule + [T + R](before) − [T + R](after, by base velocities)
```

where T is translational and R rotational kinetic energy; "after" is computed from the values
actually written (momentum-exact `v_base`, `ω = L_pair/I` **after the caps**) — then the
clamps automatically enter the bookkeeping. `fmaxf(0, POOL)`: with a tiny moment
of inertia of the product and a large L_pair, "after" may exceed "before" (the ω cap destroys the excess
L, as it does now) — the deposit is clamped to zero, with a log entry.

**The gate becomes BUFFER-INCLUSIVE** (amendment of 2026-07-09, the outcome of the dispute about ordering):

```
rel_ke + E_i + E_j ≥ max(Ea, −ΔE)
```

Reason: a collision lives for several updates (approach ≤ 0.5σ/update with a 2.5σ
zone) — exchanges of PAST updates have already shaved the pair's approach velocity before the exam;
the intra-update order does not protect the gates, "pre-contact" velocities in a steady state
do not exist. But what was shaved off has not vanished — it lies in the buffers of THIS SAME pair. A gate
examining the sum that the exchange conserves is **invariant to the exchange by
construction** — the shaving of Ea dies structurally, not through the ordering of passes. Physics:
internal energy takes part in overcoming barriers (RRKM; Polanyi's late barriers
are taken by vibrations, not by the translational impact). Bonuses: (а) the gate and the pool
measure the same sum — the guarantee `POOL ≥ 0` for endo becomes direct
(at the moment of contact; the tail drift is open question 5); (б) with `E_int ≡ 0`
the gate degenerates into today's one — backward compatibility without a flag; (в) a second
mechanism of the flame front even before E4: fuel warmed by the exchange passes
the gates more easily. A semantic shift of the catalogue: a hot scene reacts more readily — deliberate.

Splitting the pool by weights:

- **Fusion → 2 products / fission → A+B**: weights `1 : c_C : c_D`. The kinetic share
  `POOL/(1+c_C+c_D)` goes to the existing axial kick (`s_c/s_d`, momentum-exact,
  capped; **what is not delivered because of the cap returns to the buffers** — no losses). The buffer
  shares are `∝ c_C : c_D`. With a global `c` in v1 the products split equally automatically.
- **Fusion → 1 product**: there is no axial mode — **the whole pool goes to the buffer** regardless of `c`.
  This is not a hack but physics: capture A+B→AB in nature does not proceed without a third body precisely
  because the binding energy has nowhere to go except the internal modes.
- **Fission**: `POOL = E_C + ΔE_rule` (+ the same ledger correction), split as for 2 products.

### 4.2 Exchange pass (relaxation to equipartition)

A pair (i, j): axis `n = (r_j − r_i)/|r|`, radial relative velocity
`v_n = (v_j − v_i)·n`, radial kinetic energy `K_n = ½μv_n²`, `μ = m_i m_j/(m_i + m_j)`.

```
S    = K_n + E_i + E_j
K_n* = S · 1  /(1 + c_i + c_j)
E_i* = S · c_i/(1 + c_i + c_j)
E_j* = S · c_j/(1 + c_i + c_j)

E_i' = E_i + β·(E_i* − E_i)        // and likewise E_j', K_n'
```

Then the impulse along the line of centres:

```
v_n' = sign · sqrt(v_n² + 2·(K_n' − K_n)/μ)
Δp   = μ·(v_n' − v_n)
v_i −= (Δp/m_i)·n ;  v_j += (Δp/m_j)·n
```

Properties:

- **Momentum and angular momentum** are conserved exactly (the force acts along the line of centres).
- **Total energy**: only the radial mode changes (KE = KE_com + ½μ(v_n²+v_t²)),
  the ledger is exact.
- **Two-sidedness**: a hot buffer gives to cold kinetics AND hot kinetics
  pumps cold buffers. The second is mandatory — otherwise compressing a gas does not heat the buffers
  and the whole heat capacity / the feed of endo is lost. Therefore **all suitable pairs
  exchange**, not only molecules with `E_int > 0`.
- ~~**Sign rule**: release (K_n grows) only on separation (`v_n ≥ 0`), absorption —
  on approach. Does not deepen overlaps; "recoil after the collision".~~
  **REMOVED (owner, 2026-07-14)** — the rule turned out to be the sole
  source of a numerical heating pump (the A·β term, +8.7%/hour at the working
  point): it FORCIBLY correlated the sign of the transfer with the phase of the collision,
  and the correlation with the contact force did not let the mixed-time errors
  average out. The direction of the transfer is now set by the relaxation itself — it is
  phase-even (driven by K_n = ½μv_n², blind to the sign of v_n); together with the sync frame
  the residual falls to +0.5%/hour (×17). Diagnostics: bare impulse without the rule
  and without the sync frame pumps IN THE NEGATIVE direction — the rule overpowered the natural
  cooling correlation with a stronger heating one. The protection against "release on
  approach deepens overlaps" rides on the caps v_cap/ε_max (dense scenes
  are stationary). Bonus: the inter-buffer channel of the pair opened up (E_i↔E_j
  equalization, which the rule choked on approach) — gate s9b1.
  The full history (the ladder sync→narrow→drag→LA→OU and the measurements) is in
  `docs/energy_e3_e5_worklog.md`; alternatives of the FD class (LA/DPDE)
  rejected by engine data ("a thermometer on contacts" + the variance of the
  full redraw).
- Rotation does NOT take part in the exchange in v1: spins thermalize on their own through the LJ torques of the sites,
  the buffer↔rotation coupling arises transitively.

### 4.3 Caps

- `ε_max` — the maximum of |K_n' − K_n| per event; implemented as a **reduction of the step toward the target**
  (a smaller effective β for the event), not as subtracting a fixed piece.
- `v_cap` — a fraction of VELOCITY_LIMIT for the resulting `v_n'`; also by shrinking the step.

Quantization: compute the float deltas, apply the caps with a common multiplier s ∈ [0,1],
quantize the buffer deltas to integers (clamp by the available balance), the kinetics receives
exactly `−(δ_i + δ_j)·E_INT_QUANTUM` — the sum is conserved exactly. Fix the order of the clamps
deterministically (first δ_j, then δ_i, or proportionally —
decide at implementation, only the fixedness matters).

### 4.4 The invariant E_int ≥ 0 — by construction

The relaxation step is a convex combination: `E_i' = (1−β)·E_i + β·E_i*`, both operands ≥ 0 ⇒
the result ≥ 0 for `β ∈ (0, 1]` (static_assert; β > 1 = overshoot, the only way
to go negative). The caps shrink the step — we stay on the segment [current, target]. Under the root
`v_n'` is non-negative for the same reason (`K_n' ≥ 0`).

Discrete writers are guarded by their firing conditions:
- deposit: `fmax(0, POOL)` (§4.1);
- endo deduction from the buffer (future): a gate "is there enough" BEFORE the event commit;
- thermo-split (stage 2, §8): the write-off is guarded by the trigger — the event is valid
  only when `E_C ≥ E_diss` (the stochastic rate grows with E_int, but below
  the cost the decay does not fire).

The integer representation adds its own guards (§3.2). A canary for debugging:
a "minus" reached before the clamp / an underflow — a gpu_log signal modelled on
`REACTION_DROP_CAPACITY`.

---

## 5. Placement in the pipeline (collision pipeline v2)

The substrate is collision pipeline v2 (`docs/collision_pipeline_plan.md`, LANDED
2026-07-09): chemistry by Verlet contacts, the decision at the head of the update, physics and
commit in the tail; the reaction staged snapshot and the ring scan are removed. The exchange
is embedded as an **isolated system** (an owner requirement): what it shares with chemistry is only
the substrate of the K1 notes (read-only, like the Verlet lists) and the world state;
nobody reads foreign scratches, the systems do not contain each other's code.
The prehistory of the decisions (the else branch, the order of passes, the cancelled merge of δ into K2,
the snapshot schemes) — register §10 and the §10 amendment of plan v2.

### 5.1 Canon of the update

```
verlet build → K1 notes               — shared substrate (nearest site-site partner)
X1 exchange-decision: mutuality → δ   — gate: buffers on; read-only on bodies
X2 exchange-apply: impulse + e_int to own — gate: buffers on
K2 reactions-decision: mutuality →    — gate: catalogue non-empty;
   gates → verdicts                     sees the POST-exchange world
narrow loop ×10                       — on post-exchange velocities
TailExecutor: E2′ (reactions only —
   deposit §4.1, dead marks, products) → E3 compaction
trailing prep
```

Key properties:

- **Exchange at the head, reactions deferred.** The exchange does not change the layout (only
  values: velocity, e_int) — the deferral of v2, which protects the mutation of the SET,
  is not needed for it; the released energy enters the dynamics in the same update.
  The exchange does not go inside the narrow loop (leapfrog half-step, Verlet invariants);
  the rate is set by β, not by frequency — the precedent of DSMC (exchange on
  collision events) and of the Shardlow sweeps of DPD-E.
- **The exchange is UNCONDITIONAL for every mutual pair, including reacting ones**: every
  collision exchanges heat, some in addition react
  (Larsen–Borgnakke verbatim). For a reacting pair the exchange is mathematically
  neutral — fusion sweeps the SUM of the accounts (buffers + rel-KE) into the pool, the exchange
  only pours between them: the pool/impulse/product are the same (the float bits of the pool
  will shift — goldens E2 as semantics). The verdict encodes chemistry only.
- **X1/X2 are separate** because of the race of body reads/writes: X1 read-only computes δ
  (writes only into its own scratch slot), X2 applies only to its own molecules and
  reads immobile data (positions do not change between X1 and X2). Barriers are the boundaries
  of kernel launches; snapshots are not needed.
- **Cross-domain pair**: both sides compute one transaction from identical
  reads (bit-identical), each domain writes only its own — the seam contract of v2.
- **X1 filters** (a pair candidate): valid + non-frozen + mature (phantoms are outside
  all event systems, §6) + non-mech (§8b). Type/substance are NOT filtered —
  heat conduction goes through chemically inert substances too. K2 applies
  its own group of filters independently (isolation).
- **The unmatched wait**: mutual pairing does not match everyone every update
  (the nearest to A is B, the nearest to B is C ⇒ A has no pair); the effective rate is
  `β_eff = β · fraction_matched` (measured in E3), loners with no neighbours
  hold their energy until a collision — physical.

### 5.2 Gating

The two systems are gated independently, there are no common gates: buffers on/off is a
SimSettings switch (§6): off ⇒ X1/X2 do not launch, `e_int` is not
read anywhere; catalogue empty ⇒ K2/the tail do not launch, the exchange works.

### 5.3 Determinism and goldens

- Gate off ⇒ bit-for-bit the current behaviour; the determinism smoke and the goldens are untouched
  (except the one-time dump format bump from §2, items 8–9).
- Gate on ⇒ under the current policy a host-gated feature enters the Phase F audit table.
  Internally the design is determinism-clean: one writer per molecule (X1 writes δ only
  into its own slot, X2 — only into its own molecules), read consistency via launch
  barriers, no float atomics, integer transfers, pair_draw is not needed (the exchange
  fires always, the magnitude is a function of state). The audit follows the general Phase F plan.

---

## 6. Knobs and API

| Knob | Meaning | v1 | v2 |
|------|---------|----|----|
| gate | on/off of the entire feature — a switch in **SimSettings** (owner, 2026-07-09). **OFF ⇒ `e_int` IS NOT READ by any kernel** (saving bandwidth, not "reading zero"): the gates are purely velocity-based (as today), X1/X2 do not launch, the executor is the legacy R7 path; bit-for-bit the current behaviour. **ON ⇒ the buffers enter all energy sums where appropriate** (fusion gate, deposit pool, exchange) | SimSettings, persisted with the save | — |
| `c` | heat capacity: the equilibrium share of a molecule's heat in the buffer = c/(3+c) | global | per-substance (a column of the substance catalogue, like Cv in `fix eos/cv`) |
| `β` | relaxation rate per event, (0, 1] | config/API | — |
| `ε_max` | cap on the transfer per event | constexpr | — |
| `v_cap` | cap on the resulting v_n' (a fraction of VELOCITY_LIMIT) | constexpr | — |
| ~~`EXCHANGE_RADIUS`~~ | DIED with the rebase onto v2: the exchange partner = the collision partner from the Verlet contraction | — | — |
| `IMMATURE_MOLECULES_EXCHANGE` | whether phantoms (a ticking λ) take part in the exchange | constexpr, **default `false`** (owner 2026-07-09): a phantom is outside ALL event systems — chemistry (the flip of `IMMATURE_MOLECULES_REACT` → `false` is **ALREADY IN THE CODE**, reactions_config.h, arrived with the collision wave; the goldens of that wave reflect it — smoke green; the E2 item is closed ahead of schedule), exchange (a filter in X1), the thermo-split of stage 2 (the same mature filter). Subject vs environment: the rule forbids a phantom to BE A PARTY to an event; a passive role (`LAMBDA_GHOST_PARTICIPATE_IN_REACTIONS = true` — the phantom's impulse as an impactor) is legitimate, the precedent is the skin in the grav splat; in ON mode the impact dies in E4. A product buffer sealed for the ramp = a built-in fuse; a neighbour with a note-on-a-phantom waits an update (nominal, like frozen) | — |

The gate lives in SimSettings (owner's decision; the settings inbox drain is already atomic);
c/β — next to it or via the `SimAPI_SetGravityG` API pattern — a detail of E1. The caps are
constexpr in `energy_config.h`. The parameters are persisted with the save.
**The decision is the owner's**: whether global c/β suffice, or c should be per-substance right away
(then — a field in the substances schema, +1 revision).

Landmarks for intuition. Only ONE mode takes part in the exchange pot (the radial relative one),
while the full thermal motion of a molecule in 2D has THREE (2 translational + rotation); in
equilibrium each mode carries ½kT, the buffer — c·½kT. Hence the equilibrium share of a
molecule's heat in the buffer = **c/(3+c)**: `c = 0` — the buffer is empty (the limit of an instantaneous kick at
β→1); `c = 1` — 25%; `c = 3` — 50%; `c = 9` — 75% (a heavy reservoir, smooth
combustion). This is an idealization: pairing with the nearest neighbour, the sign rule, the caps and
the LJ potential energy shift the actual constant — the E3 thermometer must
MEASURE the real ⟨E_int⟩/⟨E_kin⟩ over a grid of c, scenes are calibrated from the table, not from the
formula. The balance is statistical: one event makes a β-step toward the target, an individual molecule
at a given moment may be arbitrarily unbalanced — c governs the averages over the gas.
Real physics: rotation relaxes within a few collisions, vibrations within
hundreds to millions, so a small β is the norm, not a simplification.

---

## 7. Observability and calibration (before the thermo-split and scenes)

The SimTests scenario `energyledger` (modelled on gravmeasure):

1. **Ledger test**: N updates with reactions and exchange; `Σ(T + R + e_int·q)` over the world —
   the drift within what the clamps explain (every clamp is logged, counters are printed).
   For pure plumbing (no writers) — `Σ e_int` bit-for-bit (§2).
2. **Thermometer**: a histogram of E_int, the mean by region.
3. **Relaxation time**: seed hot buffers in a half-domain, measure the equalization time τ of
   E_int ↔ kinetics in updates for a (β, c) grid — a calibration table for scenes.
4. **Match fraction** of the mutual pairing at the working density (for recomputing β_eff).
5. **The λ pump — a caveat for the PASS criteria**: the intro-λ scales
   the pair potential IN TIME — mechanical energy in the ramp-up windows is not conserved
   (an existing property of the λ system, unrelated to the buffers, but the ledger
   will SEE it). Clean PASS criteria — on scenes without births (reactions off);
   on scenes with reactions the λ contribution is reported as a separate line and is not gated.

---

## 8. Thermo-split — STAGE 2 of the same assignment (owner's decision, 2026-07-09)

The Lindemann mechanism: collisional activation (the exchange heats E_int) + spontaneous
decay. With buffers enabled the thermo channel **REPLACES the impact channel** (not a third channel
alongside, but one mechanism per regime — the "E4 epoch" as a separate package is dead):

- **buffers ON**: fission = self-decay. The trigger is a stochastic rate growing with
  E_int (Arrhenius-like, the `rate_per_step` + hash-draw pattern; a deterministic
  threshold was rejected: synchronous volleys in a warmed zone + the temperature curve of the rate
  cannot be fitted to legacy, see fissioncal). No partner is needed at all — the gate reads
  only its own `e_int` (more local than the impact channel, ideal for the isolation of systems).
  Bookkeeping: the children receive `E_C − E_diss + ΔE`; non-negativity is automatic
  (the trigger = a sufficiency check), a cascade is excluded by the write-off. Phantoms
  (a ticking λ) are OUTSIDE the channel (the same mature filter as chemistry has; the rule
  "a phantom is outside all event systems", §6).
- **buffers OFF**: the legacy impact channel (`rel-KE with the partner from the note ≥ E_diss`),
  bit-for-bit today. A permanent regime fork of the trigger in K2 — the price is accepted
  (small, regime-gated, `e_int` is not read when off).
- The stochastic channel `rate_per_step` is orthogonal, works in both regimes.
- `dissociation_energy` — regime semantics: off = the impact energy threshold; on =
  a parameter of the thermo channel (after fissioncal). A `thermal_threshold` field is NOT needed.
- `c = 0` kills thermo-activation (the buffer holds nothing) — physically honest
  (an atom has nothing to decay with); with a per-substance c (v2) the validator checks c > 0
  for fission substances.

**Why stage 2 and not at once with the exchange**: the rate of self-decays is a function of β/ε_max/c;
"one variable at a time" is achieved by the order of acceptance: stage 1 (E1–E3) calibrates
the exchange with the thermometer on catalogues WITHOUT fission rules, stage 2 builds the decay on a
measured foundation. The intermediate regime (buffers on + impact) exists only
inside the assignment — scenes are not calibrated against it.

### Autocalibration fissioncal (stage 2, goal — to reproduce the legacy behaviour)

The owner's goal: the parameters of the thermo channel are selected AUTOMATICALLY so as to
reproduce the behaviour of the impact channel (not bit-for-bit — approximately). A scenario
modelled on the thermometer:

1. A reference world with a fission catalogue at a controlled temperature (thermostat);
   a run with buffers OFF → the split rate (events/update per molecule of the substance).
2. The same world, buffers ON, candidate parameters → the same measurement.
3. Fitting until they match (secant / binary search).

The basis of solvability: both mechanisms are Arrhenius-like in T (impact ∝
exp(−E_diss/kT) — the tail of the impact distribution; thermo ∝ exp(−E'/⟨E_int⟩),
⟨E_int⟩ = c·½kT). A fit over TWO temperature points (threshold + prefactor = two
parameters) gives a match over a range, not at a point. The equivalence is approximate anyway
(impact has an instantaneous response to a hot impact, thermo has a warm-up delay
through β): fissioncal measures and REPORTS deviations at the edges of the range;
the match tolerance at the working points is the owner's decision at the acceptance of stage 2.

### 8a. Buffer-inclusiveness of the impact gate (HISTORICAL — lifted by the channel replacement)

> The question below was analysed before the decision "thermo REPLACES impact with buffers on" and was
> LIFTED by it: there is no mixed gate any more in any regime (on — a pure E_int rate,
> off — a pure rel-KE). Kept as a record of the analysis (whose buffer would have been entitled
> to enter and why a gate without a write-off = a cascade).

The question: whether to include buffers in the fission impact gate (`rel-KE ≥ E_diss`), by analogy
with the fusion gate.

**Whose buffer is entitled to enter.** Only `E_C` — the buffer of the molecule being split itself:
the bond is broken by the energy concentrated IN IT (the impact + its vibrations;
Lindemann). The partner's buffer — NO: the partner is not consumed, a V-V transfer during
the impact is unrealistic, and whatever had to flow over has already been flowed over by the X1/X2 exchange. Including
another's buffer would give the artifact "a cold molecule splits against a hot one". (For fusion
both buffers are legitimate — a common complex is formed, both enter the product pool.)
There is one meaningful form: `rel_ke + E_C ≥ E_diss`.

**A trap: a gate without a cost = a cascade.** The impact channel today is a pure trigger
(energy is not consumed, v1). While the gate is velocity-based — harmless. But if the gate
passes AT THE EXPENSE of E_C without a write-off, the children inherit the whole pool `E_C + ΔE` → themselves
pass the gate → a chain cascade of decays out of nothing (the same artifact that
E4 defends against with the mandatory `E_C − E_cost`). So a buffer-inclusive impact gate
is not introduced without write-off bookkeeping — and that is already half of E4 (how much to write off
on a mixed pass, threshold vs Arrhenius, unification with the behaviour with
buffers off — the question already stands in plan v2).

**Decision-recommendation:** E2 — the impact gate stays purely velocity-based. The asymmetry
with the fusion gate is not scary: the buffer-inclusiveness of fusion cures a specific disease
(multi-update shaving of the approach by the exchange); the fission channel has no such disease —
the shaving merely DELAYS the split by some updates, and does not block it systematically. E4 —
`rel_ke + E_C` enters together with the write-off of the cost and probably ABSORBS
the separate thermo channel: "self-decay" = the same gate at rel-KE ≈ 0 (one decay hook
instead of two — the unification that plan v2 is already thinking about).

### 8b. Mech twins (axis/pin) ↔ buffers — owner's decision 2026-07-09

> **BEHAVIOUR CHANGED 2026-07-30 (owner).** The E2 implementation took bit A as the marker —
> but mech v2 (reaction parity E4) changed the semantics of the bit from "this is mech"
> to "not your turn to react in this update": every update exactly ONE
> twin passed the X1 filter and received a one-sided velocity kick from the
> contacts of its layer. For free DOFs (mask 0) this was an engine of unfastening twin pairs
> (the Σ-mix of BodyResolve equalizes only the acceleration accumulators, nobody
> reconciles the velocities) — found on the ICE assembly Э4.3
> (ice_engine_worklog). Fix: the X1 filter (both sides of the transaction) reads
> `tracked_id != 0` — payloads are buffer-inert ALWAYS, as v1 of this
> paragraph intended. A deliberate extension: ANY tracked molecule is exchange-inert
> (the production writer of tracked is only mech; the SimTests debug stamp is a
> test seam); a future non-mech client of tracking must revisit this
> filter. Consequences for the neighbourhood: a molecule whose K1 note pointed to a payload
> does not exchange at all in this update (there is one note, no fallback) — the exact
> precedent = the frozen skin; a pin under load = a point inclusion of
> skin, the load-bearing cells of the pocket are deprived of continuous E_buf relaxation (bond
> events and mechanics are not affected). Inter-layer heat conduction through the pin
> did not exist before either (the exchange is intra-layer). A noted limitation:
> if friction-heating of the nodes becomes a feature — return here (a two-sided
> transaction distributing dv to both halves, "variant В" of the investigation).

**v1 (this assignment): the axis and the pin are buffer- AND chemically inert.** Twins
are excluded from the exchange (a filter in X1) and from reactions (a filter in K2) by a single
mech marker (which marker is cheapest to reach for the kernels — bit A /
a mech register flag — a detail of E2 next to the tracked table). Consequences:
the twins' buffers ≡ 0 (no deposits, no exchange), the stage 2 thermo channel is
silent on them automatically; mech objects are athermal; cooling of scenes is the zone
thermostat F5 / open boundary. Rationale: extra complexity is not needed, 95% of
scenarios are satisfied with this.

Why v1 is a simplification, and NOT a forced invariant (the owner's correction to
the early "no variants"):
- **Chemistry on twins** — a designed path: a twin reacted/
  decayed → rebind miss → DYING → the nominal decay of the object (DYING is exactly the
  universal loss detector feeding decay). May be enabled later.
- **Exchange on twins** — valid through the SYNCHRONIZER: the twin machinery
  already equalizes poses/velocities every integration phase; extending it to
  `e_int` removes the asymmetry of the exchange kick by the same construction that keeps
  the twins identical. Fully within the concept of a "double molecule".
  BONUS: synchronizing the twins' buffers = a thermal bridge between layers almost
  for free (heat enters by exchange in layer A, the synchronizer equalizes,
  the exchange spreads it in layer B — "a hot piston heats the shaft layer") — a separate
  "thermal mech" feature is not needed.

**Recorded for later, NOT implemented in the current plan** (the trigger for introduction:
a scene needed heat exchange through a mechanism or chemistry on twins).

---

## 9. Commit plan

> **STATUS (2026-07-10): E0 accepted (133d659), E1 = ae52717, E2 = b5ef473,
> E3 = 9af8ed3, E4 = 0500c21, E5 = 27b8fcd — ALL in master (not pushed),
> gates green. The full report on all steps: `docs/energy_e0_e5_worklog.md`
> (consolidated; the E3–E5 part is incorporated from `energy_e3_e5_worklog.md`).
> With the owner: acceptance of the fissioncal tolerance (×0.22/×1.22/×1.43, worklog §E5),
> the Unity rebuild (.sdef grew EnergySettings), recalibration of K_T/K_P at the
> working point of the ICE scenes at the first scene.**

| # | Commit | Content | Gate |
|---|--------|---------|------|
| E0 | Plumbing (in progress) | the `e_int` field + all relocations (§2, checklist) + bump of save/dump versions + regeneration of goldens (format). **Synchronized with step 3 of the tracked package: a common wave, a common bump, a common tripwire** | `saveloadeq`, determinism smoke, Σ-conformance |
| **STAGE 1** | | | |
| E1 | Deposit | `energy_config.h` (quantum/cap/asserts), `DELTA_E_LIMIT` in the validator, a ledger deposit in TailExecutor instead of the R7 kicks (gate on), the gate in SimSettings + persistence | gate off bit-for-bit; a unit estimate of POOL |
| E2 | Exchange | X1 (mutuality → δ) + X2 (apply) at the head before K2, a buffer-inclusive fusion gate, caps + guards, gpu_log signals; X1 filters: phantoms (§6) + mech twins (§8b) | a ledger test by hand. (The flip of `IMMATURE_MOLECULES_REACT` → `false` is ALREADY in master with the collision wave, the goldens reflect it; excluded from E2) |
| E3 | Observability and calibration of the exchange | the `energyledger` scenario (§7), a calibration table (β, c) — on catalogues WITHOUT fission rules | scenario green, PASS criteria |
| **STAGE 2** | | | |
| E4 | Thermo-split (replacing the impact channel with buffers on) | a regime fork of the trigger in K2 (on: a stochastic E_int rate + the write-off `E_C − E_diss`; off: legacy impact), regime semantics of `dissociation_energy` | fissioncal PASS |
| E5 | Autocalibration fissioncal | §8: legacy rate vs thermo rate, a fit over two T points (threshold + prefactor), a report of deviations at the edges | match tolerance — owner's acceptance |

E1 and E2 can be merged if E1 cannot be meaningfully tested without the exchange (the deposit accumulates —
verified by the thermometer without a drain; most likely the split will hold).

---

## 10. Decision register

| Question | Decision | Rationale |
|----------|----------|-----------|
| Optionality | host-gated; off = the old R7 path bit-for-bit | the host-gated features policy; goldens stay alive |
| The "share in the buffer vs in motion" knob | the heat-capacity weight `c` (+ the rate `β`), a single weights rule `1 : c : c` everywhere | a physically honest form of the same knob; RRKM; Cv per-species = LAMMPS practice |
| Fate of the R7 kicks | with gate on they are replaced by the deposit; the hash kick of a single product goes away | the buffer removes the per-event momentum violation |
| Split between products | ∝ c (with a global c in v1 — equally) | the RRKM statistical limit, not by mass and not equally |
| Fusion into 1 product | the whole pool into the buffer | third-body physics |
| Who exchanges | ALL mutual pairs, including reacting ones (the owner's revision of either/or 2026-07-09); not only E_int > 0 | the exchange = an unconditional property of a collision (Larsen–Borgnakke); for a reacting pair it is neutral (the sum of the accounts is invariant, fusion pools it whole); otherwise there is no heat capacity/absorption |
| Cadence | once per update, the head of the update (X1/X2 after the K1 notes), outside the narrow loop | leapfrog/Verlet invariants; the DSMC/Shardlow precedent |
| Pairing | REBASED onto v2: the exchange partner = the collision partner from the Verlet contraction (K1/K2 notes); EXCHANGE_RADIUS is not needed | plan v2 §4, §10 |
| Order exchange×chemistry | FINAL (owner 2026-07-09): either/or revised — the exchange is unconditional for every mutual pair (including reacting ones), chemistry executes in a second pass. For a reacting pair the exchange is neutral (the sum buffers+rel-KE is invariant, fusion pools it whole — the pool/impulse/product are the same). The gates are protected NOT by the order (the intra-update order does not protect — past exchanges have already shaved the approach), but by the buffer-inclusive gate. The verdict encodes chemistry only; the else branch and the priority die | §5.1; plan v2 §10 (amendment) |
| Home of the exchange execution | the HEAD, BEFORE the reaction decision, as an ISOLATED system (owner 2026-07-09, final): X1 (mutuality → δ, read-only) → X2 (apply to own) → K2 (reactions, sees the post-exchange world). The exchange does not change the layout — deferral is not needed for it; the loop runs on post-exchange velocities. Isolation of systems is the owner's requirement: only the substrate of the K1 notes is shared, nobody contains foreign scratches/code; buffers off ⇒ X1/X2 do not launch (zero branches in chemistry), catalogue empty ⇒ K2 does not launch (the exchange works). Price: mutuality twice + 1 launch + a repeated read of pairs (~tens of µs). The early merge "δ in the reaction K2" is CANCELLED as coupling the systems. Mech twins: the v1 filter per §8b | §5.1 |
| Buffer-inclusive gate | `rel_ke + E_i + E_j ≥ max(Ea, −ΔE)` (amendment 2026-07-09): the sum that the exchange CONSERVES is examined, → the gate is invariant to the exchange by construction; the shaving of Ea (absorption on approach, accumulated over a multi-update collision) dies structurally. Physics: RRKM/Polanyi — internal energy takes part in overcoming barriers. E_int ≡ 0 ⇒ today's gate (compatibility without a flag). A semantics shift: a hot scene reacts more readily (a second mechanism of the flame front before E4) | §4.1 |
| E_int < 0 | excluded by construction (a convex combination) + guards of the discrete writers + fmax/clamp against rounding | §4.4 |
| Representation | uint32 fixed-point, quantum 2⁻⁷, derived from the caps | §3; an exact ledger; the D2 pattern |
| Thermo-split | STAGE 2 of the same assignment (owner's decision): buffers on ⇒ thermo REPLACES the impact channel; off ⇒ legacy impact bit-for-bit; per-rule opt-in and `thermal_threshold` are NOT needed (regime semantics of `dissociation_energy`); autocalibration fissioncal against the legacy rate | §8 |
| Capturing the energy sheared off by the caps into the buffer | REJECTED: the caps are safety valves, their energy = numerical garbage (placement overlaps, discretization), banking it = preserving error and masking scene instability. A force clamp additionally gives no local ΔE (the loss is non-local); for a velocity clamp ΔE is exact. Instead of capture — counters of the sheared energy in gpu_log (needed by the E3 ledger). Revisit only by E3 data and only for the velocity clamp (bank min(ΔE, ε_max)) | discussion 2026-07-09 |
| Phantoms (immature λ) | outside ALL event systems until maturity: chemistry (the flip of `IMMATURE_MOLECULES_REACT` → `false` in E1/E2 — owner 2026-07-09), exchange (the X1 filter), thermo-split (the mature filter); default `IMMATURE_MOLECULES_EXCHANGE = false` | §6; a product's sealed buffer = a built-in fuse; the new rationale cancels the early "not essential" (said before the buffers) |
| Mech twins | v1: the axis/pin are buffer- AND chemically inert (a single mech filter in X1 and K2; buffers ≡ 0, the thermo channel is silent). Recorded for later: exchange through extending the twin synchronizer to e_int (= a thermal bridge between layers for free) + chemistry on twins through the nominal DYING decay | §8b |
| Skin pairs in the exchange (the note's partner is beyond the LJ cut, in the GUARD band) | WITHOUT a filter, literally by the note (confirmed 2026-07-09): the reach of the exchange = the reach of the pairing by construction (β is not scaled by distance — only the pairing controls geometry); the effect is only in sparse regions, bounded by GUARD; an honest filter = a lookup of the pair's σ (not "one line"). Trigger for revisit: a calibration distortion visible to the E3 thermometer | executor's question E |
| Exchange sign rule | **REMOVED (owner, 2026-07-14)**: the sole source of the A·β pump (+8.7%/hour → +0.5%/hour without it with the sync frame); the direction of the transfer — from the relaxation, phase-even; overlap protection = v_cap/ε_max; the inter-buffer channel of the pair is opened (gate s9b1). FD alternatives (LA full redraw / OU mix) rejected by engine data: the variance of large jumps + the "thermometer on contacts" (a class defect of redraw schemes). The full history — energy_e3_e5_worklog.md | §4.2 |
| Exchange every narrow step (×10) | DEFERRED (the owner has the mechanism). Geometry: with a cap of 0.025σ/step the approach of a pair is ≤ 0.5σ per update < the interaction radius — collisions last ≥ several updates, once-per-update misses nothing; correctness does not suffer. ×10 only raises the CEILING of pumping (~½μv_cap² per event; ~1300 units/update → a deposit of 5000 is bled off in 4–10 updates — fine for a deflagration). Price: performance in the hot loop + editing velocities between kick/drift (a new invariant of the leapfrog contract, a point in the two-layer interleave, an audit). The upgrade is fully compatible (the same formula, c does not change, β/10). Triggers for revisit: (1) E_INT_SATURATED in calibrated scenes; (2) the flame front is limited by the release rate at β=1/ε_max=max; (3) a scene requires heat conduction higher than achievable, a zone thermostat does not cover it | discussion 2026-07-09 |

Open questions (do not block E0/E1):
1. Is c global via the API or per-substance right away? (recommendation: global in v1)
2. The exact order of clamps when quantizing the exchange deltas (§4.3) — to be fixed at
   the implementation of E2.
3. PASS criteria of `energyledger` (the permissible ledger drift from the caps) — from the results
   of the first E3 runs.
4. ~~The home of the exchange transaction execution~~ **DECIDED (owner, 2026-07-09):
   the HEAD, as an isolated system** — X1 (mutuality → δ) → X2 (apply) before K2;
   the exchange does not change the layout, there is no reason to defer; the loop runs on post-exchange velocities
   (§5.1, register §10). Mech twins — decided in §8b (v1: inert, a single
   mech filter in X1/K2; the choice of the concrete marker is a detail of E2).
5. **Endo pool < 0 in the tail: clamp or cancel** (discussion 2026-07-09): the gate measured
   the energy at contact, over the cycle the pair has decelerated — an endothermic reaction may lack
   rel-KE at the moment of execution (the reaction would go through "at a discount"). Default: fmax(0,POOL)
   + a log (a legalized leak in a rare corner). An alternative, if the E3 ledger shows
   a noticeable leak: cancelling the endo event in the tail when POOL < 0 — both sides of the seam
   compute the same pool from the same live data (the invariant of the partner's immobility
   in E2′), the cancellation is consistent by construction.
