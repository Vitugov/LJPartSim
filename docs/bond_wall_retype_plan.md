# Bond core wall retype: ε_B → ε_wall (strength package, step 1)

Owner decision 2026-08-01 (variant B of the WCA question): the bond core keeps
its WCA wall, but the wall runs on the pair's ε_wall (the LJ epsilon product
already present in `BondPairScalars`), not on ε_B. Bonding becomes "add the
Morse well on top of the world's continuous wall" — the excluded volume of a
pair is identical before, during and after a bond.

Context: this is step 1 of the strength ladder discussed 2026-07-31/08-01
(step 1½ = α_bar stretch via passports, no code; step 2 = 2.5σ windows +
liq-gated over-bond destruction channel, separate plan; step 3 = repulsion
softening, contingent on the C2 price-list stand).

## 1. Motivation (numbers)

- The frozen-oscillator budget of a bonded pair is
  `(57 + 2·ᾱ²)·ε_B·dt²/(μσ²)` (substance_validator.cpp:560). The 57 term IS
  the WCA(ε_B) curvature at the well bottom: at the default ᾱ = 6 it is 44%
  of the whole budget. Retyping the wall to ε_wall (tens, vs ε_B in the
  thousands) shrinks that term by ~99.5% → **ε_B can grow ×1.79 at the same
  pair frequency** (or, equivalently, +34% frequency margin at unchanged
  passports). This multiplies with the α_bar stretch of step 1½.
- Birth/death semantics become exact: in
  `bond_event_delta_per_side = ½(1−liq)·(U_WCA(ε_wall) − B)` the wall terms
  on the two sides of the swap are now the same expression with the same
  arguments — they cancel bit-exactly, so δ ≡ −½(1−liq)·U_M·T at every r.
  A birth never swaps walls; compressed births get no force step.

## 2. The change (complete edit list)

Physics (ONE file, the mirror contract keeps force and book together):

1. `Sim/physics/bond/bond_book_math.cuh:91` — `bond_u_bond`:
   `bond_u_wca(r, s.sigma_ab, s.eps_b)` → `s.eps_wall`.
2. `Sim/physics/bond/bond_book_math.cuh:169` — `bond_core_force_over_r`:
   `bond_wca_force_over_r(r2, s.sigma_ab, s.eps_b)` → `s.eps_wall`.

Nothing else computes the bond-core wall: the unbonded WCA leg
(`bond_interaction_operation.cuh:224`) already runs on `eps_wall`; the 0.3σ
tech floor lives inside `bond_wca_force_over_r` and stays untouched.

Validator:

3. `Sim/core/substances/substance_validator.cpp:559-561` — budget becomes
   `(2·ᾱ²·ε_B + 57·ε_M)·dt²/(μσ²)` (the max() collapses: the bonded side now
   dominates the bare-wall side by construction); update the message text.
   `cfg::bondwca::STIFFNESS_BUDGET` value unchanged.

Comments/docs (state the new constraint where the old one is spelled):

4. `bond_book_math.cuh` — header ladder comment and the Д1/Д6 line
   (`U_bond = U_WCA(ε_B) + U_M·T` → ε_wall); one line added to the
   `bond_event_delta_per_side` block: the wall terms cancel bit-exactly, δ is
   pure −½(1−liq)·U_M·T (do NOT rewrite the code form — the general form
   stays correct and the cancellation is exact).
5. `bond_interaction_operation.cuh:34` — the BOND channel comment
   (`F_WCA(ε_B)` → `F_WCA(ε_wall)`).
6. `SimTests/common/engine_blueprint.h:195-196` — the stiffness-budget
   comment; the blueprint's own budget arithmetic (57+2·36) is stale after
   this change.
7. The bond physics spec (§5.1/§7.1 forms referenced from bond_book_math) —
   same substitution, one line on the δ collapse.

No schema change, no new scalars, no layout/capacity changes.

## 3. Invariance statement (what CANNOT change)

`U_WCA(r; ·) ≡ 0 for r ≥ r_e` — both the old and the new wall are
identically zero at and beyond the well minimum. Therefore:

- everything at r ≥ r_e is bit-identical: lattice bonds at rest, the band,
  births/deaths at band distances, the 2σ death (free as before);
- behavior changes ONLY for compressed pairs (r < r_e): softer wall
  (ε_wall ≪ ε_B), larger birth credit, slightly different latch price;
- the latch↔meter identity and NVE closure hold by construction (all six
  book consumers draw from the two edited functions).

## 4. Build discipline

`.cuh` edits → touch the instantiating `.cu` BEFORE Build:
`Sim/physics/world_simulation_manager.cu`, `SimTests/kernel.cu` and the bond
scenario `.cu`s. Verify actual recompilation via the `ptxas -v` lines.
Validator edit is a `.cpp` — tracked normally.

## 5. Gates

Full smoke set. Expected outcomes:

- **green as-is**: bondstorage, bondrupture (the cut frame lives at 2σ where
  both forms are 0), solidauth, bondreact (its exact anchors sit at band
  distances), determinism entries (reproducibility is unaffected; note
  bonds-ON trajectories DO change through compressed encounters — that is
  the physics change, not nondeterminism);
- **may shift numerically**: bondformation (compressed-birth credits),
  bondlatch (latch price on the compressed half of oscillation → St
  numbers, TAU 0.36/0.32 were provisional anyway). If an exact anchor moves:
  re-derive the expectation from the new forms and document it — this is a
  physics change, not a test-fitting situation; scene softening rules apply
  only if a gate fails on scene noise;
- energymeter + energyledger smokes must stay green (shortfall ≡ 0 within a
  run; a one-time total-U step ACROSS versions for saved worlds with
  compressed pairs is expected and harmless — note it in the worklog).
- `golden check` WILL fail → regenerate in the same commit; the commit
  message carries this plan's motivation (the regen rule).

## 6. Stands (validation → exploitation)

1. C1 ladder (the exploitation of the freed budget) — passports only:
   raise ε_B toward ×1.79 at fixed ᾱ, and/or start the ᾱ stretch
   (step 1½); gates per rung: bondrupture F_max scaling, bondformation NVE
   closure, bondlatch stationarity, melt-window T-scales re-measure
   (both temperature scales move with ε_B), bondbody solidification sanity,
   the Δσ jerk stand (BOND_INHERIT_SIGMA_CAP 0.25 was calibrated at the old
   stiffness).
2. Band passport (TAU) re-measure if bondlatch shifted.
3. Optional baseline before everything: C0 bond-length census on current
   physics (melt→quench vs melt→anneal histograms) — feeds step 2 planning
   regardless of this change.

## 7. Risks

- Latch/band recalibration is the only expected numeric churn; bounded (the
  price changes only on the compressed half).
- Old saves: loadable; one-time ledger step (compressed pairs re-priced).
- No structural risk: two-identifier physics diff, no lists/layout touched.

## 8. Commit shape

One commit: physics (2 identifiers) + validator + comments/spec + gate
expectation updates + golden regen. Message: this plan's §1 in two lines.
