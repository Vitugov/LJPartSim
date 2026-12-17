# Bonds × reactions — executor's report (living)

Plan: `docs/bond_reactions_plan.md`. Execution started: 2026-07-28 ("Go" («Поехали»)).

## Step 0 — executor's checks (а)-(г)

- **(а) The m_bond_off gate**: `bond::molecule_is_bonded` gates itself
  (`bond_degree.cuh:28` — `m_bond_off == 0 → false`). No wrapper is needed;
  in non-bond worlds both the K2 gate and the tripwire cost zero extra reads.
- **(б) Birth formula of the anchor**: `liq_from_e(bounds, e_raw)` is an already
  existing inline (`1_liq_bake_operation.cuh:86-92`), used by the front mark
  (lazy birth: store f(0)) and by the bake's segment store. Moved into a new light
  header `physics/bond/bond_liq_anchor.cuh` (namespace `bond`, the bake
  finds it by lookup from `bond::lists`) — the antiderivative rule: the product's anchor
  and the bake are computed by ONE function, bit for bit.
- **(в) Salt of the product tag**: `tick.world_seed ^ tick.update_index` — both
  fields are already in `ReactionsTickInput` and are already carried into E2 (direction draws).
  The ordinal = a serial counter of the written products (thread 0, ascending
  slot order — deterministic). A new recipe `product_birth_tag`
  (in `bond_birth_tag.cuh`, in the style of spawn_birth_tag: position bits + the domain's
  grid + ordinal + salt, 0→1 remap).
- **(г) SetReactions in a bond world**: the path is clean — `SimAPI_SetReactions`
  is accepted ONLY before Initialize (lifetime contract), the reaction validator
  does not read bond fields; the only link is the В7 reject itself in
  `SimulationInitializer::initialize`. After R1 there are no surprises. Consequence
  for the test: SetReactions BEFORE Initialize (as in reactions_test).

A check of the code confirmed both load-bearing hypotheses of R3:
- the scatter (`1_bond_row_scatter_operation.cuh` Phase S) reads the OLD
  `site_to_mol[r]` for every live row → the donor's back-references in E3 are
  load-bearing, they must be fixed;
- Phase Z clears tag/liq/mol_to_sites only on `[n_post, n_resident)` and
  relies on the inductive invariant "the tail was zeroed by the previous scatter"
  → E3 must zero the freed slots itself (otherwise the S1 spawn gets poisoned).

## Step 1 — mechanics (R1-R4) — DONE, commit 52a397c

Composition (all of R1-R4 in one commit, as the plan requires):
- **R1**: the В7 block was removed from `simulation_initializer.cu`; the neighbouring gates
  (formation⇒enabled, bond⇒energy) were not touched.
- **R2**: `collision_decide.cuh` — `!molecule_is_bonded(...)` as the LAST
  conjunct in own-eligibility and in `n_participating` (short-circuit:
  only eligible candidates pay; in a non-bond world the helper exits on
  `m_bond_off == 0`). The fission impact channel is unreachable in a bond world
  (bond⇒energy ⇒ thermo channel instead of impact) — the partner check
  is not needed there.
- **R3**: `collision_tail_compact_kernel` is bond-aware: the donor's plans
  (tag/liq/mol_to_sites) travel with the swap, the back-references of span rows
  are restitched, EVERY freed slot is zeroed (including the branch
  "the dead one = the last one", where there is no swap — otherwise the inductive tail breaks).
  The rows do not move (the span is the same); orphans of dead degree-0 are harmless
  until the scatter (between Tail and the preparation phase there are no readers of their rows; mech T1/T2
  after E3 read through molecule_is_bonded — correct by construction).
- **R4**: `product_birth_tag` (the third recipe in `bond_birth_tag.cuh`);
  the stamp at all 5 points where products are written (fusion 1-prod, fusion C/D,
  fission A/B); the anchor in `tail_deposit_e_int` instead of the guard call;
  `liq_from_e` moved into `bond_liq_anchor.cuh` (the bake uses the same one).
  The PRODUCT site was removed from the guard's list (the values 2/3 are not reused).
- **Tripwire**: `BOND_REACT_BONDED_DEATH = 110` + `tail_assert_unbonded`.

Gates of step 1: incremental build (touch WSM; `SimTests/kernel.cu` from
the checklist DOES NOT EXIST — the only instantiating .cu of the affected
kernels = world_simulation_manager.cu, confirmed by grep); smoke 22/22
PASS; goldens d0_star / mech_tunnel / react_energy BIT-EXACT (plain worlds
and plain reactions bit for bit — all new paths are behind the m_bond_off gate).

### Micro-details / forks versus the plan

- **Tripwire — call points**: the plan lists the dead-marks + both reuses.
  The reuse slot in fusion is ALWAYS one of the already dead-marked reagents
  (reuse_slot ∈ {w, j}), so a check at the reuse would give a duplicate marker for the same
  molecule. One check per DEATH was placed: the dead-mark of own w,
  the dead-mark of local j (fusion) + the reuse of the fission parent (pass 2, before
  the overwrite). The cross-domain partner is covered by its own owner (each one
  consumes ITS OWN w). The coverage is equivalent, the marker without duplicates.
- **Anchor by q after saturation**: liq is written from the e_int actually written
  (q, after float_to_e_int_saturating) — consistent with the stored
  pair (liq, e) of the bake.
- **The donor's site_to_mol**: a full Chunk {new_slot, k} is written (rank k =
  position in the span by construction of the scatter's Phase W) — one 4B store, no RMW.
- **The anchor may land ABOVE P_BAND_BASE** (a deposit at the top of the window): this is
  legal — the band stores a free coordinate, and f(e) is its honest
  value; the front mark's band branch is stable (tgt == prev → no store).
- **R5 "not our hole"** (confirmed by reading): the asymmetry of
  REACTION_DROP_CAPACITY (the second product of fusion is dropped after the first
  one is written) exists and does not concern bonds — not touched.

## Step 2 — the bondreact test — DONE, commit aedf14c

Sections A-E (see the header of bondreact_test.cu). Key decisions:
- **Exact anchor through isolation**: the product of an isolated micro-pair
  A+B has no exchange partners → e_int is frozen from the deposit, the bake is in the deadband
  (target == anchor) → `liq == f(e)` holds bit for bit for arbitrarily
  long after birth — no race against "fresh" products by λ.
- **Host mirror of f(e)**: the builder's arithmetic (e_low = T_lo·c·128,
  scale = 65535/span) + the kernel's ((e−e_low)·scale, trunc, clamp) — two-op
  float chains without FMA contraction, bit-identical to the device. The gate passed
  with an EXACT comparison from the first run (no tolerance was needed).
- **deltaE 220 inside window C** [26624, 29952] raw — the anchor is non-trivial
  (0 < liq < 65535), checked by a separate check.
- **Inertness in the same domain**: gas A+B at 5 units from the body — the E3 swaps
  travel in the body's domain all bursts; the body's pair graph == the pre-burst one, the mirrors
  are intact, all 36 tags are alive.
- **The reaction validator requires stock chemistry** (a first-run finding):
  deltaE must equal Σchem(reagents) − Σchem(products) —
  `chemicalEnergy: 220` on type A.
- Determinism ×2 (full re-inits, spawns, 50 updates): LMOL+LBND
  byte for byte — from the first run.

Gates of step 2: bondreact 33/0 PASS; full smoke 22/22 PASS; a clean
run 2.2 s.

## Step 3 — finalization — DONE

- Spec §7.3: the "Birth" bullet — the lazy rule + two closed revisions
  (О9 = carry-over; В7 = the product's computed anchor, the antiderivative rule).
- bond_links_design §4c: banner — В7 lifted, interim gate "bonded ⇒
  non-reagent"; the contract "the tag does not survive a type change" is SUPERSEDED
  by the inheritance direction (part B); the section stays as the reference of
  the debt formula.
- solid_authoring_design §7: a note — reactions are NOT hooked to the death channel
  (not needed: the inertness gate + the mirror invariant),
  the channel waits for the inheritance package.
- CLAUDE.md: the block "Bonds × reactions (В7 LIFTED)", the bondreact line in
  the list of tests, the death channel — "reactions will be hooked by the inheritance package".
- Sanitizer: compute-sanitizer memcheck over the FULL bondreact —
  **0 errors**, 33/0 PASS.
- **Proposal to the owner**: SMOKE_SET += bondreact (2.2 s for a clean
  run; closes the only bonds×reactions seam not covered by smoke).
  The decision is the owner's — I did NOT add it to the set.

## Acceptor's checklist

- [x] R1: a bonds+formation+energy+reactions world comes up (bondreact A).
- [x] R2: bonded molecules are non-reagent on both sides (bondreact B:
  the body's graph is unchanged with reacting gas of the same type in the same domain).
- [x] R3: E3 maintains the catalog; freed slots are zero; structural
  integrity after swaps (bondreact D); the S1 spawn is not poisoned
  (solidauth in smoke is green).
- [x] R4: all products have a tag ≠ 0; liq == f(e) exactly (bondreact C).
- [x] The tripwire BOND_REACT_BONDED_DEATH is set up (110), silent by construction.
- [x] Plain worlds bit for bit: goldens d0_star / mech_tunnel / react_energy
  BIT-EXACT after step 1.
- [x] Smoke 22/22 after steps 1 and 2; the determinism leg of bondreact ×2.
- [x] Sanitizer 0 errors (step 3).
- [x] SMOKE_SET += bondreact — CONFIRMED by the owner 2026-07-28
  (the set = 23 participants, full smoke 23/23 PASS).
