# Bonds × reactions, part B — bond inheritance (plan-task)

Status: TASK for the executor. The physical forks were closed by the owner
on 2026-07-28 (the dialogue after part A); the plan was checked against the code (executor, booking
library, dictionary, workspace — files:lines below). It lifts the interim gate
of part A "bonded ⇒ non-reactive" and makes solid-state chemistry possible: rusting
in place, etching from the surface, emergent heat of sublimation.

## Owner's decisions (fixed, NOT discussed by the executor)

1. **Heir = the canonical first-by-rule reagent; inheritance =
   MUTATION IN PLACE**: the slot, the tag, the catalog rows and the POSITION are kept,
   the type is overwritten (+ derived values). The key design fact: bond records
   are addressed by the partner's TAG — keeping the tag keeps the validity of
   all partner halves WITHOUT a single row edit.
2. **Arities**: 2→1 — the product mutates from the first-by-rule reagent,
   the second dies (rupture debt); 1→2 — the first product mutates from
   the parent IN PLACE (the offset of product A goes away), the second is born with
   an offset as today; 2→2 — pairwise 1↔1, 2↔2, BOTH nodes in their own
   places, across a seam — symmetric execution (each side writes ITS
   OWN product). The same-type canon is a tiebreak of stable identity
   (`first_is_placer` remains the tiebreak, the placer role is determined by
   the RULE).
3. **Momentum**: per-node. 2→1: v_C = p_pair/m_C (as today, only the
   position changes); a 1↔1 mutation (inside 2→2 and 1→1 inheritance): the node
   keeps ITS OWN momentum, v′ = v·m_old/m_new — the total momentum
   is conserved automatically; the whole kinetic difference goes into the event pool
   (the existing before/after machinery).
4. **The heir's liq is RECOMPUTED** from the new substance's window by e_int
   after the deposit (the shared `liq_from_e`, bond_liq_anchor.cuh). The
   reparameterization debt is booked over the FULL MIXTURE on each live bond of the
   heir: Δ = blend_new(r, liq_new, parameters of the new type) −
   blend_old(r, liq_old, parameters of the old type) → the event pool. One formula
   covers both the change of the well and the jump of the anchor.
5. **λ does NOT enter the bond forces** (the zero variant): the bond kernel and the bond
   leg in S_i stay λ-free — today's structure of S_i ALREADY mirrors this
   exactly (λ on the LJ/wall legs, none on the bond) → ZERO edits in the λ plane,
   the bondlatch identities hold automatically. The invariant "bonded ⇒
   mature" is cancelled without replacement (maturity stays a requirement of
   FORMATION). Protection against a force jerk at mutation — the validator cap Δσ (R1).
   The heir's λ ramp starts like that of any product and damps the jump
   only on the LJ plane (unbonded neighbors). Fallback (a recorded
   option, do NOT do it without a decision): min(λᵢ,λⱼ) in the bond kernel + an S_i leg,
   ncu before/after is mandatory.
6. **Gate K2**: the interim gate of part A is lifted; in its place — a debt
   extension of the fusion energy gate: `rel_KE + pair_e_int ≥ max(Ea, −ΔE) +
   Σ rupture debt of the dying sides` (spec §4c — a "gift": the heat of
   sublimation enters the activation, a solid burns from the surface).
   The heir's reparameterization is NOT forecast into the gate — the shortfall
   is clamped by the pool with the existing legalized marker
   E_INT_POOL_NEGATIVE (class open-question-5; Δσ is capped — the contribution is small).
7. **The death of a bonded reagent = a regular client of the S3 death channel**:
   the obituary is published by the KILLER in E2; the partners' halves are dropped by the prune
   of the NEXT update (the obituary window survives the update boundary
   by construction — bond_workspace.h:153 "prune(N)..prune(N+1)"; forces
   from a dead partner are impossible — the packs are built after the prune).
8. **v1 = single-site**: for inheriting rules ALL reagents and products
   are single-site (validator, LOUD reject in a bond world). The reason is mechanical:
   an in-place mutation with a different number of sites breaks the row space
   before the scatter. Recorded options (do not do them without a decision): relaxing the cap to
   "only the inheriting pair"; a fallback birth for multi-site rules;
   site exchange (the owner's idea — sites survive the reaction, inheritance
   becomes a consequence).

## Consequences to know in advance

- **Placement changes EVERYWHERE, including plain worlds** (owner: one law
  for all, no gas/solid branching): the fusion heir takes the place of
  its reagent (not the COM), the second product of 2→2 takes the place of the second
  reagent, the fission heir sits exactly at the parent's pos (the offset goes away).
  ⚠️ **The `react_energy` golden WILL BREAK LEGITIMATELY** — regenerate it with
  a commit with an explanation (the physics is changed deliberately: node
  placement); `d0_star`/`mech_tunnel` contain no reactions — they must
  stay BIT-EXACT.
- **The part A tripwire BOND_REACT_BONDED_DEATH DIES** (the death of a bonded
  becomes legal): remove the `tail_assert_unbonded` calls, mark code 110
  as retired (do not reuse the value — the precedent of guard sites).
- The `bondreact` test section B ("lattice inertness") is INVERTED in
  meaning — replace the scene (see step 3): a cold surface is now
  held by DEBT, not by the gate.
- The meter's e_chem is stock chemistry by type: the heir's type change is metered
  by the existing column, no meter edits.

## Step 0 — DONE by the planning session of 2026-07-28 (results)

- **(а) Dictionary Stage→Tail: ALIVE.** It is written ONLY by
  `0_bond_dictionary_build_operation.cuh` (resolve, Stage); prune/fused are
  readers; between Stage and Tail nobody touches the dict/H2 layout
  (the bonds' narrow loop does not know about it, mech T1/T2 read the catalog, not the workspace).
  `win_molecular.mol_refs` (flat H2 refs) are stable for the whole update. The order
  resolve → K2 is confirmed (WSM :328 → :456). The lookup = a self-contained
  block `3_bond_resolve_fused_operation.cuh:164-194` (bucket = tag & MASK,
  segment scan, duplicate run) — factor out as a helper. Coverage: partners ≤ 2σ —
  are in my H2 (halo 20); partners of the partner ≤ 2σ + R_reaction — also.
  ⚠️ **FINDING-2**: the disambiguation of duplicates in fused ("the first valid in
  the canonical order of the run") is window-LOCAL — the order of entries by
  (tag, MY h2 index) across a seam differs. For resolve this is legitimate
  (a unique writer of the row); the debt helper of K2/E2 needs a
  window-INDEPENDENT tiebreak — on a duplicate run choose the valid
  candidate with the MINIMAL global stable key (position bits +
  grid, class stable_identity) — bit-symmetric from both sides of the seam.
  Duplicates are rare (collision budget) — a full scan of the run is cheap.
- **(б) The heir's role**: `ReactionRuleGpu` does NOT carry reagents
  (the (a,b)→rule matrix is filled symmetrically, :94-95) — but the structure has
  a free `pad` byte → `reagent_a`; it is filled in the
  `ReactionsController` ctor from `defs` (reactant_a/reactant_c are in scope,
  reactions_controller.cu:74-101). K2: my_type == rule.reagent_a ⇒ my
  side inherits; same-type — the `first_is_placer` tiebreak (:54-69).
  The interim gate of part A = two conjuncts `!molecule_is_bonded` (eligibility
  + n_participating) — removed surgically.
- **(в) Validator caps**: the `ReactionsController` ctor receives (catalog,
  substances, energy) — WITHOUT bond settings; extend the ctor with a BondSettings
  parameter following the energy precedent (:26-33 "validated copy"; the E1 promotion
  :47 = the same location and the same class "mode is known ⇒ hard reject").
  The caps (single-site participants, the heir's Δσ) are validated only
  when bond.enabled — class В7, both settings are init-time. SubstancesData is
  in scope (sites/σ — from the same place as the builders' lj_counts).
- **(г) Fission heir**: the offset of product A goes away (A exactly at pos_c);
  there are no other consumers of the placement axis (ax/ay only in pos/vel of both
  products). B sits at the FULL 2·FISSION_PLACEMENT_OFFSET (today's
  separation of the pair, not its own mass-weighted share — otherwise an LJ blast);
  the orbital term ω×r of B is DROPPED (the mass-weighted compensation
  of the pair died together with the COM geometry): the linear momentum is exact
  (the kicks cancel, v_base is mass-exact), the loss of angular momentum
  is BOOKED automatically — the executor already computes after from the actually
  written values. The COM shift ~m_b·2FPO/(m_a+m_b) is accepted (node priority —
  the "in place" decision).
- **(д) Obituaries from E2**: `publish_obituaries(workspaces, accessor,
  domain_idx, mol, gpu_log)` (bond_obituary.cuh:49) — fits AS IS:
  all arguments are in KernelDataSet; the call in E2 BEFORE E3 = the old layout is intact
  (the helper's legality condition); the append window prune(N)..prune(N+1)
  survives the update boundary by construction; atomics in serial code
  are harmless. Zero edits to the channel.

⚠️ **FINDING-1 (the main one) — a race of the reparam booking in E2.** The partner
immobility of part A covers only the participants of ITS OWN event; the bond
partners of the heir are other molecules, which in part B can THEMSELVES
mutate in their own events (parallel domains → torn reads of
type/liq → a nondeterministic ΔU). Positions are safe (a mutation does not
move molecules, compaction is behind a barrier). The solution — a three-beat Tail:
**E2a** (verdicts: mutations/deaths/writes; each mutant STASHES
{old_type, old_liq} in the tail scratch, sentinel = "did not mutate"; precedent
"the tail scratch time-shares the BasePairList slot") → **stream barrier**
→ **E2b** (serial per-domain booking: for each OWN mutant
a walk over live bonds, a partner lookup (the helper with the symmetric tiebreak),
Δ = blend_new − blend_old over the full mixture; share rule: the partner did NOT
mutate → I book the FULL Δ of the pair, it mutated (visible by its stash) → ½Δ
from each side — the sum is exact, deterministic) → **barrier** → **E3**.
The booking goes into the e_int of the HEIR itself (a refinement of decision 4: the pool equivalent —
a 1-product banks the pool to the same place; a shortfall is clamped with a marker
of the POOL_NEGATIVE class). Merging E2b with the head of E3 is FORBIDDEN: the compaction
of another domain moves the slots that E2b reads across the seam.

## Mechanics (reconnaissance — files:lines)

- **The debt/event formula is READY**: `bond_event_delta_per_side(r, scalars,
  liq_pair)` = ½(1−liq_pair)(U_WCA(ε_wall) − U_bond) —
  `bond_book_math.cuh:186` (the whole booking library is there too: bond_u_bond,
  bond_u_wca, the combiners are COMMUTATIVE — bit agreement across the seam).
  The rupture debt of the dying side = −δ on each live bond (removing
  a bond at an arbitrary r; at 2σ both forms are 0 — the cut was free,
  a reaction death NOT at 2σ — pays). The convention liq_pair =
  (min(liq_i, BASE) + min(liq_j, BASE)) / (2·BASE) —
  `3_bond_resolve_fused_operation.cuh:391-396`, lift it out into a helper and
  reuse it (the antiderivative rule).
- **A partner by tag from E2/K2**: `BondDictionary` (bond_workspace.h:47) —
  CSR over the H2 window, built by resolve in Stage; K2 goes AFTER (ring:
  K2 last) — the dictionary is fresh; the H2 layout is stable for the whole update, positions
  are read live from the domains. The debt in K2: a walk over OWN catalog rows
  (root data, accessor) + a partner lookup through the dictionary → position →
  r → δ. Symmetry across the seam — by the rel_ke discipline (squares of differences,
  re-base `offset_position`, commutative combiners). Cheap: gas
  pays only a read of mol_to_sites/partner_count (degree-0 → debt 0).
- **The heir's role in the verdict**: determined by the RULE (my_type ==
  rule.a ⇒ my side is the heir of branch a), same-type — the tiebreak
  `first_is_placer` (collision_decide.cuh:54-69). VERDICT_PLACER_FLAG
  is reinterpreted as "the inheriting side".
- **E2** (collision_tail_execute.cuh): a MUTATION branch instead of
  dead-mark+tail_write_product for the heir: type := product,
  v′ = per-node momentum, the position is NOT touched, the tag is NOT touched,
  intro-λ starts, deposit + anchor f_new (the shared liq_from_e already —
  the bounds of the new type are substituted by themselves from the new type_id), reparam booking
  Σ over live bonds (rows + dictionary). The dying side: dead-mark
  as today + `publish_obituaries` (bond_obituary.cuh) + debt into the pool.
  Across a seam: each side executes ITS OWN node; the pool is computed
  bit-consistently by both sides (commutative forms — a new
  E2 discipline, today the pool is computed by one side; shares by c-weights
  are deterministic).
- **E3** — already bond-aware (part A); the death of a bonded reagent lies on the
  existing zeroing of plans; orphan rows live until the scatter
  (no readers — verified by part A).
- **Validator** (reaction_catalog): (а) single-site participants
  of inheriting rules in a bond world; (б) the heir's Δσ cap:
  `|σ_new − σ_old| / σ_old ≤ BOND_INHERIT_SIGMA_CAP` (default 0.25,
  constexpr in bond_wca_config; calibrated by the jerk stand in step 3 —
  the final number goes into the report).

## Order of steps (= commits; the tree is green after each)

0. **Reading the code — DONE by the planning session** (the results and two
   findings — the "Step 0" section above). Questions to the owner — before "Go" («Поехали»);
   the executor needs no repeated reconnaissance.
1. **Caps in the ReactionsController ctor** (a separate commit — a pure
   narrowing): ctor += BondSettings (the energy precedent); when bond.enabled —
   single-site participants of inheriting rules (LOUD reject), the heir's Δσ cap,
   `BOND_INHERIT_SIGMA_CAP` in bond_wca_config. GATE: build,
   smoke (the valid test catalogs pass; the bondreact catalog must
   pass the caps — it is single-site).
2. **The mechanics in ONE commit** (separately they are illegal: lifting the gate
   without a mutation branch = a product with a new tag on a slot with live rows
   of the old one = graph corruption; the death of a bonded without an obituary = a zombie sleep):
   `reagent_a` in the rule's pad + lifting the interim gate + the debt term of
   K2 (the lookup helper with the symmetric tiebreak — finding-2) + Tail
   E2a→barrier→E2b→barrier→E3 (finding-1: stashes of {old_type, old_liq} in the
   tail scratch, the reparam booking in E2b by the share rule) + the mutation branch
   of E2a (type/per-node momentum/anchor) + the death of a bonded (obituary + debt
   into the pool) + the fission heir in place (B at 2·FPO, the orbital term
   dropped) + per-node placement of 2→2 + removal of tripwire 110 +
   a bit-consistent pool across the seam. GATE: build; the smoke IN FULL (23;
   bondreact MAY fail in section B TEMPORARILY — acceptable ONLY between
   steps 2 and 3, note in the report); goldens d0_star + mech_tunnel
   BIT-EXACT; react_energy REGENERATE with an explanation.
3. **Tests**: a revision of bondreact (section B → "a cold surface is held
   by debt": cold gas B at a body with a large ε_B does NOT burn; a heated one —
   burns) + a new `bondinherit`: (а) rusting in place — surface
   A+B→C: the tag set of the body is UNCHANGED, the types of the surface nodes changed,
   the pair graph is alive (the same tags), the node positions did not move;
   (б) etching — a rule where a bonded type dies: the nodes disappear, obituaries drop
   the neighbors' halves in the NEXT update, a hole in the lattice, no zombie pairs;
   (в) reparameterization — an isolated bonded pair, mutation of
   one node: a ledger check of the full mixture (the e_int balance is exact);
   (г) the jerk stand — calibration of BOND_INHERIT_SIGMA_CAP (the maximum
   Δσ without breaking the lattice), the final number into the config + report;
   (д) determinism ×2 (a body on a domain seam, inheritance across the seam).
   GATE: bondinherit PASS, bondreact PASS (revised), smoke.
4. **Finalization**: spec §4c is REWRITTEN (inheritance = normative;
   the part A banner is lifted), bond_physics_spec §7.3 (mutation = the third
   class of revision: re-anchoring is paid for by the full mixture), CLAUDE.md,
   sanitizer on bondinherit, SMOKE_SET += bondinherit (the owner's decision),
   the final report.

## Verification

- Smoke (23) after steps 1, 3, 4 (after step 2 — the allowance above).
- Goldens: d0_star / mech_tunnel always BIT-EXACT; react_energy —
  regen at step 2 with an explanation in the commit message, BIT-EXACT afterwards.
- Sanitizer: memcheck over bondinherit (step 4).
- Perf: ncu is NOT required for the zero λ variant (the bond kernel is untouched);
  the K2 debt is a rare path of bonded candidates (a few reads + a lookup);
  optionally — ncu Duration of collision_decide in a bond world, into the report.

## Files

```
Create (+ .vcxproj/.filters):
Sim/physics/bond/bond_dict_lookup.cuh          # step 2 (lookup with the symmetric tiebreak)
SimTests/scenarios/bondinherit_test.h/.cu      # step 3
docs/bond_inheritance_report.md                # live report from step 1

Edits:
Sim/orchestration/controllers/reactions_controller.h/.cu  # step 1 (ctor += BondSettings, caps); step 2 (reagent_a)
Sim/core/configs/bond_wca_config.h             # BOND_INHERIT_SIGMA_CAP
Sim/physics/reactions/reactions_state.h        # pad -> reagent_a
Sim/physics/collisions/collision_decide.cuh    # step 2 (debt gate, heir role)
Sim/physics/collisions/collision_format.cuh    # (if the verdict needs a role bit)
Sim/physics/collisions/collision_tail_execute.cuh  # step 2 (E2a/E2b/E3, mutation, obituaries, pool)
Sim/physics/bond/bond_book_math.cuh            # helpers: liq_pair (convention lifted out), blend U of the full mixture
Sim/core/log/gpu_log_entry.h                   # 110 retired
(bond_obituary.cuh — NO edits, the helper fits as is)
SimTests/scenarios/bondreact_test.cu           # revision of section B
SimTests/goldens/react_energy.bin.lz4          # regen (step 2)
docs/bond_links_design.md (§4c), docs/bond_physics_spec.md (§7.3),
.claude/CLAUDE.md                              # step 4
```

## ⚠️ Build — pitfalls

- Edits of `.cuh` → touch `Sim/physics/world_simulation_manager.cu` BEFORE
  `/t:Build` (the executor's only instantiating .cu — verified by
  part A; `SimTests/kernel.cu` does NOT exist); `ptxas -v` as the sign of
  a real recompilation.
- MSBuild strictly VS2022 (NOT vswhere/VS18); smokes from `x64\Release`.
- PS 5.1: no `2>&1` on natives, do not use quotes in the commit
  here-strings.

## Executor's report

`docs/bond_inheritance_report.md`: chronology, gates as they are, forks
against the plan with a record, step-0 (а)-(д), the calibration of the Δσ cap, the final
acceptor's checklist. Commits straight to master
(`bond: inheritance step N — ...`), WITHOUT Co-Authored-By, do not push without
the owner's command.
