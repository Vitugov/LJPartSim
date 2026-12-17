# Bonds × reactions — a minimal compatibility patch (plan-assignment)

Status: an ASSIGNMENT for the executor. The scope was fixed by the owner on 2026-07-28:
**a minimal patch so that bonds and reactions live in the same world; chemistry is needed
for LIQUIDS AND GASES; bonded molecules are NON-REACTANT** ("this is still
better than a ban on bonds and chemistry in one world"). Bond inheritance,
the break debt, the λ reinterpretation — NOT this package (part B: a recorded
direction). The plan is cross-checked with the code (the executor's reconnaissance of 2026-07-28:
collision_decide / collision_tail_execute / the init ban — files:lines below).

The owner's Q&A is closed (2026-07-28):
- the gate "bonded ⇒ non-reactant" — both sides, the surface is fully inert
  (etching of a solid by a gas = the inheritance package);
- products receive a TAG (first-class status: water from combustion condenses) and a
  LIQ ANCHOR at a hot birth (a revision of the lazy-birth rule §7.3 — otherwise
  a phantom melting credit, a hole in the ledger);
- λ does NOT enter the bond pass (products are born unbonded — the invariant
  "bonded ⇒ mature" is intact);
- obituaries in the Tail are NOT needed (only degree-0 reactants die — nobody
  references them, by the mirror invariant); a TRIPWIRE instead of them.

---

## Working mode

- **The question window is at the start**; after "Go" («Поехали») — autonomous mode.
- **Does not fit the code — revise it yourself**, recording it in the report.
- **A living report** `docs/bond_reactions_report.md` — from step 0.
- Micro-details — decide yourself, note them in the report.

## Goal

Lift the init ban В7 (bonds × reactions) with minimal integrity:
1. K2: a bonded molecule (bond_degree > 0) is neither a reactant nor a partner.
2. The E3 compaction maintains the bond catalogue (the only machinery hole of В7).
3. Products: a fresh tag + an honest liq anchor (e_int > 0 at birth).
4. The `bondreact` test + docs.

## Part A — the minimal patch (key decisions R1..R6)

### R1. Lifting the init ban

`simulation_initializer.cu:54-64` — the В7 block is removed. The neighbouring gates
are NOT to be touched: formation ⇒ enabled (`:68-71`), bond ⇒ energy (`:79-85`).
The reaction validator requires no bond checks: bondable types in rules are legal
(bonded instances simply do not react).

### R2. K2: bonded ⇒ ineligible

`collision_decide.cuh`:
- own side: eligibility `:124-128` (next to `reaction_blocked` `:127`)
  += `!bonded(own)`;
- partner: `n_participating` `:167-169` += `!bonded(n)`;
- fission channels (`:260-325`) follow their own eligibility — covered.

`bonded(m)` = `bond::molecule_is_bonded(data.domain_accessor, src_idx, mol)`
(`bond_degree.cuh:24-37`; step-0 (а): make sure the helper itself is gated on
`m_bond_off == 0` — otherwise wrap it). Placement — AFTER the cheap gates
(only eligible candidates of a bond world pay). The order of the ring already guarantees
freshness: K2 last ("the future bond-debt gate must see the post-mutation
catalog", `world_simulation_manager.cu:726-741`), and between K2 and Tail the links
do not mutate (the narrow loop does not touch the catalogue) — the degree at E2 == the degree at K2.

### R3. Bond-aware E3 (the only hole of В7)

`collision_tail_execute.cuh:577-607`, the same serial thread-0 loop,
a bond world (`m_bond_off != 0`):
- the donor's swap carries its planes: `bond_tag`, `liq`, `mol_to_sites`
  (the donor MAY be a bonded molecule of a solid or a fresh product);
- the donor's rows do NOT move (the span is the same) — only the reverse map is repaired:
  `site_to_mol[span.start + k].start = the new slot`;
- **the donor's original slot is ZEROED** (tag=0, liq=0, mol_to_sites={0,0}) —
  restoring the inductive invariant of the zero tail: spawn appends at
  `molecules_count` and writes ONLY the tag (S1) — the donor's stale planes in
  the tail would poison the next spawn;
- the rows of the dead one (empty: degree-0) remain orphans until the next
  scatter — it rebuilds the row space wholesale, harmlessly
  (between Tail and prep there are no readers).
- **TRIPWIRE** (insurance of the R2 invariant): in E2 at a dead-mark and at slot
  reuse — `if (molecule_is_bonded(...)) push BOND_REACT_BONDED_DEATH`
  (a new gpu_log code; unreachable by construction — like BOND_BIRTH_HOT).
  Points: `:200-201` (dead-marks), `:276-277`/`:304-306` (reuse by the placer),
  `:546-549` (reuse by the fission parent).

### R4. Products: tag + liq anchor

- **Tag** — in `tail_write_product` (`:126-143`), a bond world: a fresh tag
  by a pure function modelled on `spawn_birth_tag` (`bond_birth_tag.cuh`):
  the product's position bits + the domain grid + the SERIAL ordinal of the E2 event
  (thread-0 order = a ready deterministic ordinal) + a salt from what is
  available in the tick (step-0 (в): update_index is already carried for the draws);
  a 0→1 remap. Slot appends take the tag the same way (their planes are the zero tail).
- **Liq anchor** — in `tail_deposit_e_int` (`:83-105`): instead of calling
  `bond_birth_guard` (the PRODUCT site, `:103-104`) the anchor is written
  `catalog->liq[slot] = f(e_final, type)` by the same formula as the birth branch
  of the liq bake (step-0 (б): find the exact formula/helper in
  `1_liq_bake_operation.cuh`, factor it out into a shared inline — the antiderivative
  rule: the anchor and the bake compute with ONE function). A product without
  a deposit (e=0) → anchor 0 is correct by the birth rule. The site
  `BOND_BIRTH_SITE_PRODUCT` goes away from the guard list (a legal path);
  the guard stays on SPAWN (the future spawn-with-temperature). The revision
  of spec §7.3 — step 3.
- The intro-λ of products REMAINS (unbonded — the invariant is intact); `tracked_id=0`
  and a clean bit A — as is.

### R5. What the patch does NOT have (deliberately)

- Obituaries in the Tail (see Q&A; a tripwire instead of them).
- Link debt in the gate (bonded ones do not react — the debt does not exist).
- Inheritance, the canon of the first reactant, symmetric 2→2 (part B).
- λ in the bond kernel (the invariant is intact).
- The REACTION_DROP_CAPACITY asymmetry (the second product of fusion is dropped
  after the first is written) — existing, does not concern bonds: a note
  "not our hole" in the report.

### R6. The `bondreact` test (a new file scenarios/bondreact_test.cu + a command)

The world: bond.enabled+formation+energy+reactions (a rule A+B→C;
`SimAPI_SetReactions` — the model is reactions_test). Scenes:
- **Init**: the world comes up (the fact itself — the former В7).
- **Inertness of the lattice**: a bonded body of type A (spawn S2 auto-hex — the
  solid authoring package itself gave this as a gift) + gas A + gas B: free A
  react (C appears, the committed counter grows), bonded A —
  do NOT (the tagged composition and the lattice pairs are unchanged; structural attribution:
  the same TYPE reacts as a gas and is silent as a lattice).
- **Products are first-class**: all C have tag ≠ 0 (LBND); the anchor is honest —
  `liq(C) == f(e_int(C))` by an exact comparison of LBND.liq against the expectation from
  LMOL.e_int and the type-C bounds (bounds from substances.json).
- **E3 integrity**: reactions in the body's domains → swaps of bonded donors →
  the catalogue invariants (the bondstorage class: the span prefix, site_to_mol
  reverse maps, pair mirrors) are intact; the tripwire is silent.
- **Determinism ×2**: init → spawns → reactions for 50 updates → LMOL+LBND
  byte-for-byte.
- A sanitizer over the full run — at finalization.

## Order of steps (= commits; the tree is green after each)

0. **Reading the code** — the executor's reconnaissance was DONE by the planning session
   (files:lines in R1-R4). What remains for the executor: (а) the m_bond_off gate inside
   `molecule_is_bonded`; (б) the birth formula of the anchor in the liq bake (+ factoring out into a
   shared inline); (в) the salt of the product's tag from the tick/E2 data fields;
   (г) `SimAPI_SetReactions` in a bond world — the validator path without surprises.
   Questions for the owner — here; after "Go" the window is closed.
1. **Mechanics** (R1-R4 in one commit — illegal separately: lifting the
   ban without E3 = catalogue corruption): init, the K2 gate, bond-aware E3 +
   zeroing of the donor slot, tag+anchor of products, the tripwire, the gpu_log code.
   GATE: build; the WHOLE smoke (22 participants — bondstorage/solidauth/
   reactions must stay green: in non-bond and non-reaction worlds
   the behaviour is bit-for-bit); the reactions test is green (the plain reaction world
   is untouched).
2. **The bondreact test** (R6): the file + main.cpp + vcxproj/filters.
   GATE: bondreact PASS; the determinism leg ×2; smoke.
3. **Finalization**: spec §7.3 (a revision of lazy-birth: the product's anchor is written
   at birth — "the model answer to О9/T2, a computed anchor"),
   bond_links_design §4c — a banner (the contract "the tag does not survive a change of type"
   is superseded by the inheritance direction, part B of this plan; the temporary
   gate bonded⇒non-reactant), solid_authoring_design §7 — a mark "reactions
   connected to the channel... NOT connected — not needed (the inertness
   gate); the channel awaits the inheritance package", CLAUDE.md (the init exception
   is gone; the K2 gate; products are tagged — the three birth paths are uniform),
   the bondreact sanitizer, a proposal SMOKE_SET += bondreact (the owner's
   decision), the final of the report.

## Part B — the direction "bond inheritance" (recorded, NOT in progress)

Decisions of the 2026-07-28 discussion (the owner confirmed it makes sense; the scope is
a future package):
- **Identity = a lattice node**: in a reaction the links AND THE TAG are inherited;
  the contract "the tag does not survive a change of type" (2026-07-11) is cancelled by this
  direction. 2→1: the product inherits the reactant FIRST BY THE RULE
  (iron is always iron; the placement canon = the first reactant, not the
  hash placer; same-type — a hash tie-break); 1→2: the first product inherits
  the parent; 2→2: 1↔1, 2↔2 (across the seam = symmetric execution: each
  side writes ITS OWN product).
- **Re-parametrization of the well**: ΔU = U_new(r) − U_old(r) is booked into the
  reaction pool (the re-formation of a bond = part of the reaction's energetics); large Δσ —
  validator/acceptance; the 2σ cut cleans per the Г-book.
- **Break debt**: dying sides (the second reactant of 2→1; a refusal of
  inheritance) pay by the mirror cost formula
  (`bond_event_delta_per_side`, spec §551-554) through the K2 gate (the place is
  prepared: K2 last) — etching/burning of a solid from the surface,
  the emergent heat of sublimation. bondable:false is NOT needed for "a gas
  leaves the lattice": non-inheritance + a paid debt (the example of CO₂,
  the owner 2026-07-28).
- **A limitation of v1 of inheritance**: all reactants and products are SINGLE-SITE.
  A future generalization (the owner's idea): **site exchange** — sites
  survive the reaction, only the belonging to molecules changes; the link
  lives with the site → inheritance becomes a consequence, not a rule.
- **λ reinterpretation**: λ = a damper of RE-PARAMETRIZATION (not only
  of birth) — a mutation σ_min→σ_max is dangerous for unbonded ones too; the bond kernel
  joins the "rule of three weights" (λ damps everything) with the multiplier
  min(λᵢ,λⱼ); the invariant narrows to "FORMATION requires maturity"; the price =
  λ reads in the hot bond kernel (ncu before/after is mandatory); the energetics of
  the ramp = the accepted class of the intro-λ transient.
- The gate "bonded ⇒ non-reactant" of part A is lifted by this package.

## Verification

- Smoke (the full 22) after steps 1 and 2; the determinism leg of bondreact ×2.
- Goldens `golden check` after step 1 (reactions and bonds in the goldens
  are dormant — a delta = a regression).
- Sanitizer: compute-sanitizer memcheck over bondreact (step 3).
- Perf: ncu is not required (the K2 gate = 2-3 reads per eligible candidate
  of a bond world; the E3 edit is serial cold code; if desired — ncu
  Duration of collision_decide before/after in a bond world, into the report).

## Files

```
Create (+ .vcxproj/.filters, mirroring the directories):
SimTests/scenarios/bondreact_test.h/.cu       # R6
docs/bond_reactions_report.md                 # the living report

Edits:
Sim/orchestration/init/simulation_initializer.cu  # R1 (lifting В7)
Sim/physics/collisions/collision_decide.cuh       # R2 (gate)
Sim/physics/collisions/collision_tail_execute.cuh # R3, R4 (E3 + products)
Sim/physics/bond/bond_birth_tag.cuh               # R4 (the product's tag — if a new recipe is needed)
Sim/physics/bond/bond_birth_guard.cuh             # R4 (the PRODUCT site goes away)
Sim/physics/bond/lists/1_liq_bake_operation.cuh   # R4 (factoring out the birth formula of the anchor)
Sim/core/log/gpu_log_entry.h                      # tripwire BOND_REACT_BONDED_DEATH
SimTests/main.cpp                                 # the bondreact command
docs/bond_physics_spec.md (§7.3), docs/bond_links_design.md (§4c banner),
docs/solid_authoring_design.md (§7 mark), .claude/CLAUDE.md   # step 3
```

## ⚠️ Build — pitfalls

- Edits of `.cuh` → touch `Sim/physics/world_simulation_manager.cu` +
  `SimTests/kernel.cu`/`bondreact_test.cu` BEFORE `/t:Build`; `ptxas -v`.
- MSBuild strictly VS2022 (NOT vswhere/VS18); smokes from `x64\Release`.

## The executor's report

`docs/bond_reactions_report.md`: a chronology, gates as is, forks
against R1-R6, step-0 (а)–(г), micro-details, the final acceptor's checklist.

## Commits

Straight into master, by steps (`bond: react-compatibility step N — ...`), WITHOUT
Co-Authored-By. Do not push without the owner's command.
