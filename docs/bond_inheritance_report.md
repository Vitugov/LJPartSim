# Bond inheritance (part B) — executor report (live)

Plan: `docs/bond_inheritance_plan.md` (step 0 was done by the planning
session, merged into the plan — ed0fd1a). Execution start: 2026-07-28
("Go" («Поехали»)). The owner's directive at start: new kernels must have an
EARLY EXIT when there is nothing for them to do (99% of updates) — implementation:
a per-domain "has events" flag, set by K2 when it writes a non-NONE verdict;
E2a0/E2b (and, along the way, the existing E2/E3) exit on it.

## Step 1 — caps in the ReactionsController ctor — DONE, commit 8cb8059

ctor += BondSettings (E1-promotion pattern); when bond.enabled: single-site
for all participants (LOUD reject), Δσ cap of the heir (BOND_INHERIT_SIGMA_CAP
= 0.25). Smoke 23/23; the bondreact catalog passes (Δσ = 0.133).

## Step 2 — mechanics — DONE

Composition: `reagent_a` in the pad byte of the rule; the part-A interim gate is removed (both
conjuncts); the K2 debt term (`bond_react_death_debt` +
`bond_dict_lookup_symmetric` with a window-independent tiebreak —
bond_dict_lookup.cuh); Tail = **E2a0 → E2a1 → E2b → E3** (launch
boundaries = barriers); in-place mutation (`tail_mutate_product` — position,
tag, rows, tracked preserved; `tail_inherit_tag` — keep-or-mint);
symmetric 2→2 execution (both sides mutate THEIR OWN node,
capacity-immune, a bit-consistent pool from stashes); 2→1 death =
dead-mark + obituary (S3 channel, `publish_obituaries` fit as is);
fission heir exactly at the parent's pos, B on the full 2·FPO without
the orbital term; E2b booking (the dead one's debt → e_int of the heir;
reparametrization by the share rule full/half/skip-dead); E3 pre-pass of full
zeroing of the rows of the dead (down to the tag bytes —
canonical dump bytes); tripwire 110 retired, a new marker
BOND_REPARAM_SHORTFALL (111). Early exit (owner's directive):
the per-domain flag `collision_has_events` is set by K2, all four
tail passes exit on it by the first read; E2b additionally
self-gates on the bond world. The stash of old attributes = an alias of a slot of
BasePairList (TailStash; lifetime strictly inside Tail — a new, disjoint
lifetime of the slot; static_assert on size).

### Findings/revisions of the execution (beyond the plan)

- **Cross terms of the 2→2 kick** (caught by s8b with the full ledger): with per-node
  baselines v_C0 ≠ v_D0 the orthogonality of the kick died — k_actual by the
  k_target formula lied, a leak of 23 units/event. Fix: k_actual =
  the ACTUAL kinetic delta from the written velocities — the ledger is exact
  by construction (s8b: 69.9911 ≈ 70 ✓).
- **The s8b share — a deterministic pin instead of analytics**: the old COM split
  was exchange-immune (t_after0 is fixed by the momentum); the per-node one is not
  (the reagents are immature for ~30 updates, the pair manages to exchange buffers
  before the reaction). Clean analytics of the shares no longer exists; the physical gate
  = the full ledger (analytic, exactly 70), the share = a deterministic
  regression pin 29.6172 (golden discipline). I did not touch the scene
  (checked: a shift by 3.9 gives the same bits — the exchange goes in the ramp).
- **Per-node ω**: ω′ = ω_old·moi_old/moi_new (conservation of the node's own
  L), the loss is booked through r_after.
- **Orientation of the mutant**: written as for today's product (pair axis /
  atan2(u)) — for single-sites in v1 cosmetic, no branching.
- **The heir's tracked_id is PRESERVED** (today's product zeroes it):
  identity = node; a tracked molecule stays tracked throughout
  its chemistry. tracked smoke is green.
- **The slots of B that have appeared clear their verdict** (and a cancelled fission —
  its own): E2b reads the post-E2a1 verdicts as a map of fates — stale verdicts
  are inadmissible.
- **POOL_NEGATIVE across the seam is duplicated** (both sides of 2→2 clamp the pool
  by their own call) — a cosmetic of the marker, not of the ledger.

Gates of step 2: full Rebuild (LJWorkspace changed); smoke **23/23
PASS** (including reactions with the s8b revision and bondreact — its tag/graph gates
are invariant to mutation, the type revision is at step 3); goldens d0_star +
mech_tunnel **BIT-EXACT** (the plain pipeline and mech are not touched); golden
react_energy REGENERATED (placement/velocities changed deliberately —
the node convention; the scene is valid: C mid 1006, ramps 230).

## Step 3 — tests — DONE

**Revision of bondreact**: section B "inertness" → "rusting in place"
(semantically inverted by part B): the tag set and the pair graph of the body are unchanged
THROUGH mutations (tag addressing), the nodes stayed on the lattice (max drift <
1.5 versus ~half the gap with the old COM placement), some of the nodes are
type C. A finding of the scene: for the gas B the nearest partner is the mix itself (the note
is mutual inside the gas, B burns out instantly) — the surface needs a "rusting
line" of single B whose nearest neighbour = a node of the body.

**New bondinherit** (69/0): A four inheriting rules pass the caps
of step 1; B reparametrization — the A–A bond SURVIVES the mutation of a node into C1
(the same tag pair), the deepening of the well (195→279 pair) is BOOKED AS CREDIT
into e_int of the mutant (> 2000 quanta); C cold etchants are HELD BY DEBT
(three mature F in contact with the E surface for hundreds of updates — not a single
event, body 36/36); E jerk stand Δσ — bodies hold the graph under mutation
of the edge by +0%/+12%/+24% through a 300-update soak (**BOND_INHERIT_SIGMA_CAP
= 0.25 CONFIRMED by the stand** — the whole range under the cap is clean); D fast
etchants (v=4.5, launched from 4.8 — the maturity ramp expires on entering
the window) PAY the debt — E die, obituaries clean the halves (zero zombies,
mirrors intact); F determinism ×2 — etching ACROSS A DOMAIN SEAM
byte for byte.

### ⚠️ MAIN FINDING OF STEP 3 — the single-death hole in the obituary channel

Test D caught: the S3 channel published into the obituary the tags of the dying one's PARTNERS,
while the MISS branch of prune looks for the tag of the DEAD one. Cluster deaths
(rect removal of half a body — geometry solidauth E) worked BY ACCIDENT: each dead one
is published by its dead neighbours. A SINGLE death (a reaction death
of a node, a welded mech payload) — the tags of the deceased are published by no one →
the halves of survivors sleep forever (zombies). Plus a latent reverse
hole: the tag of a LIVE partner in the list = a false drop on its simultaneous
page-out. REVISION (both publishers: the helper + the arrival-drop of the scatter):
**obituary = the dead one's OWN tag** (one record per death; skip degree-0).
It closes both holes, and also fixes the latent mech case; solidauth 101/0 stays
green (drops are now by own tags — stricter). The design line
solid_authoring §7 "partners' tags" is corrected at step 4.

Gates of step 3: bondinherit 69/0 (3.3 s clean), bondreact 35/0, solidauth
101/0, full smoke 23/23; all three goldens BIT-EXACT (the obituary fix
affects only bond worlds with single deaths — before part B the path
is unreachable).

## Step 4 — finalization — DONE

- bond_links_design **§4c REWRITTEN AS NORMATIVE**: the contract "identity
  = lattice node", the part-A banners removed, the debt/gate formulas marked
  implemented (+ a reference to the stand proof "a cold gas does not
  etch, a fast one does").
- Spec §7.3: the third revision of the birth rule — MUTATION =
  re-anchoring (anchor by the window of the new type + explicit reparam booking of E2b).
- solid_authoring_design §7: the revision of the obituary (= the dead one's OWN tag)
  entered into the constitution of the channel.
- CLAUDE.md: the Bonds × reactions block rewritten (inheritance = normative),
  the bondreact (rusting) and bondinherit lines in the list of tests.
- Sanitizer: compute-sanitizer memcheck over the FULL bondinherit —
  **0 errors**, 69/0 PASS.
- **Proposal to the owner**: SMOKE_SET += bondinherit (3.3 s clean;
  it closes debt/obituaries/jerk/seam — no other test of this junction
  covers them). The decision is the owner's — I did NOT add it to the set.

## Tails/notes for the acceptor

- **BOND_INHERIT_SIGMA_CAP = 0.25 confirmed by the stand** (jerk +24% clean
  on a 300-update soak of 4×4 bodies) — the number stays.
- A closed NVE run of the inheritance scene (a quantitative check of the
  reparam booking by the meter) — a nightly candidate, was not part of the package.
- POOL_NEGATIVE at 2→2 across the seam is logged twice (both sides clamp
  their pool) — a cosmetic of the marker.
- The s8b share — a deterministic pin of the convention (the analytics of shares died
  with the exchange-immunity of the COM split); the ledger gate (70) is analytic.

## Step 5 (unplanned, owner) — the BondWorkspace constitution restored

The owner's question after finalization revealed: the S3 obituary channel carried
state ACROSS the update boundary in BondWorkspace (the window
"prune(N)..prune(N+1)", the mech publisher — before part B, the reaction
deaths — a frequent client since part B), while the workspace is constitutionally
intra-update: any rebuild of the active set (any camera movement)
relocates slots and breaks the attribution of lists (loss → sleep — safe,
but someone else's stale list → a potential false drop). The owner rejected
legalizing it; of the two alternatives (finish it within its own update vs
a persistent section ~1 KB/domain + a save bump) **variant 1** was chosen.

Implementation: **`BondDeathDropPhase`** (`bond_death_drop.cuh`) — a "drop
by death lists" pass right after EACH ring consolidation:
the Settle call closes the publishers of preparation phase №1 (rects, obj-removals,
transit) — including PAUSED refreshes, where the update does not live to Tail;
the TrailingSettle call — the reaction deaths of Tail and the trailing hooks (tunnel,
transit). One launch of the drop (the only writer per row, the neighbouring
lists read-only) + a separate launch of the clear beyond the launch boundary. Early
exit: a scan of the counters of the 9-neighbourhood. REMOVED: the obituary branch of
prune (a miss → a clean paging sleep), the Stage clear-rider. The tag collision
window collapsed to a single half-update.

Gates of step 5: bondinherit 69/0, solidauth 101/0, smoke 23/23, goldens
all three BIT-EXACT, sanitizer bondinherit 0 errors.

## Acceptor checklist (part B)

- [x] The heir mutates IN PLACE: slot/tag/rows/position/tracked
  preserved (bondreact B: max drift < 1.5; bondinherit B: the tag pair is intact).
- [x] Per-node momentum; placement is nodal everywhere (react_energy
  regenerated with an explanation; d0_star/mech_tunnel BIT-EXACT).
- [x] Rupture debt in the K2 gate, bit-symmetric across the seam (bondinherit C
  cold holds / D speed pays; F seam determinism ×2).
- [x] liq recomputed by the window of the new type; the full mix paid by E2b
  (bondinherit B: the deepening credit > 2000 quanta).
- [x] λ outside bond forces; the Δσ cap 0.25 confirmed by the stand (bondinherit E).
- [x] Death of a bonded = the obituary channel, WITHOUT zombies (bondinherit D) —
  including the own-tag revision that fixes single deaths and the latent
  mech case.
- [x] Early exit of all new kernels by the K2 flag (owner's directive).
- [x] BondWorkspace strictly intra-update (step 5: a death is closed by its own
  update, the obituary branch of prune and the clear-rider are removed).
- [x] Smoke 23/23 after steps 1-5; sanitizer bondinherit 0 errors.
- [x] SMOKE_SET += bondinherit — CONFIRMED by the owner 2026-07-28
  (the set = 24 participants).
- [x] Push of part B — the owner's command 2026-07-28.
