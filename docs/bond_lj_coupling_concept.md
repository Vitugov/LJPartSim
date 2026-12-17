# Coupling LJ and bonds — a conceptual fork

**DECIDED: Г-исходный (owner, 2026-07-21).** The fork is closed; Variant
Г-исходный was chosen (event-driven bonds + liq for fade/gate). The normative
document of the transition is `docs/bond_variant_g_patch_plan.md` (the patch plan, the
sole anchor of the new physics); the force spec was rewritten for Г by the same
patch (P0, 2026-07-22). This file is a historical sketch of the concept,
kept for the context of the §4 findings and the freeze stand (1.06 bonds/particle).

*A discussion anchor document (NOT a spec): it records the state of the discussion
of 2026-07-20/21 between the owner and the architect, for continuation in a separate
task. The goal is to work out and develop a concept for coupling the LJ world and
bonds. Current documents: `docs/bond_physics_spec.md` (the spec of the
liq-blend — the formula authority BEFORE this fork is decided),
`docs/bond_links_design.md` (the machinery), `docs/bond_links_worklog.md`
(what is implemented), `docs/bond_catalog_v3_plan.md` (catalog v3 — closed).*

---

## 1. Owner's requirements (evaluation criteria, verbatim)

1. Superficial absence of stickiness of solids (solid ↔ solid) —
   a **gameplay law**: two stones next to each other do not attract; molecules in
   a solid are "grains of substance", not molecules.
2. The process should be as physical as possible.
3. Strength and stiffness of solids adjustable separately from LJ.
4. Simple and understandable energy accounting.
5. A minimum of passes over neighbours; preferably NO passes over
   neighbours of neighbours.
6. The owner is ready to pay for the beauty and elegance of the overall scheme.

## 2. Current state

**Implemented (packages A/B/C + catalog v3, in master):** storage
(per-site rows, tags, consolidation/migration/paging), the tag dictionary,
resolve → pack lists, WallList (r-only, bonds included), the liq bake
(a plane in BondWorkspace), the WCA list, formation (notes + confirm in
fused), geometric rupture r² > 4σ² in the canonical frame, catalog v3
(bondable, per-molecule c fp16, absolute melt_window, no defaults).
Bonds are so far FORCELESS; there is no energetics (booking = the forces package).

**Force spec (liq-blend, bond_physics_spec):** three weighted passes
(liq·λ·LJ / (1−liq)(WCA(ε_B)+T·Morse) / (1−liq)·λ·WCA), the Δliq-walk as
the carrier of latent heat (§7.3), event bookings of formation/rupture.

**DEFECT FOUND (2026-07-21), the reason for the fork:** the loop
E_buf → liq → Δliq-booking → ΔE_buf. Linear analysis: the latch reads e,
the booking writes e → the recurrence x_{n+1} = x_n − St·(x_n − x_{n−1}),
the roots of the characteristic equation are **λ = 1 and λ = −St**, where
St = latent heat/(c·ΔT_window) is the Stefan number. With a target St = 3–10 ⇒
the explicit scheme RINGS: a front molecule blinks liq 0↔1 every update
(the booking ±L, the energy is exact, but the forces rattle, the front buzzes, the
walk list does not empty on a static front). The owner saw the vice of the loop
before the analysis; the analysis confirmed it quantitatively.

**Debunked myth:** the walk does NOT require separate pair lists and memory —
it is the 5th client of the unified traverser (the existing master list + bond
rows), walks the edges incident to the front (pairs with ≥1 changed
end; both ends changed → two visits, each books its own
half — linearity of the mean), the full Verlet radius (the hot−cold
difference is alive up to 2.5σ). In equilibrium the list is empty.

## 3. The fan of variants

| Variant | Essence | Status |
|---|---|---|
| 0 | do not pay for Δliq | REJECTED: perpetual motion machine of the reheat cycle |
| 1 | explicit walk (spec §7.3 as written) | DEFECTIVE at St > 1 (ringing) — must not reach code |
| Б | implicit latch | alive, fallback |
| В | enthalpy plateau | alive, fallback |
| Г-исходный | event-driven bonds + liq for fade/gate | MAIN CANDIDATE |
| Г-чистый | event-driven bonds WITHOUT liq | blocked by the lower gate |

**Б — implicit latch.** The latch solves the self-consistency:
liq_new = (f(e) + St·liq_prev)/(1 + St) — the root St/(1+St) < 1,
unconditional stability at any St, accuracy down to the quantum. The walk
merges with the bake (in the implemented Stage order the lists are already
there for the bake). It preserves continuous melting and direct T control of the window.

**В — enthalpy plateau (the classic of Stefan problems).** The author sets
latent_heat for the substance; liq = the position on the energy plateau
[E_lo, E_lo + c·ΔT + L_cat]. There is NO booking/walk/liq_prev/loop (a single
energy variable, changed only by booked flows).
The price: the discrepancy of the actual sum over pairs from L_cat (the surface ~½
of the volume coordination) is not booked — a residual leak at the fronts,
a passport artifact (closed cycles of equal coordination — zero).

**Г-исходный — event-driven bonds, liq stays for fade and gate.**
- A bond is binary (weight 1): full WCA(ε_B) + T(r)·Morse, without liq and λ.
- A NEW EVENT — thermal rupture (the precedent of thermo-fission 1:1):
  a branch in the fused resolve (the canonical r² is already computed for prune):
  p = P0·exp(−K·|U(r)|/T_buf) ∧ the solvency gate
  (e_i ≥ cost/2 ∧ e_j ≥ cost/2); the draw is a counter-hash(tags, update) —
  both halves compute the same hash → symmetry for free. The buffers pay
  |U(r)| — latent heat per quantum per event, exactly.
- liq stays: the fade of attraction of unbonded pairs ((1−liq)) + the formation gate
  (liq_i<1 ∧ liq_j<1 ∧ max>0).
- **The Δliq-walk stays, but defanged**: bonded pairs are energetically
  liq-independent → they drop out of the sums; the window no longer carries a large
  heat (the Stefan physics moved to the balance of rates) → the window width
  validator St_attr = fade heat/(c·ΔT) < 1 → the loop is stable. A rough estimate:
  fade ~ 6ε_M, at c = 6 it is enough to have ΔT > ε_M (a window of ~40% T_melt).
- The melting point is EMERGENT (the balance of formation/rupture), shifted
  by the knobs K/P0 (a fissioncal-class calibration). Owner: acceptable,
  "the main thing is that I can shift it".
- Algorithmics: ZERO new passes (a branch in fused + the LJ filter −bonded
  by the same merge mechanics + 2 catalog knobs + 2 validators).
- Drawbacks: all the liq machinery stays alive; two bookkeepings of solidity
  (liq and bonded can diverge — "hot-but-bonded" until the
  Arrhenius fires, "cold dust" without bonds — legal
  transients, to be documented); the formation booking = the difference of the full
  bond potential and the liq-blend; the formation popcorn is full-scale;
  the perf of three weighted passes as in the current plan.

**Г-чистый — liq does not exist.** The roles of liq dissolve:
- the bond weight → binarity (as in Г-исходный);
- non-stickiness → topology: attraction off ⟺ BOTH ends bonded
  (the owner's "grain" = a molecule with bonds; the wall stays —
  grains push each other; bonded-free pairs live — a liquid wets the crystal,
  vapour deposits as frost);
- the lower formation gate → topology: "at least one free" — stones
  do not get welded lying still; BUT: the rule blocks completing
  the coordination after the first bond → an addition "∨ a common bonded neighbour"
  is needed (triangle closure, the intersection of two bond rows ≤12).
  Emergent bonuses of the triangle: sintering only through heating,
  soldering by a solder molecule in a gap;
- the upper gate → the SINGLE temperature: T_i, T_j ≤ T_form at the moment of
  the event (the threshold cannot be removed: rupture cannot kill faster than the quantum of an
  update → a hot pair would sit in the ε_B well for at least 10 iterations);
- the walk DOES NOT EXIST (there is no continuous state in the energy; the jump
  of attraction at a flip of the bonded bit is booked IN the event by a mini-walk
  over the pairs of one molecule).
**Owner's verdicts:** the additive spring (LJ is not touched, Morse
on top) — REJECTED: non-stickiness is a gameplay law, the attraction of
grains must die out. The triangle rule — DISLIKED, a simpler
check is needed. → Г-чистый is blocked at the lower formation gate;
if a simple equivalent of the triangle is found — the variant revives.

## 4. Key findings of the session (do not rediscover)

1. **The ringing analysis** — §2 above; it is cured either by implicitness (Б),
   or by removing the large terms (Г), or by eliminating the variable (В, Г-чист).
2. **liq_prev need not be persistent** (dissolution of В13):
   a transient plane + the birth rule `liq_prev := f(e_int)` at
   page-in/load/spawn — "while it slept, there was no transition" — this is true
   (e_int does not change during sleep), phantom heat is impossible
   by construction. The permutation of the plane is the preparation phase's old_to_new. An edge: a change of the
   catalog between save/load teleports liq without booking
   (the class "a physics change = goldens").
3. **Popcorn**: thermal ruptures are QUIET by themselves (Arrhenius picks
   stretched bonds — |U| is small → both the force step and the cost are small);
   FORMATION is noisy (the slide from the birth point to the bottom: up to ~0.7ε_B into
   kinetics at birth at the edge of the window). Clap validator:
   1.4·ε_B/μ ≤ (f·V_LIMIT)². Granularity knob: formation acceptance
   |U_M(r)| ≥ θ·ε_B (the θ-bowl as a noise regulator). Physical meaning: the heat
   of crystallization, self-braking of the front through heating.
4. **The crystallization front in Г**: the supply is alive (bonded-free attraction);
   the selection is double — differential detachment (Arrhenius rips
   the stretched/low-coordinated) + the δ<0 refusal of formation (in Г-чистый
   the loss of attraction to neighbours makes sloppy landings endothermic);
   the attachment is multi-round (1 bond/round) with transient
   stress.
5. **What bare LJ gives/does not give**: it gives the statistical mechanics of the transition (nucleation,
   attach/detach — a textbook system; the liq-blend LOST it, Г brings it back);
   structurally it does not give: the lock of a single knob ε (depth=stiffness=T_melt=
   stickiness), cracks do not live (surfaces get re-captured), no
   topology/identity of fragments, no coupling to chemistry (bond debt in
   activation — solid fuel burns from the surface).
6. **The physical yield of Г**: nucleation with a barrier and supercooling,
   seeds (Czochralski), melting from the surface, anneal/Ostwald,
   creep and thermally activated fracture (stretched bonds rupture
   exponentially more often), impacts: local melting (kinetics →
   buffers → exponential growth of the rupture rate), chipping at concentrators,
   fragments = connected clusters of the bond graph, friction welding.
7. **The algorithmic delta of Г against the current one**: zero new launches;
   a thermo branch in fused (r² is already there, the Morse math rides along with the forces);
   the LJ filter gets −bonded (the 3rd application of the sorted merge);
   the catalog: +K, +P0 per material; validators: p·1 « 1 per update, clap.
8. **The draws are deterministic** (a counter-hash of tags + a counter —
   the class of reaction identity); the bond gates of the D1 scope are preserved.

## 5. Matrix of variants against the owner's requirements

| Requirement | Blend (Б) | Blend (В) | Г-исходный | Г-чистый |
|---|---|---|---|---|
| 1. Non-stickiness solid↔solid | ✓ liq-fade | ✓ liq-fade | ✓ liq-fade | ✓ bonded bit |
| 2. Physicality | medium: a continuous caricature; defects freeze in (confirmed by the freeze stand: 1.06 bonds/particle, "s=1 freezes in defects") | the same | HIGH: selection, nucleation, emergent T_melt | the same + soldering/sintering are emergent |
| 3. Strength/stiffness separately | ✓ (ε_B, ᾱ) | ✓ | ✓ | ✓ |
| 4. Simplicity of energy accounting | exact, but latch+walk (implicit) | simple, but the passport residual of the fronts | events are exact + a small stable walk | ONLY events — simpler than all |
| 5. Minimum of traversals | walk over the front edges (neighbours of neighbours NOWHERE) | no traversals | a small walk | event mini-walks; the triangle = the intersection of OWN rows (not neighbours of neighbours, but complex for the owner) |
| 6. Beauty | a compromise | engineering | an honest middle | maximal, IF the lower gate gets simplified |

## 6. Open questions for the new task

1. **The main one**: is there a check simpler than the triangle for the lower
   formation gate of Г-чистый ("stones do not get welded lying still, but the coordination
   gets completed")? No candidates found; if none — the choice is between
   Г-исходный (liq stays) and Б/В.
2. The choice of branch: Б / В / Г-исходный / Г-чистый — by the matrix §5.
3. The fate of the implemented stage-A artifacts by branch: LiqBake, the liq
   plane, the WCA list live in Б/В/Г-исходный; in Г-чистый they are dead.
4. Calibration of K/P0 → T_melt (a fissioncal-class scene); the validator
   p « 1/update; the sharpness of overheating.
5. Popcorn: the θ-acceptance and the clap validator — v1 or the shelf.
6. The double bookkeeping of solidity (Г-исходный): documenting
   the legal transients "hot-but-bonded", "cold dust".
7. The formation booking in Г: the difference U_bond − U_blend at the point of the event
   (Г-исходный) or + the jump of attraction of the neighbours (Г-чистый, mini-walk).
8. If Г: bond_physics_spec §5–§7 are rewritten (blend → events);
   the catalog: melt_window is rethought (T_form + the anchor K), T_lo
   possibly dies.
