# Patch plan: transition to variant Г-исходный (event bonds)

*Status: the owner has FINALLY chosen Г-исходный (2026-07-21, the fork —
docs/bond_lj_coupling_concept.md). This document is the plan for moving the
behaviour from the old scheme (liq blend, bond_physics_spec §5–§7 as written)
to the new one. Context: the catalog package v3
(docs/bond_catalog_v3_plan.md) is IMPLEMENTED; the forces package is NOT
implemented. Consequence: the patch mostly redirects the BLUEPRINT (the force
spec) and touches the built code minimally.*

---

## 0. Summary of the chosen scheme (Г-исходный, as an anchor)

```
Bonded pair:       FULL  WCA(ε_B) + T(r)·Morse  +  liq·λ·LJ(ε_M)
                   — the bond core without liq/λ; liq·LJ lives ON TOP of the
                   bond forces (Д2: there is NO filter by bonds — the owner's
                   decision 2026-07-22; the σ theorem §5.1 of the spec: both
                   minima at r_e at any liq — the lattice does not breathe)
Unbonded pair:     liq·λ·LJ(ε_M)  +  (1−liq)·λ·WCA(ε_wall)   — as in the spec
Formation:         an event (the gates of the liq window AS IS) + booking credit (Д4)
Geometric rupture: r² > 4σ_AB² in the canonical frame — AS IS + taper;
                   WITHOUT a limit; UNCONDITIONALLY free (both book parts
                   are zero at 2σ, liq·LJ is continuous — the pair does not
                   leave the LJ pass)
Thermal rupture (NEW): two-stage, precedent thermal fission:
    PASS-1 (micro-pass after the dictionary, BEFORE fused) — the FULL verdict
    on the FROZEN e_int: pre-sample hash < MAX_P0 (the engine's upper
    bound: the max of the per-substance P0 over the catalog, computed at
    init — review Д4) selects a ~MAX_P0 share of the records → only for them
    the dictionary lookup + canonical r → the exact rate p = P0·exp(−K·|U_bond(r)·T(r)|/
    T_pair), where T_pair = (e_i/c_i + e_j/c_j)/2 — the MEAN via a
    commutative intermediate (О2); runtime clamp p := min(p, P_MAX)
    + gpu_log marker, P_MAX ~ 0.2 — an engine constant (О4); K, P0 —
    PER-SUBSTANCE (О1) ∧ solvency e_i ≥ price/2 ∧ e_j ≥ price/2;
    THE ORDER OF GUARDS — TO THE LETTER (review Д3): solvency and the e-guards
    (e_i = 0 ∨ e_j = 0 → skip the record) are computed BEFORE the exponent —
    the NaN/inf territory (T_pair = 0; an honest 0/0 at |U·T| = 0)
    is unreachable by construction, not by the grace of fast-math; (energy-off
    bond worlds after О10 DO NOT EXIST — the e-guards remain as insurance
    for cold molecules with empty buffers, not as a world mode);
    ONE LOT (review Д4): the same hash is compared with the refined p —
    the pre-sample is only an early exit, no re-throws →
    those that pass write atomicMin(hash) into the thermal note of BOTH molecules
    the draw: a hash of the RAW HOME position bits of both MOLECULES + the ord of both
    ends (precedent reaction identity — bytes are hashed, not
    arithmetic; site positions are NOT computed for the lot at all —
    frame divergence is impossible by construction); persistent across
    save/load for free (positions are state; an update counter is NOT needed)
    FUSED branch: ONLY matching (hash == note of both ends) + kill +
    debit. INVARIANT: nobody reads e_int in fused (all verdicts
    are closed by pass-1); all mutations of e_int in fused are int atomicAdd
    (associative, D2 class)
    → ≤ 1 thermal rupture per molecule per update (matching by notes);
    the thermal notes — a SEPARATE per-molecule plane (~8 KB)
Booking of events (ONE mirror library, Д4): the transition is paid/
    credited by the difference of book forms at the point of the event; the liq·LJ term
    is continuous through BOTH events and does NOT enter the formulas (λ = 1 by the
    maturity gate):
    formation: δ = [(1−liq_pair)·U_WCA(ε_wall,r) − U_bond(r)]/2 per
               side; δ < 0 → refusal (П2); at r ≥ r_e this is |U_M(r)|/2
    rupture:   price = [(1−liq_pair)·U_WCA(ε_wall,r) − U_bond(r)·T(r)]/2
               per side; at 2σ = 0 identically
Δliq booking:      EXPLICIT BAKE + exact booking (review Д1, 2026-07-22;
                   THE IMPLICIT LATCH IS CANCELLED — it was a cure for the OLD
                   scheme: with ε_B taken out of liq the sign of the loop CHANGED —
                   fade = dU/dliq < 0 ALWAYS, melting RELEASES
                   fade heat, there is no ringing in Г; for
                   negative St the formula (f+St·prev)/(1+St)
                   is undefined at St = −1 and unstable below).
                   Walk and booking — ONE per-molecule home kernel;
                   the deadband pre-check (a SINGLE form, review of the 4th pass):
                   |f(e) − liq_prev| > 1 quantum → walk, otherwise skip
                   (a quiet steady state) — only the front molecules work:
                   fade_i = Σ_all pairs ½λ·U_LJ
                          − Σ_unbonded, r<r_e ½λ·U_WCA(ε_wall)    (< 0)
                   (the LJ leg is blind to bonds per Д2; the WCA leg distinguishes
                   bondedness by reading the molecule's OWN persistent catalog
                   row — resolve is NOT needed: ≤12 tags in registers,
                   the check only for compressed pairs r < r_e, where WCA ≠ 0)
                   liq = f(e); booking fade·Δliq by the same kernel (deadband is
                   the ONLY form: the pre-check above; there is no second store).
                   NAMED PROPERTIES OF THE SIGN: |St| = |fade|/(c·ΔT) —
                   not a stability threshold, but a SPECTRUM OF CHARACTER:
                   |St| < 1 → a smooth monotonic fade (root +|St|,
                   no oscillations); |St| > 1 → a "Schmitt trigger":
                   the molecule skips through the window with a snap, self-limited
                   (clamps 0/255 + energy hysteresis ~|fade| —
                   chatter is impossible); a cooling cascade = a front of
                   switching stickiness off at the speed of heat conduction
                   (Stefan-like, self-limited by the heat supply).
                   BALANCE OF SIGNS: the fade phase 0→1 is EXOTHERMIC, but
                   complete melting is ENDOTHERMIC (the ε_B debits of
                   ruptures dominate; the guarantee — the validator ε_B > ε_M).
                   FLOOR OF THE FADE DEBIT (review Д10): freezing pays
                   |fade|·Δliq from the buffer; in the standard path the wallet is fed by
                   recalescence (formation credits ε_B/2 ≫ fade,
                   the same guarantee ε_B > ε_M), but in the named mode
                   "quench into dust" there is NO formation — a lean wallet →
                   an unsigned floor → CLAMP + a LOUD named marker
                   WITH THE SUM OF THE UNDERPAYMENT (gpu_log payload — without the value
                   "drift exactly by the sum" is unverifiable;
                   the discipline of the LOW-c artifact; Д8 covers only
                   the solvency of thermal rupture — this is a SEPARATE
                   floor). Accuracy in energy: exact OUTSIDE the clamp; the clamp is
                   a named property of the quench mode; the expectation of the
                   NVE-quench stand = drift EXACTLY by the sum of the markers.
                   The slew cap |Δliq| ≤ Δmax — a RECORDED OPTION pending stands.
                   CONVENTION OF TIMES: the bake books by the PRE-resolve
                   composition of bonds; a change of composition within the same update is
                   booked by the EVENTS (the mirror formula Д4) — the sum
                   is exact by construction.
                   Until P3 (no forces) fade ≡ 0 → no booking, bake =
                   the current one bit-for-bit.
Melting point:     EMERGENT (the balance of formation/rupture); shifted by K/P0 and ε_B
```

**CONSTITUTIONAL LINE (owner, 2026-07-22): everything that survives the
update boundary lives ONLY in the persistent sections of the domain
(DomainAccessor content: catalogs, e_int, positions). The workspace is
transient by definition; inter-update state in it is an architectural error.
Consequence: the former В13 plan (a transient liq_prev + birth rules) is
eliminated — liq₈ = a persistent per-molecule byte in BondCatalog (Д5).**

## 1. What does NOT change (a list for peace of mind)

The catalog v3 as a whole: bondable, per-molecule c (fp16), ABSOLUTE
melt_window {T_lo, T_hi} — the liq window lives (fade + the formation gate),
both edges are needed. The П3 scalars (sqrt_eps_B, sqrt_w, alpha_abs_half) —
dormant consumers will come with the forces, as planned. All the A/B/C
machinery: storage/tags/consolidation, the dictionary, the notes formation and
its gates, fused resolve (prune in the canonical frame), WallList, LiqBake,
WcaList (wall − bonded − liq255 — already subtracts the bonds ✓). All existing
gates (bondstorage 53, bondrupture 25, bondformation 18, smoke 20) stay green
UNTIL P1: bonds are forceless until P3, the behaviour of records does not
change until P2, but О10 (bond⇒energy) in P1 migrates bondstorage/bondrupture
to energy-on — the invariant sections (the multiset of pairs, mirrors, the
exact survivor gate) survive, the count references are re-derived in the same
commit.

## 2. Deltas (what is patched)

| # | Object | Was (spec/plan) | Becomes (Г) |
|---|---|---|---|
| Д1 | bond pass (not built) | (1−liq)·(WCA(ε_B)+T·Morse) | FULL WCA(ε_B)+T·Morse; liq and λ are not read |
| Д2 | LJ pass × bonds | (blend) bonds in the LJ pass with weight liq | THERE IS NO FILTER BY BONDS (owner's decision 2026-07-22): liq·λ·LJ lives on top of the bond forces (the σ theorem holds the bottom at r_e — the lattice does not breathe); the merge mechanics is NOT built; the perf drop of liq_pair=0 — an option once forces exist. A named property: a warm crystal is slightly stronger (+liq·ε̃_M per pair), on cooling the addition fades continuously. Turning the filter on later = a separate local change of the class "physics change = goldens" (merge + Д4 on the full difference + walk exclusion) |
| Д3 | rupture | geometry only + E_load (stage 2) | + the thermal channel (§0); the E_load criterion of stage 2 is ABSORBED by the thermal channel (a stretched bond: |U|↓ → p↑ exponentially — "mechanics through thermics"), a separate criterion is not built |
| Д4 | booking of formation/rupture | δ = −(1−liq)·U_M(r)/2 | ONE mirror library (§0): δ_form = [(1−liq_pair)·U_WCA(ε_wall,r) − U_bond(r)]/2; the rupture price — the same formula with T(r); the liq·LJ term is continuous through both events and does NOT enter (Д2); the δ < 0 → refusal REMAINS; the 2σ cut is free identically (both parts are zero) |
| Д5 | Δliq booking (explicit bake, Schmitt) | all pairs, St = 3–10 → RINGING (a defect of the OLD scheme); liq_prev = a transient plane with birth rules (В13) | EXPLICIT BAKE (review Д1, 2026-07-22 — the implicit latch is CANCELLED: the sign of fade in Г is negative, there is no ringing, the latch formula is undefined for St ≤ −1; §0): there are NO ε_B terms (the latent heat is in the events); walk and booking are one per-molecule home kernel (fade sums, deadband, the convention of times — §0); |St| is a spectrum of material character (smooth fade ↔ a Schmitt snap with hysteresis), a window-width validator DOES NOT EXIST, the slew cap is a recorded option; the floor of the fade debit on quench — a clamp + a loud marker, NVE drift = the sum of the markers (Д10, §0); liq₈ = a PERSISTENT per-molecule byte in BondCatalog next to bond_tag (permutation by consolidation old_to_new is free, paging/save are standard; a version bump of the bond section + goldens + an extension of bondstorage); В13 is REMOVED ENTIRELY — no birth rules, no lists of paths: the byte travels with the molecule, like e_int (the constitutional line §0). PLACEMENT (owner, 2026-07-22): in the bond block, accessible through DomainAccessor (bond_catalog(slot)), NOT in the Domain itself. TRANSPORT — to be spelled out over ALL paths of the molecular preparation so that the byte moves together with the other fields: (а) the chunk-sort permutation — through consolidation old_to_new (per-molecule catalog planes); (б) cross-domain transfer — an extension of the BondTransfer packet (+1 byte/molecule: export + row-scatter); (в) save/load of the bond section; (г) initialization of a new state at spawn/worldgen/reaction products: liq₈ := f(e_int) of birth — an honest init, not a В13 revival |
| Д6 | energy meter u_bond | the (1−liq)-weighted form | unweighted: u_bond = U_WCA(ε_B)+U_M·T over BondList — simpler |
| Д7 | catalog/config | — | K, P0 of rupture — PER-SUBSTANCE (О1: the carrier is the molecule, the pair combination is the mean; substances.json v4: +2 fields, atomic migration of master+inline; PRESENCE POLICY — a mirror of melt_window: mandatory at bondable:true, forbidden at false, the validator writes it to the letter — review Д6); +BondSettings.thermal_rupture — an additive .sdef field (Full Rebuild), an init-time gate of the В8 class, like rupture/formation (review Д5); validators: the formation pop 1.4·ε_B/μ_AB ≤ (f·V_LIMIT)², the corridor of two-point zeroing-in (4-К), the p cap = runtime clamp P_MAX + marker (О4); the St_attr < 1 validator DIED (Д1 review: the sign is negative, explicit bake); the dt budget §3.1.4 of the spec counts the SUM of stiffnesses of a bonded pair: k_in = (57+2ᾱ²)·ε_B + 57·ε_M (worst liq = 1 — the additive term of Д2); **init-reject `bond.enabled ∧ !energy.enabled` (О10, an honest В7 class — both settings are init-time)**: in Г bonds live on buffers (formation credits e_int, thermics reads T_pair, fade debits, liq = f(e_int)) — a bond world without energy is degenerate, and writing a credit into e_int at energy-off would break the legacy doctrine "energy off ⇒ no kernel touches e_int" |
| Д8 | В15 (buffer floor on melting) | a deferred question | DISSOLVES: the solvency gate of the thermal channel is the answer ("cannot pay — the bond holds", the physics of a barrier) |
| Д9 | the Stefan number | the rule of window width St=3–10 | DIES in this role: the Stefan dynamics of the front is carried by the event rates; there are NO constraints on window width (Д1 review: the sign of fade is negative, there is no ringing); |St| = |fade|/(c·ΔT) — a spectrum of fade character: |St| < 1 smooth, |St| > 1 a Schmitt snap with hysteresis ~|fade| — a named property, a stand in P3 |

## 3. The patch ladder

**P0 — docs (the first commit, before any code):**
- bond_physics_spec §5–§7 are rewritten for Г (Д1, Д3, Д4, Д5, Д6);
  the §6.1 formation gates are NOT touched; the concept doc gets a header
  "DECIDED: Г-исходный, 2026-07-21"; a worklog entry.
- Explicitly fix the legal transients of the double bookkeeping:
  "hot-but-bonded" (before the Arrhenius fires), "cold dust"
  (no bonds, attraction extinguished) — documented states.

**P1 — validators and constants (the catalog-layer code, a small commit):**
- K/P0 per-substance (О1: substances.json v4, +2 fields per molecule,
  atomic migration of the catalogs; the presence policy — a mirror of
  melt_window, review Д6) + the engine constants P_MAX and MAX_P0 (О4/Д4);
  a clap validator over all bondable pairs after mixing + a validator of the
  zeroing-in corridor (4-К) + a reject of bonds×mech in the API
  Add{Tunnel,Axis,Pin} and on the load path of mech.json (О9; NOT init —
  mech is runtime). The St_attr validator is NOT built (О3/Д1 review).
- Init-reject `bond.enabled ∧ !energy.enabled` (О10) + an ATOMIC
  migration of bondstorage/bondrupture to energy-on IN THE SAME commit
  (the reject breaks their init): re-derivation of the count references;
  the invariant sections (the multiset of pairs, mirrors, the exact survivor
  gate) survive; a check of the В5(б) arithmetic on EVERY migrated scene
  (⟨e⟩ ≈ c·T·128 raw ≪ E_lo; bondstorage: ~1900 against 26624 — a margin
  of 14×); the byte determinism gates of these scenes move to the EMPIRICAL
  D1 class (precedent react_energy: exchange+reactions are byte-replicable;
  if not held — the bisection tool `golden series` is already in the repo).
- Gates: substances_test (new refusal sections, including
  bond-without-energy), the full smoke.

**P2 — the thermal channel (records, WITHOUT booking):**
- BondSettings += thermal_rupture — an additive .sdef field (Full
  Rebuild), an init-time gate of the В8 class, like rupture/formation (review Д5).
- The two-stage channel STRICTLY PER §0/О8 (review of the 4th pass — the former
  wording "a branch in fused" was a pre-О8 remnant): PASS-1
  (a micro-kernel after the dictionary) — the pre-sample, |U_bond(r)·T(r)|
  (the Morse formula is pure math, no forces needed), the exact rate, the
  solvency gate, atomicMin into the thermal notes; FUSED — ONLY
  the matching branch + kill (verdicts are NOT collected in fused — that is a race
  that О8 killed); DEBIT BEHIND A FLAG (off until P3 — the worklog's
  wisdom: "booking of forceless bonds = the leak itself"). The solvency
  gate with booking off WORKS (the shape of the rate curve),
  no money moves.
- The K/P0 scene (fissioncal class) — an HONEST NAME: a test of the curve shape
  and of D1, NOT a calibration (without debits there is no Stefan self-braking, without forces there is no
  honest r statistics) — the numbers are TEMPORARY, re-submitted in P3/P4
  (precedent of the stuck TAU 0.36/0.32). The fraction of living bonds vs T, a map of
  (K, P0) → the curve shape; + a RECROSSING COUNTER (rupture↔rebonding
  at r_e = a Kramers-type transmission coefficient < 1 — physics, not a
  bug; the effective melting rate is below the nominal p, the calibration
  absorbs it; a refractory tick = a recorded option AFTER measurement, not
  preventively). The thermal draws are deterministic (a hash of the positional
  HOME bits) — a bit gate ×2 in the scene, of the EMPIRICAL D1 class: the scene
  carries exchange per О10, the formal plain scope does not cover it; the
  precedent of stability — the golden react_energy; the isolation of the thermal channel
  from exchange stays at the value level (the shape of the curve p(T)).
- bondrupture is NOT touched (the thermal channel in its scene is switched off by a setting;
  it received energy-on already in P1 per О10).

**P3 — the forces package per the rewritten spec (the main load):**
- Three passes: bond UNweighted (Д1), LJ WITHOUT a bond filter — liq·λ·LJ
  on top of the bond forces (Д2; the perf drop of liq0 is an option), wall as in the spec;
  the taper with a clamp.
- Bookings are TURNED ON at once: formation (Д4, δ<0 refusal), thermal debit
  (the P2 flag is lifted), the bake booking of fade (Д5: a per-molecule kernel
  of fade sums + the PERSISTENT liq₈ byte in BondCatalog — a version bump of
  the bond section, goldens, an extension of bondstorage; LiqBake degenerates into
  a distributor of the byte into the window plane; before this step fade ≡ 0 — bake
  is bit-for-bit the current one).
- Fade stands (Д1 review): a counter of liq₈ oscillations on a static front
  (zero: deadband + the hysteresis of the snap), NVE reheat, a character stand
  (a material with |St| > 1: the size of hysteresis ~|fade|, a cooling cascade
  = a front of switching stickiness off at the speed of heat conduction).
- Energy meter: u_bond (Д6), u_wall/u_attr per the spec; the NVE gate of the reheat scene
  = a tripwire of all event bookings and of walk accuracy.
- The popcorn gate: a measurement of the max per-event Δv on a freeze scene against
  the validator bar.
- The organization of kernels is DELIBERATELY outside this patch (the patch edits physics):
  the fixed decisions go into the implementation plan of P3 without
  revision — one fused kernel for three force passes, a reference of
  bond scalars (the П3 lookup) in shared, the owner's personal review, a perf gate
  of ~1M molecules (a DELIBERATE revision from 10M, owner 2026-07-22:
  the existing bench scene and its ncu baseline) "bonds-OFF within
  noise".

**P4 — physical scene gates:**
- A reheat cycle (melting↔freezing) under the NVE meter — E_total stands.
- Crystallization: a comparison with the freeze stand (bonds/particle > 1.06 «тоя»
  [sic] — differential uncoupling must improve the order).
- Supercooling: a proof of metastability (no nucleation without a
  seed in the band below T_melt) + a seeded scene.
- The 4-К chain: an anchor scan of the band [t_melt_low, t_melt_high]; a SWEEP STAND
  of range intersection (the position of t_high relative to the band × the cooling
  rate); a quench-into-dust stand (the rate threshold; the NVE-quench gate:
  drift EXACTLY by the sum of the markers of the fade-debit floor — Д10); a
  coexistence stand (a solid block + liquid at the band T, a Stefan front).
- The IMPACT SCENE (О8 verification): a projectile into a bonded slab; counters
  of "geometric vs thermal ruptures per update" (the division of labour of the
  reapers: spall — by geometry without a limit, melting of the edge — by thermics
  under matching), an eyeball probe of the fragments (connected clusters, the grain of
  fragmentation at an extreme impact).
- Mixed determinism: bond gates of D1 scope with the thermal channel.

## 4. Decision questions (state 2026-07-22: О1–О10 CLOSED; no open ones;
the executor's review is incorporated in full — Д1–Д10 + passes 3–5)

- **О1. K and P0 — DECIDED (owner, 2026-07-22): PER-SUBSTANCE.**
  The deciding argument — the doctrine of material character (a steep K = brittle:
  stone/ice/rubber; a soft K = plastic: metal through
  rupture-reformation): "difficulty for the player = a content decision
  of the catalog" works only with a per-substance K; a global P0 would give
  the very first material that does not fit into the corridor of two-point
  zeroing-in (4-К). The carrier is the MOLECULE (next to melt_window, like c);
  the pair combination — the MEAN via an isolated commutative intermediate
  (seam class, precedent c_sum). The substances.json schema: +2 per-substance
  fields = a v4 bump with atomic migration of the master+inline catalogs.
  The presence policy — a mirror of melt_window: MANDATORY at
  bondable:true, FORBIDDEN at false (the validator writes it to the letter; review Д6).
- **О2. T_pair — DECIDED (owner, 2026-07-22): the MEAN**
  T_pair = (e_i/c_i + e_j/c_j)/2 via a commutative intermediate.
  Argument: a bond at the melting front (hot × cold ends) with the
  mean breaks at the rate of the heat supply — the right speed of the
  Stefan front; with min the front would stick until the cold side warms up.
  Precedent — liq_pair (also a mean, chosen for the sake of the
  hot/cold boundary).
- **О3. St_attr — DECIDED (2026-07-22, refined by review Д1): the validator is NOT
  built.** The sign of fade in Г is NEGATIVE (melting RELEASES
  fade heat) — there is no ringing, the explicit bake is correct (§0);
  there is no constraint on window width. The formula for |fade| (conservatively
  BOND_COORDINATION_GEOM(9) × ε_AB × k_attr; the sign of the quantity is
  negative, the modulus is taken in diagnostics) remains as a
  DIAGNOSTIC: |St| = |fade|/(c·ΔT) — the boundary "smooth fade ↔ Schmitt
  snap" and the size of hysteresis for the material passport.
- **О4. The p cap — DECIDED (owner, 2026-07-22): a runtime clamp
  p := min(p, P_MAX) + a gpu_log marker.** P_MAX ~ 0.2 — a named
  engine constant (NOT a catalog knob): the top of the zone of honesty —
  the discretization error "once per update" ~10%, the matching bias
  O(p²) ~4%, in gameplay terms already "instant" (half-life ~3 updates).
  A pure validator was rejected: it does not bound the runtime temperature
  (overheating of the scene by the player). The philosophy of the engine's existing caps
  (V_LIMIT/ε_max): the violent is smeared over updates, nothing
  is lost silently.
- **О5. The θ acceptance of formation — DECIDED (owner, 2026-07-22): a SHELF.**
  In v1 — only the clap validator (Д7) + an audio/visual probe of the
  first freeze scene; safety (caps, Verlet budget) is already guaranteed by the
  validator, θ is a knob of the grain of noise, not of safety
  (prove-before-machinery). The RECORDED PRICE of turning it on later: the acceptance
  changes the statistics of formation = the class "physics change = goldens"
  (regeneration with an explanation).
- **О6. Early P2 — DECIDED (owner, 2026-07-22): YES, as a separate
  step.** All the record dynamics of the thermal channel (two-stage sampling,
  matching, D1 bits ×2, the shape of the curve p(T)) are debugged in a quiet world
  of forceless bonds — the death of a record changes no force, the gates
  are green; the debit is behind a flag ("booking of forceless bonds = the leak itself" —
  worklog); P3 is relieved. Precedent — the dormant bakes V2 of the catalog
  package.
- **О7. The E_load criterion — DECIDED (owner, 2026-07-22): STRIKE IT OUT**
  (stage 2 of bond_links_design §7 — an edit in §5). Absorbed by the thermal channel:
  a stretched bond → |U|↓ → p↑ exponentially; in the limit |U|→0 p→P0
  at any T — "mechanics through thermics" (creep, fatigue,
  concentrators). A NUANCE FOR THE PASSPORT: the rupture rate of a maximally stretched
  cold bond rests on P0 (per-substance — tunable, О1); the check —
  the creep stand of P4 (the working load holds, an overload creeps and ruptures at the
  concentrator); if a brittle material needs it sharper — a recorded
  option, not an add-on now.
- **О8. Concurrent debits of thermal ruptures — DECIDED (owner,
  2026-07-21): the paradigm "≤ 1 thermal rupture per molecule per update".**
  The problem: several bonds of one molecule that fired in one update
  pass the solvency gate against ONE initial balance →
  the total debit exceeds the account → an unsigned clamp → a leak of the E0–E5
  class. Solution А (ACCEPTED, refined 2026-07-22): matching by
  the notes idiom (the formation precedent В3, mirrored),
  TWO-STAGE SAMPLING: pass 1 (after the dictionary, before fused) —
  the pre-sample hash < P0 (the hash does not depend on r), for a ~P0 share of records
  the dictionary lookup + canonical r + the FULL VERDICT (the exact rate
  p(r, T_pair) ∧ solvency) on the FROZEN e_int; those that pass
  write atomicMin(hash) into the thermal note of both molecules (min is canonical,
  idempotent — a D1-safe seam class); pass 2 (the fused branch) —
  the bond ruptures ⟺ hash == note of both ends; e_int in fused is NOT READ
  (rechecking the rate/solvency there is FORBIDDEN — it would bring back
  the race of reads against debits of the same launch); the debit is safe
  (each molecule is in ≤1 event; all mutations of e_int in fused are int
  atomicAdd). The plane of thermal notes is a SEPARATE per-molecule one (~8 KB,
  pennies); it is NOT SHARED with the formation one — both are consumed by one
  fused launch (the former wording "the phases do not intersect" was
  wrong; checked against the code 2026-07-22: the formation notes
  are sentinel-initialized by the dictionary rider, written by the notes kernel and
  read by fused — one's own AND the partner's box in confirm — i.e. they live
  until the end of fused; the matching notes are read by the same fused branch; plus different
  addressing — rows vs molecules. The alternative with sharing — moving
  the killer into a separate post-fused kernel — would cost a second staging
  of all rows to save kilobytes: rejected).
  THE e_int DISCIPLINE IN FUSED (tail (б), 2026-07-22): the writers of e_int in
  fused = formation credits (a multisite molecule can receive
  several per round — one from each confirm site) + the thermal
  debit (≤1 per molecule by matching); ALL mutations are an integer
  atomicAdd (associative, D2 class, order-insensitive); NO
  verdict in fused reads e_int (all verdicts are closed by pass-1 on the
  frozen snapshot). Underflow is impossible without a clamp: the thermal gate
  passed on the frozen balance (debit = price/2 ≤ e), concurrent
  writes are only credits. Overflow from above (cap-room): a saturating
  credit + a gpu_log marker (the clamp class of exchange, the precedent of the discipline of
  the named artifacts of LOW-c). The geometric reaper after the Д2 decision
  does NOT book (the cut is unconditionally free) — it is not a writer.
  NAMED PROPERTIES (2026-07-22): (а) greedy matching is imperfect
  (tail (а)): a candidate with a FULL verdict may fail to fire in this
  update if the box of one of its ends is occupied by another one that passed — including
  the crossed case (the winner at A ≠ the winner at B → neither
  ruptures); bonds are not lost in this: positions shift — the next
  update gives a fresh lot; the rate bias O(p²) per molecule,
  absorbed by the calibration (K, P0); [a note: the former wording
  "a candidate that failed the rate occupies the note" is obsolete — with the full
  verdict in pass-1 ONLY the fully passed ones write into the notes];
  (б) a hash of the raw HOME bits
  of molecule positions (+ the ord of the ends; refined 2026-07-22: NOT site
  positions — the lot hashes state bytes without arithmetic, a cross-frame
  divergence is impossible by construction) → a pair with STRICTLY
  unchanged bits draws the same lot every update
  (no thermal jitter — no draws); it concerns only
  v ≡ 0 — the frozen skin and mech pins, where ruptures are not needed anyway;
  a bonus: the lot is persistent across save/load for free, an update counter
  is not needed; (в) the Arrhenius rate
  is computed from U_bond, the true connectivity of a warm pair is deeper
  by liq·ε̃_M (the additive term of Д2) — a slight overestimate of the rate of warm ruptures,
  absorbed by the calibration.
  SENTINEL-INIT of the thermal notes: a rider of the DICTIONARY launch, like the
  formation notes (a В1 class — the order is fixed by the letter, not by
  "obviousness"; review Д7).
  IMPACT LOADS — why the limit is not critical: (1) the violent
  mode "all bonds at once" is carried by the GEOMETRIC reaper — free and
  unlimited (spall/fragments are not throttled); (2) the granularity is finer than
  the physics: a shock wave at the velocity cap crosses an interparticle
  distance in ~4–5 updates — a molecule sheds its full coordination
  faster than the front passes two nodes; (3) the residual artifact =
  strain-rate hardening (the material is slightly stronger under an ultrafast
  load) — it imitates real viscoplasticity. Consistent with the
  philosophy of buffers (violent events are smeared over updates
  by design).
  Recorded alternatives (do NOT build without data from scenes):
  (а) ≤2 ruptures/molecule — notes with two slots (the top-2 min hashes);
  (б) Solution Б — a serial per-domain executor (the reaction idiom)
  for the thermal path only: an exact unlimited version, the price = cutting the fused kernel
  into three stages.
- **О9. bonds × mech (tunnel) — DECIDED (owner, 2026-07-22): OUTSIDE
  THE PATCH** (review Д2). The tunnel T2 does not carry the bond payload (the tag
  was lost silently even before the patch); with a persistent liq₈ the quiet loss would
  become an honest hole (garbage/a phantom Δliq at the receiver). The v1 insurance
  (refined by the 3rd pass of the review: an init reject is mechanically INFEASIBLE —
  mech objects do not exist at init, they are runtime): a LOUD refusal
  in the API calls SimAPI_Add{Tunnel,Axis,Pin} themselves at bond.enabled +
  the same check on the load path of mech.json (a safety belt against a save
  made before the reject) — the spirit of В7 (bonds × reactions), but the gate is
  at runtime; there is no real intersection today (bond worlds are single-layer,
  mech is two-layer). Lifting the reject = the recorded option
  "the tunnel — the fifth birth path": tag := 0, liq₈ := f(e_int)
  at the receiver.
- **О10. bond.enabled ⇒ energy.enabled — DECIDED (owner, 2026-07-22):
  init-reject.** In Г bonds live on buffers: formation credits e_int,
  the thermal channel reads T_pair, the fade booking debits, liq = f(e_int) —
  a bond world without energy is degenerate, and writing a formation credit into
  e_int at energy-off would violate the doctrine "energy off ⇒ no kernel
  touches e_int (bit-for-bit legacy)". A reject of an honest В7 class —
  both settings are init-time (unlike mech/О9). CONSEQUENCES:
  (а) bondstorage/bondrupture migrate to energy-on ATOMICALLY with
  the reject (P1): the invariants survive, the count references
  are re-derived, the byte determinism gates move to the EMPIRICAL
  D1 class (precedent react_energy; insurance — the bisection
  `golden series`); (б) the В5(б) branch "eternally solid" survives by
  the arithmetic of the window (⟨e⟩ = c·T·128 ≪ E_lo — checked on every
  migrated scene); (в) the P2 bit gate is of the react_energy class, the isolation of the
  thermal channel from exchange stays at the value level; (г) any future
  bond scene carries energy and its noise band — a property, not a bug.

## 4-К. Calibration chain (the owner's decisions 2026-07-22; the band and
the sweep — the same date)

Two weakly coupled systems (the LJ phase vs temperature / the bond graph with
its own rates) are calibrated SEPARATELY; the coupling points are exhausted by
four: the formation gate (the liq window), the liq·LJ addition on bonded pairs
(Д2), the common e_int bath, T_pair in the Arrhenius. None of them forms a loop.

Substance inputs: the melting BAND of bare LJ [t_melt_low, t_melt_high]
(the bottom — reliable ordering on cooling; the top — completion of
melting on heating; between them metastability/supercooling, in
2D — a hexatic interlayer) and the liq window [t_low, t_high].

The ladder (DEFAULT):
  T_ambient < t_low < t_high ←Δ_anneal→ t_melt_low ≤ t_melt_high
                                       the Arrhenius zone covers the band

1. **The τ* anchor scan of bare LJ** (the first step of the chain): take the band
   [t_melt_low, t_melt_high] of the substance at liq ≡ 1 (criterion hexatic/
   6-coordination; the heating and cooling branches with a seed).
2. **The catalog window**: t_high = t_melt_low − Δ_anneal (LJ has time to
   order AND anneal the lattice BEFORE cementing; Δ_anneal is a per-substance
   knob of character: more = a better crystal, but a wider sticky band and
   a stronger shift of the heat of freezing); t_low — ABOVE the game ambient
   (non-stickiness at working T is the law); the window width is FREE (bake Д5,
   Д1 review: there is no width validator).
3. **Zeroing-in of (K, P0) by the two-point criterion** on a deep bond
   (|U| ≈ ε_B): the half-life at t_high ≫ the session (the cemented does not
   creep apart); the half-life at t_melt_high ≲ the visible scale (a melt
   without bond pieces). The feasibility validator of the corridor: the needed
   ~6–9 orders of magnitude require a sufficient ratio t_melt_high/t_high —
   a window pressed against the band collapses the corridor → a loud refusal.
   A BONUS OF THE BAND: the |U| scatter of bonds itself lays out deaths over the band
   (the surface/defects/grain boundaries — at t_melt_low, the deep interior —
   toward t_melt_high): melting from the surface is not tuned — it
   lays onto the band automatically, by a single pair (K, P0).

Division of labour: LJ above t_high ORDERS (honest statistical mechanics:
nucleation, supercooling, seeds, annealing — at liq ≡ 1 this is bare
LJ); the bonds in the window CEMENT the ready order (the lattice neighbours at
r_e — inside the σ window of formation); fade below the window removes stickiness. The answer
to the freeze stand (1.06 bonds/particle): the bonds need not CREATE order —
they record the order created by LJ.

The named regimes of the ladder:
- **The malleable band (t_high, t_melt_low)**: the body is held by bare LJ —
  softer (the ε_M scale against ε_B), sticky (liq = 1), formation is closed
  (the gates require liq < 1); hysteresis by history: on heating the body is still
  bonded (the Arrhenius has not finished), on cooling — already an LJ solid, not yet
  cemented.
- **Vitrification: t_high = T_g for free.** A supercooled liquid
  that skipped through the band without nucleation is cemented on entering the window
  on DISORDER — glass. Devitrification is honest: the glass bonds are
  crooked/short → |U| is small → on heating the Arrhenius eats them FIRST →
  cold crystallization through LJ reordering.
- **Recalescence of cementing**: every formation credits
  ~|U_M(r_e)|/2 = ε_B/2 per side → the front heats itself back toward
  t_high → the rate of cementing = the rate of heat removal by exchange; at the same time
  protection against skipping the window under moderate cooling.
- **Quench into dust** (a named mode): cooling that outran
  cementing carries unbonded order below t_low — the cohesion
  vanishes (liq = 0, no bonds) → an inert powder; reheat into the window =
  re-cementing. A stand: the threshold of the cooling rate.
- **The shifted heat of freezing** (released at t_high, not in the
  band) and **the coexistence band** — the prices of the ladder; both are compressed by
  the knob Δ_anneal at the price of annealing quality.

**Intersection of ranges — a legal experimental mode
(per-substance; owner, 2026-07-22).** The default is a window below the band
(rule 2). But Г has its own corrector (differential
uncoupling), and the intersection [t_low, t_high] × [t_melt_low, t_melt_high]
returns the original Г calibration: a balance of rates inside the band, heat
AT the transition, coexistence contracts to a point. Risks: fade extinguishes
the attraction during ordering (the LJ corrector weakens); the bond
corrector is orders of magnitude slower than LJ (p « 1 versus
attach/detach at every collision); a gel phase in the intersection zone.
Decided by the SWEEP STAND (P4): the position of t_high relative to the band
{separate / flush / middle / full cover} × the cooling rate;
the metrics of the freeze stand (bonds/molecule, the coordination spectrum, the share of
glass, the crystallization time). The forecast for the protocol: a deep
intersection loses at game rates; a light one (flush..middle)
— a candidate for the sweet spot.

## 5. Edits of other documents (the composition of P0)

- bond_physics_spec: §5 (passes — Д1/Д2), §6.2 (+thermal channel, Д3, Д8),
  §7 (bookings Д4/Д5/Д6; the walk section: EXPLICIT bake + fade booking +
  the Schmitt spectrum + the floor of the fade debit with a clamp/marker (Д5/Д10);
  there are NO width/St validators — Д9/О3), §8 (constants: +K/P0 per-substance,
  +P_MAX, +MAX_P0; the Stefan row is removed).
- bond_links_design: the §7 ladder (stage 2 "mechanical rupture" →
  strike out per О7; stage 3 "full s(T) thermodynamics" → rewrite as
  "thermal channel + calibration"); the D3 blend gets a banner "the bond weight is
  SUPERSEDED by the Г decision (f4b0e89 → this plan)".
- bond_lj_coupling_concept: the header "DECIDED: Г-исходный".
- bondformation: the reheat section after P3 must include the thermal channel and
  re-take the gates (geometry on heating will not kill a bond — the bonds hold;
  item 7 of the review of 2026-07-22).
- The catalog spec §1.3: the row about the kick of low-c products remains;
  the Stefan hint is already removed (the advisory layer is dead) — agreed.
