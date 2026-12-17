# Bond links: concept R1′ — substitution with a personal line

*Status: CONCEPT AGREED with the owner in the session of 2026-07-22/23 (a global
rethinking of the bond system). There is NO implementation plan; the current scheme Г
(bond_physics_spec.md, P0–P4) stays in production until a separate decision on
adoption. This document is the anchor of the concept: the scheme, its arithmetic, the constraints
on substance parameters (§5 — all in one place), the register of decisions and rejected
moves. The empirical base of the session: the bondheat stands (Ф′-2), the k-sweep of the pump,
the formation-ON passport (F1/F2/F3), the analysis of the exchange "rectifier".*

Related docs: `docs/bond_physics_spec.md` (Г as it is — what R1′
replaces), `docs/fade_ledger_fix_plan.md` (Ф′: the shortfall column, the wallet directive,
the lesson of §0.1 "the loop closes in E_phys"), `docs/bond_links_worklog.md`
(history), `docs/bond_variant_g_patch_plan.md` (the register of О/Д decisions of Г —
historical).

---

## 1. Motivation (what is wrong with Г — measured, not assumed)

The owner's criteria (in descending order): **stability** (no self-heating and
leaks) > **simplicity of the concept** > plausibility of effects.

Practical problems of Г established by the passports:

1. **Event quanta ≫ gate bands**: the formation credit ε_B/2 is up to 60× the
   window width (P4), 0.6× even on the directive catalog; consequences — the red
   §4 gates of Ф′ (melting-front clamps +9.3k/+4.3k on the normative
   catalog), quench clamps, the hole of the Д10 model on the shot layer.
2. **The formation–stretch–cut conveyor**: a measured pump
   kinetics→buffer (T̄→110 on the calibration legs); the formation-ON balance of Г
   had no passport at all until the F series.
3. **Silent re-cementing below the window** (F1: 1046 births at T̄ 1.7, +0.95
   u/upd of self-heating — the tail of the e-distribution keeps the gate ajar).
4. **Coupled parameter constraints**: the K/P0 tuning corridor
   conflicts with window alignment, the clap validator limits ε_B, the
   wallet directive — the windows.
5. **Load-bearing complexity**: the thermal channel (two-stage sampling, matching,
   notes, hash lottery, P_MAX/MAX_P0), the mirror library of prices, the wallet
   floors — each piece plugs a real hole of the event scheme; the holes are a
   property of the scheme itself.

NOT problems of the scheme (separated by measurements): drift of standing lattices = the pump of
**position** quantization (lj_pos_t int16 at the force input; k-sweep: slope
1.15→1.51, NOT the int32 accumulators — that channel is 7 orders of magnitude lower);
the "exchange rectifier" F2 does not exist (zone-target units + honest
relaxation to equipartition T̄_buf = ⟨k_n⟩).

## 2. Scheme R1′

### 2.1 Potentials

```
Unbonded pair:  U_u(r; liq, λ) = liq_pair·λ·U_L(r) + (1−liq_pair)·λ·U_W(r; ε_wall)
                — today's formula, UNCHANGED (fade + wall)
Bonded pair:    U_b(r; liq) = θ(liq_pair)·B(r),   B(r) = U_WCA(r; ε_B) + U_M(r)·T(r)
                — and EXCLUDED from the LJ/WCA passes (list filter OR
                algebraic compensation in the bond pass — equivalent,
                the choice is an implementation matter)
```

liq is a latched thermometer (persistent liq₈), λ is maturity. A bonded
pair is liq-FREE in the force: θ depends on liq only through the line (§2.3), liq
does not appear in the book itself. The σ-theorem keeps both minima at r_e — the bottom of the
lattice does not breathe at any θ.

### 2.2 Birth: substitution with energy conservation

Formation gates as in Г (σ window [1.0, √2]σ, maturity, capacity, dedup,
mutual-argmin) with the liq gates replaced by:

```
liq_pair ≥ LIQ_MIN (~0.2)          — birth floor (cap on the line slope, §2.3;
                                      also suppresses the F1 tail)
θ₀ = (1+h)·U_u(r, liq)/B(r)        — energy-conservation fit;
θ₀ ∈ (0, 1] is mandatory, otherwise the round is REFUSED (a sliver of
                                      sign mismatch — П2-class)
```

Birth booking: h·|U_u| — a small credit (units; h ~ 0.05 — a
hysteresis margin from the death threshold, §2.4). At h = 0 a birth is
identically free; h > 0 is a payment for debounce, computed exactly.

A record stores TWO IMMUTABLE birth constants: **(θ₀, liq_b)** —
a byte each. θ is not state but a function; there is no per-update mutation of θ,
transport = the existing record transport.

### 2.3 The line: θ is tied to liq

```
θ(liq) = θ₀ + (1−θ₀)·(liq_b − liq)/liq_b
```

The record's personal straight line from the birth point (liq_b, θ₀) to the point (0, 1).
Properties:

- **Synchronous finish**: θ = 1 ⟺ liq = 0. The phase "the bonds have matured while liq has
  not yet arrived" (an energy counter-phase) is impossible by construction.
- Those born late (small liq_b) strengthen more steeply — slope
  (1−θ₀)/liq_b, bounded by the floor LIQ_MIN (≤ ~5).
- Strengthening of the bonds and quenching of the LJ go IN ONE dliq step — the bond channel
  is always in antiphase with the motion of the thermometer (a Stefan brake in every step).
- Reversibility: partly melted, refrozen — θ travelled along its own line,
  the bookings cancelled (θ is a function of liq → a function of state).
- The rate of strengthening in TIME = slope × thermometer rate (slew);
  θ has no clock of its own — the source of the counter-phases of the old R1 is eliminated.

### 2.4 Death: a live correspondence condition

```
DIES when  θ(liq)·B(r) ≥ U_u(r, liq)   — the bond book has become equal to the
                                          unbonded alternative
CHECK only at r > r_e                  — COMPRESSION NEVER KILLS
                                          (otherwise a mature bond wall is
                                          "shallower" than the unbonded one on the
                                          rebound — false deaths)
stretch death — only at r > √2σ        — outside the formation window (no churn
                                          of rebirth)
cut at 2σ — a backstop                 — both books there ≈ 0
```

One rule serves melting (liq rose toward liq_b — the line returned θ
to the threshold) and stretching (B·T became shallower with r). Zero-quantum at the
crossing point; the residual of the discrete check is booked exactly (a small credit).
The margin h from §2.2 separates the birth threshold from the death threshold — chatter requires
a liq excursion ≥ h (slew stretches it to ≥ h/s_max updates).
Directional gates (birth only on descent) are REJECTED — they break annealing
(re-cementing on approach to the threshold from below).

### 2.5 Thermometer: slew + a solvent step

```
liq steps by ≤ S_MAX per update (an ABSOLUTE cap; the latch is rejected — its
    relative step breaks booking on a quench jump, the class of the obsolete
    anchor S3)
the step executes only if its booking is solvent ("no money — the
    thermometer waits") — clamps of the Д10 class are structurally impossible in both
    channels; instead of an injection — an honest stall
```

### 2.6 Booking: one door, small quanta

Walk books ∂U/∂liq of the active branch: for unbonded pairs — the fade legs (as
today), for bonded ones — the line (B(r)·dθ/dliq·Δliq, the slope from the constants of the
record). All events are exact differences of books. Velocities are not
touched by events (the half-step class is absent). Kinetic booking (latent
heat as a radial impulse of the pair, the math of X2) is a RECORDED OPTION
of the second phase: it removes the c constraints of §5.2, the determinism class does not degrade
(bond worlds carry the exchange anyway, per О10).

### 2.7 Transition doctrine: two steps (owner, 2026-07-23)

Crystallization is by default two-step: **LJ orders — bonds
fix**. Step 1 — above the window (liq ≡ 1): pure LJ physics
orders under FULL attraction (fade is silent, the bond system sleeps);
nucleation, annealing, supercooling — honest statistical mechanics. Step 2 — the
transit of the window: substitution rewrites the finished lattice into a bond graph.
The sequence is ensured by the PLACEMENT OF THE WINDOW, not by machinery:

```
T_hi ≤ t_melt_low − Δ_anneal      — the authoring rule (heir of rule 2 of the
                                    4-К ladder, now by choice, not by the
                                    compulsion of the corridor)
```

Why an ordered lattice is the ideal input to substitution: ring neighbors
sit at r_e = 1.122σ — exactly inside the formation window [1.0σ, 1.414σ], the second
shell (1.94σ) — exactly outside; formation rewrites the lattice graph without
errors in ~6 rounds versus the ~1/S_MAX rounds of the transit. Instant full
coordination = the brake of §3 at maximum strength from the first step. Births at the
top of the window are safe for quality PRECISELY in R1′ (a bond is born weak,
a probation; in Г a full-strength bond at 0.99 would lock disorder in
— that is why 4-К demanded separation). Melting is the mirror: decoupling within the
window (order is intact — above the window it is still an LJ crystal), then ordinary
LJ melting on the band.

The overlapped mode (window ∩ LJ band) is a legal per-type experiment
(the corridor no longer exists): a quality↔speed spectrum; the two-step design is the
default of the reference.

**Transcription phase (№18, owner 2026-07-23): batch births on the entry
event.** Births in R1′ are energetically empty (the price = the fit residual:
quantization of θ₀ to a byte ≤ |B|/255 + the h shift — ±units, alternating in sign) →
the throttling "1 bond/round" has lost its energy role (in Г it was a
safeguard against ε_B/2 credits). On the EVENT of entering the window (bake sees
the crossing liq_prev ≥ threshold > liq_now; liq₈ is persistent — the comparison is
free) the molecule is processed IN A BATCH: all suitable pairs at once
(geometry [σ, √2σ], maturity, capacity, dedup; competition for capacity —
by canonical ordering; in a lattice a ring of 6 ≤ the limit of 12 — there is no
competition). The phase does not need to recognize a "finished lattice": ordered matter
gives a ring transcription in 1–2 rounds, disordered matter — the contacts that
exist (smooth degradation into glass). Idempotence is free (dedup:
re-entry re-proposes only unbonded pairs). Stationary
paths (frost, healing, feeding) stay on argmin 1/round.

**Bake monotonicity theorem**: with completed transcription and κ_exo =
1.5 every dliq step of the bake is sign-guaranteed (exo down / endo up) —
κ_exo is derived exactly from the sums of full coordination, the two theorems close
together. The precondition gap with the batch phase: ~1 round ≈ 1·S_MAX of the window (without it —
~6 rounds). The guarantee is conditional on the premise "LJ has ordered": for
glass/partial order it degrades into a tendency (the two-arm brake
works on every bond formed, without a sign guarantee for every step).

## 3. Arithmetic (the paper runs of the session — results)

**Closure theorem.** dU is decomposed without remainder: ∂/∂r — the integrator,
B·dθ — walk (via the line), ∂U_u/∂liq — walk (fade), events — exact
differences. Any closed path in E_phys cancels identically.
Verified on: the full cycle 0→1→0 (including the fade leg of the return — balance
exactly 0), the birth–death churn, the conveyor (carries zero), partial
reheat, quench, hysteresis chatter (swap credits are redeemed by the
walk legs — exactly 0).

**Policy-independence theorem.** The correctness of the ledger does not depend on the
policy of births/deaths (gates, hysteresis, refractory, tolerances) —
every swap books the actual difference of the books. The policy is a free
knob of shape and machinery load.

**Signs of processes.** ΔQ_freezing ≈ (n_b/2)·(ε_B − ε̃_M) − fade_residual:
substitution pairs give a guaranteed release (validator §5.1), the fade of
unbonded ones works against it. Equilibrium transitions (full coordination):
exo-freezing/endo-melting, self-braking ✓. Metastable
states (dust, glass, under-cemented) are energy-charged; their
relaxation with an "inverted" sign (exothermic warm-up of dust =
cold crystallization/sintering) is one-shot, bounded by the reserve,
physically correct. There is no cyclic leak.

**Pre-bond phase on entering the window and the TWO-ARM FORMATION BRAKE**
(owner, 2026-07-22/23; №16): the descent of unbonded matter through the window is
self-financed by the fraction St_eff = (fade + dispersion)/(c·ΔT) — for
St_eff < 1 the window is impassable without an external sink (amplification ×1/(1−St)),
for St_eff ≥ 1 — it is self-propelled (a snap). St_eff includes DISPERSION too
(pairs jumping out of the shallowed wells in the lower third of the window, a channel via
kinetics+exchange). The LOAD-BEARING stability MECHANISM is the formation brake,
which has TWO arms per bond:

1. **line credit**: slope·ε_B/2 per side per unit of descent;
2. **striking the pair out of the count**: a bonded pair is excluded from the
   fade sums — the |fade| count itself falls; ~15–25% remains until
   full coordination (the second shell).

Numbers: (б)-class — one bond (credit ~260) covers the whole count
(120–180); water (θ₀ at the top = 0.62, the line credit only 74/bond) —
the credit arm would not suffice (222 < 360–540), striking out saves it
(count residual 90–130 < brake) — for low-ratio materials the main
arm is the exclusion, and it exists by construction of the substitution. Before the first bonds the
descent is supercritical, but slew limits the run to ≤ a few S_MAX
(~2–5% of the window) — a bounded entry transient. In the two-step
doctrine of §2.7 the brake is at maximum from the first step (full coordination is
available instantly).

## 4. What dies from Г (the list of deletions)

The thermal channel in full (two-stage sampling, matching ≤1/molecule,
thermal notes, hash lottery, P_MAX, MAX_P0, BOND_THERMAL_P_CLAMP); catalog
K/P0 (**schema v5: the rupture{} block is removed**); the corridor validator;
the clap validator (there are no drops to the bottom of a well); the mirror library of
event prices; the floors/clamps/markers of Д10 (replaced by the stall);
Δliq booking as it was (walk is reformulated in §2.6); the 4-К tuning chain
(the anchor scan of the melting band of bare LJ may survive as an
authoring tool for choosing the window). **Melting point = the catalog window
{T_lo, T_hi}** — a direct authoring number.

What remains: all the record machinery (storage, consolidation, dictionary,
resolve, packs), the formation idiom (notes/argmin/capacity), the liq bake,
the wall scheme and the law of non-stickiness, the geometric cut, О10
(bond ⇒ energy), the persistent liq₈, the discipline of the canonical frame.

## 5. CONSTRAINTS ON SUBSTANCE PARAMETERS (all in one place)

Notation: ε̄_M — the mean LJ ε over the sites of the molecule; ε̃_M — the shifted
depth; |fade| ≈ 3–4.5·ε̄_M (the full LJ connectivity of a molecule in liquid,
the Ф′ band); ΔT = T_hi − T_lo.

| # | Constraint | Type | Rationale | Violation → |
|---|---|---|---|---|
| 1 | **ε_B_AB ≥ 1.5·ε_AB** (κ_exo = 1.5; it was ε_B > ε_M) | hard validator | the sign of EQUILIBRIUM transitions compares SUMS: n_b bonds against the whole LJ coordination (1st shell + ~15–20% of the second + edge pairs); with a real coordination n_b ≈ 4.5–6 a margin of ~1.4 is needed; 1.5 — with room for defects (owner, 2026-07-23) | a weakly endothermic crystallization even for a perfect crystal (inverted equilibrium sign) |
| 2 | ~~c·ΔT ≥ κ₂·\|fade\|~~ **DISMANTLED (№16)** — St_eff = (fade + dispersion)/(c·ΔT) remains a CLASSIFIER of character in the authoring reference, not a validator | classifier | stability is held by: the two-arm formation brake (§3), the exact ledger without clamps (stalls), slew (a rate limiter of any snap). St > 1 on bondless paths = a "first-order transition": a slew-limited snap up, a stall with an empty wallet down — a named, exact, bounded BEHAVIOR, not a breakage (in Г/Ф′ the directive guarded CLAMPS — they do not exist in R1′) | a material/configuration with St > 1 snaps/stalls on paths without formation — a character, not a defect |
| 3 | dt budget: ((57+2ᾱ²)·ε_B + 57·ε_M)·dt²/(μσ²) ≤ 0.04 | hard validator | unchanged (Д7) | oscillator instability |
| 4 | ᾱ_AB ≥ 5 | hard validator | the well dies before the taper — unchanged | undelivered ε_B |
| 5 | T_lo < T_hi; T_lo above the game ambient | authoring | the law of non-stickiness at working T | a sticky "cold" |
| 6 | ε_B ≲ thousands (soft, substrate) | operational note | the substrate pump of standing lattices ~k^1.25 (k-sweep) — an EMPIRICAL ceiling: at ε_B 2700 the lattice creeps up to the window in ~10 min of NVE. THE MECHANISM IS NOT IDENTIFIED (2026-07-23): positions REFUTED by a 32-bit experiment (a drop of ×1.0–1.6 — a minor 18–40% on stiff legs), accelerations REFUTED by a float32 experiment (within noise), int64 accumulators — a dead path. Candidates: a residual half-step pump of the exchange on bonded oscillators (the discriminator — the β ladder {0, 0.25, 0.5} on the ksweep rig) and non-conservativeness of the fast-math force (the discriminator — a build without fast-math). The hunt is DEFERRED — a standalone non-urgent task (owner) | self-heating of an isolated strong solid; it is workable at the current accuracy |
| 7 | bondable ⇒ energy.enabled | init-reject | О10 unchanged | a degenerate bond world |

**The small-c case (owner: "c may be 0.1") — rehabilitated after №16.**
With working formation the wallet is a flow-through pipe: line credits
finance the fade payments IN THE SAME step, the size of the treasury hardly
matters — **c = 0.1 lives as long as the substance cements**. Bondless
paths of low-c matter (a quench past formation, bondable in a foreign
solvent, formation-off stands) — the snap-and-stall character
(the St classifier): exact, bounded, without injections. Kinetic
booking (the recorded option of §2.6) is demoted from "necessary for low-c"
to "polish": it removes the stalls altogether. A refinement to the budget
argument: kinetic booking does NOT change the self-financing fraction
(it is route-independent) — it changes the solvency of the steps (kinetics
at working T is always solvent) and thereby removes the freezing of the
thermometer.

Engine constants of the scheme (NOT catalog ones): LIQ_MIN (~0.2, the birth floor),
h (~0.05, birth/death hysteresis), S_MAX (thermometer slew; linkage:
S_MAX·(ε_B·coord/(2·LIQ_MIN) + |fade|) ≤ κ₃·c·ΔT for the worst bondable type
of the catalog — checked by the validator at load), the existing
BOND_PER_SITE_LIMIT / WALL_* / the σ multiplier ladder.

## 6. Named properties and transients

- **Melting plateau / recalescence** — emergent from the loop "θ pays →
  buffer empties → liq stalls" (observed live: F3, T̄ 11.99 at
  t_hi 12).
- **Metastable states**: dust/glass are energy-charged; warm-up
  is exothermic (sintering, devitrification) — one-shot, bounded.
- **Stuck stickiness**: a slam quench with an empty wallet stalls liq
  mid-window (instead of a Д10 injection) — cold half-sticky dust,
  the unsticking is paid off by any heat inflow.
- **Quench = few but mature bonds** (θ reaches 1 together with liq→0);
  a "soft quench with maturation" does not exist — it died with the independent clock.
- **Warm is softer in stretch**: the matching death at liq > 0 fires
  slightly before 2σ; at liq = 0 it degenerates exactly into the cut (cold bonds
  are immortal — geometry is the only reaper).
- **Entering the window without bonds** — subcritical amplification of cooling
  ×1/(1−St_eff) over the first rounds before the first bonds.
- **Malleable band** (between T_hi and t_melt_low, doctrine §2.7):
  an LJ crystal without bonds — ordered, soft (the ε_M scale), sticky
  (liq = 1). Gameplay: FORGING — heat to the band (locks released, the shape is
  held by LJ), deform, cool — fixed. The width = the knob
  Δ_anneal, per type.
- **Supercooling → glass**: LJ shot past the band without nucleation —
  disorder arrives at the window, the bonds honestly fix the glass
  (the probation gives partial annealing). The two-step doctrine
  yields a crystal IF step 1 worked; otherwise glass — that is physics.
- **Standby duty of the bond system**: active only in the band of the window; above — it sleeps
  (liq is constant), below — it sleeps (the lines have grown θ = 1, no bookings,
  only the force pass works).

## 7. Register of the session's decisions (2026-07-22/23, owner)

1. The goal of the revision: stability > simplicity > plausibility; Г was judged
   over-complicated.
2. A single smooth process of LJ→Bond flow instead of separated phases.
3. Substitution: a bond is born with θ₀ from energy conservation, the pair is excluded
   from LJ (owner). A single transfer (ε_B − ε_M) instead of ±ε_B/±ε_M.
4. Valence (the ReaxFF move) — REJECTED: a parallel system, it does not
   guarantee non-stickiness (liq-fade is needed anyway) — duplication.
5. liq-fade remains the sole carrier of non-stickiness (the decision "(а) both
   weights" simplified to "liq alone", since there is no valence).
6. R2 (weight = 1−liq, resonant birth) — investigated, the paper run
   passed, DEFERRED: at large ε_B/ε_M the band of births collapses at the
   top of the window (liq* = ε_B/(ε_B+ε̃_M)), inheritance →0, the catalog
   constraint returns; no healing in the window.
7. The owner's requirement: NO phases with energy against the direction of the
   process → θ loses its own clock → the LINE (R1′). The scenario
   "θ=1, liq>0" is impossible by construction.
8. Directional death gates — REJECTED (they break annealing); debounce =
   h hysteresis (booked) + the refractory option.
9. Latch — REJECTED in favor of absolute slew (a relative step breaks
   booking on a quench).
10. A solvent step of the thermometer (a stall instead of a clamp) — the Д10 class is
    structurally closed.
11. κ_exo = 1.5 (owner; sums of bonds against sums of LJ coordination).
12. κ₂ ≈ 2 in the wallet directive (a dispersion addition to fade).
    [SUPERSEDED by №16: the directive is dismantled; St_eff is a classifier.]
13. Low-c bondable — impossible under buffer booking (validator №2);
    kinetic booking — a recorded option of the second phase.
    [SUPERSEDED by №16: low-c is rehabilitated with working formation.]
14. Kinetic booking of latent heat — viable at small
    quanta (the "clap" objection removed by the ramp), class X2, deferred as
    phase 2.
15. The cause of the drift of standing lattices is closed: a positional pump (k-sweep);
    int64 accumulators — a dead path (not the right channel).
    [CORRECTED 2026-07-23: the positional attribution is REFUTED by a 32-bit
    experiment (float2 in shared of the force kernels: a drop of ×1.0–1.6 instead of
    ≥2 orders of magnitude, the k-scaling 1.1–1.25 survived the replacement); the accumulator one —
    refuted by a float32 experiment (within noise). The dominant
    channel is NOT identified; candidates and discriminators — §5 row 6;
    the hunt is deferred as a standalone non-urgent task.]
16. The directive c·ΔT ≥ κ₂·|fade| is DISMANTLED from the hard constraints
    (owner, 2026-07-23): stability is carried by the two-arm formation brake
    (line credit + striking the pair out of the fade count) + the exact ledger
    (stalls instead of clamps) + slew; St_eff is a classifier of character
    (a dimmer / a first-order transition), not a validator; low-c bondable
    is rehabilitated with working formation.
17. The two-step transition doctrine (owner, 2026-07-23): LJ
    orders above the window — bonds fix in the window (transcription of the
    lattice); the window is below the melting band by default
    (T_hi ≤ t_melt_low − Δ_anneal — an authoring rule, not a validator);
    the malleable band and glass — named properties; overlapping the window with
    the band — a legal per-type experiment.
18. Batch transcription of the entry (owner, 2026-07-23): births
    are energetically empty → the limit of 1/round has lost its energy role;
    batch birth of all suitable pairs on the window entry event,
    argmin — in the stationary regime; closes the gap of the monotonicity theorem to
    ~1 round. The question of unifying the policies (batch everywhere?) — to the stand.

Alternatives rejected in the session (do NOT reopen without new data):
an implicit latch as a booking stabilizer (№9); valence/saturation (№4);
resonant R2 as the main one (№6); a free per-record θ clock (№7,
counter-phases); margin hysteresis with an unbooked quantum (violates
policy independence — booking is mandatory); int64 accumulators
against drift (№15).

## 8. Open implementation questions (outside the concept)

The LJ list filter vs algebraic compensation; the place of the death check in
fused; the magnitudes LIQ_MIN/h/S_MAX (stands); whether a refractory is needed (by the churn on
the plateau); the fate of the bondformation/bondrupture/bondthermal scenes (the thermal-channel
gates die with the channel); the anchor scan as an authoring tool for the window;
the St_eff stand (a quench of a bonded liquid with formation-OFF — a direct measurement of the
self-financed fraction of the descent, the bondheat rig is ready); the popcorn gate of
young walls (the θ₀ wall is weakened, a 12th-degree root — the turning point is
~20% deeper); kinetic booking (phase 2); unification of birth
policies (batch not only at entry — by stand data on the quality of the graph
at condensation of disorder).
