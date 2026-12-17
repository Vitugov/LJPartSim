# Bonds: concept Б′ — blend substitution with a latch

*Status: CONCEPT AGREED with the owner in the 2026-07-24/25 session. There is
NO implementation plan; the current scheme Г (bond_physics_spec.md, P0–P4 + Ф′)
stays in production until a separate decision on rollout. This document is the
anchor of the concept: the scheme, its arithmetic, the constraints on substance
parameters (§5), the register of decisions and of REJECTED moves (§7 — read
before reopening anything). Empirical base: the bondheat stands (Ф′-2), the
pump k-sweep, the formation-ON passport F1/F2/F3.*

**Name of the scheme.** In the old taxonomy of cures for the cycle
`E_buf → liq → Δliq → E_buf` the owner named three: **Б** — implicit latch,
**В** — enthalpy formulation, **Г** — event universe. Г was chosen then,
without comparison. Б′ = variant **Б** with this session's refinements
(u16 thermometer, run-up band, denominator guard, gates on the thermometer).
It is also a rehabilitation of the FIRST variant of the spec (2026-07-16,
blend weights), which Г moved away from.

Related docs: `docs/bond_physics_spec.md` (the first variant — §5.3 weight
table; and Г as is — what Б′ replaces), `docs/bond_substitution_concept.md`
(R1′ — exclusion of the pair from LJ + the θ-line; the arithmetic of §3/§5 is
partly carried over), `docs/fade_ledger_fix_plan.md` (Ф′: the shortfall
column, the lesson "the cycle closes in E_phys"), `docs/bond_links_worklog.md`
(history), `docs/energy_meter_design.md` (column conventions).

---

## 0. What is replaced and why (measured/derived, not assumed)

The owner's criteria (in descending order): **stability** > **simplicity of
the concept** > plausibility of effects.

**0.1. Г (binary bond + event melting) — replaced.** The bond core carries
full weight independently of liq, melting lives in EVENTS (thermal rupture).
Consequences established by passports: the event quanta (ε_B/2 formation
credit, an ε_B-class thermal price) ≫ the gate bands → red §4 gates of Ф′
(melting-front clamps +9.3k on the NORMATIVE catalog), the
formation-stretch-cut conveyor as a kinetics→buffer pump (T̄→110), quiet
re-cementing below the window (F1: 1046 births at T̄ 1.7). The load-bearing
complexity of the thermal channel (two-stage sampling, matching, notes, hash
lottery, P_MAX/MAX_P0, the mirror library of prices, wallet floors) — every
piece plugs a hole of the event scheme; the holes are a property of the
scheme.

**0.2. Thermal rupture as an ORDERING ENGINE — rejected as incompatible with
low c (owner + analysis 2026-07-25).** Reversible formation (form↔rupture with
an Arrhenius bias) really can reorder disorder — this is annealing/kMC, and as
a mechanism it is physically honest. But rupture is ENDOTHERMIC (it gives θ·B
to the potential, draws from the buffer): annealing drives the temperature
DOWN, that is, it quenches itself, and uncontrollably (all 6 bonds ruptured →
a local collapse of the buffer by 6·ε_B). The root: annealing needs a LARGE
heat bath relative to ε_B, so that the temperature is a background while the
system explores configurations; here the bath is a per-molecule buffer of
capacity c, and at low c a single bond event dominates the whole bath.
**Annealing in a tiny bath is thermodynamically impossible** — not
"difficult". An exact ledger (stalls) saves the BOOKKEEPING, but not the
annealing itself. Since a low c is mandatory (the doctrine of velocity
normalization), and self-ordering is a pleasant addition, not a load-bearing
mechanic, the choice is **Variant 1: we postulate that the LJ lattice is
already ordered, the bonds FIX it.**

**0.3. R1′ (exclusion of the bonded pair from LJ + the θ-line) — rejected for
the asymmetry of melting (owner, 2026-07-25).** Crystallization in R1′ is
smooth by construction (birth at r ≈ r_e, θ₀ is fitted), but the reverse morph
"weak bond → full LJ" DOES NOT EXIST: the pair is binary in membership (bonded
= no LJ), therefore (а) matching-death is continuous in POTENTIAL but not in
FORCE (the check at r > r_e, where the Morse tail ≠ the LJ tail → a force jump,
the larger the deeper ε_B); (б) compressed bonds (r < r_e) cannot
matching-die at all and hang in the liquid as "a bond without LJ". Plus the
per-record θ₀ is ineliminable: even in an ordered lattice at working T the
instantaneous r of ring neighbours is scattered by tens of percent, and the
shapes U_u and B differ — a "global constant θ₀" is impossible.

**0.4. The wallet directive `c·t_hi ≳ |fade|` — DISMANTLED (owner: "an
absolutely harmful and meaningless constraint; nothing sane can be built on
it").** It requires the buffer to be able to pay the fade debit IN ADVANCE as
a separate item, but there is no such item: the very same physical act
(birth/strengthening of a bond) that causes solidification also pays for it
with a margin (the guarantee ε_B > ε_M). Double payment, sterilizing
authoring (drives to an absurd c or an absurdly wide window). Replaced by §5
row 1 (κ_exo) + the arithmetic of §3.2.

**0.5. Isolated testing of the fade channel (Ф′-2 stands with formation OFF) —
recognized as invalid as a model test.** Fade is the exothermic HALF of a
two-sided relay; having amputated the second (the ε_B channels), the stand
measures the imbalance of its own amputation. They remain as the passport of a
degenerate regime.

## 1. Scheme Б′

### 1.1 Potentials — a blend by a single weight

```
liq_pair = (liq_i + liq_j)/2

UNBONDED pair:  U_u = liq_pair·λ·U_L(r)  +  (1−liq_pair)·λ·U_W(r; ε_wall)
BONDED pair:    U_b = liq_pair·λ·U_L(r)  +  (1−liq_pair)·B(r)

B(r) = U_WCA(r; ε_B) + U_M(r)·T(r)        — bond core, shapes as in §7.1 of the spec
```

A single "cold channel" with weight (1−liq): for unbonded pairs it holds the
non-sticky wall (ε_wall), for bonded ones — the bond core. An equivalent
statement: **θ ≡ 1 − liq GLOBALLY** — no per-record θ₀/liq_b/lines, the record
carries only "bonded/not" (+ the existing tag/ord).

Load-bearing properties that neither Г nor R1′ has:

1. **A symmetric smooth morph in BOTH directions.** U and its r-derivative are
   continuous in liq. At liq_pair = 1 a bonded pair is IDENTICAL to an
   unbonded one (full LJ, zero cold channel) → birth AND death at liq = 1 are
   free and jumpless. The asymmetry of melting §0.3 does not exist.
2. **There is no cohesion collapse for bonded pairs**: the cohesion of a
   bonded pair = `liq·ε̃_M + (1−liq)·ε_B ≥ ε̃_M` with the guarantee
   ε_B > ε_M — it only GROWS through the transit. The collapse exists only for
   pairs that remained unbonded (the non-stickiness law works as intended).
3. **The σ theorem holds both minima at r_e** → the blend = ONE well of
   interpolated depth `liq·ε̃_M + (1−liq)·ε_B`, not two; the bottom does not
   breathe at any liq.
4. **The dt budget RELAXES**: the curvature of a bonded pair =
   `liq·k_L + (1−liq)·k_B` — a convex combination, hence the worst case =
   `max(k_L, k_B) = k_B`, and NOT the sum. The additive term of Д7
   (`+57·ε_M`) dies (§5 row 3).
5. **Warm is softer**: a bonded pair at liq > 0 is less stiff (k_L < k_B) —
   the opposite of Г (there liq·LJ was added on top and heated the stiffness).
   Physical.

### 1.2 The p16 thermometer and the derived weight liq

The roles DIVERGED (in Г they coincided, which hid the trap):

| quantity | meaning | carrier | who reads it |
|---|---|---|---|
| **p16** | position in the window = THERMOMETER (raw), SATURATES at the top | `BondCatalog`, persistent, u16 | formation gates, latch, cap |
| **liq** | the APPLIED force WEIGHT | derived, computed in place | force kernels, the book (S_i, Δliq) |

```
p16 = clamp( (e_int − c·T_lo)/(c·ΔT), 0, 1 ) · P_FULL        P_FULL = 65535
liq = min( p16 / P_BAND_BASE , 1 )                          P_BAND_BASE = (1−BAND)·P_FULL
```

**Why u16, and not u8 or fp16** (analysis 2026-07-25):

- **u8 is insufficient for TWO independent reasons.** (а) The latch step is
  sub-byte by construction: `Δliq = q/(c·ΔT + L)` — with a transit of 1000
  updates this is 0.26 bytes/update → rounds to zero → deadlock/ratchet. (б)
  The band cap (`25/60 ≈ 0.42` bytes) cannot be expressed in a whole byte.
- **u8 for the APPLIED weight brings back ringing on the quantization floor**
  (owner): one tick `Δliq = 1/255` books `S_i/255`, which in units of p equals
  `S_i/(c·ΔT) = St` bytes — that is, **a step forward in liq rolls the
  thermometer back by St steps**. At St > 1 this is an overshoot → chatter. The
  latch damps the ringing precisely by sub-byte steps; a u8 weight forbids
  them. Consequence: **the resolution of the APPLIED weight cannot be coarser
  than the step that the buffer capacity allows** — "u16 anchor + u8 weight" is
  identical to "u8 everywhere" and is REJECTED.
- **fp16 is worse than u16 here**: its resolution is non-uniform and coarsest
  near 1.0 (2⁻¹¹) — exactly in the run-up band, where it is needed more; the
  uniform u16 gives ×32 there. Plus integer-ness = the project's doctrine
  (e_int fixed-point, encode_accel, "no float atomics into the state"), the
  latch on an integer anchor is D1-clean.

**The plane carries p16** (one canonical quantity); consumers derive their own
in place — the force kernel does one FMA+saturate when staging into shared (per
SITE, not per pair → dust). Cost: `BondWorkspace.liq` u8→u16 = +3 KB/slot,
`BondCatalog` +2 KB/domain, transfer +1 B/molecule, a version bump of the bond
section (sizeof change → old bond saves are rejected by the block-size guard;
precedent P3). The occupancy of the hot kernel HOLDS: `28.3 KB + 3 KB ≈ 32.0 KB
< 102400/3 = 34133 B` → 3 blocks/SM (check with the shmem gate at rollout).

### 1.3 The run-up band (BAND) — "do not start fade until there are bonds"

```
BAND = 0.3                                  the share of the window at the TOP
band:    p16 ∈ [P_BAND_BASE, P_FULL)        here liq ≡ 1
ramp:    p16 < P_BAND_BASE                  here liq ticks 0→1
above the window: p16 = P_FULL (saturation) liq = 1, no formation
```

The task of the band is NOT "bond only here" (this is rejected, §7 item 7),
but not to start fade before the bonds have accumulated. In the band:

- **there is no fade** — liq does not tick, the debit ε̃_M does not drip, the
  buffer is not spent;
- **births are identically free** — `(1−liq_pair)·ε_B = 0`;
- **deaths are identically free** — the same multiplier;
- **bonds are INERT** (weight 0) — the structure is held by full LJ, as is
  proper for an LJ solid; on leaving the band an EXACT RELAY takes place: LJ
  fades out, and exactly in its place the already accumulated bonds switch on.

The band is energetically neutral AS A WHOLE — neither the bake nor events book
in it.

**The transcription cap** guarantees the dwell:

```
in the band:  |Δp16| ≤ CAP = (P_FULL − P_BAND_BASE)/N_MIN      N_MIN = 60
in the ramp:  there is NO cap (the latch works freely — a cap would break the plateau)
```

The cap is symmetric in direction (zero branches; on melting it is harmless —
in the band the physics is already liquid, the delay gives a "melting plateau"
at the top of the window). In the band there is no booking → **the cap is
energetically free** (it is a phase marker, not a stall).

`N_MIN = 60` is justified by the period of the bond oscillation: the dt budget
holds `(ω·dt)² ≤ 0.04` → `ω·dt ≤ 0.2` → **period ≥ 2π/0.2 ≈ 31 updates**, i.e.
a pair that is outside the formation window [σ, √2σ] at the moment of entry
will spend ~15 consecutive updates outside it. 60 = two periods + a margin for
successive births at 1/round.

**N_MIN = 1 ⟹ CAP ≥ the width of the band ⟹ the cap never binds** = the
"no cap" mode identically, without dead code (owner's decision 2026-07-25: we
build the cap in at once, both modes are tested by a single constant).
`BAND = 0` gives a third mode — a ramp over the whole window, no band.

### 1.4 Birth — the gate of the original spec §6.1, NO CHANGES in the machinery

```
σ_AB² ≤ r² ≤ 2·σ_AB²                    geometry — pure σ algebra (П2)
∧  p_i < P_FULL  ∧  p_j < P_FULL        both at T_hi or below: melt ABOVE the
                                        window does not bond (bulk liquid is clean)
∧  max(p_i, p_j) > 0                    at least one above T_lo — no cold welding
∧  count_i < CAP ∧ count_j < CAP        capacity of both sides (peer partner_count)
∧  λ_i = 1 ∧ λ_j = 1                    maturity
∧  both bond_tag ≠ 0  ∧  not bonded     dedup by tag
∧  δ = −(1−liq_pair)·(B(r) − U_W(r; ε_wall))/2  ≥ 0
                                        the signed gate of П2: compressed births (B > 0)
                                        are cut off by the sign; δ ≥ 0 → a CREDIT to each
                                        side into its buffer
→  mutual-argmin by MIN r² (tie-break: the smaller partner tag → position bits),
   ONE bond per site per round
```

**CRITICAL: the gates read p16 (the thermometer), NOT liq (the weight).** In the
band `liq ≡ 1`, therefore the condition `liq < 1` would forbid formation
exactly in the run-up zone. In Г these quantities coincided (there was no
band), which hides the substitution — the trap is entered in §7 item 11.

The price of birth = `(1−liq_pair)·ε_B` as a credit (in the band — exact zero;
deeper — recalescence). The credit is always paid for → **solvency checks and
clamps at birth do not exist** (as in Г).

Formation is allowed OVER THE WHOLE transit (not only in the band): late
bonding is crystal growth and completion of coordination, it cannot be cut off
(§7 item 7).

### 1.5 Death — ONE reaper

```
r > 2·σ_AB      geometric cut — IDENTICALLY FREE
                (U_WCA(ε_B) = 0 at r > r_e; U_M·T = 0 at 2σ by the taper)
```

A separate "the pair has melted" reaper is NOT NEEDED: a bond in a hot melt has
weight `(1−liq_pair) = 0`, i.e. is physically indistinguishable from an
unbonded pair (full LJ, zero bond) — the molecules drift apart by diffusion and
fall under the cut. No thresholds, no hysteresis, no birth/death chatter at
T_hi.

Thermal rupture, matching-death, the mirror library of prices — do not exist.

### 1.6 Booking: the sum over pairs + the latch

One per-molecule home kernel (the existing quartet of bake launches: FrontMark →
FadeAccum → HomeBake → Distribute).

**The sum over pairs** — an extension of today's fade accumulator by ONE term:

```
S_i = ∂U/∂liq_i = Σ_all pairs     ½·λ·U_L(r)
                − Σ_unbonded,r<r_e  ½·λ·U_W(r; ε_wall)      ← already exists
                − Σ_bonded          ½·B(r)                   ← NEW term
```

(the factor ½ = `∂liq_pair/∂liq_i`; the LJ leg is blind to bonds — all pairs;
the WCA leg distinguishes bondedness by reading the molecule's OWN catalog row,
≤12 tags in registers; the bond leg goes over the already resolved packs.)

Signs: a solid lattice z=6 at r_e → `S_i = 3(ε_B − ε̃_M) > 0` (melting is
endothermic ✓); bare liquid → `S_i < 0` (fade exotherm ✓, as today).

**The latch** (an update step, synchronous in direction — the sign of Δliq
decides itself):

```
p_tgt = clamp((e − c·T_lo)/(c·ΔT), 0, 1) · P_FULL

if p_prev ≥ P_BAND_BASE ∨ p_tgt ≥ P_BAND_BASE:            // BAND
    p_new = p_prev + clamp(p_tgt − p_prev, −CAP, +CAP)     // NO booking

else:                                                      // RAMP
    f_liq   = p_tgt / P_BAND_BASE
    St      = S_i / ((1 − BAND)·c·ΔT)                      // SIGNED
    liq_new = clamp( (f_liq + St·liq_prev) / max(1 + St, DENOM_MIN), 0, 1 )
    Δliq    = liq_new − liq_prev
    // affordability: debit > e → STALL (the maximum affordable Δliq)
    e      += −S_i·Δliq
    p_new   = liq_new · P_BAND_BASE

p16 = p_new       (ANCHOR: in the deadband the byte is FROZEN, does not track — lesson P3)
```

**The deadband/anchor is preserved** (lesson P3: an unconditional store turns
the deadband into a leak — a slow monotonic creep crosses the window unbooked).
At `|f_liq − liq_prev| < DEADBAND` the step is skipped and the anchor does NOT
move → the residue is bounded by ±DEADBAND per molecule IN TOTAL. With u16
(DEADBAND ~4 units) the residue is ≈ `S_i·4/65536 ≈ 0.016` units/molecule — 64×
less than with u8.

**The denominator guard `DENOM_MIN ≈ 0.25`.** At `S_i > 0` (bonded material) the
latch is unconditionally stable: the root of the scheme `St/(1+St) < 1`, the
ringing is killed STRUCTURALLY (this is
a solution of the self-consistency equation, not a clip). At `S_i < 0` (an
unbonded molecule in the window: surface, defect, gas) `1+St` may pass through
zero — physically this is positive feedback (a first-order snap), mathematically
a singularity; the guard limits the gain to ×4/update, beyond that clamp +
stall. The energy is exact in any case. This is exactly the singularity for
which the latch was rejected in §7.3 of the spec — it is REAL (at c=10, ΔT=5,
ε_M=40: St = −2.8) and is closed by a single fmax, not by abandoning the scheme.

### 1.7 The doctrine of transition: two zones, window placement is an authoring rule

```
T_hi ≤ t_melt_LJ − Δ_anneal        authoring rule (not a validator)
```

Stage 1 — above the window (liq ≡ 1): pure LJ physics orders at FULL
attraction (fade is silent, the bond system sleeps); nucleation, annealing,
supercooling — honest statistical mechanics. Stage 2 — the window transit: the
run-up band accumulates inert bonds, the ramp executes the LJ→bond relay.

Why an ordered lattice is the ideal input: ring neighbours stand at
r_e = 1.122σ, exactly inside the formation window [1.0σ, 1.414σ], the second
shell (1.94σ) — exactly outside. Melting is mirror-like: the ramp uncouples
(weight → 0, the order is intact — above the window it is still an LJ crystal),
then ordinary LJ melting on the band.

The combined regime (window ∩ the LJ melting band) is a legal per-substance
experiment: a quality↔speed spectrum.

## 2. What dies from Г / Ф′ / R1′

**Dies:** the thermal channel AS A WHOLE (two-stage sampling, matching,
thermal_notes, hash lottery, P_MAX, MAX_P0, BOND_THERMAL_P_CLAMP,
`MoleculeRuptureLookup`); the catalog K/P0 (**schema v5: the `rupture{}` block
is removed**); the corridor validator (§3.1.6) + the bars TAU_EST/T_EST_MARGIN/
CORRIDOR_MIN_LOG; the clap validator (§3.1.5 — there are no drops to the bottom
of the well: a bond is born with zero weight); the mirror library of event
prices (§7.2 — ONE blend difference remains); the additive term Д7 in the dt
budget; the wallet directive §1.4; the floors/clamps/markers of Д10 (replaced
by the stall) — **the column `u_fade_shortfall` becomes an identical zero and
stays as a tripwire**; the θ-line/θ₀/liq_b/per-record bytes of R1′ (never
built); the slew of R1′ (replaced by the latch + the band cap); the Δliq
booking "as it was" (reformulated in §1.6); `liq8` u8 (→ p16 u16).

**Remains:** all the record machinery (storage, consolidation, dictionary,
resolve, packs, transfer, row scatter); the formation idiom (notes/argmin/
capacity/dedup/reciprocity) — **unchanged except for the cascade of gates**;
the quartet of bake launches (extended by one term of S_i); the non-stickiness
law and the wall scheme; the geometric cut; the discipline of the canonical
frame (symmetric verdicts of the cut); the σ theorem; О10 (bond ⇒ energy); the
validators κ_exo / ᾱ / dt budget; the persistent per-molecule byte (u16 wide);
the ledger doors of the meter.

**The meter is simplified**: the pair-potential column = ONE blend formula
`liq_pair·λ·U_L + (1−liq_pair)·(U_W | B)` instead of the Г split (unweighted
u_bond + liq·LJ on top). The rule "book = antiderivative of the applied force"
is observed literally — the weight is the same in the force, in the book and
in the ledger.

## 3. Arithmetic (the paper runs of the session)

### 3.1 Closure

`dU` decomposes without remainder: `∂/∂r` — the integrator; `∂U/∂liq` — the
walk (S_i, latch); births/deaths — exact differences of the books at the point
of the event. Any closed path in E_phys cancels identically (the lesson of Ф′
§0.1 is observed: the cycle closes in E_phys, not in E_total). Residues:
±DEADBAND per molecule (anchor) + 2⁻²⁴ quantization (unbiased → a √N walk, not
a pump) + the velocity-cap clips on violent events.

### 3.2 The sign of descent: the required share of bonds = z/R

Let `R = ε_B/ε̃_M ≥ 1.5` (the only thing the validator holds), coordination z,
a full descent of liq 1→0, ½ per side:

```
BONDED pair:    dU/dliq = U_L − B = ε_B − ε̃_M   →  CREDIT ½(ε_B − ε̃_M)
UNBONDED pair:  dU/dliq = U_L − U_W = −ε̃_M      →  DEBIT  ½·ε̃_M

net = ½·ε̃_M·(n_b·R − z)      →  EXOTHERMIC ⟺  n_b ≥ z / R
```

| R = ε_B/ε̃_M | bonds needed out of 6 | share of coordination |
|---|---|---|
| **1.5 (validator guarantee)** | **4.0** | **67%** |
| 2 | 3.0 | 50% |
| 3 | 2.0 | 33% |
| 6 | 1.0 | 17% |

**This is the load-bearing justification of the run-up band** (owner,
2026-07-25): at the guaranteed boundary TWO THIRDS of the coordination must be
bonded BEFORE fade begins, otherwise the initial section of the descent is
endothermic. The formula agrees with the justification of κ_exo = 1.5 in
`bond_substitution_concept.md` §5 row 1, derived independently — it is the
same arithmetic from two sides.

### 3.3 The transit rate is PHYSICAL, the latch does not brake

With an inflow/outflow q per update:

```
Δliq = q / [ (1−BAND)·c·ΔT·(1+St) ] = q / ((1−BAND)·c·ΔT + S_i)      ← ENTHALPY
```

The factor `1/(1+St)` does not slow down — it MERGES with the sensible
capacity into the full enthalpy. The buffer grows per update only by the share
`q·(1−BAND)c·ΔT/((1−BAND)c·ΔT + L)` ≈ 0 at L ≫ c·ΔT → this is the
**PLATEAU**: the temperature stands, the latent heat flows. A slew cap in the
ramp is NOT NEEDED (it would brake).

The band takes 30% of the sensible capacity from the ramp →
`St_eff = St/(1−BAND) = 1.43·St` (the step validators use `(1−BAND)·c·ΔT`, not
`c·ΔT`).

### 3.4 Affordability of melting — STRUCTURAL

The cost of a latch step on melting:
`S_i·g/(1+St) = g·S_i·c'·ΔT/(c'·ΔT + S_i) < g·c'·ΔT ≤ e`
(where `c' = (1−BAND)·c`, `g = f_liq − liq_prev ≤ 1`, and `e ≥ f_liq·c'·ΔT`).
**The latch cannot write out an unaffordable debit on the melting of bonded
material** → clamps of the Д10 class are structurally impossible; the stall is
an edge (unbonded freezing with a poor buffer), and it does NOT inject.

### 3.5 The liq excursion from birth credits — bounded and self-damping

```
credit per side = ½(1−liq_pair)·ε_B ;  liq response = credit/((1−BAND)c·ΔT + L)

liq_pair = 0.5, c·ΔT = 50, L = 129:   25/164 ≈ 0.15   →  15% of the window back
liq_pair → 0 (worst allowed):         50/164 ≈ 0.30   →  30% of the window back
```

Bounded, exactly counted, self-damping (credit ∝ (1−liq): a rise of liq makes
the next birth cheaper). This is **recalescence** — a standard phenomenon, not
a defect (owner 2026-07-25: "if liq goes in the reverse direction temporarily —
no problem").

### 3.6 Policy independence

The correctness of the ledger does not depend on the birth/death policy (gates,
hysteresis, tolerances, cadences) — every swap books the ACTUAL difference of
the books. The policy is a free knob of shape and of machinery load.

## 4. Named properties and transients

- **The melting/freezing plateau** — a direct consequence of the latch (§3.3):
  the inflow is balanced by the booking of latent heat, the temperature stands.
- **Recalescence** — the birth credits (§3.5) and the ramp credits of bonded
  pairs; observed live on F3 (T̄ 11.99 at t_hi 12).
- **Stuck stickiness** — an unbonded descent is ENDOTHERMIC (§3.2, debit
  ½ε̃_M per pair): with a poor buffer the latch goes into a STALL, the material
  gets stuck in the middle of the window half-sticky, metastable,
  energy-charged. Resolved by supplying heat or by forming bonds. The energy is
  exact, there is no injection.
- **Quench → dust/glass** — by rate and by `N_MIN`: with the cap (N_MIN = 60)
  the run-up band guarantees the accumulation of bonds at any rate → fast
  quenching gives GLASS (the bonds transcribe the disorder); with `N_MIN = 1`
  fast quenching skips through the band → n_b ≈ 0 → endothermic descent →
  stall/DUST. Both modes are available through a single constant.
- **The malleable band** (between T_hi and the LJ melting point): an LJ crystal
  without bonds — ordered, soft (ε_M scale), sticky (liq = 1). Gameplay: heat
  to the band, deform, cool.
- **Supercooling → glass**: LJ skipped through the band without nucleation —
  disorder arrives in the window, the bonds honestly fix the glass.
- **Warm is softer in tension and in compression** (§1.1 item 5).
- **Duty of the bond system**: above the window it sleeps (liq = 1 constant, no
  formation); in the band — formation only (no bookings); in the ramp — the
  full bake; below the window it sleeps (liq = 0, all bonded, no bookings, only
  the force pass works).
- **A defect on a steep front is the NORM** (owner): a pair whose endpoints
  passed the window out of sync does not bond; a bad lattice under abrupt
  cooling is the correct answer of the engine. Slow cooling is a task of the
  player and the scene.

## 5. CONSTRAINTS ON SUBSTANCE PARAMETERS (all in one place)

Notation: ε̄_M — the mean LJ ε over sites; ε̃_M — the shifted depth;
`R = ε_B/ε̃_M`; ΔT = T_hi − T_lo; z — coordination.

| # | Constraint | Type | Justification | Violation → |
|---|---|---|---|---|
| 1 | **ε_B_AB ≥ 1.5·ε_AB** (κ_exo = 1.5) | hard validator | §3.2: exothermicity of the equilibrium descent requires `n_b ≥ z/R`; at R = 1.5 this is 67% of coordination — the run-up band provides the accumulation | weakly endothermic crystallization even for a perfect crystal |
| 2 | ~~c·t_hi ≳ \|fade\|~~ **DISMANTLED** (§0.4) | — | stability is carried by: the latch (ringing killed structurally), the stalls (no clamps), the run-up band (the sign of the start), the denominator guard | — |
| 3 | dt budget: `(57+2ᾱ²)·ε_B·dt²/(μσ_AB²) ≤ 0.04` | hard validator | the blend = a convex combination of curvatures → the worst case is MAX, not the sum (§1.1 item 4); **the additive term 57·ε_M is removed** | oscillator instability |
| 4 | ᾱ_AB ≥ 5 | hard validator | the well dies before the taper — unchanged | undelivered ε_B |
| 5 | T_lo < T_hi; T_lo above the game ambient; `T_hi ≤ t_melt_LJ − Δ_anneal` | authoring | the non-stickiness law at working T; the two-stage doctrine §1.7 | sticky "cold"; fixation of disorder |
| 6 | c ∈ [0.01, 100] (fp16) — WITHOUT additional conditions from the bond system | unchanged | latch+stalls work at any c; low c = a sharp melting point + a pronounced plateau (latent/sensible = R·z/(2c·ΔT) is large) — a physically DESIRED regime. For the first implementation the owner fixes **c > 10** (buffer booking); kinetic booking of latent heat (by momentum, the math of X2) — a recorded option of PHASE 2 for low c | — |
| 7 | ε_B ≲ thousands (soft, substrate) | operational note | the substrate pump of standing lattices ~k^1.25 (k-sweep); THE MECHANISM IS NOT IDENTIFIED (positions refuted by a 32-bit experiment, accelerations by a float32 experiment). Candidates: a half-step exchange pump on bonded oscillators (discriminator — the β ladder), non-conservativeness of fast-math. The hunt is a separate non-urgent task | self-heating of an isolated strong solid |
| 8 | bondable ⇒ energy.enabled | init-reject | О10 unchanged | a degenerate bond world |

**Engine constants of the scheme** (NOT catalog ones): `BAND = 0.3` (the share
of the window for run-up; the knob "how much we forgive of the cooling rate"),
`N_MIN = 60` (the band cap; 1 = cap off), `DENOM_MIN ≈ 0.25` (the latch's
denominator guard), `DEADBAND ~4` u16 units (anchor), the existing
`BOND_PER_SITE_LIMIT` / `WALL_*` / the ladder of σ multipliers.

**A recorded option**: a soft floor `liq_pair > 0.1` on birth — cuts off births
at the very bottom of the window (credit ≈ the full ε_B, an excursion up to
30%). NOT introduced now; the first thing to try if a stand shows recalescent
spikes at the bottom.

## 6. Gates of the first implementation

Everything above is PAPER. Three mandatory gates before the scheme is declared
working:

1. **Closed NVE on a reheat cycle**: `Δ(E_total) − Δ(sources)` stands through
   the whole transition 0→1→0 (the precision of S_i; the column
   `u_fade_shortfall` must be an IDENTICAL zero — stalls do not inject).
2. **The front does NOT buzz** at St = 3 / 10 / 50: the walk list is empty at
   steady state, forces do not chatter — that is, the ringing is really dead,
   not damped.
3. **Quench leg**: the anchor lag is bounded, the energy is exact; `N_MIN` 60 vs
   1 gives glass vs dust (both modes are reproducible).

Plus: goldens ×3 bit-exact in plain worlds (bond worlds change the physics —
regeneration of the bond-scene goldens with an explanation in the commit),
determinism ×2 on a bond scene, the shmem gate (occupancy 3 blocks/SM), FULL
smoke.

## 7. Register of the session's decisions (2026-07-24/25, owner) and REJECTED moves

1. The goal of the revision: stability > simplicity > plausibility; Г is
   overcomplicated, its holes are a property of the event scheme.
2. **The wallet directive is DISMANTLED** (§0.4): instead — "the growth of
   bond forces overlaps the fall of LJ" (§3.2, κ_exo).
3. **Testing fade without bond forces is meaningless** (§0.5): the Ф′-2 stands
   with formation OFF are not a model test, but the passport of a degenerate
   regime.
4. **Thermal rupture as an ordering engine is REJECTED** (§0.2): incompatible
   with low c (one cannot anneal in a tiny bath). Consequence: **Variant 1** —
   we postulate LJ pre-order, the bonds fix it.
5. Self-ordering/annealing of defects is a pleasant addition, NOT a
   load-bearing mechanic (owner).
6. **R1′ (exclusion from LJ + the θ-line) is REJECTED** for the asymmetry of
   melting (§0.3). Return to the blend = the first variant of the spec.
7. **The band as an EXCLUSIVE formation zone is REJECTED** (owner, item 5 of
   the analysis): narrowing the formation window does NOT raise the probability
   of bonding at the top — it only forbids late bonding, and late bonding is
   crystal growth and completion of coordination. The band is reinterpreted as
   a RUN-UP ZONE (§1.3): its task is not to start fade while there are no
   bonds.
8. **The latch (variant Б) is ACCEPTED**; its historical singularity at
   St = −1 is real and is closed by the guard `DENOM_MIN` (§1.6), not by
   abandoning the scheme. The slew in the ramp is REJECTED (it would brake the
   physical plateau); the cap only in the band.
9. **The enthalpy formulation (variant В) is DEFERRED**: it has no cycle at all,
   but the catalog `L_cat` does not match the actual coordination → a
   front leak; the latch is more precise and almost free, since the
   per-molecule pass over pairs (fade accumulator + buffer mutation) is
   ALREADY in the scheme (owner).
10. **u16 fixed-point for the thermometer** (§1.2): u8 fails on the latch step
    and on the cap; **"u16 anchor + u8 applied weight" is REJECTED** (owner) —
    equivalent to u8 everywhere and brings back ringing on the quantization
    floor; fp16 is worse than u16 (coarsest near 1.0).
11. **The gates read the THERMOMETER p16, not the weight liq** (§1.4). In Г
    these quantities coincided; with the run-up band `liq ≡ 1` at the top, and
    a gate on liq would have killed the run-up. The trap is entered in the
    register.
12. **The N_MIN cap is built in at once, N_MIN = 1 = off** (owner): one
    parameter covers both modes without dead code; `BAND = 0` is the third
    mode.
13. The cap is symmetric in direction; `N_MIN = 60` = two periods of the bond
    oscillation (§1.3).
14. Death — ONE reaper (the 2σ cut); "the pair has melted" is not needed
    (weight 0 makes a bond indistinguishable from an unbonded pair).
15. A defect on a steep front is the norm, not a defect of the scheme (owner).
16. First implementation: buffer booking, c > 10; kinetic booking of latent
    heat — phase 2 (a needed regime, but a detail that fits well afterwards).

**Rejected moves (do NOT reopen without new data):** the wallet directive
(item 2); thermal-rupture-as-annealing at low c (item 4); exclusion of the pair
from LJ + the θ-line (item 6); a global constant θ₀ (scatter of r in the
lattice at working T + different potential shapes); the band as an exclusive
zone (item 7); a narrow band by the MEAN p (cuts crystal growth B–R) and the
rule "at least one in the band" (replaced by the Г gate on p); u8 for the
applied weight (item 10); fp16 for the thermometer (item 10); the slew in the
ramp (item 8); valence/saturation (the ReaxFF move,
`bond_substitution_concept.md` §7 item 4); resonant R2 as the main one (same,
item 6); int64 accumulators against the drift of standing lattices (the wrong
channel).

## 8. Open implementation questions (outside the concept)

The LJ list filter is not needed (the blend does not exclude the pair — both
legs live in one pass with different weights); the place of the cut check in
fused; the values of `BAND`/`N_MIN`/`DENOM_MIN`/`DEADBAND` (stands); a
per-domain flag "is there a molecule in the window" for gating the formation
pass; the fate of the bondthermal/bondrupture scenes (the thermal-channel gates
die together with the channel) and bondformation/bondheat (reformulate for Б′);
an anchor scan of the melting band of bare LJ as an authoring tool for choosing
the window; kinetic booking (phase 2); whether a refractory is needed (by churn
on the plateau); ncu A/B of the force kernel (blend = the same three legs, but
the weights differ) and the shmem gate of the u16 plane.
