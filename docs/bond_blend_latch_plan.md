# Implementation plan: scheme Б′ (blend substitution with a latch)

*Status: AGREED with the owner 2026-07-25. This is a COMPLETE guide to action —
reading other documents is not required: the scheme, formulas, constants, verdicts on
all decisions of Variant Г, the commit ladder with gates, the list of physical
deletions and the engine invariants are gathered here. The work is joint: the steps are defined by the
owner, questions are asked in text BEFORE work begins.*

*Concept anchor (for the history of the derivation, reading not required):
`docs/bond_blend_latch_concept.md`.*

---

## 1. Context: three epochs

1. **THE ORIGINAL VARIANT** (spec, 2026-07-16). Almost the whole bond system was
   designed, EXCEPT the force computation: the bond is weighted `(1−liq)`, the LJ is weighted `liq`
   ("the three-weights rule"). Stages A/B/C were implemented — lists, rupture, formation —
   **forceless**.
2. **VARIANT Г** (P0–P4, 2026-07-21/22). The scheme was redone: the bond became
   BINARY (full weight, `liq` is not read), `liq·LJ` was laid ON TOP, melting
   moved into EVENTS (a thermal channel by Arrhenius). With it came
   **forces** (P3), event bookings, the bond-world meter. The Ф′ package (2026-07-22)
   measured the fade channel, found the Д10 injections, the `bondheat` stands hit a stop.
3. **REASSESSMENT** (2026-07-24/25). Thermal rupture as an ordering engine
   is incompatible with a low `c` (one cannot anneal in a tiny bath: a single bond event
   ε_B dominates the whole bath of capacity `c` → not annealing, but self-quenching).
   The wallet directive `c·t_hi ≳ |fade|` was recognized as harmful. A binary bond without
   a thermal channel cannot melt. **THE OUTCOME: we return to the blend (the original
   variant) — but with the forces that Г built, and with the amendments of this session.**

**What we do:** we turn Г back into a blend, keeping everything that Г built and that is
scheme-neutral (the force kernel, the meter, the library of book forms, bookings as
exact differences, all the machinery of records/dictionary/lists). **The WEIGHTS and the
melting mechanism change, not the machinery.**

The postulate of the scheme (Variant 1): **the LJ lattice orders ITSELF, above the window;
the bonds FIX it.** Self-ordering/annealing of defects is not supported
(a pleasant addition, not a load-bearing mechanic).

---

## 2. The scheme Б′ in full

### 2.1 Potentials and weights

```
liq_pair = (liq_i + liq_j)/2                        λ — maturity (intro-λ)

UNBONDED pair:  U_u = liq_pair·λ·U_L(r)  +  (1−liq_pair)·λ·U_W(r; ε_wall)
BONDED pair:    U_b = liq_pair·λ·U_L(r)  +  (1−liq_pair)·B(r)
```

One "cold channel" with weight `(1−liq_pair)`: for unbonded pairs — a non-sticky wall
(ε_wall), for bonded — the bond kernel. Equivalently: **θ ≡ 1 − liq globally**,
there is NO per-record force state (the record carries only tag/ord = "bonded with whom").

The forms (all already in `Sim/physics/bond/bond_book_math.cuh`, do not change):

```
r_e      = 1.122462048 · σ_AB                       σ_AB = sigma_half_i + sigma_half_j
U_W(r;ε) = 4ε(s¹²−s⁶) + ε,  s = σ_AB/r,  at r < r_e;  0 at r ≥ r_e
U_M(r)   = ε_B·[(1 − e^(−α_abs(r−r_e)))² − 1]
T(r)     = 1 at r ≤ 1.6σ_AB;  smoothstep 1 − t²(3−2t), t = (r−1.6σ)/(0.4σ);  0 at r ≥ 2σ
B(r)     = U_W(r; ε_B) + U_M(r)·T(r)
ε_B_AB   = sqrt_eps_B_i · sqrt_eps_B_j      ε_wall_AB = sqrt_w_i · sqrt_w_j
α_abs    = alpha_abs_half_i + alpha_abs_half_j       (all combiners are commutative)
```

Load-bearing properties (verified on paper):

1. **A symmetric smooth morph.** `U` and its r-derivative are continuous in liq. At
   `liq_pair = 1` a bonded pair is IDENTICAL to an unbonded one → birth AND death at
   liq = 1 are free and jumpless. (The asymmetry of melting R1′ does not exist.)
2. **There is no cohesion dip for bonded pairs**: cohesion = `liq·ε̃_M + (1−liq)·ε_B ≥ ε̃_M`
   with the guarantee ε_B > ε_M — it only GROWS through the transit.
3. **The σ-theorem**: both minima at `r_e` → the blend = ONE well of interpolated
   depth, the bottom does not breathe at any liq.
4. **The dt budget RELAXES**: the curvature = `liq·k_L + (1−liq)·k_B` — a convex
   combination → the worst case is `max(k_L, k_B) = k_B`, NOT the sum.
5. **Warm is softer** (k_L < k_B) — the reverse of Г.

### 2.2 The p16 thermometer and the derived weight liq

The roles DIVERGED (in Г they coincided — the main trap when porting):

| quantity | meaning | carrier | who reads |
|---|---|---|---|
| **p16** | position in the window = THERMOMETER, SATURATES at the top | `BondCatalog`, persistent, u16 | **formation gates**, latch, cap |
| **liq** | the APPLIED force WEIGHT | derived, in place | force kernels, the book (S_i, Δliq) |

```
P_FULL       = 65535
BAND         = 0.3                                  the share of the window at the TOP for the run-up
P_BAND_BASE  = (1 − BAND)·P_FULL = 45875

p16 = clamp( (e_int − c·T_lo)/(c·ΔT), 0, 1 ) · P_FULL        ΔT = T_hi − T_lo
liq = min( p16 / P_BAND_BASE , 1 )
```

**Why u16, and not u8 or fp16** (mandatory to understand — the scheme stands
on it):

- u8 fails TWICE: (а) the latch step is sub-byte by construction
  (`Δliq = q/(c·ΔT + L)` — with a transit of 1000 updates it is 0.26 byte/update →
  rounding to zero → deadlock); (б) the band cap (`0.42` of a byte) cannot be
  expressed in a whole byte.
- **u8 for the APPLIED weight brings back ringing on the quantization floor**: one tick
  `Δliq = 1/255` books `S_i/255`, which in units of p equals `St` bytes — a step
  forward in liq rolls the thermometer back by St steps → at St > 1 an overshoot →
  chatter. The latch damps the ringing precisely by sub-byte steps. **Conclusion: the resolution
  of the applied weight cannot be coarser than the step that the buffer capacity resolves.**
  The scheme "u16 anchor + u8 weight" is identical to "u8 everywhere" and is FORBIDDEN.
- fp16 is worse than u16: the resolution is non-uniform and coarsest near 1.0 (2⁻¹¹) — exactly in
  the run-up band; a uniform u16 gives ×32 there. Plus integer-ness = the project's doctrine.

**The plane carries p16** (one canonical quantity); consumers derive their own:
the force kernel — one FMA+saturate at staging into shared (per SITE, not per pair).

### 2.3 The run-up band and the transcription cap

```
band:        p16 ∈ [P_BAND_BASE, P_FULL)   →  liq ≡ 1
ramp:        p16 < P_BAND_BASE             →  liq ticks 0→1
above window: p16 = P_FULL (saturation)    →  liq = 1, no formation
```

The task of the band is — **not "to bond only here", but not to start the fade while there are
no bonds.** In the band: there is no fade (liq does not tick, the debit does not drip), births and deaths
are **identically free** (`(1−liq_pair) = 0`), bonds are INERT (the structure is held by the
full LJ). On leaving the band — an exact relay: the LJ goes out, and in its place the
accumulated bonds switch on. **The band is energetically neutral as a whole.**

```
cap (ONLY in the band):  |Δp16| ≤ CAP = (P_FULL − P_BAND_BASE)/N_MIN
N_MIN = 60   →  CAP = 19660/60 ≈ 328
in the ramp there is NO cap (the cap would break the physical plateau of the latch)
```

The cap is symmetric in direction (zero branches; on melting it gives a "melting plateau"
at the top of the window). There is no booking in the band → **the cap is energetically free.**

`N_MIN = 60` is justified by the period of bond oscillation: the dt budget holds `(ω·dt)² ≤ 0.04`
→ `ω·dt ≤ 0.2` → **period ≥ 2π/0.2 ≈ 31 updates**. A pair that finds itself outside the formation window
at the moment of entry will spend ~15 updates in a row outside it. 60 = two periods
+ a margin for successive births of 1/round.

**Test modes by one constant:** `N_MIN = 1` → CAP ≥ the band width → the cap
never binds = the "no cap" mode (a fast quench skips through the band →
dust). `N_MIN = 60` → a guaranteed run-up (a fast quench gives glass).
`BAND = 0` → no band, the ramp over the whole window.

### 2.4 Bond birth

The gate (the machinery does NOT change — only the cascade of conditions):

```
σ_AB² ≤ r² ≤ 2·σ_AB²                    window [1.0σ, √2σ] — pure σ-algebra
∧  p_i < P_FULL  ∧  p_j < P_FULL        both at T_hi or below: the melt ABOVE the
                                        window does not bond (the bulk liquid is clean)
∧  max(p_i, p_j) > 0                    at least one above T_lo — no cold welding
∧  count_i < 12  ∧  count_j < 12        capacity of both sides (peer partner_count)
∧  λ_i = 1  ∧  λ_j = 1                  both mature
∧  both bond_tag ≠ 0  ∧  not bonded     dedup by tag in one's own row
∧  δ = −(1−liq_pair)·(B(r) − U_W(r; ε_wall))/2  ≥ 0
                                        a sign gate: compressed births (B > 0)
                                        are cut off by SIGN; δ ≥ 0 → a CREDIT to each
                                        side in its e_int
→  mutual-argmin by MIN r² (tie-break: the smaller partner tag → position bits),
   ONE bond per SITE per round
```

**CRITICAL: the gates read p16, NOT liq.** In the band `liq ≡ 1`, so the condition
`liq < 1` (as it was in Г) would have forbidden formation precisely in the run-up zone.

Formation is allowed **over the whole transit**, not only in the band: late bonding is
crystal growth (a pair "in the band × below the band") and the completion of coordination.
It must not be narrowed: narrowing does NOT raise the probability of bonding at the top, it only
forbids the late kind. The price of a late birth = `(1−liq_pair)·ε_B` as a credit (this is
recalescence), the credit is always paid for → **solvency checks at
birth do not exist**, the argmin throttle of 1/round limits the pace.

### 2.5 Bond death — ONE reaper

```
r² > 4·σ_AB²      geometric cut at 2σ — IDENTICALLY FREE
                  (U_W(ε_B) = 0 at r > r_e;  U_M·T = 0 at 2σ by the taper)
                  UNCONDITIONALLY ON (no flag), r² in the CANONICAL FRAME
```

A separate reaper "the pair has melted" is NOT NEEDED: a bond in a hot melt has
weight 0, i.e. is physically indistinguishable from an unbonded pair — the molecules drift apart
by diffusion and fall under the cut. No thresholds, no hysteresis, no chatter.

**There is NO mechanical criterion** (the owner's decision 2026-07-25): the material is ideally
brittle-elastic — a stretched bond holds up to 2σ and snaps. No creep, no fatigue,
no concentrators; cold bonds are immortal. (The R1′ correspondence rule under the
blend degrades into "never": beyond r_e `U_W = 0`, `B < 0` always.)

### 2.6 Booking: S_i, the latch, the stall

One per-molecule home kernel (the existing four launches of the bake).

**The sum over pairs** — an extension of today's fade accumulator by ONE term:

```
S_i = ∂U/∂liq_i = Σ_all pairs      ½·λ·U_L(r)          ← over base_pairlist (blind to bonds)
                − Σ_unbonded,r<r_e ½·λ·U_W(r; ε_wall)  ← over wall_list, READY
                − Σ_bonded         ½·B(r)               ← a NEW term, over the packs
```

(the factor ½ = `∂liq_pair/∂liq_i`; bondedness is distinguished by reading one's OWN
catalog row — ≤12 tags in registers, the idiom already exists in FadeAccum.)

Signs: a solid lattice z=6 at r_e → `S_i = 3(ε_B − ε̃_M) > 0` (melting is
endothermic ✓); a bare liquid → `S_i < 0` (the fade exotherm ✓).

**The latch** (synchronous in direction — the sign of Δliq decides itself):

```
p_tgt = clamp((e − c·T_lo)/(c·ΔT), 0, 1) · P_FULL

IF p_prev ≥ P_BAND_BASE ∨ p_tgt ≥ P_BAND_BASE:              // BAND
    p_new = p_prev + clamp(p_tgt − p_prev, −CAP, +CAP)       // NO BOOKING

ELSE:                                                        // RAMP
    f_liq   = p_tgt / P_BAND_BASE
    St      = S_i / ((1 − BAND)·c·ΔT)                        // SIGNED
    liq_new = clamp( (f_liq + St·liq_prev) / max(1 + St, DENOM_MIN), 0, 1 )
    Δliq    = liq_new − liq_prev
    IF the debit −S_i·Δliq > e:  STALL — take the maximal payable Δliq
    e      += −S_i·Δliq
    p_new   = liq_new · P_BAND_BASE

p16 = p_new         ANCHOR: in the deadband the byte is FROZEN, does NOT track
```

**The anchor/deadband is mandatory** (the lesson of P3, which cost a measured +27k units of leak):
an unconditional store turns the deadband into a leak — a slow monotonic creep
crosses the window unbooked. At `|f_liq − liq_prev| < DEADBAND` the step
is skipped and **the anchor does not move** → the residual is bounded by ±DEADBAND per molecule
IN TOTAL (≈0.016 units at DEADBAND = 4 u16 — 64× less than on u8).

**The guard `DENOM_MIN = 0.25`.** At `S_i > 0` the latch is unconditionally stable: the root of the scheme
`St/(1+St) < 1`, ringing is killed STRUCTURALLY (this is the solution of the self-consistency equation, not
a clip). At `S_i < 0` (an unbonded molecule in the window: a surface, a defect, a gas)
`1+St` can pass through zero — physically positive feedback (a first-order
snap), mathematically a singularity. The guard limits the gain to
×4/update, beyond that clamp + stall. Numerically realistic: `c=10, ΔT=5, ε_M=40` → St = −2.8.

**The stall instead of the clamp** — the class of Д10 injections is closed STRUCTURALLY: a step
is not executed if it is not paid for; energy is not created from nothing. The difference from Г:
the clamp ZEROED the buffer and injected the shortfall, the stall DEFERS the step.

### 2.7 Order in Stage (do not change)

The existing placement of records in `STAGE_GROUPS`
(`Sim/physics/world_simulation_manager.cu:666`), all with the gate `gate_bond`:

```
Verlet build → [meter] → bond.wall_list (:628) → K0/K1 → X1/X2 exchange
             → bond.liq_bake (:631)  ← BAKE: the latch reads e_int AFTER the exchange
             → bond.prepare (:634)   ← resolve: dictionary → notes → fused → wca
             → K2
```

**The place of the bake became LOAD-BEARING** (in Г it was "convenient"): the latch must see `e_int`
after the exchange, and `S_i` requires a fresh `wall_list` and packs.

**The convention of times** (verified, no circularity): the bake books by the **PRE-resolve**
bond composition; the change of composition within the same update is booked by EVENTS (birth/cut).
The sum is exact by construction.

---

## 3. Arithmetic and anchor numbers

### 3.1 The sign of the descent: the required fraction of bonds = z/R

`R = ε_B/ε̃_M ≥ 1.5` (the only thing the validator guarantees), z — the coordination,
a full descent of liq 1→0, ½ per side:

```
BONDED pair:    dU/dliq = U_L − B = ε_B − ε̃_M   →  CREDIT ½(ε_B − ε̃_M)
UNBONDED pair:  dU/dliq = U_L − U_W = −ε̃_M      →  DEBIT  ½·ε̃_M

net = ½·ε̃_M·(n_b·R − z)      →  EXOTHERMIC ⟺  n_b ≥ z / R
```

| R = ε_B/ε̃_M | bonds needed out of 6 | coordination fraction |
|---|---|---|
| **1.5 (guarantee)** | **4.0** | **67%** |
| 2 | 3.0 | 50% |
| 3 | 2.0 | 33% |
| 6 | 1.0 | 17% |

**This is the load-bearing justification of the run-up band**: at the guaranteed boundary one needs to
bond 2/3 of the coordination BEFORE the fade begins, otherwise the initial stretch of the descent is
endothermic. A mistake NOT to repeat: taking a favorable ratio
(e.g. 100/14 ≈ 7 → "one bond is enough") and passing off the consequence as general.

### 3.2 The pace of the transit is physical, the latch does not brake

```
Δliq = q / ((1−BAND)·c·ΔT + S_i)          ← the full ENTHALPY
```

The factor `1/(1+St)` does not slow down — it merges with the sensible capacity. The buffer
per update grows only by `q·(1−BAND)c·ΔT/((1−BAND)c·ΔT + L)` ≈ 0 at L ≫ c·ΔT —
this is the **PLATEAU**: the temperature stands, the latent heat flows. The band takes 30% of the
sensible capacity from the ramp → `St_eff = St/(1−BAND) = 1.43·St`.

### 3.3 Payability of melting — structural

`S_i·g/(1+St) = g·S_i·c'ΔT/(c'ΔT + S_i) < g·c'ΔT ≤ e`, where `c' = (1−BAND)·c`,
`g = f_liq − liq_prev ≤ 1`. **The latch cannot write out an unpayable debit on the
melting of a bonded material.** The stall is an edge case (unbonded freezing with a
poor buffer).

### 3.4 The excursion of liq from birth credits

```
credit per side = ½(1−liq_pair)·ε_B ;  response = credit/((1−BAND)c·ΔT + L)
liq_pair = 0.5, c·ΔT = 50, L = 129:   25/164 ≈ 0.15  →  15% of the window back
liq_pair → 0 (the worst allowed):     50/164 ≈ 0.30  →  30% of the window back
```

Bounded, exactly counted, self-damping (credit ∝ (1−liq)). This is
recalescence, a standard phenomenon. **A recorded option** (do not introduce now): a soft
floor `liq_pair > 0.1` cuts off the largest credits — the first thing to try if
a stand shows spikes at the bottom of the window.

### 3.5 Shared memory / occupancy

According to the worklog entry P3 the bond force kernel ≈ 28.3 KB shared, 3 blocks/SM. The threshold of three
blocks: `102400/3 = 34133 B`. The u8→u16 plane adds 3072 B →
≈ 32.0 KB < 34133 ✓ three blocks hold, a margin of ~2 KB. **Be sure to re-measure
with the shmem gate at step 3** (do not take the numbers from docs on faith).

---

## 4. Verdicts of the audit of Variant Г (the full list)

The boundary rule (the owner's decision 2026-07-25): **the ESTIMATE of `|fade|` ex ante**
(a sum over the presumed coordination: `3–4.5·ε̄_M`,
`BOND_COORDINATION_GEOM(9)·ε_AB·k_attr`) — **into the trash in any role**: a validator,
a soft directive, a "character classifier", passport diagnostics.
**The ACTUAL solvency of a step** (the measured `S_i` against the real
`e_i`, falls short → stall) — stays. The criterion of distinction: `St` inside the latch
is computed from the MEASURED `S_i` → load-bearing; `|St|` as a catalog characteristic from the
estimated `|fade|` → trash.

| # | decision of Г | verdict under Б′ |
|---|---|---|
| Д1 | the bond kernel at full weight, liq/λ are not read | **DIES** (the blend brings back (1−liq)). The maturity invariant LIVES: λ=1 by the birth gate and does not decrease → the bond leg is λ-free |
| Д2 | there is NO filter by bonds in the LJ pass | **LIVES LITERALLY** — the only delta of Г inherited without edits: the LJ leg over ALL pairs with weight liq_pair. Only the cold channel is distinguished, the machinery of distinction exists (wca_list = wall − bonded, packs = bonded) |
| Д3 | the thermal rupture channel | **DIES ENTIRELY** |
| Д4 | one mirror library of prices | PARTLY: the formation δ survives with weight (1−liq_pair); the thermal price dies; "the 2σ cut is identically free" RE-CHECKED — it holds |
| Д5 | persistent liq₈ + explicit bake; "the implicit latch CANCELLED" | persistence LIVES (→ p16); the removal В13 lives (the byte travels as e_int); **the cancellation of the latch is REVERSED** (latch + DENOM_MIN); "NVE drift = the sum of markers" was lifted already by Ф′1 |
| Д6 | u_bond is unweighted in the meter | **DIES** — the meter books the blend by one formula |
| Д7 | K/P0 per-type; the clap/corridor validators; dt budget = SUM | K/P0 die (scheme v5); both validators die (a double reason: the thermal channel + the boundary rule); **dt budget SUM → MAXIMUM**; the О10 reject inside Д7 LIVES |
| Д8 | the buffer floor dissolves into the thermal channel's solvency gate | **REFORMULATED**: the carrier died, the principle lives → the latch's stall |
| Д9 | Stefan → "the spectrum of the material's character" | **DIES ENTIRELY** (an estimate form; St becomes a measurable quantity inside the latch) |
| О1, О2, О4 | K/P0 per-type; T_pair average; P_MAX clamp | **DIE** with the thermal channel |
| О3 | the St_attr validator is not built; \|fade\| as diagnostics | "not built" LIVES; "\|fade\| as diagnostics" — **INTO THE TRASH** |
| О5 | the θ-acceptance of formation = a shelf | LIVES (the shelf); weakens even further — there is no fall to the bottom of the well at all |
| О7 | E_load struck out, absorbed by the thermal channel | **DECIDED (owner): there is NO mechanical criterion and there will not be.** The material is brittle-elastic, the only reaper is 2σ |
| О8 | ≤1 thermal rupture/molecule (competing debits) | dies with the channel, and **its PROBLEM dissolves structurally**: one debit per molecule (the latch, no competition), formation only credits, deaths are free |
| О9 | bonds × mech — the reject `SimAPI_Add{Tunnel,Axis,Pin}` | **LIVES as is** |
| О10 | bond.enabled ⇒ energy.enabled (init-reject) | **LIVES, became MORE load-bearing** (the latch mutates e_int) |
| В1 | the order dictionary → notes → fused | LIVES; the convention of times is verified (§2.7) |
| В2 | the canonical frame for rupture verdicts | **LIVES** (the 2σ cut must be symmetric: `pos + 75.0f` is rounded before the quantization of `lj_pos_t`, therefore r² is computed from the HOME bits of both ends with a fixed operand order) |
| В3 | the u32 note `{slot u16 \| row u16}`, sentinel 0xFFFFFFFF; one bond/site/round | the decision LIVES, **THE RATIONALE IS DIFFERENT**: it was an energy safety fuse against ε_B/2 credits → it became a throttle of sub-band recalescence + the band gives time. Rewrite explicitly, otherwise it will be removed at the first optimization |
| В4 | BOND_TAU_HI/LO 0.36/0.32 | already dead (catalog v3 made the windows absolute) |
| В5 | global c; the bake is gated only by the bond; span≤0 → liq=0 | "global c" is ALREADY superseded by v3 (per-molecule `mt.heatCapacity`); the energy-OFF branch is dead by О10; the span guard LIVES as a tripwire |
| В6 | ε_M = the average over the molecule's sites | **REMOVED** (the owner's decision): the consumers were estimate-based and go away; κ_exo compares `ε_B_AB ≥ 1.5·ε_AB` pairwise |
| В7 | bonds × reactions — a loud init-reject | **LIVES** (the cause is mechanical: the E3 compaction of reactions rebuilds molecules AFTER bond consolidation) |
| В8 | the rupture flag is init-time; BOND_DELTA_OVERFLOW is loud only with rupture | **THE FLAG IS REMOVED** (the owner's decision): the cut is the only reaper and must always be on; `BOND_DELTA_OVERFLOW` becomes UNCONDITIONALLY loud |
| В10 | dumps: canonical half-Stage; LBNP v2 | LIVES, extends to p16 |
| В11 | the WallList overflow is tested as `n_kept > LIMIT`, NOT `writer.blocks()` | **LIVES** (the trap of exact filling: 18 = 3 full packs ⇒ finish emits a 4th empty terminator) |
| В13, В15 | the rules of birth of liq_prev; the buffer floor | stay removed / → Д8 |
| В14 | C4 the exact re-check of capacity = a dead branch | **LIVES dead**: the counters between notes and confirm only decrease (prune), in-degree ≤ 1/row (reciprocity) |
| — | the lazy-birth rule "e==0 ⇔ birth" + the marker `BOND_BIRTH_HOT` at three birth sites | **LIVES UNCHANGED** (the owner's decision): spawned bondable matter is born at `e=0` → `p16=0` → `liq=0` → non-sticky solid DUST = instant arrival at the end point of the quench, bypassing the window. **Accepted**, the player must heat it. (`bondable=false` gives a saturating encoding → `liq ≡ 1` always = ordinary matter, NOT dust.) If spawn-with-temperature ever appears, the lazy rule MUST be revised, the marker stands for exactly that |
| — | the four launches of the bake; anchor/deadband; the cross-domain write of a note (the LJI precedent); `std::size` on all ring tables | **LIVE** |
| — | "the dump never mutates" (WSM forces flags on the dump path, `:936-938`) | **LIVES and became MORE CRITICAL**: the latch mutates e_int → the dump path must run ONLY the p16 dispenser, never the full bake |
| — | the place of the bake after X1/X2 | LIVES, from "convenient" became **LOAD-BEARING** |
| — | the meter column `u_fade_shortfall` + the exact int door | **LIVES AS A TRIPWIRE**: under Б′ it must be an IDENTICAL ZERO (the stall defers, it does not inject). Any nonzero value = a bug, not a "named mode" |
| — | κ_exo = 1.5 (ε_B ≥ 1.5·ε_M) | **LIVES** (a comparison of two catalog numbers is exact). A caveat: the factor 1.5 was derived from the ESTIMATED coordination z ≈ 4.5–6; if it requires revision — the reason will be exactly this |

---

## 5. The physical deletion list

**Files:**
- `Sim/physics/bond/resolve/2_bond_thermal_verdict_operation.cuh` — DELETE
  (+ entries in `Sim/Sim.vcxproj:112` and `Sim/Sim.vcxproj.filters:441`)
- `SimTests/scenarios/bondthermal_test.{h,cu}` — DELETE (+ vcxproj/filters
  of SimTests + the command in `SimTests/main.cpp`)

**Structure fields:**
- `Sim/SharedDefs/SimSettingsStructures.sdef:48-53` — `BondSettings`: remove
  `rupture` and `thermalRupture`; KEEP `enabled`, `formation` (the scenes need it for
  isolation of channels)
- `Sim/physics/kernel_data_set.h:38,51,52` — `bond_rupture`, `bond_thermal`,
  `bond_thermal_presample`
- `Sim/physics/world_simulation_manager.h:53,58,59` — the same in `SystemsWiring`
- `Sim/orchestration/init/settings_catalog.cpp:59,170` — json keys
- `Sim/core/substances/substance_types.h` — `RuptureLawDef`
- `substance_shared_types.h` — `MoleculeType.ruptureK`, `.ruptureP0`
  (+ `build_flat_arrays`)
- `Sim/data_set/structures/lookup_tables.h` — the slot `MoleculeRuptureLookup`
  (+ the lookup itself + its builder)
- `Sim/data_set/structures/bond_workspace.h` — `thermal_notes`

**Constants of `Sim/core/configs/bond_wca_config.h`:** delete `P_MAX`,
`CLAP_VLIMIT_FRACTION`, `TAU_EST`, `T_EST_MARGIN`, `CORRIDOR_MIN_LOG`.
Add: `BOND_BAND_FRACTION = 0.3f`, `BOND_BAND_MIN_UPDATES = 60`,
`BOND_LATCH_DENOM_MIN = 0.25f`, `BOND_PHASE_DEADBAND = 4` (u16 units),
`BOND_PHASE_FULL = 65535`. Leave as is: `WALL_PARTNERS_LIMIT = 18`,
`WALL_COVERAGE_MARGIN` + its static_assert, `BOND_PER_SITE_LIMIT = 12`,
`BOND_TRANSFER_ROWS_LIMIT = 256`, `ALPHA_BAR_MIN = 5`,
`STIFFNESS_BUDGET = 0.04`, `BOND_DICT_BUCKETS = 2048`.

**Functions/branches:** `bond_thermal_hash` (`bond_canonical_frame.cuh:97`);
the thermal matching branch in `3_bond_resolve_fused_operation.cuh` (~:253-320); the thermal
sentinel rider in `0_bond_dictionary_build_operation.cuh` (STAGE 0); the call of the
thermal pass in `bond_preparation_phase.cuh:7,51`; the computation of `MAX_P0` in
`simulation_initializer.cu:244`; the reject of `thermalRupture` without `enabled` (:78-81).

**Validators (`Sim/core/substances/substance_validator.cpp`):** version 4 → **5**;
delete the parsing of `rupture{}` and the `RUPTURE_*` error family; delete §3.1.5
`PAIR_FORMATION_CLAP`; delete §3.1.6 `PAIR_CORRIDOR_COLLAPSED`; §3.1.4
the dt budget — **SUM → MAXIMUM** (`(57+2ᾱ²)·ε_B·dt²/(μσ_AB²) ≤ 0.04`, remove the additive
`57·ε_M`).

**Catalogs:** `Sim/substances.json` → v5 (remove the `rupture` block) + 11 inline
catalogs in the tests (betascan, golden, energymeter, fissioncal, reactions,
energyledger, twolayer, openworld, mech, coulomb, determinism) + the inline catalogs
of the bond scenes.

**gpu_log markers:** `BOND_THERMAL_P_CLAMP` — delete.
`BOND_FADE_FLOOR_CLAMP` — rethink as `BOND_PHASE_STALL`
(informational, payload = the unpaid remainder of the step); it NO LONGER means
an injection. `BOND_DELTA_OVERFLOW` — remove the condition "only with rupture", make it
unconditionally loud. `BOND_BIRTH_HOT` — do not touch.

**The estimate of `|fade|` (the boundary rule §4) — purge from code:**
`SimTests/scenarios/bondheat_test.cu` — `FADE_LO_K`/`FADE_HI_K` (:112-113) and the §0
wallet/St gates (:597-606).

---

## 6. The implementation ladder

The general rule of every step: **plain worlds (bond.enabled = 0) must remain
bit-exact throughout** — the goldens `d0_star` / `mech_tunnel` /
`react_energy` are checked ×3 after every step. The physics of bond worlds changes
consciously: the expectations of bond scenes are re-derived IN THE SAME commit (the rule
no-test-fitting: first soften the scene, loosening the bar is the last resort).

| # | step | content | gate |
|---|---|---|---|
| **0** | audit of Г | DONE — §4 | verdicts closed by the owner |
| **1** | catalog v5 + validators | version 4→5, removal of `rupture{}` and `RUPTURE_*`, deletion of the clap and corridor validators, dt budget SUM→MAX, deletion of `MoleculeRuptureLookup`/`RuptureLawDef`/the `MoleculeType` fields, migration of the master catalog + 11 inline + bond scenes | the `substances` test green (the RUPTURE_*/clap/corridor sections deleted, a version-5 positive + a version-4 reject); FULL smoke; **goldens ×3 BIT-EXACT** (removing fields does not move the physics). **Full Rebuild** (the size of `MoleculeType`) |
| **2** | death of the thermal channel + removal of flags | deletion of the thermal verdict file, the branches in fused, `thermal_notes`, `bond_thermal_hash`, the sentinel rider; deletion of the `.sdef`/KDS/wiring/settings fields; **the 2σ cut becomes unconditional**, `BOND_DELTA_OVERFLOW` unconditionally loud | `bondstorage`/`bondrupture`/`bondformation` green (expectations re-derived where the "always-on cut" moves them); FULL smoke; goldens ×3. **Full Rebuild** (.sdef + KDS) |
| **3** | thermometer p16, **BAND = 0** | `LiqBounds` into the u16 scale; `BondCatalog.liq8` u8 → `p16` u16; the `BondWorkspace` plane u8 → u16; transport +1 B (export + row scatter + save/load); the distributor writes p16; the force kernel derives `liq` by FMA+saturate at staging; **the formation gates are switched to p16**; a bump of the LBND/LBNP versions + readers | RE-MEASURE the shmem gate (3 blocks/SM); `bondstorage` byte-determinism ×2; FULL smoke; goldens ×3. The physics of bond worlds changes only by a refinement of quantization — this is the ATTRIBUTION step. **Full Rebuild** + a bump of the bond-section version (old bond saves are rejected by the block-size guard) |
| **4** | **BLEND + LATCH** (the core; ONE commit) | `bond_book_math`: δ with weight (1−liq_pair); the force kernel: `liq_pair·λ·F_LJ` (all pairs) + `(1−liq_pair)·λ·F_WCA(ε_wall)` (wca_list) + `(1−liq_pair)·F_bond` (packs); the bake: `S_i` += the bond leg, the latch with `DENOM_MIN`, **the stall instead of the Д10 clamp**, anchor/deadband in u16; the meter: the pair potential = one blend formula. **The blend and the latch must not be separated** — an intermediate step would knowingly ring | a closed NVE on reheat: `Δ(E_total) − Δ(sources)` within the bar; **`u_fade_shortfall` IDENTICALLY 0**; the front does NOT buzz at St = 3/10/50 (the walk list empties in the stationary state); determinism ×2 on a bond scene; shmem; ncu A/B of the bond kernel; FULL smoke; goldens ×3 bit-exact, the goldens of bond scenes are REGENERATED with an explanation in the commit |
| **5** | run-up band + cap | `BAND` 0 → 0.3, `N_MIN` = 60, the band branch in the bake (no booking, the cap), `liq = min(p16/P_BAND_BASE, 1)` | dwell in the band = 60 updates measured; `n_b` at exit from the band ≥ z/R measured; the three modes are reproducible (`N_MIN` 60/1, `BAND` 0); the closed NVE holds; FULL smoke; goldens ×3 |
| **6** | scenes and passports | deletion of `bondthermal`; `bondrupture` — only the geometric survivor gate; `bondformation` — re-derivation for blend credits; `bondheat`/`bondphys` — re-formulation for Б′ **with deletion of the §0 wallet/St gates**; NEW legs: the band passport (dwell + n_b), an St sweep for the "does not buzz" gate, three quench modes | all bond scenes green; npz of raw series + a full table and chart to the owner (the delivery rule for experimental data); stress legs ≥ 1 min wall-clock |
| **7** | documents | the spec: delete §1.4, the estimate parts of §7.3/О3/Д9, return §5.3 to the blend, §6.2 — one reaper, catalog v5, delete the "average ε_M" (В6); the concept: purge the estimate in §5 item 6; `fade_ledger_fix_plan` → a clean registry of the dead end; worklog entries for each step; synchronization of `.claude/CLAUDE.md` (SMOKE_SET, if changed) | docs do not contradict the code; not a single live reference to the `\|fade\|` estimate |

The order 3→4 is discussable, but justified: p16 with `BAND = 0` is a pure attribution step
(only the resolution changes), after which the blend+latch arrive on an already ready
resolution. The reverse order would seat the latch on u8 = a knowing deadlock/ringing.

---

## 7. Constraints on substance parameters (what is validated AFTER)

| # | constraint | type |
|---|---|---|
| 1 | **ε_B_AB ≥ 1.5·ε_AB** (κ_exo) | hard validator |
| 2 | **dt budget: `(57+2ᾱ²)·ε_B·dt²/(μσ_AB²) ≤ 0.04`** (MAXIMUM, not the sum) | hard validator |
| 3 | **ᾱ_AB ≥ 5** (the well dies before the taper) | hard validator |
| 4 | `T_lo < T_hi`; `T_lo` above the game ambient; `T_hi ≤ t_melt_LJ − Δ_anneal` | authoring (not a validator) |
| 5 | `c ∈ [0.01, 100]` (fp16), per-molecule — **no additional conditions from the bond system**. First implementation: `c > 10` (buffer booking); kinetic booking of latent heat — PHASE 2 | unchanged |
| 6 | `ε_B ≲ thousands` — the substrate pump of standing lattices ~k^1.25; the mechanism is **NOT identified** (positions refuted by a 32-bit experiment, accelerations by a float32 experiment). A separate non-urgent task | operational note |
| 7 | `bondable ⇒ energy.enabled` (О10) | init-reject |

**Deleted:** the wallet directive, the corridor validator, the clap validator, any
constraints on the window width, K/P0.

---

## 8. Engine invariants (violation = regression)

**Determinism D1/D2.** No float atomics into the simulation state; no
compactions by order of arrival on layout paths (canonical rank or scan);
new writers into the acceleration accumulators — only through `encode_accel`/
`encode_ang_accel`; sums over pairs — int64 `atomicAdd` (integer addition is
associative). Bond scenes are of the EMPIRICAL D1 class (the exchange runs on them), they hold
×2 byte-identically.

**The transition ring.** The records of the bond block are in `STAGE_GROUPS`
(`world_simulation_manager.cu:666`), all under `gate_bond` (= the presence of
`m_bond_off`); a false gate = ZERO launches = bit-exact dormancy. All counters of
the transition tables are derived through `std::size` (a hard-coded number once
silently dropped the last group — Ф′3 closed the class).

**The e_int ledger.** Unsigned uint32, quantum 2⁻⁷; every subtraction is first
clamped by the available balance, every deposit saturates — both with a
gpu_log marker. "energy off ⇒ no kernel touches e_int" (in bond worlds
energy is mandatory by О10).

**The meter's ledger doors.** `meter_book_flow` — ROUNDING, for physical
float flows; `meter_book_flow_quanta` — EXACT, for already quantized ones
(`e_int` quanta `<< 17` → 2⁻²⁴). The promise "the closure is identical" is attainable
only by the integer path.

**The dump never mutates.** `WSM` forces the bond flags on the dump path
(`:936-938`). Under Б′ **the latch mutates e_int** → the dump path must run ONLY
the p16 dispenser. A precedent of the trap: the bondformation D gate caught a double booking
through repeated dumps.

**Build.** MSBuild of exactly VS2022
(`C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe`
— `vswhere -latest` gives VS18, the CUDA 13.1 BuildCustomizations are not there); build
the `.sln`, not `Sim.vcxproj`. **ANY edit of `.cuh`/`.h` → `touch` the instantiating
`.cu` BEFORE Build** (`Sim/physics/world_simulation_manager.cu` + the relevant
`SimTests/*.cu`), otherwise STALE KERNELS remain in Sim.dll: the build "succeeds",
the behavior does not change. Verify the fact of recompilation by the `ptxas -v` lines.
Full Rebuild — only on a change of structure sizes / `.sdef` / `KernelDataSet`
(steps 1, 2, 3 require it). A new file in `Sim/` → mandatory `Sim.vcxproj` +
`Sim.vcxproj.filters`.

**Smoke.** `SimTests.exe smoke` (from `x64\Release`) — 20 entries, the set in
`SMOKE_SET` (`SimTests/main.cpp`), including `bondstorage`, `bondrupture`,
`bondformation`, `determinism` ×2 + the cross-process `dump`/`cmp`, `energymeter`.
`bondthermal`/`bondheat`/`bondphys` are NOT in the smoke (nightly/manual).

---

## 9. What remains open (for stands, not for paper)

- the values of `BAND` / `N_MIN` / `DENOM_MIN` / `DEADBAND` — calibration by a stand
  (starting: 0.3 / 60 / 0.25 / 4);
- whether a soft floor `liq_pair > 0.1` on birth is needed (§3.4) — by the spikes of
  recalescence at the bottom of the window;
- a per-domain flag "is there a molecule in the window" for gating the formation pass —
  an optimization, if the pass turns out to be noticeable;
- whether a refractory period by churn is needed on the plateau;
- ncu A/B of the force kernel: the blend — the same three legs, but the weights differ; the expectation ~0,
  to verify;
- the `anchor` scan of the melting band of bare LJ as an authoring tool for choosing the window;
- kinetic booking of latent heat (by the pair's impulse, the math of X2) — PHASE 2, for
  low `c`: removes stalls entirely and makes the transition fast with a narrow window;
- the substrate pump of standing lattices (§7 item 6) — an independent non-urgent task.
