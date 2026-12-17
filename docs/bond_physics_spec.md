# Bond links: physics and computation — from substances.json to the force formulas

Status (2026-07-16): agreed with the owner in the session of 2026-07-16 in full —
catalog format v3, the no-defaults policy, the liq inversion, three force
passes, event conditions, the energy ledger with Δliq booking. This
document is the **single authority on the physical formulas of the bond system**;
it is written in the liq convention and supersedes the formula parts of
`docs/bond_links_design.md` (written in the s convention). The machinery —
storage, lists, resolve, splitter, fusion, pipeline cadences —
stays in `bond_links_design.md`.

PATCH 2026-07-20 (owner) EMBEDDED IN THE TEXT: П1 — the degenerate liq case
is removed (not inverted); П2 — the formation δ-booking rule replaces
the ln2 floor of the window, the cut is invariant; П3 — there are NO pair tables,
per-site factorization (§2.2 replaced entirely); the bounds c = [0.01, 100] + fp16;
the advisory layer of the validator is abolished (one mode — hard rejection).
Implementation of part 1 (catalog v3 + migration of c): `docs/bond_catalog_v3_plan.md`.
Alignments with the final decisions of the dynamics sessions of 2026-07-17 are made in
§6.1 (mutual-argmin by MIN r²; capacity by direct peer reading of partner_count).

PATCH Г 2026-07-22 (variant Г-original, owner 2026-07-21/22) EMBEDDED IN
THE TEXT — the normative source: `docs/bond_variant_g_patch_plan.md`
(deltas Д1–Д6, the register of decisions О1–О10; in case of a conflict of the old wording
of this spec with §0 of the plan, the plan is authoritative). The essence: a bond is BINARY — the bond
kernel carries the FULL weight (liq and λ are not read, Д1), liq·λ·LJ lives ON TOP of
the bond forces (there is NO filter by bonds, Д2); melting/freezing are EVENTS
(formation as it was + a NEW thermal rupture channel, Д3); event bookings —
one mirrored library (Д4); Δliq — an explicit bake +
fade booking with a persistent liq₈ (Д5); u_bond is unweighted (Д6); catalog
v4: per-species K/P0 (Д7). The substances.json schema in this document is v4.

PATCH Б′ 2026-07-25/27 (blend substitution with a latch, Ф1–Ф7) EMBEDDED IN THE TEXT —
the normative source: `docs/bond_blend_latch_plan.md` (scheme §2, arithmetic
§3, Г audit §4, ladder §6) + `docs/bond_blend_latch_worklog.md`
(execution, defects found, measurements). The essence: a return to the BLEND with the
forces that Г built — the weights of §5.3 (one cold channel (1−liq_pair));
the thermal channel Д3 is DEAD ENTIRELY (one 2.5σ reaper + a reciprocity sweep, §6.2);
the Δliq booking = a LATCH (integer-first + the segment rule + the stall, §7.3);
a u16 thermometer + a ramp-up band with a cap and a threshold rule (§4.2); catalog
v5 (the rupture{} block removed, the dt budget SUM→MAXIMUM, the clap and
corridor validators removed). In case of a conflict of the Г wording in this text with the Б′ plan,
the plan is authoritative.

Notation: liq — melt degree (0 = the freezing floor, 1 = the melting
ceiling; an INVERSION of the former s = solidity, s ≡ 1 − liq); λ — maturity
(the birth intro-λ, `lambda_state.h`); ε_M — the LJ epsilon (liquid/gas);
ε_B — the Morse epsilon (solid); ᾱ = α·σ_AB — the dimensionless channel width;
σ_AB = (σ_A + σ_B)/2.

---

## 1. The substances.json format (schema v5)

### 1.1 Cards

```json
"lj_types": [{
    "sigma": 2.556,
    "eps":   120.0,              // ε_M — the liquid/gas scale
    "mass":  ...,
    "bond": {                    // site chemistry ON bonding
        "eps_B":     360.0,      // ABSOLUTE Morse depth, energy units
        "alpha_bar": 6.0         // dimensionless width ᾱ = α·σ
    }
}],
"molecules": [{
    "sites": [...],              // composition, as in v2
    "bondable": true,            // REQUIRED participation bool
    "c": 6,                      // buffer heat capacity (dimensionless)
    "melt_window": {             // ABSOLUTE temperatures, kB = 1
        "T_lo": 40.0,            // freezing floor  (liq = 0)
        "T_hi": 55.0             // melting ceiling  (liq = 1)
    }
}]
```

### 1.2 Policy: NO default values (the owner's decision)

The default of a physical parameter is a calibration decision that nobody
made. In v3 it does not exist:

- `bondable` is required for EVERY molecule; absence = a load error.
- `bondable: true` ⇒ `melt_window` of the molecule AND the `bond{}` block
  of EVERY lj_type of its composition are required (the cross-validator names the molecule and the site).
- `bondable: false` ⇒ `melt_window` is FORBIDDEN (a contradictory declaration is
  an error, not a silent ignoring). Semantics: liq ≡ 1 forever,
  it forms no bonds, the bond block capacity is 0, it lives only in the hot world.
- `rupture{}` DOES NOT EXIST (v5, Б′): the thermal channel is dead; a `rupture{}` block
  remaining in the catalog is LOUDLY rejected (`RUPTURE_REMOVED`).
- `c` is required ALWAYS (the buffers are needed by the exchange and the reactions independently of
  bonds), **0.01 ≤ c ≤ 100** (Q&A-6 2026-07-20; supersedes the former
  c ≥ 1 — the lower bound serves the low-c working gas of the velocity
  normalization doctrine). In the engine c is stored as **fp16**
  (the Scalar<HalfPolicy> precedent); validation is BEFORE quantization, rounding
  to half is de minimis, there is no representability rule.
- `bond{}` on an atom used only by non-bondable molecules is legal
  and SILENT (the shareability of atomic types is precisely the gain; there is
  nothing to report about it).

The boundary of responsibility: **the author writes the substance, the law writes the pair** (§2).
Requiring an explicit pair matrix is dishonesty in the opposite direction.

### 1.3 Why the parameters are exactly these (the decision register of the session of 2026-07-16)

| Parameter | Form | Rationale |
|---|---|---|
| ε_B | absolute | ε_M is not a basis for the bond depth, but a comparison threshold (validator); tying the bond through the ratio R gave a hidden propagation "recalibrated the liquid → the solid went off" |
| ᾱ | relative (·σ) | the channel width is tied to the radial event ladder (§6), and the ladder must scale with σ (otherwise the well bottom breathes); an absolute α gave two length scales across the whole machinery — rejected by comparison |
| T_lo/T_hi | absolute | the "ε_ref of a molecule" (the mean over sites) is an invented intermediary; the corresponding-states doctrine (τ) moved into authoring: the catalog author's reference |
| c | per-molecule | heat capacity is a property of the species (internal degrees of freedom); the industrial norm (LAMMPS DPD-E: Cv per-species); the velocity normalization doctrine already planned a low-c working gas |
| c ∈ [0.01, 100], fp16 | bounds + quantization | (Q&A-6 2026-07-20) low-c reaction products get the deposit pool mainly as KINETICS — the kinetic share 1/(1 + c₁ + c₂) grows at small c; this is a deliberate effect (a kick of the light ones through the products' buffer), not an artifact |
| bondable | molecule bool | participation is a molecular decision, chemistry is atomic (the shareability of an lj_type between bondable and non-bondable molecules) |

The bond world relies on LJ in exactly two places, both are theorems:
**σ (the geometry of the floor and of the ladder) and the validator ε_B > ε_M (the thermodynamics
of the transition)**. The energy scales are fully separated: the hot world is ε_M,
the cold one is ε_B.

### 1.4 (REMOVED: the wallet directive — БР-5, 2026-07-25)

The wallet directive `c·t_hi ≳ |fade|` and the whole class of ex ante |fade| estimates
(a sum over the assumed coordination) are IN THE TRASH IN ANY ROLE: validator,
soft directive, "character classifier", passport diagnostics
(the owner's boundary rule, plan Б′ §4). The only thing that remains is
the ACTUAL solvency of a step: the measured S_i against the real e_i,
not enough → the stall (§7.3). There are no additional conditions on `c` from the
bond system (plan §7).
---

## 2. Mixing and the engine's derived reference tables

### 2.1 Combination rules (pair = law)

```
σ_AB   = (σ_A + σ_B)/2                      (as today, sigma_half)
ε_AB   = √(ε_A · ε_B)                       (as today — the engine's factorized
                                             mixing via eps_24_sqrt;
                                             there is no pair matrix in the engine)
ε_B_AB = √(ε_B_A · ε_B_B)
α_abs  = alpha_abs_half_A + alpha_abs_half_B — the mean of the ABSOLUTE α (П3, see §2.2)
```

There are NO per-pair overrides in v1 (П3): passivation is expressed only by the bool
`bondable` on a molecule (globally for the substance), not "this pair is not welded".
A sparse override matrix is a recorded option of §8 until a real
need; its appearance = the appearance of a pair table, a separate decision of the
owner.

The cold-wall amplitude of a pair (for the Wall and Bond passes, §5):

```
w_X      = eps_B of site X if it has bond{}, otherwise eps of site X
ε_wall_AB = √(w_A · w_B)
```

For a pair of two bondable substances this is ε_B_AB; for a mixed pair
(bondable × non-bondable) the non-freezing side contributes its LJ scale.
Note: a pair with a non-bondable side always has liq_pair ≥ 0.5, so
the cold share of the wall is small; the formula is needed for continuity, not for
strength.

### 2.2 Per-site scalars + inline algebra (П3 2026-07-20; replaces the "pair tables")

The rule: **not a single pair (type × type) table at runtime**. All pair
quantities are either factorized into per-site scalars or computed
inline from σ_AB:

| Quantity | Factorization | Storage |
|---|---|---|
| σ_AB | sum of halves | `sigma_half` — already exists |
| ε_B_AB = √(ε_B_A·ε_B_B) | product of roots | `sqrt_eps_B` per site type |
| ε_wall_AB | product of roots | `sqrt_w` per site type (w = eps_B when bond{} is present, otherwise eps) |
| α_abs | sum of halves: α_abs = alpha_abs_half_A + alpha_abs_half_B | `alpha_abs_half = ᾱ_X/(2·σ_X)` — baked at load from the catalog's alpha_bar |
| r_e | 1.122·σ_AB | inline |
| r_hi² (top of the window) | 2·σ_AB² | inline |
| r_taper², r_cut² | 4.41·σ_AB², 6.25·σ_AB² | inline (package 2-minimal; was 2.56/4) |
| r_lo² (ln2 correction) | — | REMOVED (П2: replaced by the rule δ < 0 → rejection, §6.1/§7.2) |

A footnote on the mixing law of α: the combination convention is the mean of the absolute
α ((α_A + α_B)/2), NOT the σ-weighted mean that the fraction
ᾱ_AB/σ_AB implicitly gave. For pairs of equal σ they are identical; for mixed ones they diverge
at second order in the σ contrast. The factorizable form was chosen (and by meaning it is
more accurate: the channels' own inverse widths add). The §3 validators
on the host at load compute BY THE SAME law:
ᾱ_AB_eff = (alpha_abs_half_A + alpha_abs_half_B)·σ_AB = α_abs·σ_AB.
The catalog does not change: the material specifies alpha_bar (all conclusions about
σ-relative storage remain in force — an edit of the substance's σ recomputes its
α_abs at load automatically).

The resulting per-site plumbing of the bond world: four scalars per type
(`sigma_half` existing, `sqrt_eps_B`, `sqrt_w`, `alpha_abs_half`) —
travel in the family of type lookups next to sigma_half (as a separate array —
the hot LJPotential structure is not touched, lesson A1). The §3 validators
remain a loop over pairs ON THE HOST at load (a check, not
a runtime structure).

### 2.3 Per-molecule tables

```
E_lo_q = round(T_lo · c · 128)              — bounds of the liq window in e_int quanta (2⁻⁷)
E_hi_q = round(T_hi · c · 128)
inv_w  = 1 / (E_hi_q − E_lo_q)              — for the latch
bondable, c                                  — the flag and the heat capacity (c is fp16)
(the thermal-rupture law K/P0 does not exist — v5, Б′)
bond block capacity = bondable ? BOND_PER_SITE_LIMIT : 0
```

---

## 3. Validation

All checks run at catalog load, loud, with the names of substances/sites in
the error text. **The validator has ONE mode — hard rejection; there is no
advisory layer** (2026-07-20; the former advisory ones of §3.2 — Stefan, τ_implied,
an unused bond{} — are abolished: the first two are needed by nobody ever,
the third is legal and silent). The physical bars apply TO ALL PAIRS after
mixing (not to substances).

### 3.1 Hard (a load error)

| # | Check | Derivation of the bar |
|---|---|---|
| 1 | schema (v5): bondable on all; true → melt_window + bond{} on all sites of the composition; false → melt_window is forbidden; the rupture{} block DOES NOT EXIST and is loudly rejected (`RUPTURE_REMOVED`); c always, 0.01 ≤ c ≤ 100 (before fp16 quantization); T_lo < T_hi; eps_B > 0; alpha_bar > 0 | the policy of §1.2 + Б′ |
| 2 | ε_B_AB > ε_AB — over bondable pairs | the exothermicity of freezing: the WCA wall gives zero at the floor at any amplitude → the depth of the bound state = ε_B, of the unbound one = ε_M; freezing releases heat ⟺ ε_B > ε_M |
| 3 | ᾱ_AB_eff ≥ 1.0 | a QUALITATIVE floor, not a guard (owner 2026-08-01, "the restrictions are ideological"): the ledger is exact at any ᾱ, the well depth = ε_B exactly (the taper redistributes the tail work, does not eat it); what degrades is the SHAPE of the force — the ridge −U·T′ in the window grows from ~1% of F_max (ᾱ=6) to ~4×F_max (ᾱ=1), below ~2 the rupture profile is set by the smoothstep, not by Morse, and the passport formulas do not describe the material. The zone ᾱ<2.5 is open to stands (bonddrift a15/a10) |
| 4 | (2·ᾱ_AB_eff²·ε_B_AB + 57·ε_AB)·dt²/(μ_AB·σ_AB²) ≤ 0.04 | the dt budget = the MAXIMUM of the curvatures, not the sum (Б′: the blend weights are convex; the Д7 additive is dead); the 2026-08-01 retyping of the wall: the kernel wall = ε_wall = ε_M, the 57·ε_B term left the budget (×1.79 margin on ε_B at ᾱ=6), the old max() collapsed into the additive bond form; ω·dt by the stand bar pairstiff |
| 5 | (REMOVED — Б′) the formation clap validator: a fall to the well floor does not exist — birth at the weight (1−liq_pair) = 0 is free and jumpless (§5.3); the bar was also an estimate (БР-5) | plan Б′ §5 |
| 6 | (REMOVED — Б′) the zeroing-in corridor validator: it gated the thermal channel K/P0 that no longer exists; the bar was an estimate (БР-5) | plan Б′ §5 |

μ_AB = m_A·m_B/(m_A + m_B) — the reduced mass of the pair FROM ATOMIC MASSES:
conservative, to the safe side — the real inertia of a multi-site
molecule along the bond is larger, the real ω is lower than computed, the validator is stricter than
reality.

The τ doctrine (corresponding states) lives in authoring, not in the engine: the catalog
author computes T_hi ≈ 0.9·τ*·ε_M for single-site ones themselves (or by tooling;
the literature reference for 2D LJ is τ* ≈ 0.40, the exact anchor τ*_engine is a future
anchor scan); the engine reads only absolute numbers.

---

## 4. liq: definition and latch

### 4.1 Definition (the inversion of s, the owner's decision)

```
liq = clamp( (E_buf/c − T_lo) / (T_hi − T_lo), 0, 1 )

in the engine (e_int quanta):  liq₈ = clamp((e_int − E_lo_q)·inv_w)·255
```

liq = 0 — the freezing floor (fully solid), liq = 1 — the melting ceiling
(fully liquid/gas). It grows monotonically with the buffer energy — in the
direction of the thermometer. **Historical**: the former convention s = solidity
= 1 − liq; the whole commit history and bond_links_design are written in s —
translate when reading the archive.

### 4.2 The p16 thermometer, the ramp-up band and the discipline of the stored quantity (Б′)

The stored quantity is **liq** of type `liq_t` (u16, `base_types_declaration.h`):
the position in the melting window, saturating from both sides; the width is LOAD-BEARING, not a
matter of style (u8 fails twice: the latch step is sub-byte by construction —
rounding to zero = a deadlock; an 8-bit applied weight brings back the ringing of the
quantization floor; fp16 is coarsest near 1.0 — exactly in the band). The force
weight is DERIVED in place (§5.3) and is not stored anywhere; the formation gates read
the COORDINATE (saturation = "hotter than T_hi"), not the weight.

**The ramp-up band** (Ф5): the top `BOND_BAND_FRACTION = 0.3` of the window
(P_BAND_BASE = 45875). The weight is pinned to 1 — bonds are inert, births and deaths
are identically free, the structure is held by the full LJ; the thermometer moves
FREELY (no booking — physically nothing changes), but with a cap
`BOND_BAND_CAP = floor(19660/N_MIN)` — a guarantee of ≥ N_MIN = 60 updates per
transit (the job of the band is not "to bind only here", but NOT TO LAUNCH the fade
while there are no bonds: §3.1 of the plan requires n_b ≥ z/R before the descent starts). MEASURED
(band passport, bondheat): residency min 72, the median n_b at exit = 4 =
z/R at the κ_exo floor; without the cap the median falls to 2.

**The threshold rule** ("a step stops at the boundary", owner
2026-07-27): the bake branch is chosen by the place of STANDING; the band step
is clamped at the boundary from above, the latch's ramp target — at the boundary from below;
a crossing costs +1 update, in exchange not a single share of the weight moves anywhere
without payment (an OR condition would leave up to CAP/BASE ≈ 0.7% of the weight × S
unbooked per crossing).

The latch, integer-first, the stall, the birth drain guard — §7.3 (normative).
"A dump never mutates": the dump path is driven ONLY by the dispenser (the latch
mutates e_int), `bond_cut = 0` + `bond_formation = 0` are forced.
### 4.4 The double bookkeeping of solidity: legal transients (Г)

In Г "solidity" is carried by TWO weakly coupled variables: liq (continuous,
= f(e_int)) and connectivity (a binary bond graph, changes by events). Their
divergence is not a desync but PHYSICS; two documented states:

- **"Hot-but-bonded"**: the buffer is already above the window (liq = 1), but the Arrhenius
  has not yet fired — the bond holds the full bond potential. This is the barrier
  of melting/superheating; the lifetime ~ 1/p(T).
- **"Cold dust"**: liq = 0 (the attraction is extinguished, the wall ε_wall), but
  there are no bonds (the quench skipped the formation window, or a reheat cycle tore
  the bonds without re-cementation). Inert powder; a reheat into the window =
  re-cementation. The named regime "quench into dust" — §7.3 (the floor of the
  fade debit) and the cooling-rate threshold stand (P4).

### 4.3 The pair weight

```
liq_pair = (liq_i + liq_j) / 2      — the MEAN (not min, not the product)
```

The mean: (а) wetting survives — a hot molecule at a cold wall
keeps half the attraction; (б) linearity in liq_i → the Δliq booking
decomposes over molecules exactly, without coordination (§7.3).

---

## 5. Three force passes

### 5.1 Potential forms

```
LJ (full):     U_LJ(r; ε_AB)  = 4ε_AB[(σ/r)¹² − (σ/r)⁶],  r < r_c = 2.5σ_AB
WCA (wall):    U_WCA(r; ε)    = 4ε[(σ/r)¹² − (σ/r)⁶] + ε,  r < r_e;  0 beyond
Morse:         U_M(r)         = ε_B_AB[(1 − e^(−α(r−r_e)))² − 1]
Taper:         t = clamp((r − 2.1σ_AB)/(0.4σ_AB), 0, 1);  T(r) = 1 − t²(3−2t)
               (package 2-minimal 2026-08-01: the window [2.1σ, 2.5σ]; was [1.6σ, 2σ])
```

The load-bearing theorem: **the position of the LJ minimum depends only on σ**
((σ/r)⁶ = 1/2 → r_min = 1.122σ at any amplitude). Therefore at r_e all
forces — F_WCA (of any amplitude!), F_Morse (r_e is the contract), the attraction
tail — are zero INDIVIDUALLY: the bottom of the composite well is liq-invariant,
the lattice does not breathe at the transition. WCA and Morse are not "stitched" — they
add; a value-matching condition does not exist.

### 5.2 The pass formulas

```
LJ pass     (ALL pairs of the liq list,
             NO filter by bonds):     liq_pair · λ · F_LJ(ε_AB)
Bond pass   (bonded pairs):           (1 − liq_pair)·[F_WCA(ε_wall_AB) + T(r)·F_Morse]
                                      (Б′: the blend weight; λ is NOT read — maturity;
                                       the 2026-08-01 wall retyping: the kernel carries the
                                       WORLD's wall, the bond only adds the well —
                                       docs/bond_wall_retype_plan.md)
WCA pass    (unbonded, liq_pair<1,
             r < R_wall_cov):         (1 − liq_pair) · λ · F_WCA(ε_wall_AB)
```

λ = min(λ_i, λ_j) on the LJ and WCA legs. The bond leg carries the blend weight
(1 − liq_pair) WITHOUT λ (Б′ — §5.3): melting softens the body by the WEIGHT on the force,
the event thermal channel is dead. liq·λ·LJ lives ON TOP (Д2 — the only
delta of Г inherited literally): there is no filter by bonds, the σ theorem
of §5.1 holds both minima at r_e at any liq — the lattice does not breathe.
difference + walk exclusion).

The table readers: the LJ pass is the only reader of the ε_M scale;
WCA — σ + ε_wall + liq + λ; Bond — σ + the ε_B scale + the Morse parameters + liq,
WITHOUT λ — the maturity invariant: the formation gate requires
λ = 1 on both sides, and λ does not decrease after maturing.

### 5.3 The three-weights rule (Б′ — the BLEND; the binary bond of Г is dead)

    liq_pair = (w_i + w_j)/2,   w = min(p16, P_BAND_BASE)/P_BAND_BASE
    UNBONDED pair:  liq_pair·λ·F_LJ  +  (1−liq_pair)·λ·F_WCA(ε_wall)
    BONDED pair:    liq_pair·λ·F_LJ  +  (1−liq_pair)·F_bond
                       (λ on the bond leg is NOT read: λ = 1 by the birth
                        gate and does not decrease — the maturity invariant)

A single "cold channel" with the weight (1−liq_pair): for unbonded pairs — a non-sticky wall,
for bonded ones — the bond kernel. The load-bearing properties (checked on paper, plan §2.1):
a symmetric smooth morph (at liq_pair = 1 a bonded pair is identical to an
unbonded one → birth AND death are free and jumpless), there is no cohesion
dip (cohesion only grows through the transit at ε_B > ε_M), the σ theorem (both
minima at r_e → one well of interpolable depth, the floor does not breathe),
the dt budget = the MAXIMUM of the curvatures, not the sum (convexity). The weight saturation is PER
SITE at staging into shared (u16 min, one FMA per pair); the meter books the same
blend formula (Д6 is dead).
### 5.4 Five classes of pairs (a check of the sums)

| Pair | Passes | Resulting force |
|---|---|---|
| gas (liq=1, unbonded) | LJ | λ·full LJ — today's kernel ×1.0, BIT-FOR-BIT |
| cold unbonded (liq=0) | WCA | λ·wall(ε_wall) — does not stick |
| warm unbonded | WCA + LJ | the whole wall + liq·attraction (wetting) |
| front, bonded (0<liq<1) | Bond + LJ | the FULL bond (wall(ε_wall) + T·Morse) + liq·λ·full LJ — a warm crystal is slightly stronger (Д2) |
| interior of a solid (liq=0, bonded) | Bond (+LJ with weight 0) | wall(ε_wall) + T·Morse |

Mechanics: forces every narrow iteration (under-sampled bonds
self-heat — ω comes from stiffness, not from temperature); one-sided
(symmetry from identical computations on a sign-flipped vector);
accumulation encode_accel (D2, integer).

### 5.5 The anharmonicity of the well (a consequence, not a setting)

The curvatures at the bottom of a bonded pair (the 2026-08-01 wall retyping): compression
k_in = 2ᾱ²·ε_B/σ² + 57·ε_wall/σ² (+ 57·ε_M/σ² from the liq·LJ addition at
liq = 1 — the Д2 additive; the old term 57·ε_B — 44% of the budget at ᾱ = 6 —
left together with the retyping), extension
k_out = 2ᾱ²·ε_B/σ². The force is continuous, the derivative has a kink:
the oscillation is asymmetric, the thermal mean of the position is slightly to the right of r_e —
an **emergent thermal expansion of the lattice** (as in real solids,
for the same reason). The dt budget is computed on the stiff side k_in
at the worst liq = 1 (the validator §3.1.4).

---

## 6. Event conditions

### 6.1 Bond creation (1×/update, head)

```
σ_AB² ≤ r² ≤ 2·σ_AB²                 — the distance window [1.0σ, √2·σ];
                                       pure σ algebra FOREVER (П2)
∧  p16_i < LIQ_FULL  ∧  p16_j < LIQ_FULL — both at T_hi or below; the gates read
                                       the COORDINATE, not the weight (Б′: in the band the weight
                                       is saturated — "weight < 1" would forbid
                                       formation exactly in the ramp-up band)
∧  max(liq_i, liq_j) > 0             — at least one touched by the transition window
∧  count_i < CAP  ∧  count_j < CAP   — the capacity of both sides (symmetrically,
                                       by direct peer reading of partner_count —
                                       the decision of the dynamics session 2026-07-17)
∧  λ_i = 1  ∧  λ_j = 1               — both mature
∧  not bonded (dedup by tag)
∧  δ = ½(1−liq_pair)·(U_WCA(ε_wall,r)
        − U_bond(r)) ≥ 0             — the energy gate of birth
                                       (Б′ §7.2 — the blend weight): δ < 0 → REFUSAL,
                                       δ ≥ 0 → credit; in the band δ ≡ 0
                                       (birth is free — neutrality)
→  mutual-argmin by MIN r² (the nearest candidate; tie-break: the smaller
   partner bond_tag → position bits — the final rule of the dynamics session
   2026-07-17, supersedes the former |r − r_e|), ONE bond per molecule per
   round
```

The window is a filled bowl, not a thin ring: a cold (thermal) approach
spends several updates in a band of width ~0.4σ — it is caught
guaranteed; a ballistic flyby slips between samples — and this
is a feature (an elastic bounce without welding), a natural velocity filter with
a deliberate absence of a velocity check. The top of the window √2σ < the start of the
taper 2.1σ — a bond is always born in the zone of full force (and BELOW
the second radius of the hex 1.944σ: direct formation at the second radius
is impossible, it is populated only by displacement).

**П2 (2026-07-20): there is NO lower energy edge.** The former
ln2 correction of the window floor (r_lo = max(σ, r_e − ln2/α)) is CANCELLED together with
the very notion: protection against a bond with a positive cost is the sign gate δ,
not a radius. The form of δ comes from the mirrored library Д4 (§7.2): the difference
of the booking forms of the unbonded and bonded states at the event point;
the liq·LJ term is continuous across the event and does not enter. Properties of the δ gate:
(1) the confirmation kernel computes both booking forms anyway for the booking —
the gate costs one comparison of a ready number; at r ≥ r_e both WCA parts are
zero and δ = |U_M(r)|/2 > 0; (2) δ is a pure function of the shared bytes (the
same window positions as mutual-argmin) → the verdict is symmetric,
half-records are impossible; (3) at formation the buffers ONLY RECEIVE —
there are no solvency checks or peer reads of e_int.
The context of the derivation (the 2026-08-01 wall retyping): the wall terms of both
sides of the swap are ONE expression with the same arguments, they cancel
bit for bit, δ ≡ −½(1−liq)·U_M·T at any r; Morse is positive at
r < r_e − ln2/α — compressed births are still honestly cut off
by the sign (the threshold is now purely Morse).

### 6.2 Rupture: ONE reaper (Б′; the thermal channel Д3 is dead entirely)

    r² > 6.25·σ_AB² — the geometric cut 2.5σ (package 2-minimal
                      2026-08-01; was 2σ): IDENTICALLY FREE
                      (both booking forms are zeros at 2.5σ: U_W dies at r_e,
                      Morse — with the taper) and UNCONDITIONAL (there is NO
                      user flag; `KernelDataSet::bond_cut` is the internal
                      hygiene of the dump path, not a catalog knob)

The verdict is in the CANONICAL FRAME from the home bits of both ends (В2):
bit-identical on both halves WHEN both resolve. There is no separate reaper
"the pair has melted": a bond in the melt has weight 0 (§5.3),
is physically indistinguishable from an unbonded pair and disperses by diffusion under
the cut. There is NO mechanical criterion (БР-1): the material is perfectly
brittle-elastic — a stretched bond holds up to 2.5σ and snaps; no creep, no
fatigue; cold bonds are immortal.

**THE RECIPROCITY SWEEP** (Ф5; the "sleep versus cut" seam is closed): a pair that
is being pulled apart is cut by the side that still sees the partner in its window;
the sleeping half (a dictionary miss = sleep, not rupture — the letter of Ф2) stays
a corpse and on re-approach would re-arm by a ONE-SIDED force (caught
by the E mirror of bondformation at 4.24 Å). The norm: A RECORD IS ALIVE ONLY WHILE
IT IS MUTUAL — a resolve of a record without its own tag in the partner's row =
a drop (`2_bond_mutual_prune_operation.cuh`, two launches MARK→APPLY over
stable rows behind the launch barrier; a fused check would be torn
by a race with its own write-backs and would break D1). A sleeping corpse (unresolvable)
is legal and powerless — it dies at the first resolve.
### 6.3 The radial map of a bond's life

| r / σ_AB | Event |
|---|---|
| 1.0 | the bottom of the formation window (σ algebra); protection against a bond with a positive cost is the sign gate δ (§6.1), not a radius |
| 1.122 | r_e: the well floor, liq-invariant; depth ε_B |
| 1.414 (√2) | the top of the formation window |
| 1.944 (√3·2^⅙) | the second radius of the hex — INSIDE the cut: displaced bonds live (the destruction channel is deferred — the ladder, step 2-full) |
| 2.1 | the start of the Morse force taper (package 2-minimal 2026-08-01; was 1.6) |
| 2.5 | the cut: T = 0, the record dies at the nearest resolve (was 2.0) |

There is no thermal channel on the map any more (Б′): the melting point is set by the catalog WINDOW
through the weight (1 − liq_pair) — a bond in the melt is powerless and goes away
by diffusion under the cut; the only reaper is 2.5σ (§6.2).

The cadence of 1×/update is legal from the drift budget (0.5·σ_min per update — the same
guarantee as for the Verlet skin): an overshoot past the cut is de-energized by the taper,
skipping over the formation bowl is possible only at ballistic velocities.

---

## 7. The energy ledger

The load-bearing rule (inherited from the energy meter): **the booking U of each term is
the exact antiderivative of the APPLIED force**; all shift constants live
only in the measurement/ledger layer, the force kernels do not see constants.

### 7.1 Booking forms (one library next to the force math)

```
LJ share:    liq·λ·[U_LJ(r) − U_LJ(r_c)]          (truncated-shifted, the meter's rule;
                                                    ALL pairs — there is no filter by bonds, Д2)
wall share:  (1−liq)·λ·U_WCA(r; ε_wall)            (UNbonded; the shifted form of §5.1:
                                                    0 at r_e, continuous — there are
                                                    no phantom steps)
bond kernel: U_bond(r) = U_WCA(r; ε_wall) + U_M(r)·T(r)
                                                   (bonded; the UNWEIGHTED form —
                                                    liq and λ do not enter, Д1/Д6;
                                                    U·T → 0 at the cut continuously;
                                                    the 2026-08-01 wall retyping: the
                                                    kernel's wall = the world's wall, ε_B no
                                                    longer enters the wall)
```

One library of forms for ALL consumers: the P-pass of the energy meter
(u_bond = the unweighted sum of U_bond over the BondList — Д6), the event bookings
(§7.2 — both formulas are assembled from these same forms), the fade booking bake (§7.3).
The tripwire of the identity F = −dU/dr (host mirror, the fieldcore precedent)
makes a silent drift of conventions impossible. The ledger everywhere computes on
the same quantized liq₈ that the force kernels read (the ledger follows
the applied force, not the "exact" liq).

**The lesson of Ф′ §0.1 (a checklist of energy channels, next to the discipline above):
close the 0→1→0 cycle in E_phys, not in E_total.** Moving the physical
booking into an accounting column not read by the dynamics breaks the compensation
of the cycle: switching the attraction on at a distance ≈ free, switching it off in
contact ≈ −max → a rectification of ~½ε̃ per revolution (a perpetual motion machine,
neatly recorded in E_total). The sign arithmetic of the cycle must be run
BEFORE building the machinery; the fade ledger was rejected precisely by this analysis
(the dead-end register — docs/fade_ledger_fix_plan.md §0.1).

### 7.2 Event bookings: ONE mirrored library (Д4)

A transition is paid/credited by the DIFFERENCE of the booking forms at the event point;
the liq·LJ term is continuous across BOTH events and does NOT enter the formulas
(λ = 1 by the maturity gate):

```
Formation: δ = [(1−liq_pair)·U_WCA(ε_wall, r) − U_bond(r)]/2   per side
           δ < 0  →  formation REFUSAL (П2: a bond with a positive cost
                     is not born)
           δ ≥ 0  →  the bond is born, δ is credited to the buffer of each side
           (T ≡ 1 across the whole formation window; after the 2026-08-01 wall retyping
            the WCA parts are identical and cancel at ANY r: δ = −(1−liq)·U_M·T/2 —
            at r ≥ r_e this is the former δ = |U_M(r)|/2)
Geometric rupture (2.5σ):
           cost = 0 IDENTICALLY (both booking parts are zero at the cut) —
           unconditionally free, a booking record does not exist
Thermal rupture: DOES NOT EXIST (Б′ — the thermal channel is dead; the weight of a bond in
           the melt is zero, there is nothing to pay and nobody to pay)
Reactions: the pool pays the bond debt of dying bonds by the same mirrored
           cost formula (E1 mechanics §4c of the design; the mechanics are outside the patch —
           the В7 reject of bonds × reactions lives)
```

Clamping the formation deposit to zero in the prod path is FORBIDDEN (a sign-definite
injection, class E0–E5) — the question is removed by the refusal rule. "Pressure welding"
(storing elastic energy at a compressed birth) is a recorded option of §8:
it in any case requires a separate branch of bond generation, by refusing we
lose nothing that works.

### 7.3 The Δliq booking: the LATCH (Б′ Ф4/Ф5; supersedes the explicit bake Д5)

The explicit bake of variant Г (the target from e BEFORE the payment, the payment moves e away, the next
update catches the front again) rang by construction (λ = −St) and died together with
it. The normative mechanics is the LATCH (`docs/bond_blend_latch_plan.md` §2.6 +
the worklog Ф4/Ф5, where the three defects found by the stands and their closures are recorded):

- **The step cost** S_i = ∂U/∂liq_i — the MEASURED sum of three legs over the lists
  of applied forces: +½λ·U_L over base_pairlist (Д2 — blind to bonds),
  −½λ·U_W(ε_wall) over wall∖bonded, −½·U_bond over FRESH packs (order (б):
  the bake goes AFTER resolve — a sleeping record applies no force and is not
  booked BY CONSTRUCTION). U is linear in liq ⇒ S_i does not depend on liq ⇒
  the latch is solved in closed form.
- **The step** (the INCREMENTAL form — normative; the ratio form of the early records
  steps AGAINST the drive when the guard fires — the defect was found in Ф5):

      liq_new = clamp(liq_prev + (f_liq − liq_prev)/max(1 + St, DENOM_MIN), 0, 1)
      St = S_i/((1−BAND)·c·ΔT),  BOND_LATCH_DENOM_MIN = 0.25 (gain ≤ ×4 to the target)

  For S_i > 0 the root St/(1+St) < 1 kills the ringing STRUCTURALLY; a snap S_i < 0
  (of the first kind) is resolved in several gain-capped updates.
- **INTEGER-FIRST + THE SEGMENT RULE** (the owner's В3 + the Ф5 defect): first
  the integer payment de_q = round(−S_i·Δliq) in quanta of e; the stored liq :=
  f(e after the payment), but NOT beyond the paid segment [liq_prev, liq_new]
  ± the rounding slack of the payment — the clamp cases (the band door, the window edges, the guard)
  would otherwise teleport weight for free (measured: +10k units/record).
- **THE STALL** (the Д10 clamp is DEAD): an unpayable debit pays down to a floor of 1 quantum
  of e (the lazy birth branch is protected by the drain guard "e==0 ∧ liq==0"), liq
  moves exactly by the paid share, the marker BOND_PHASE_STALL
  is INFORMATIONAL (deferred, not injected); the meter column `u_fade_shortfall`
  is a pure tripwire, it must be IDENTICALLY 0.
- **Anchor/deadband** (BOND_PHASE_DEADBAND = 4 u16) gates only the booking.
  The convention of times: events (birth/cut) book the change of composition by
  the OLD liq (fused reads the catalogs directly), the latch books the change of liq by
  the NEW composition — an exact decomposition of the path, there is no circularity.
- **Birth** ("the lazy rule": e == 0 ⇔ the book of birth — a fresh slot
  gets f(0) WITHOUT booking; the drain guard "e==0 ∧ liq==0" distinguishes
  a drained debtor). A hot birth must REVISE the rule, not
  bypass it (the tripwire BOND_BIRTH_HOT remains for the future
  spawn-with-temperature). Two closed revisions of 2026-07-28: **О9** —
  the tunnel T2 commit is a TRANSFER, not a birth (the anchor and the tag travel with
  e_int, the rule is not consulted); **В7** (bonds×reactions) — a reaction
  product is a LEGAL hot birth: the tail's executor writes
  a COMPUTED anchor liq := f(e_deposit) by THE SAME function as the bake
  (`bond_liq_anchor.cuh` — the antiderivative rule), a phantom credit of
  melting does not exist by construction; the guard site PRODUCT is removed.
  The exact gate: bondreact C (an isolated product, liq == f(e) bit for bit).
  The THIRD revision (part B, inheritance): a MUTATION of a node is neither a transfer nor a
  birth, but a RE-ANCHORING: the anchor is recomputed by the window of the NEW type
  (the same f), and the jump of the full mixture (the well parameters + the anchor) is paid by
  the explicit reparam booking of E2b — δ(new) − δ(old) on each surviving
  bond; the lazy rule is again not consulted.

Sharp accuracy gates: bondlatch (the bit-freeze of an isolated step at
St ≈ 4/15/74 + the identity "booked == −Δu_lj" with a remainder of 0.01%),
bondformation D2 (the law "settled-or-converging" on two dumps),
closed NVE (cumulative −762 units/run of the formation scene).
## 8. Summary of the engine's global constants

The boundary: the substance parameters are set by the catalog author (§1); everything below is hardwired
by named engine constants (the doctrine: limits are cheap to raise, everything
hangs on names; a test for exceeding the cap comes with the implementation).

| Constant | Value | Role |
|---|---|---|
| ladder multipliers | 1.0, 1.122 (2^⅙), √2, 2.1, 2.5 (·σ_AB) | the formation window, r_e, the taper, the cut (package 2-minimal; was 1.6/2.0) |
| bounds of c | 0.01 ≤ c ≤ 100 | the validator bar (before fp16 quantization; Q&A-6) |
| WALL_COVERAGE_RADIUS | 1.122·σ_AB + 0.6·σ_min | the wall coverage contract (0.6: the formation top √2σ of the largest pair must fit; static_assert in bond_wca_config) |
| WALL_PARTNERS_LIMIT | 18 (3 packed words) | the capacity of the WCA list (×1.5 for dense media above the ring 8.46) |
| BOND_PER_SITE_LIMIT | 12 | the capacity contract (a ring of 9 + stretched transients; a symmetric refusal + a marker) |
| BOND_COORDINATION_GEOM | constexpr ceil(π/asin(σ_min/(σ_min+σ_max))) = 9 | a formula, not a literal — recomputed when the σ bounds change |
| stiffness bar | 0.04 (hard), 0.01 (clean) | stand calibration of pairstiff |
| ᾱ floor | 5 | the well dies before the taper |
| ledger quanta | e_int 2⁻⁷; energy meter 2⁻²⁴ | existing |
| taper smoothstep | 1 − t²(3 − 2t) on [2.1σ, 2.5σ] | the form of the field's table_outer_taper |
| BOND_BAND_FRACTION | 0.3 | the ramp-up band — the top share of the window with weight 1 (Ф5; test mode BAND = 0 = the Ф4 behavior) |
| P_BAND_BASE | 45875 | the band base in liq_t; weight = min(p16, BASE)/BASE, saturation per site at staging |
| BOND_BAND_MIN_UPDATES | 60 | the guarantee of band transit (two periods of the bond oscillation + a margin); test mode 1 = "no cap" |
| BOND_BAND_CAP | floor(19660/N_MIN) = 327 | the cap of the stored coordinate in the band; floor ⇒ the guarantee is the true minimum |
| BOND_PHASE_DEADBAND | 4 (u16) | the anchor-deadband of booking (the remainder ≤ ±DB per molecule IN TOTAL) |
| BOND_LATCH_DENOM_MIN | 0.25 | the latch denominator guard: gain ≤ ×4 TO THE TARGET (the incremental form — §7.3) |
| (K/P0/P_MAX/MAX_P0/τ_EST/T_EST_MARGIN/CORRIDOR_MIN_LOG/CLAP_VLIMIT_FRACTION) | — | DEAD together with the thermal channel and the estimate validators (Б′, plan §5) |

Recorded options (do NOT do them without a new decision): a universal wall
amplitude ε_w ≥ ε_max (a uniform anti-tunnel); softening the shape of the cold
wall (non-12-6), if the stiffness validator pins down a specific material;
displacement on capacity overflow; a θ-bowl of formation by U instead of the
geometric window (it degenerates into it at a narrow ᾱ corridor;
О5: in v1 — a shelf; the clap validator is gone (Б′) — acceptance changes the
formation statistics = the class "a change of physics = goldens");
(the alternatives О8 died with the thermal channel — Б′);
to build without data from the scenes;
"pressure welding" — storing elastic energy at a compressed birth
(requires a separate branch of bond generation, П2); a sparse pair
override matrix ε_B/ᾱ (its appearance = the appearance of a pair table —
a separate decision of the owner, П3).

Open tails: the anchor scan τ*_engine (an authoring tool — an overnight
scenario, the criterion hexatic/6-coordination by the kinetic T with the
exchange switched off); a replica of the freeze stand on the engine for calibrating
the melt_window of multi-site ones.
