# Bond Links — Engine Integration Design

> **⚠ BANNER Г (2026-07-22): the formula parts of this document are SUPERSEDED
> twice.** (1) All formulas are written in the OLD s-convention (s = 1 − liq) and
> partially converted; (2) more importantly — the liq-BLEND of the bond weight
> ((1−liq_pair)·F_Bond and the whole D3 weight algebra on bonded pairs)
> is SUPERSEDED by the Г decision (fork f4b0e89 → plan
> `docs/bond_variant_g_patch_plan.md`): the bond is BINARY — full
> WCA(ε_B) + T·Morse without liq/λ, liq·λ·LJ lives on top, melting —
> by events (thermal channel). Formula authority — `docs/bond_physics_spec.md`
> (rewritten for Г 2026-07-22). The MACHINERY of this document (storage,
> lists, resolve, cadences, determinism) remains in force.

> **AUTHORING (2026-07-28):** creation and stitching of bond solids
> (SpawnBatch with bonds at birth, BondZone weld, death of CreateBond,
> the "birth vs event" boundary) — a separate concept
> `docs/solid_authoring_design.md`.

*How the bond mechanism (owner's physics doc: `Bond_связи_2.md`) maps onto the
LJPartSim architecture. Status: design sketch agreed 2026-07-10/11; NOT in work.
The ICE milestone does not gate on this — bonds are the next-generation material
system, not a prerequisite. Energy audit 2026-07-15: conservation verdict CLEAN
by construction (piecewise-parametric potential + ledger at the jumps; no
velocity-touching events → no half-step pump class), three bookkeeping holes
fixed in place — forced-cut residual debit (§5), ledger on quantized liq₈
(D3/§3c), Δliq walk universal after D6 (D3c); §7.0 prerequisite fulfilled by
`docs/energy_meter_design.md`. Wall form 2026-07-15: TARGET = variant B
(WCA split, universal ε_w — D3 amendment); variant A (4ε·r⁻¹²) is the
current form and the §8 contracts' referent. Same day: the two-pass split
kernel + ε_w ship UP FRONT as the PRE-STAGE (§7 step 0.5) — one always-on
architecture, identity decomposition while liq ≡ 1. 2026-07-16: list scheme
FINAL = THREE lists (D3 amendment) — wall folded into weighted kernels
(sum invariant), WallList = unbonded × (1−liq_pair) at 1.122σ_AB + 0.5σ_min,
bonded test = sorted merge (Verlet segment ascending BY CONSTRUCTION —
verified in code, named invariant + tripwire), bit-exact identity gate
restored, chemistry on its own list; implementation = owner's 3-phase
plan (storage → lists → forces), planned in a separate session.
2026-07-17: the ORDER inside the Stage superseded the 2026-07-16 chain —
see §4 (the splitter's r-half moves BEFORE chemistry/exchange, the
in-kernel merge becomes the one-time WCAList materialization).*

> **RENAME 2026-07-17 (owner): the phase weight `s` (solidity) is renamed to
> `liq` (liquidity) with INVERSION — `liq = 1 − s`, `liq_pair =
> (liq_i + liq_j)/2 = 1 − s_pair`. liq = 0 ⇔ fully solid, liq = 1 ⇔ fully
> liquid; the scale now RISES with buffer energy (intuitive alignment). All
> formulas in this doc are rewritten in liq terms; historical commit messages
> and older worklog entries may still say s.**
>
> **Same session: the Stage ORDER around bonds is FIXED — see §4 (WallList
> r-half before K0/K1, the liq bake after X1/X2, the bond block after the
> bake, WCAList materialized once, K2 last).**

This doc fixes the ENGINE decisions: storage, identity, lifecycle, cadence,
pipeline placement, determinism. Physics (potential forms, energy balance,
formation/rupture criteria) stays in the physics doc; calibration values are out
of scope.

---

## 1. Core decisions (with rationale)

**D1. No registry — bond records are per-molecule payload (CSR blocks in Domain).**
The molecule is the only persistent entity; everything that must survive
chunk-sort / transfer / paging / save must ride the molecule machinery. A
global registry would need repair after every one of those events; payload
needs none.

**D2. Identity = u32 birth-hash tag, not a sequential ID.**
`tag = hash(birth position bits, spawn CPU-ordinal, layer)` — a write-once
molecule field, a pure function of birth (no counter, no persisted allocator
state, deterministic because spawn is CPU-ordinal-ordered). Tags are NOT
globally unique; a reference only needs to disambiguate Verlet neighbors for
the lifetime of a bond. Collision math: same tag in one neighborhood (~1e-5)
× same substance × both site ordinals × a matching record — vanishingly rare;
consequence is one phantom spring that self-heals via rupture/GC. Sequential
IDs were rejected: exhaustion is a *rate* problem (chemistry mints ~1e5
products/sec in a burning scene), and u64 everywhere is dead weight — the
runtime only ever consumes a 32-bit hash. Current position bits were rejected
as identity: they are a *per-update* identity (reactions, mech rebind); bonds
need a *cross-update* identity, and position is the one attribute guaranteed
to change. Birth-hash IS position bits — frozen at the only immutable moment.

**D3. Potentials: LJ stays the non-bonded world; Morse is the bond well;
the LJ repulsive wall is NEVER phase-WEAKENED** (2026-07-16: under the
three-list scheme the wall travels in (1−liq)/liq SHARES across kernels
that always sum to the full wall — the invariant is a SUM invariant, see
the amendment below).**

> **⚠ BOND WEIGHT SUPERSEDED by the Г decision (f4b0e89 →
> `docs/bond_variant_g_patch_plan.md`, 2026-07-22):** the weight (1−liq_pair) on
> the bond core DIED — a bonded pair carries the FULL WCA(ε_B) + T·Morse (Д1),
> liq·λ·LJ lives on top with no bond filter (Д2). The liq weights below
> remain valid only for UNbonded pairs (LJ/WCA passes).
> Current formulas — bond_physics_spec §5.
- Non-bonded role: existing LJ as-is (the F10 pair matrix plays the physics
  doc's Morse matrix; the r^-12 wall beats Morse's finite core for
  anti-tunneling).
- Bond role: Morse is required. LJ has 2 knobs (ε, σ) for 3 requirements
  (r_e, depth, stiffness) — depth and stiffness are locked together, which
  destroys the calibration freedom (latent heat ε_B/ε_M ~ 2–5 without
  multiplying stiffness into the dt budget). Morse's α is the decoupler.
  One `__expf` in the cold bond kernel is negligible.
- Blending (owner scheme, 2026-07-11; liq terms 2026-07-17): liq lives PER
  MOLECULE (1 byte, liq(E_buf), baked 1×/update) and rides the per-site byte
  lookup the force kernel already reads (the LjTypeLambda idiom; pair-scalar
  combination precedent = min(λi,λj) maturity). The main kernel weights the
  attractive branch of EVERY pair by liq_pair = (liq_i + liq_j)/2
  (universal — see D6 corollary; avg not product so wetting survives); the
  wall is never weakened in sum (2026-07-16). Weighting is a MULTIPLY, not
  a branch — no divergence. The bond
  kernel adds pure `(1−liq_pair) · F_Bond` — no subtraction term (kernel
  packaging updated 2026-07-16: under the three-list scheme the bond
  kernel carries the bonded pair's WALL share too, (1−liq_pair)·(WCA(ε_w) +
  F_Bond) — still no ε-table math and no subtraction; the BLEND FORMULA
  is unchanged). Consequences: (a) cold surfaces lose ALL attraction —
  total non-stick, the old Gaussian-hump goal achieved stronger than the
  physics doc's per-pair λ; (b) a deep-cold
  unbonded straggler cannot be pulled into the lattice (rattler / quenched
  defect) — accepted; add an attraction floor constant only if scenes show
  it; (c) Δliq energy accounting is FRONT-LOCAL: only molecules inside the
  transition window change liq — at the liq bake such a molecule walks its
  Verlet partners and charges the resulting ΔU (bonded and non-bonded terms,
  ALL pair types — the walk is as universal as the weighting itself after D6;
  a same-type filter here would leave cross-type liq·attr changes unpaid —
  energy audit 2026-07-15) to its OWN buffer. The walk evaluates ΔU with the
  SAME 8-bit quantized liq the force kernels consume (the ledger follows the
  APPLIED force — the antiderivative discipline of
  `docs/energy_meter_design.md` §4); exact liq exists only inside liq(E_buf)
  before quantization. Exact ledger, cheap because fronts are thin.

**D3 amendment — wall form (owner decision 2026-07-15): TWO variants stand
documented, the TARGET is variant B.** Both keep "the wall is never
phase-weakened" (as a SUM invariant under the three-list scheme). Carrier
(final, 2026-07-16): the THREE-LIST scheme below + ε_w land as PHASE 2 of
the owner's bond implementation plan — the rest of B's consequences
activate as the liq machinery arrives.

- **Variant A (current form; the §8 contracts below are its record):**
  wall = 4ε_AB·(σ/r)¹² — the TERM split of the fused kernel. The wall under
  a bond costs +ε_M at the well bottom → the force-matching contract, the
  R > 2 exothermicity threshold, the composite-stiffness dt budget.
- **Variant B (TARGET): the WCA decomposition with a UNIVERSAL amplitude.**
  Wall = the LJ repulsive branch at ONE world constant ε_w (validator:
  ε_w ≥ ε_max of the catalog — load-bearing, see below), shifted by +ε_w
  and truncated at its zero-force point 1.122σ_AB; attraction = the
  remainder (carries the pair correction ~(ε_w − ε_AB) inside contact).
  Why B wins:
  (1) geometry is σ-only BY CONSTRUCTION — the wall dies with zero force
  at 1.122σ_AB for every pair, no ε in the hot wall kernel;
  (2) at r_min ALL terms have zero force INDIVIDUALLY → the well bottom is
  weight-invariant trivially — the §8 force-matching contract dissolves,
  naive shared r_e is restored;
  (3) the exothermicity threshold drops R > 2 → R > 1 (the wall no longer
  intrudes into the well bottom);
  (4) anti-tunneling is uniform — ε_w is sized ONCE against
  VELOCITY_LIMIT / m_max; today the weakest-ε pair is the soft spot a fast
  heavy impactor selects;
  (5) physically honest: Pauli repulsion is not proportional to dispersion
  ("repulsion = geometry, attraction = chemistry"); this split is the
  canonical liquid-state decomposition (Weeks–Chandler–Andersen).
  Price, accepted with the decision: a PHYSICS change — goldens regenerate
  with an explaining commit, the calibration chain (fissioncal, exchange
  working points, scene feel) revisits; the dt budget counts the ε_w wall
  curvature for EVERYONE; frozen contacts feel the full ε_w wall (stiffer
  than their liquid one — physically right, solids are stiffer). The
  "weighting never softens repulsion" invariant survives BECAUSE
  ε_w ≥ ε_max: the liq-weighted correction only ever softened the wall
  down toward the pair's true LJ — weighting it away hardens, never
  softens; the bound becomes an F10 validator.
  Algebra note (why coefficient-only universalization was REJECTED):
  A·x¹² − 4ε·x⁶ is still a 12-6 well — a universal wall coefficient,
  r_min = 1.122σ, and depth = ε cannot hold simultaneously (pick 2 of 3;
  today's LJ picks the last two). Changing the FORM (WCA), not the
  coefficient, is what makes σ-only geometry real.

**THREE-LIST SCHEME (owner session 2026-07-16) — SUPERSEDES the pre-stage
two-list split below (kept for history) and the §4 list definitions.**
The wall is FOLDED INTO the weighted kernels; the weights reassemble it
to exactly 1.0 per pair. Memberships and forces:

| pair class | lists | force | visits |
|---|---|---|---|
| unbonded, liq_pair = 1 (gas) | LJ | λ·LJ_full | **1** (= today's kernel ×1.0) |
| unbonded, 0 < liq_pair < 1 | Wall + LJ | wall + liq·attr | 2 |
| unbonded, liq_pair = 0 | Wall | wall (non-stick) | 1 |
| bonded, liq_pair > 0 (front) | Bond + LJ | wall + (1−liq)·Morse + liq·attr | 2 |
| bonded, liq_pair = 0 (interior) | Bond | wall + Morse | **1** |

- **LJList**: liq_pair > 0, bond-blind, ANY r in Verlet range; kernel =
  liq_pair·λ·F_LJ_full(ε_AB) — today's full polynomial × weight; the
  ONLY kernel reading the ε table. At liq ≡ 1 it IS today's fused kernel
  (in-place alias of lj_verlet_list — zero copy).
- **BondList** (from resolve): bonded pairs; kernel =
  (1−liq_pair)·(F_WCA(ε_w) + F_Morse) — σ-only + Morse params, no ε, no λ
  (maturity invariant). The bonded pair's wall share rides here.
- **WallList → WCAList** (2026-07-17: the FORCE list is the materialized
  WCAList — see §4): UNBONDED pairs with liq_pair < 1 at
  r < 1.122·σ_AB + 0.5·σ_min (drift margin is ABSOLUTE, σ_min — owner
  correction); kernel = (1−liq_pair)·λ·F_WCA(ε_w), σ-only. The owner's
  original "cold-unbonded-only" membership had a hole: an unbonded pair
  with liq_pair → 0⁺ (pre-formation window!) got liq·wall → NO wall; the
  (1−liq_pair)-weighted membership closes it — summed wall =
  (1−liq)·wall(WCA) + liq·wall(LJ) = full wall for every unbonded pair.
- **Invariant restated**: "the wall is never liq-weighted" holds in the SUM
  across lists (total wall per pair ≡ 1.0·wall), not per kernel.
- **Identity gate UPGRADED**: at liq ≡ 1 with no bonds, WCA and Bond lists
  are empty and the LJ kernel multiplies today's polynomial by 1.0 →
  BIT-EXACT vs today (IEEE x·1.0 = x) — stronger than the two-pass
  scheme's ulp-tolerance gate. Solid interior: 2 visits → 1; gas: back
  to today's cost — the two-pass overhead evaporates.

**Bonded test in the splitter = SORTED MERGE (verified in code
2026-07-16). ⚠ SUPERSEDED for the HOT PATH 2026-07-17:** the bonded test
no longer runs in any narrow-loop kernel — it runs ONCE, in the WCAList
materialization inside the bond block (§4). At WallList ≤ 18 × bond
records ≤ 12 per site even a quadratic mask is trivial; the sorted merge
below remains the recorded option for that filter, and the ascending-order
proof stays valid — but the named invariant/tripwire is load-bearing ONLY
if the filter chooses the merge. The Verlet segment is STRICTLY ASCENDING
in partner
window index BY CONSTRUCTION — proof chain: (1) partner delta is signed,
relative to the OWN site index (build_verlet_list_operation.cuh:189), so
order comes from traversal, not the format; (2) neighbor chunks are
visited y-outer/x-inner both ascending (ibid.:126–127) and the chunk id
is y·COLUMNS + x (grid_ops.h:31) → chunk ids strictly ascend;
(3) window chunk starts are a prefix sum in id order
(2_build_lj_offsets) → indices ascend across and within chunks; skips
preserve monotonicity. Bond sublists per SITE are sorted by resolved
partner_site at resolve emission (≤12 u16, insertion sort; unique keys →
deterministic) + per-molecule ordinal sub-pointers give the per-site
segment (owner's device). The splitter then runs one forward cursor:
ONE comparison per decoded pair + ≤12 cursor advances per site — the
bonded test is cheaper than the r² the splitter already computes.
⚠ **NAMED INVARIANT (new)**: the Verlet build traversal order IS the
merge's load-bearing wall — any reordering (e.g. "own chunk first")
silently breaks it. Tripwire: debug assert in the splitter that decoded
partner indices ascend.

**Pipeline order — SUPERSEDED 2026-07-17 by the FINAL Stage chain in §4**
(the 2026-07-16 chain "formation → resolve → splitter" is history): the
splitter is CUT IN TWO — the r-half (WallList, liq-blind, bonds included)
runs right after Verlet so chemistry/exchange sit on it; the liq-half
(LJList filter + WCAList) runs after the liq bake, which itself runs after
X1/X2. Formation candidates come from the FRESH WallList (not the master
list). Chemistry/E2 move to the raw WallList (owner 2026-07-16: "it's about
time"). Phase 2 can still land BEFORE bond storage: with zero bond records
the WCAList filter degenerates (nothing to exclude) and the scheme is
complete without bond code.
⚠ THE WALLLIST BUILDER: the owner holds an unrecorded ECONOMICAL scheme
for organizing it — the phase-2 plan author MUST ask BEFORE designing
the splitter's emission (step-0 question; marker carried over from the
superseded pre-stage — it applies to this scheme unchanged).

**PRE-STAGE (owner decision 2026-07-15, SUPERSEDED 2026-07-16 by the
three-list scheme above — kept for history; the THREE-WEIGHT RULE TABLE
inside REMAINS VALID and load-bearing): the two-pass split ships FIRST —
one always-on architecture, no bond code yet.** Rejected alternative:
keep the fused kernel until bonds and switch architectures then — that
breeds two parallel force paths (every future force change done twice,
the dormant path untested and rotting). Instead the production kernel
becomes two loops in ONE launch immediately (the §4 fusion note pulled
forward): per site — walk the WallList segment (repulsion only), then
the AttractionList segment (attraction only); own position loaded once,
both loops accumulate in the same float registers, one warp aggregation,
one encode_accel → quantization is NOT doubled, the D2 contract intact.

Loop read-sets:
- **WALL loop**: partner position + σ_AB + **λ byte** (the LjTypeLambda
  idiom the fused kernel reads today). NO ε table (ε_w is one global
  scalar), NO liq — the universality win lands in the hottest loop. λ is
  NOT excludable (owner catch 2026-07-15): intro-λ exists precisely to
  soften the REPULSIVE blow of spawn overlap — an unramped wall
  catapults every newborn placed over an existing molecule straight to
  VELOCITY_LIMIT.
- **ATTRACTION loop**: position + σ_AB + ε_AB + λ (+ the dormant
  liq_pair multiplier later). Piecewise coefficient: ε outside
  contact, (ε − ε_w) inside — force is LINEAR in ε, so the contact
  remainder is the SAME polynomial; one predicated select on
  r² < 2^(1/3)·σ_AB², no second formula.

The three-weight rule (fixes a recurring confusion):

| weight | semantics | wall | attraction | bond kernel |
|---|---|---|---|---|
| λ (maturity) | birth ramp — softens EVERYTHING incl. anti-penetration (that is its purpose) | YES | yes | no — not needed |
| liq (liquidity) | phase weight — NEVER weakens anti-penetration | never | liq | (1−liq) |

The bond kernel skips λ by INVARIANT, not economy: formation requires
"both mature", and λ never decreases after maturity → BondList carries
no immature pairs by construction.

Gate class (bit-exactness honestly stated): the two-pass kernel is NOT
bit-identical to the fused one — per-molecule float accumulation changes
ORDER (wall entries first), and ε_w-factoring shifts last ulps. This
dies with ANY two-pass layout, an ε-dependent wall included — so the
universal ε_w costs nothing extra in bit terms. Gates: (a) dump-compare
vs the fused kernel at quantum/ulp tolerance, discrepancies confined to
in-contact pairs; (b) golden regeneration in the "identity
decomposition, not physics" class (the e_int-bump precedent); (c) the
two-pass kernel at liq ≡ 1 becomes the NEW bit baseline — every later
rung gates bit-exact against it (the dormant liq hook multiplies by
1.0 = bit-exact; list re-partitions are order-free thanks to the D2
integer accumulation).

⚠ SPLITTER IMPLEMENTATION — ASK THE OWNER FIRST: the owner holds an
unrecorded scheme for organizing the WallList builder ECONOMICALLY.
Whoever writes the implementation plan for this pre-stage MUST ask for
it BEFORE designing the splitter pass (step-0 question, the 4A Q&A
pattern) — do not invent the builder independently.

Cost, accepted: contact partners are visited twice (two position loads)
— at the kernel's ~70/70 mem/compute this is the real bill; estimate
+10–20% on LJInteraction, +5–10% end-to-end; measure by the owner's
rule (ncu Duration, ≥4 runs) and record the number. The loan is repaid
by the first solid scene (solid interiors leave the AttractionList —
the §4 ×4–5 saving). While liq ≡ 1 the AttractionList is an ALIAS of
`lj_verlet_list` (zero new memory); only the small WallList
(r < r_min + 0.5σ = 1.622σ, ~30% of entries) is new. All other
consumers (chemistry NotesPass, E2 exchange, future formation) stay on
the original list until the bond package proper — the pre-stage does
not sprawl. Sequencing: after 4A lands and after energymeter v1 (the
NVE gate watches the split go in).

**Attraction-tail cutoff (owner decision 2026-07-15): MAIN direction =
keep the truncated tail AS IS (the ~0.039 ε/σ force step at r_c stays);
the switch is a RECORDED FALLBACK, not scheduled.** Rationale: the force
kernel runs at ~70% memory AND ~70% compute throughput — the cure's
rsqrt + ~10 FLOPs are NOT free there, and the purchase is purely
metrological: keeping the step costs only (a) a measured, sign-indefinite
(diffusive, √N) noise floor under the energymeter's NVE gate — the
meter's calibration run turns it into a number; (b) a cosmetic g(r) blip
at r_c; (c) micro-heating in very long unthermostatted runs. NOT affected:
stability (the step is 3 orders below the well curvature), momentum
(pair-symmetric evaluation), determinism, bonds/reactions/exchange (all
live at contact ~1.1σ), the τ* anchor and corresponding states (the 2D LJ
literature is itself truncated at 2.5σ — as-is matches the anchors
BETTER than a switch would). The fallback, if the direction is ever
wanted: smoothstep switch on the POTENTIAL (the fields
`table_outer_taper` idiom), t0 = 0.8·r_c = 2.0σ (spares the second
lattice shell at 1.94σ), force = exact derivative T·F − U·T′ (analytic
both ways; U·T → 0 continuously at r_c, which would also supersede the
energymeter's shifted-bookkeeping constant); carrier = the three-list
LJList kernel ONLY (2026-07-16; never today's fused kernel at its 40-reg
ceiling), one golden regeneration together with B's physics change.

**D4. liq ("liquidity") is derived, never stored.** Naming: the physics doc
calls this weight λ; renamed engine-side because λ is taken by the molecule
maturity lifecycle (intro-λ of spawns/reaction products, `lambda_state.h`).
First engine name was `s` (solidity); RENAMED + INVERTED 2026-07-17 (owner):
`liq = 1 − s`, so the scale rises WITH buffer energy — liq = 0 fully solid,
liq = 1 fully liquid. Per molecule:
liq_i = clamp((T_i − T_low)/(T_high − T_low)) from the molecule's E_int
buffer (1-byte field, baked 1×/update); the pair weight is the average,
which equals the physics doc's λ(T_pair) in the linear region. Both halves
compute identical values from identical inputs — symmetric duplication is
self-consistent for free. The only mutable state in the whole system is
record existence.

**D5. Rigid bonds rejected.** A rigid link is a constraint; constraints have no
local implementation (global solver or body merging). Merging breaks the static
type catalog + RADIUS_LIMIT machinery; PBD/SHAKE breaks energy accounting
(projects elastic energy into nothing — incompatible with the integer energy
ledger) and the D2 accumulation contract. True rigidity remains the mech
family's business (few, host-gated, special — axis re-pin is already a
constraint projection). Morse at the dt ceiling is the stiffest link local
physics allows.

**D6. Bonds are UNIVERSAL (cross-material allowed), intra-layer only.**
Owner decision 2026-07-11, deviating from the physics doc's same-type rule —
for universality and simple rules (composites: dirty ice, sediment, concrete).
Both of the doc's reasons for the restriction dissolve here: (a) "materials
must not merge" is enforced by the formation T-window (cold contact never
welds), and a welded composite is not a merge — particles keep their types;
alloys still require chemistry; (b) parameter economy is restored by mixing
rules — default ε_AB = √(ε_A·ε_B), α_AB = (α_A+α_B)/2 over per-material
vectors, plus a sparse per-pair override matrix (F10 pattern; zero entry =
passivation, e.g. noble metals). Differing melting points need NO pair
window logic: per-molecule liq already handles it — an ice–silicate bond
weakens exactly when the ICE side's own liq rises. The storage/resolve/shadow
machinery is type-agnostic; universality costs minus one check in formation.
Corollary: the cross-type exemption from liq-weighting is DROPPED — weighting
is universal too (cold cross-adhesion is carried by bonds now; liquid-on-cold-
solid wetting survives at half strength via the pair average). No type checks
anywhere in the hot path. Bonds
between sites of rigid multi-site molecules inherit bending stiffness through
the body constraint — the central-force floppiness of point-particle chains is
mitigated by using multi-site bricks for structural material.

---

## 2. Persistent layer (Domain)

**⚠ IMPLEMENTED AMENDMENT (2026-07-16, storage package — supersedes the CSR
sketch below; details: docs/bond_links_worklog.md KD-1..KD-3 + step 7).**
The storage landed as **STATIC per-SITE rows**, not per-molecule CSR blocks:
`BondCatalog` (a conditional CONTENT section, [Domain | BondCatalog?]) =
`partner_count[LJ_PER_DOMAIN_LIMIT]` + SoA planes
`partner_tag/partner_ord[LJ_PER_DOMAIN_LIMIT][BOND_PER_SITE_LIMIT]`
(5 B/record; own_ord = the row's site ordinal by construction) +
`bond_tag[mol]` + the ROOT addressing pair `mol_to_sites[mol]` /
`site_to_mol[row]` (owner: Domain = ROM — a paged-out domain must keep its
bonds addressable; the mappings are maintained by the same passes that
reorder content). Records per SITE, capacity structural (row full = the cap);
live records = the canonical row prefix, freed slots re-zeroed (all-zero =
"no bonds" stays literal). The catalog follows the molecule sort/transfer via
`BondConsolidationPhase` (physics/bond/; renamed from BondPreparationPhase
2026-07-17 — the RESOLVE phase took that name) riding both ring preps; the molecular
prep publishes four one-store artifacts (old_to_new, buffer_pos,
arrival_start, pretransfer_count). The "rebuilt every update" lifecycle,
symmetric half-records and D1 discipline below REMAIN as designed; the CSR
offsets/compaction mechanics are the superseded part.

**Per-molecule field:** `bond_tag : u32` (write-once, rides all payload paths).
The ONLY new persistent per-molecule field; gas and brick pay the same 4 bytes.

**Record blocks (CSR):** per-domain flat array; each bond-capable molecule owns
a contiguous block. Capacity is a pure function of the substance type: scales
with site count AND with the σ-contrast of the catalog — a single-site
substance gets its contact coordination ≈ π/arcsin(σ_self/(σ_self + σ_big)),
i.e. 6 for equal sizes but 8–9 when small sites can ring a big one (σ range
2.5–4.4 Å). Bond-capable = property of the substance, NOT of the current
phase — a condensable gas carries slots from birth (it can freeze). Genuinely
non-bondable types get 0.

**Record = 6 bytes:** `{ partner_tag : u32, own_ord : u8, partner_ord : u8 }`.
Site ordinals are 8-bit to keep the 256-sites-per-molecule future open.
Ordinals are stable forever (sites are unfolded per update, but the ordinal
within a molecule type never changes) — ephemeral sites are no obstacle.
Records are SYMMETRIC halves: each side stores its own copy; one bond = two
half-records. Symmetric halves make paging asymmetry a non-issue (each side
sleeps/wakes independently) and fit the engine's one-sided force design.

**Layout lifecycle: rebuilt every update, never repaired.** Offsets = prefix
sums over capacities in canonical post-sort molecule order (the LJ-site
histogram→offsets→scatter idiom applied to a second kind of variable-length
per-molecule data). Rebuild IS compaction: leaving molecules' blocks go into
the transfer package, dead records (last update's ruptures) are not carried
over, live records are packed to the block prefix. No persistent index, no
free lists, no holes. Within-block order is CANONICAL (partner_tag, ordinals)
— required D1 discipline (formation/rupture edits must not introduce
arrival-order into persistent state); bonus: blocks are binary-searchable for
formation dedup ("already bonded to j?").

**REJECTED option (owner 2026-07-16): fully CONTIGUOUS Domain blocks (no
capacity slack).** Honest ledger: the slack tax is ~1/fill of bandwidth on
LINEAR Domain-block passes (dead slots ride the cache lines with the live
ones), but the only such pass is resolve's single 1×/update read (~3
MB/update across the active set — μs class); every HOT consumer reads the
workspace re-pack, which is contiguous anyway (§3, the accepted scheme
below). Contiguity would buy coalescing for that one pass at the price of
complicating all four mutation classes: formation append → scratch +
merge-rebuild, variable-length transfer packaging, a count pass before
offsets. **Accepted equilibrium (owner 2026-07-16): SPARSE Domain blocks /
PACKED workspace** — mutations stay trivial and local on the sparse side,
coalescing lives on the packed side where the hot passes are.

**CONSTANTS & CAPACITY CONTRACT (owner session 2026-07-16).** Doctrine:
premises are sound and limits are CHEAP TO RAISE — the only hard rule is
that everything hangs off NAMED constants; a cap-exceed test ships with
the implementation.

```
BOND_COORDINATION_GEOM = 9    // constexpr FORMULA, not a literal:
                              // ceil(π / asin(SIGMA_MIN/(SIGMA_MIN+SIGMA_MAX)))
                              // = ceil(8.46) at the current 2.556/4.4888 —
                              // recomputes itself if the σ bounds move
BOND_PER_SITE_LIMIT    = 12   // key constant #1 (records per site;
                              // = per-molecule cap for single-site types)
WALL_PARTNERS_LIMIT    = 18   // key constant #2 (3 packed words;
                              // ≥ ceil(1.5 × ring 8.46) — dense-media ×1.5)
WALL_COVERAGE_RADIUS(σ_AB) = 1.122·σ_AB + 0.6·SIGMA_MIN
                              // named contract: every pair that can come
                              // inside 1.122σ_AB before the next build IS
                              // in the list, AND the formation window's
                              // top √2·σ_AB fits (owner 2026-07-17:
                              // 0.5 → 0.6 + the load-bearing assert
                              // (√2 − 2^(1/6))·SIGMA_MAX ≤ 0.6·SIGMA_MIN).
                              // The 1.122 factor is LOAD-BEARING: without
                              // it the largest pair loses 0.55 of the
                              // drift margin
r_bond_cut             = 2.0·σ_AB   (§5, unchanged; the rupture test is r² > 4σ_AB²)
```

Capacity contract (why 12 is enough and what happens at the edge):
- INFLOW is ring-bounded: formation only fires at |r − r_e| < δr → at
  most ~9 simultaneous formation positions (the geometric ring).
- OUTFLOW is guaranteed only at 2.0σ_AB → stretched bonds can transiently
  hold slots while new neighbors enter the ring; the survival annulus
  geometrically fits 16–21 partners, but the state is energetically
  suppressed (a stretched Morse carries ~ε_B and either snaps via the
  stage-2 E_load criterion or pulls back). Realistic peak ≈ ring + a few
  stretched transients ≈ 12.
- At cap: formation is rejected SYMMETRICALLY (published bond-count byte)
  → a missed weld / transient lattice defect that self-anneals — never a
  half-record. Rejection is a LOGGED marker (REACTION_DROP_CAPACITY
  class): if the cap ever binds in real scenes, it is heard, and the
  constant is raised by decision, not by guess. A dedicated cap-exceed
  test accompanies the implementation (owner 2026-07-16).
- REJECTED option (recorded): eviction (cut the most-stretched bond to
  admit a ring newcomer) — self-tuning cap at the price of a new class of
  cross-molecule dual-write events; do not build unless defect data
  demands it.

**Worst-case budget (single-site condensate at max σ-contrast, 2048
molecules):** persistent — blocks 12 × 6 B × 2048 = **147 KB/domain**
(+ 8 KB bond_tag + 2 KB counts ≈ 157 KB); transient (ALL packed by live
counts, §3) — shadow 2 B × ≤24.6K = 49 KB worst, BondList 4 B × ≤24.6K =
98 KB worst, shared u16 offsets 4 KB, WallList 3 words × 8 B × ~1792 =
43 KB, tag dictionary ~20 KB ≈ **~215 KB/domain worst, ~150 KB typical**.
For scale: lj_verlet_list alone ≈ 315 KB/domain. Total memory is
proportional to bond-capable molecules, not to the worst case × everyone.

---

## 3. Transient layer (workspace, one update each)

> **IMPLEMENTED (resolve stage, 2026-07-17 — docs/bond_preparation_plan.md):**
> (a) landed as specced: `BondDictionary` in BondWorkspace, B = 2048
> (`BOND_DICT_BUCKETS`), CSR `bucket_start[B+1]` + `entry_tag`/`entry_mol`
> over `WinH2::MOLECULES_LIMIT`, payload = H2 window molecule index, tag-0
> molecules skipped, entries canonically ordered by (tag, h2 idx) via
> `segment_rank`. (b)/(c) as written are SUPERSEDED for the resolve output:
> the owner's 2026-07-17 decision replaced the 12-bit absolute-index entry
> with the PAIRLIST FAMILY — `BondPairList = BasicPairList<12, dom LJ_LIMIT>`
> (10-bit win_spatial deltas, 2 packs/site, walk_pairlist/PairListWriter
> reuse; valid by the 2.0σ-cut reach argument). The (mol, ord) → H1 site leg
> is the RESTORED full-form `LjDataH1ByMolH2.to_win_spatial` (sentinel
> 0xFFFF). liq₈ baking (and whether a per-pair liq list is needed at all) is
> deferred to the forces stage. MISS = silent skip until rupture lands
> (then the loud BOND_DELTA_OVERFLOW marker). Resolve rides the Stage right
> after the Verlet build (`BondPreparationPhase`, "bond.prepare" record,
> type-1 gate).

**(a) Tag dictionary per window** — a hash map built by counting sort, not
probing: bucket = `tag & (B−1)` (B ~ 1024–2048), then
histogram → prefix → scatter with `segment_rank` (the chunk-sort idiom, key =
tag instead of position) over the window's molecules (own + halo, ~2–3k; the
H1/H2 windows already materialize neighbor domains — no separate
neighbor-domain pass). Lookup = linear scan of one bucket segment (avg 2–3).
O(n) build, O(1) lookup, zero atomicCAS, deterministic layout. Ambiguity rule
(two distinct neighbors, equal tag): match substance type + ordinals; on a
full duplicate take the canonical minimum by (tag, position bits) — never
"first found".

**(b) 16-bit shadow table** — CONTIGUOUS (updated 2026-07-16, the
sparse-Domain / packed-workspace scheme): packed by the SAME live-count
offsets as the compact list (c) — NOT a padded mirror of the Domain
blocks (the first edition's "parallel to the record blocks" carried the
slack into the workspace; superseded). Cell = resolved partner ref: 4b
domain direction + 12b molecule index (PER_DOMAIN_LIMIT ≈ 2048 = 2^11
fits), one reserved value = "not resolved" (sleeping / dead). Sleep state
is never persisted — it lives only here.

**Addressing (shared by (b) and (c))**: one offsets array = prefix sums
over LIVE per-site counts (the histogram→offsets→scatter idiom, third
use); ≤ 24576 records → u16 offsets, ~4 KB/domain. Built at resolve
emission together with the partner_site sort — packing and sorting are
one pass.

**(c) Compact force list** — structural sibling of `LjDataH1ByMolH2`
(`lj_workspace.h`): `DynamicPartitionLayout<molecules_config::PER_DOMAIN_LIMIT>`
CSR grouped by OWN molecules; entry:

```
packed u32: { own_site : 12 | partner_site : 12 | liq : 8 } = 4 B
           (owner 2026-07-16; flags byte dropped — accepted trade)
```

Both site refs are fully resolved WINDOW H1 LJ-site indices — 12 bits
suffice: WinH1 = 8×8 chunks = 100×100 units → LJ_LIMIT =
ALIGN_UP(10000 × 0.3, 256) = 3072 ≤ 4096 (25% headroom). The
`static_assert(WinH1Ops::Cfg::LJ_LIMIT <= 4096)` is LOAD-BEARING: a
density or halo raise must trip it loudly, not wrap the packing.
Deep resolution is legal
because the LJ site layout is update-stable (scatter once in LJ prep;
`UpdateLJPositions` refreshes coordinates in place, indices never move).
Ordinals drop out of the hot entry entirely — positions come straight from
`win_spatial.position[idx]`, torque lever = site pos − molecule pos, the owner
molecule comes from the CSR segment. liq is quantized to 8 bits and BAKED at
resolve time (it changes once per update): the narrow-loop kernel touches
neither buffers nor Domain records. The update-cadence energy balance
consumes the SAME quantized liq₈, never the pre-quantization float — a ledger
on exact liq against forces on liq₈ diverges by O(Δliq_quant·U) per refresh,
systematically (energy audit 2026-07-15; the antiderivative rule of
`docs/energy_meter_design.md` §4 applied to liq).

Emission is by CANONICAL RANK (counts from resolve + prefix sums + the
inherited canonical block order) — explicitly NOT an atomic-append compaction
(the D1-forbidden arrival-order class, cf. the `collision_verdict` comment in
`lj_workspace.h`). Lifetime: resolve → end of narrow loop; overlaps
`lj_verlet_list` and the collision scratch — owns its slot, no unions.

**Why a compact list at all:** it is read 10× per update (narrow loop); idle
slack threads would be paid tenfold, the dense list is built once. The shadow
alone would suffice for a 1× consumer.

---

## 4. Pipeline placement & cadence

**FINAL Stage chain (owner sessions 2026-07-17 — supersedes the 2026-07-16
"formation → resolve → splitter" order AND the in-kernel merge bonded test).**
The splitter is CUT IN TWO: the r-half (liq-blind) runs early so chemistry
sits on it; the liq-half runs after the exchange so liq is fresh THIS update.

```
molecules prep       : consolidation rides it (catalog follows the sort) — Settle
lj prep + verlet     : (unchanged) — Prepare; then the Stage:
WallList (r-half)    : ONE pass over the fresh Verlet list — keep r <
                       WALL_COVERAGE_RADIUS; bonds INCLUDED, liq-blind.
                       THE chemistry list (K0/K1, E2, formation candidates;
                       solid heat conduction + solid-state chemistry ride it)
K0/K1 → X1/X2        : chemistry pairing + buffer exchange ON WallList
liq bake             : per-molecule liq(E_buf) → per-site H1 window byte
                       array (LjTypeLambda idiom; loads into force-kernel
                       shared). THE SNAPSHOT POINT: liq is born HERE, once,
                       and frozen to the end of the update — every consumer
                       below reads this bake. Tail deposits (E2′) land in
                       the NEXT update's bake (unavoidable, accepted)
LJPairList (liq-half): filter the Verlet list IN PLACE — drop liq_pair = 0
                       pairs (solid interior vanishes as a class); kernel
                       weight liq_pair·λ·LJ_full
formation (1×/update): notes pass — candidates from the FRESH WallList,
                       the §4b FINAL rules (r² window [σ², 2σ²], liq,
                       capacity, maturity, dedup) → argmin r² notes;
                       confirm/append rides the fused resolve kernel →
                       force + energy the SAME update
bond prepare (1×)    : dictionary → RUPTURE PRUNE (r_bond_cut + stage-2
                       criterion; symmetric halves, buffer debit; methodology
                       — separate session) → packs (BondList) built on the
                       THINNED catalog → WCAList = WallList − (liq_pair = 1)
                       − (bonded pairs); new bonds are already excluded,
                       ruptured pairs re-enter WCA automatically
K2 decision          : LAST — REQUIREMENT, not accident: the future
                       bond-debt gate (Σ (1−liq)·|U_Bond|) must see the
                       catalog AFTER prune + formation
narrow loop ×10      : LJ kernel (LJPairList, liq_pair·λ·LJ_full) + WCA
                       kernel (WCAList, (1−liq_pair)·λ·WCA(ε_w)) + bond
                       kernel (BondList, (1−liq_pair)·(WCA(ε_w)+Morse)) —
                       superposition, one-sided, encode_accel; liq from
                       the baked shared array
```

Sequencing notes (2026-07-17):
- **Meter**: the raw Verlet list DIES at the in-place filter — the
  measurement group stays right after the Verlet build (its current slot,
  untouched lists) until the recorded u_wall/u_attr P-pass adaptation.
- **WallList coverage of the formation window is LOAD-BEARING**
  (owner 2026-07-17): WALL_COVERAGE_RADIUS = 1.122σ_AB + **0.6**σ_min +
  `static_assert((√2 − 2^(1/6))·SIGMA_MAX ≤ 0.6·SIGMA_MIN)` — fires if
  the σ bounds ever widen (margin today: up to σ_max ≈ 5.25 Å).
- Positions are Stage-constant (X2 touches velocities only) — WallList
  built before the exchange is position-fresh for formation after it.
- In-place LJPairList is a POINT OF NO RETURN for raw-Verlet consumers:
  chemistry/E2 must already sit on WallList in the same package; the
  lj_verlet_list consumer INVENTORY (grep) is step 0.
- A bond formed at Stage cannot rupture the same update (r_e → 2.0σ needs
  > 0.5σ drift) — recorded as a checkable consequence, not an assumption.

| job | cadence | why |
|---|---|---|
| block rescatter (consolidation) | 1×/update | rides the prep it already lives in |
| dictionary + prune + packs + WCAList | 1×/update | identity; slots stable until next prep; **rupture EVERY update is load-bearing** (10-bit delta encodability + zombie kill before Morse saturation) |
| splitter r-half (WallList) | 1×/update | fresh spatial layout — new arrivals included |
| splitter liq-half (LJPairList) | 1×/update | liq frozen from the bake + drift budget → classification exact until next build |
| **force evaluation** | **every integration** | **cold ≠ slow**: frequency = √(k/m), temperature only sets amplitude; leapfrog needs dt·ω < 2 at ANY amplitude. A once-per-update force caps stiffness ~×100 (jelly) or pumps energy — undersampled bonds SELF-HEAT → T_pair rises → liq rises → the solid melts from numerical error |
| liq bake | 1×/update (after X2) | slow quantity; the single-snapshot invariant above |
| formation (notes + confirm) | 1×/update (owner 2026-07-17; the 1×/K stride dropped) | cheap r²-algebra gates; one WallList walk — re-stride is a recorded option if ncu ever shows it |

**Bond-block phase windows — the BAKE invariant (SIMPLIFIED 2026-07-17;
supersedes the 2026-07-16 two-window form).** With formation AND rupture
both living in the Stage bond block, the catalog has ONE mutation window:
```
WRITE window (catalog):  Stage bond block (formation append + rupture
                         prune) + prep (rescatter, transfer) + tail
                         (reaction kills via the executor, §4c)
READ window (catalog):   bond prepare — reads AND prunes; the only reader
WORKSPACE BAKE:          bond prepare → end of narrow loop
                         (consumers: WCAList filter, bond kernel)
liq SNAPSHOT:            born after X1/X2, frozen to end of update;
                         every liq consumer sits after the bake point
```
No overlap BY RING CONSTRUCTION: mutations happen inside or strictly
before the phase that reads, in launch order — the bake cannot go stale,
and there is no synchronization to get wrong. When the bond package lands,
record this as a cache-validity row in the constitution (phase_contracts).

**Solid-interior LJ offload — the list split (owner requirement; this
section RESTATED 2026-07-16 to the final THREE-LIST scheme — the
authoritative spec is the D3 amendment).**
Two facts make a build-time classification EXACT for the whole update: liq
is frozen per update (born once at the mid-Stage bake, §4 chain), and max
relative drift is 0.5σ per update — the same guarantee the Verlet skin
itself stands on.
Nobody can reach the wall (1.122σ_AB) without appearing within
1.122σ_AB + 0.5σ_min at some build. The BUILDER STAYS UNTOUCHED (owner
decision): a post-build SPLITTER pass rereads the finished list (its own
full decode + r² pass) and emits the lists — data not branches, zero
divergence; the bonded test rides the sorted merge (D3 amendment).

Scope rule made explicit here: **liq weights ONLY the LJ attractive branch
(and, via the fold, the wall SHARES — never the wall's SUM). Coulomb and
gravity are NEVER liq-weighted** — a frozen ionic solid keeps its
electrostatics. Coulomb is NOT a consumer: it runs on its own charge list
(owner correction 2026-07-11). While liq ≡ 1 the LJPairList is an in-place
ALIAS of `lj_verlet_list` (zero copy); only the small WallList is new memory.
Adoption prerequisite stays: INVENTORY every consumer of `lj_verlet_list`
(grep, not memory) and assign each an explicit source — current
assignments (2026-07-17): WCA force → WCAList; LJ force → LJPairList; bond
force → BondList; formation → WallList (liq/δr gates inline, 1×/K);
chemistry NotesPass + E2 exchange → the raw WallList (covers ALL contacts
incl. bonded — solid heat conduction and solid-state chemistry ride it);
Coulomb → its own charge list.
liq discipline: liq is a BAKED snapshot — born once after X1/X2 (the §4
chain), constant until the next bake; tail E_buf deposits reach liq with a
one-update lag. Precedent for the latch style: intro-λ's LambdaTick
(`lambda_state.h`) — liq is a second tenant of the same freeze idea, with
its bake point mid-Stage instead of the prep.

Governing principle (owner, 2026-07-11; kernel packaging updated
2026-07-16): **superposition of monomorphic force lists**. The total pair
force is the SUM of contributions from every list the pair belongs to —
term-for-term the D3 blend (wall + liq·attr + (1−liq)·Bond); the wall
arrives in (1−liq)- and liq-shares that always sum to 1.0. Thresholds are
per-pair (σ_AB units, from the same table as ε). The final memberships and
kernel formulas — the THREE-LIST table in the D3 amendment:

1. **WCAList** (WallList minus liq_pair = 1 minus bonded; materialized in
   the bond block, §4) — UNBONDED pairs with liq_pair < 1 at
   r < 1.122σ_AB + 0.5σ_min. Kernel: (1−liq_pair)·λ·F_WCA(ε_w) — σ-only,
   no ε table.
2. **LJPairList** (liq-half of the splitter; in-place alias of the master
   list while liq ≡ 1) — pairs with liq_pair > 0, any r in Verlet range,
   bond-blind. Kernel: liq_pair·λ·F_LJ_full(ε_AB) — today's fused
   polynomial × weight; the ONLY ε-table reader. At liq ≡ 1: today's
   kernel × 1.0, bit-exact.
3. **BondList** (emitted by resolve) — bonded pairs. Kernel:
   (1−liq_pair)·(F_WCA(ε_w) + F_Morse) — the bonded pair's wall share
   rides here; σ-only, no λ (maturity invariant).

Non-bonded liq_pair = 0 pairs beyond contact range exist in NO force list —
force identically zero (the solid-interior saving; they DO sit in the raw
WallList for chemistry). A contact gas pair sits in LJPairList alone
(today's cost); a solid-interior bonded pair sits in BondList alone; a
melting-front bonded pair sits in Bond + LJ; a warm unbonded pair in
WCA + LJ — every combination reassembles the D3 blend exactly (per-pair
visit table in the D3 amendment).

Register note: the LJ kernel is today's fused kernel with one extra weight
multiply (`ptxas -v`; today 40 regs / 0 spills); wall and bond kernels are
lean σ-only loops.

Rupture continuity is automatic: a ruptured pair leaves BondList and, by
the same liq/r predicates, enters WCA (+LJ if liq_pair > 0) at the same
update's WCAList materialization (the filter runs after the prune) —
anti-penetration never gaps.

**Partner-count correction (owner, 2026-07-11): 6 is NOT the cap.** σ spans
2.5–4.4 Å across the catalog; a big site ringed by small ones has
contact coordination ≈ π / arcsin(σ_small/(σ_big + σ_small)) ≈ 8–9 at the
current contrast (vs 6 for equal sizes). Consequences (final numbers
2026-07-16, §2 constants): WALL_PARTNERS_LIMIT = 18 (3 packed words/site —
the ×1.5 dense-media coefficient over the 8.46 ring, list membership is
RADIUS-driven per WALL_COVERAGE_RADIUS, not top-N); BOND_PER_SITE_LIMIT =
12; the persistent worst case is priced in §2.

Plus the BondList (§3c). Interior solid site: today ~15–19 partners × full
LJ; after — ~6 bond entries carrying wall+Morse in ONE visit (better than
×4–5; fluid and boundaries unchanged — gas reverts to today's exact cost).
Second/third-shell liq=0 pairs (~2σ) exist in NO force list — their force
is identically zero all update (universal weighting, D6).

Check item for adoption: the chemistry/E2 OWN list (2026-07-16) must cover
ALL contacts including bonded (solid heat conduction, solid-state
chemistry); the vanished second-shell liq=0 pairs never win an argmin
pairing over the first shell, but verify on the reactions smoke. A future
bigger win (sleeping islands: settled solid interiors pinned like frozen
skin until a wake event) is out of scope.

Forces are one-sided by design (NEWTON_LAW removed): each half-record applies
force+torque to its OWN molecule only; symmetry is guaranteed by both sides
evaluating the same U(r) from the same (sign-flipped) vector; accumulation via
`encode_accel`/`encode_ang_accel` int fixed-point (D2 untouched). Double
force evaluation per pair is the same price the LJ kernel already pays.

---

## 4b. Formation (birth of bonds)

**Gate** (replaces the physics doc's T_pair-average window — the average
creates flypaper in a universal-material world):

**FINAL RULES (owner 2026-07-17 — squared-σ algebra; SUPERSEDES the
δr/r_e window below and in the older records; full detail:
docs/bond_dynamics_plan.md §0):**

```
σ_AB² ≤ r² ≤ 2·σ_AB²                     — distance window [1.0σ, √2·σ]
∧  liq_i < 1  ∧  liq_j < 1               — nobody fully melted
∧  max(liq_i, liq_j) > 0                 — someone in the transition window
∧  count_i < BOND_PER_SITE_LIMIT ∧ count_j < …   — capacity both sides
                                           (peer partner_count[row] read directly;
                                            the published window byte is NOT needed)
∧  λ_i = 1  ∧  λ_j = 1                   — both mature
∧  not already bonded                    — dedup by own-row tag scan
→  mutual-argmin by MIN r² (nearest); ties → smaller partner bond_tag →
   smaller position bits; one bond per molecule per round
```

Cadence: 1×/UPDATE (the 1×/K stride is dropped; δr, r_e and
FORMATION_STRIDE_K are dead constants). NO skin exclusion (owner: skin
pins motion only — buffers live, liq honest; a paged-out bond with skin
is the §5 sleeping seam by design). Coverage:
WALL_COVERAGE_RADIUS = 1.122σ_AB + 0.6σ_min with
static_assert((√2 − 2^(1/6))·SIGMA_MAX ≤ 0.6·SIGMA_MIN). Rupture:
r² > 4σ_AB², liq does not participate; dictionary miss = sleep.

Scenario audit: liquid freezing → welds; two cold bodies pressed → never
weld; hot gas on a cold wall → never welds (no flypaper — the ICE working
gas cannot plate onto the cylinder); vapor cooled into ITS window at a
deep-cold substrate → condenses/frost grows; impact/friction heats a cold
interface into the window → friction welding, emergent; annealed regions
re-attach rattler defects. Formation has NO kinetics of its own — the
condensation latency (a hot arrival must cool into its window) is entirely
the E2 exchange's business; the gate reads one latched byte. No velocity
check (physics-doc stance kept): a fly-by weld gets one update of spring tug
and dies at the next resolve (E_load or forced cut).

**Mechanics** (updated 2026-07-17 — the §4 final chain + the final
rules above): candidates come from the FRESH WallList (built this Stage,
liq-blind, new arrivals included — the r-half runs before the exchange);
the gate cascade runs cheap-first (r² window → liq → capacity → λ →
dedup). Two-phase by necessity (mutual-argmin needs a barrier): a NOTES
pass (argmin r² per own site → note into the row's HOME plane, sentinel
init rides the dictionary launch) + CONFIRM/APPEND inside the fused
resolve kernel (peer-note read, exact capacity re-check on the staged
row, append canonical). Full coordination (6–9) accumulates over rounds —
not rate-limiting next to the exchange τ (33–103 updates). Formation
writes land BEFORE the resolve packs → force + energy the SAME update.

**Cross-domain symmetry — one NEW requirement.** Both domains compute the
identical mutual-argmin from window data (both molecules' contacts lie
within the H1 halo) and each writes its OWN side's half-record — no
cross-domain writes. But the capacity gate breaks symmetry unless the
partner's slot count is visible: a one-sided capacity reject would create a
one-sided record → one-sided force → momentum violation. Fix: publish a
**bond-count byte into the windowed per-molecule data** (next to liq, same
machinery). With it the whole decision is symmetric-computable and halves
are always consistent.

**Energy** (differs from the physics doc, because the liq·LJ_attr
reduction is liq's business and happens independent of bonding):

```
ΔU = (1−liq_pair) · U_Bond(r)  < 0   →   −ΔU/2 into each buffer (quantized, exact)
```

Latent heat ≈ (1−liq_pair)·ε_B per bond. The self-limiting loop is intact:
released heat warms buffers → liq rises → newer bonds weaker and the gate
closes from the hot side → the freezing front waits for heat transport.

### Window placement & width (owner decision 2026-07-15 — SUPERSEDES the
### physics doc's "free choice above the LJ condensation point")

**The window is NOT free.** Clean lattices require order-then-lock: the LJ
dynamics packs the dense liquid near its freezing point, bonds merely
ratify the order. The morphology scale by T_high vs the LJ freezing
temperature: T_high ≫ T_freeze → welding on first contact = DLA-class
aggregation (fractal snowflakes, dendrites, glass); T_high ≈ T_freeze →
condense → order → weld = annealed crystal; window far below → clean too,
but with a dead band of unbonded "solid" in between. Quantitative anchor:
the 2D LJ liquid exists only in a NARROW band — triple point ≈ 0.40,
critical ≈ 0.51 ε/k_B (point particles, ~2.5σ cut) — so "above
condensation" and "level with freezing" are ~20% apart: the target zone
was always ~0.3–0.45 ε, there was no freedom to lose. Corroborated by the
bond_calib freeze stand (2026-07-11): the productive band is the LOW edge
of a window placed by the old rule.

**Parametrization (kills per-material tuning): the window is DIMENSIONLESS,
scaled by the pair ε.** LJ has exactly one energy scale, so every phase
line obeys corresponding states: T = τ·ε/k_B with universal τ. Catalog
stores GLOBAL constants (τ_hi, τ_lo); per-material windows are derived:

```
T_high = τ_hi · ε_M,   T_low = τ_lo · ε_M      (τ_hi ≈ 0.9·τ*_engine)
```

Every new substance gets a correct window with ZERO runs; an F10 ε
override moves the pair's window automatically (same logic as R = ε_B/ε_M
for depth). The window lives in BUFFER-temperature units through the
standard thermometer mapping (D4 reads T_i from E_buf).

**The one measured constant: τ*_engine (the anchor scan) — measured
KINETIC, decoupled from c (owner concern resolved 2026-07-15).** The
freezing point is a property of the LJ TRANSLATIONAL subsystem (buffers
never enter the LJ forces); the c knob lives in the THERMOMETER, not in
the physics. Role split:

- **Anchor**: ONE automated scan on a reference single-site substance
  around 0.4ε, order criterion vs the KINETIC temperature (hexatic /
  6-coordination fraction from dumps — cheap), exchange off or ignored →
  τ*_engine is independent of c and β by construction. Engine deltas that
  make the literature 0.40 untrustworthy to tens of percent (the 2.5σ
  unshifted cut, rigid multi-site rotation, the variant-B wall) are
  exactly what the scan absorbs; re-anchor once after variant B. KTHNY
  dislocation-unbinding from T=0 lattice sums (k_B·T_m = K·a²/16π)
  overestimates ×1.5–2 — scan seed, not a substitute.
- **Thermometer**: c enters as a KNOWN multiplier when the per-type window
  table is built — the exchange's equilibrium convention is equipartition
  with weight c, stationary buffer share c/(2+c); at the working c = 10
  this predicts 0.833 with ZERO free parameters against the measured
  0.83–0.86 (betascan stands) — the convention is data-confirmed. So:

  ```
  E_high(type) = τ_hi · ε_M · c_type      (E_low likewise)
  ```

  Free in the hot path: liq(E_buf) is per-type anyway and bakes 1×/update
  — c_type folds into the same precomputed boundary table, zero new
  mechanics. F10 ε overrides and per-substance c both propagate.

  Check items (verification, NOT calibration): (a) the share curve f(c) =
  c/(2+c) at 2–3 values of c on the existing betascan-class stand — must
  land with no fit; if the exchange convention turns out non-per-DOF
  (per-pair-radial), f(c) changes FORM but stays analytic from design
  §4.2; (b) rotational bookkeeping — 2/(2+c) vs 3/(3+c) (the measured
  0.85–0.86 sits slightly above 0.833; the same check resolves it).

  Honest caveat: at a freezing front the thermometer is DYNAMICALLY out of
  equilibrium — latent heat lands in buffers first (the 1:c:c split) and
  equilibrates over τ_exch ~ 30–80 updates, so a fast quench reads
  "hotter" than kinetic locally. This tightens the effective Stefan
  throttle (front stalls earlier — favorable for clean growth) and does
  NOT move the anchor.

**Width = the Stefan number, computable from the catalog with no runs.**
ΔT = T_high − T_low sets the growth REGIME, and the knobs are already in
the design:

```
St = latent heat / (heat capacity · ΔT) = (R−1)·ε_M / (c · ΔT)   (variant B;
                                           (R−2)·ε_M under variant A)
```

St ≫ 1: the front self-throttles on heat transport → slow clean growth;
St ≪ 1: avalanche quench → defects and glass. Target St ~ 3–10; τ_lo
follows from τ_hi and the chosen St in one line of arithmetic.

## 4c. Reactions × bonds — INHERITANCE (identity = the lattice node)

> **STATUS 2026-07-28 — the INHERITANCE package IS the norm**
> (`bond_inheritance_plan.md`, implemented; supersedes both the part-A
> interim gate «bonded ⇒ nonreactive» AND the original «a tag never
> survives a type change» contract of this section).

**Contract: identity = the lattice node.** The canonical FIRST-PER-RULE
reagent (`ReactionRuleGpu.reagent_a`; same-type ties by the strict total
order) INHERITS: it MUTATES IN PLACE into the first product — slot, tag,
bond rows, position and tracked_id are KEPT, only the type (and its
derived parameters) changes. Because bond records are TAG-ADDRESSED, every
partner half stays valid with ZERO row edits — iron stays iron, rust stays
in the lattice. 2→1: the other reagent DIES paying the rupture debt
(below); 1→2: the parent inherits into product A, product B is born at the
full pair separation; 2→2: both nodes mutate in place, symmetric execution
across seams. Momentum is per-node (v′ = v·m_old/m_new; 2→1 keeps the
momentum-exact capture), kinetic re-scale losses are booked by the pool.
The mutation re-anchors liq by the new type's window and books the full
blend re-parameterization Δ = δ(new params, new liq) − δ(old params, old
liq) per surviving bond (E2b; half shares when both ends mutate). λ never
enters the bond forces — the one-step force jump is bounded by the
validator's Δσ cap (`BOND_INHERIT_SIGMA_CAP`, stand-calibrated). v1
restriction: single-site participants (in-place mutation with a different
site count would corrupt the row space; the site-exchange generalization
is the recorded future).

The DYING side's cleanup rides the unified death channel (solid authoring
§7): dead-marked in the tail, its OWN tag published as the obituary, the
partners' halves dropped THE SAME UPDATE by the BondDeathDrop pass after
the trailing consolidation (owner, "variant 1": BondWorkspace carries
nothing across update boundaries — obituaries are consumed and cleared
inside the update that published them).

**Energy («kill them properly» — implemented):** removing the DYING side's
bonds swaps each pair's cold channel back — the cost is the full pair value
`2·δ = (1−liq_pair)·(U_wall − U_bond)(r)` per live bond
(`bond_event_delta_per_side`, counted once by the dying side; the partner
half dies free — already paid). The E2b ledger pass debits it from the
INHERITOR's e_int (the event's bank), computed at old state via the stashes;
an unpayable remainder floors at 0 with the loud BOND_REPARAM_SHORTFALL
(the POOL_NEGATIVE class, kept rare by the Δσ cap). Mutating survivors pay
only the re-parameterization delta, not the removal.

**Reaction-gate extension (the gift — implemented):** the DYING side's debt
joins the K2 energy requirement — `rel_KE + pair_e_int ≥ max(Ea, −ΔE) +
debt` (2→1 only: a 2→2 fusion kills nobody, no debt; fission's parent
inherits). Cheap: the degree pre-check keeps gas chemistry free; the full
walk (seam-symmetric: the dying side's home frame + the window-independent
duplicate tie-break, `bond_dict_lookup.cuh`) runs only for bonded dying
candidates. Emergent physics for free, PROVEN on the stand (bondinherit
C/D): sublimation heat enters the activation — a cold gas cannot etch the
lattice, a fast one can; edges before interiors — solid fuel burns from
the surface.

**Products**: the inheritor keeps its bonds (rust stays in the lattice);
BORN products (fission B) arrive bondless with a fresh tag → the formation
gate keeps them loose until cooled; cooled in place → formation re-welds,
the hole ANNEALS; escaped → a vacancy remains. Skin never interacts (no
reactions there). Known transient: the published bond-count may include
dangling halves for one K-round (published before resolve) — a
phantom-count refusal of one new bond, self-heals next round.

## 4d. Bonds × mech objects

**Axis/pin: standard behavior, zero changes (verified).** Bond force is an
ordinary encode_accel writer → AccelExchange shares it between twins exactly
like LJ contact forces today. Tags are per-twin (layer is in the birth
hash), bonds are intra-layer, rebind-by-position-bits is untouched, record
blocks ride payload, mech.json and bond payload don't intersect. Twins weld
to their own layers independently (separate buffers → separate s). Welded
axis = emergent seized bearing; a pin can be WELDED into the crank ring
instead of held by LJ geometry (stronger joint). Scene hygiene: give mech
substances bond capacity 0 (or a window far below scene temperatures) where
welding is unwanted — per-substance choice, no engine change.

**STATUS 2026-07-28: О9 LIFTED — bonds and mech now coexist.** Implemented
exactly as prescribed below, plus one thing this section did not foresee: the
jump must also CARRY the molecule's bond payload. The receiver's tail slot is
zero-filled, so an arrival would otherwise read tag 0 (never bondable again —
killing the "tunnel the dust, it re-welds" workaround) and liq 0 against its
own hot e_int (a phantom melt credit on the first bake — the Ф′3
BOND_BIRTH_HOT tripwire fired at exactly this site). Hence: T1 refuses bonded
molecules (below), T2 copies `bond_tag` + `liq` into the destination catalog,
and the tunnel stops counting as a BIRTH at all — it is a TRANSFER, the same
statement the cross-DOMAIN transfer already makes with `BondTransfer`. That
is this package's answer to spec §7.3 ("lifting О9 MUST revisit the lazy
birth rule").
Mech DECAY keeps the leak named below, by owner decision (2026-07-28):
ACCEPT it, but never silently — `MECH_BONDED_REMOVAL` is pushed at the
removal site. Note that it cannot fire today: mech payloads are content-
spawned and therefore TAGLESS, and formation requires both tags != 0 — so a
mech payload cannot weld at all yet. Giving spawned molecules birth tags is a
separate decision; the marker is already waiting for it.

**Tunnel: ONE mandatory gate.** A bonded molecule jumping layers leaves its
partners' halves to die by resolve-miss (symmetric, no one-sided force —
phase order covers it), but the bond wells' energy Σ (1−liq)·|U_Bond| would vanish
UNACCOUNTED (a ledger leak of exactly the class the E0–E5 tripwires hunt),
and the physics is wrong (free tearing out of a lattice, cross-layer).
Fix for stage 0: **bond-count > 0 → tunnel refuses** (one byte check in T1
weigh — the byte is already published for formation). Interim workaround is
already legal: grind the lump (honest rupture bookkeeping) → tunnel the
dust molecule-by-molecule → it re-welds via formation when cooled.

**Future path — CLUSTER TUNNELING (designed, not scheduled).** Transfer the
whole bonded lump atomically. Key insight making it cheap: internal bonds
survive the jump FOR FREE — records are tag-based payload; once all members
arrive, the new layer's resolve finds everyone and the seams stay alive
with zero bookkeeping. External bonds don't exist by definition (lump =
connected component; its boundary IS the bond boundary) — the transfer is
energy-clean identically, nothing to tear, nothing to account. The "solver"
is a bounded label propagation, not physics: (1) T1 candidate with bonds →
expand component by min-tag propagation over bond records, K iterations,
size cap N_lump ~ 16–32 (bigger → refuse; walls don't tunnel); min-tag is
order-free → deterministic. (2) ONE draw per component from the canonical
representative (min tag), mass-weighted |a|. (3) T2 commits all members in
one update, all-or-nothing target overlap test. (4) Components straddling a
domain boundary → refuse this round (the only genuinely nasty part is an
atomic cross-domain commit — don't build it; the lump drifts and retries).
Runs at tunnel cadence for bonded candidates only — asleep almost always.

Consistent with the layer constitution: solids couple across layers only
through mech objects — and, in the future, as whole tunneled lumps.

**Mech decay (DYING removal):** the dying twin's bond wells also vanish
unaccounted — rare, bounded. Route through the SAME buffer debit as the
forced cut / reaction path (audit 2026-07-15: the debit mechanism exists
for those anyway — reuse, don't fork); a bare log marker is the fallback
only if the removal site cannot reach the buffers.

## 5. Survival protocol

One rule, three faces (Verlet-drop ≡ resolve-miss ≡ missing mirror — the
invariant is implementation-independent):

- **Alive**: record resolves; force flows.
- **Separated**: forced rupture at `r_bond_cut = 2.0σ`. Needed because the
  energy criterion can never fire under slow stretching (Morse saturates at
  ε_B → zombie bonds); the forced cut is pair-symmetric (both sides see the
  same r → synchronous drop, no communication). Energy (audit 2026-07-15):
  "≈ flat at 2σ" is NOT zero — removing the record raises the pair potential
  by (1−liq_pair)·|U_Bond(r_cut)|, a SIGN-DEFINITE injection (every cut adds
  energy from nowhere); cyclic-load scenes (vibration, grinding, an
  oscillating melt front) turn it into a linear pump — exactly the E0–E5
  tripwire class. The residual is analytic at cut time → MANDATORY debit
  (1−liq_pair)·|U_Bond(r_cut)|/2 from each side's buffer (the formation credit run
  backwards; the unsigned-buffer clamp + marker applies as everywhere).
  Radius budget: max relative drift 0.05σ/step ×
  10 narrow iterations = 0.5σ between Verlet rebuilds ⇒
  `r_bond_cut + 0.5σ ≤ Verlet coverage` (2.0 vs 2.5σ cut holds).
- **Partner absent from the active world**: resolve-miss.
  - Molecule in FROZEN SKIN → **sleep**: shadow cell = invalid, record stays
    in payload untouched. Paging is the opposite of separation — the partner
    vanished while unstretched at r_e; cutting the seam would be PERMANENT
    (a cold body sits below T_low, outside the formation window — it can
    never re-weld). The skin pins both sides of the seam, so geometry cannot
    drift while the record sleeps; on page-in, resolve simply resumes.
  - Outside skin → partner is dead (consumed by a reaction, decayed) →
    **drop**. Leak bound: a dead partner's record in skin survives only until
    the region reactivates.

Cross-domain bonds need no special casing: bonded ⇒ within 2σ ⇒ the partner is
in the H1/H2 window; forces flow through the existing window accumulation.

---

## 6. Determinism rules (D1/D2 compliance)

- No float atomics: bond forces go through `encode_accel` helpers.
- No arrival-order in persistent state: within-block canonical order
  (partner_tag, ordinals), maintained by the per-update rescatter.
- No arrival-order compactions: the force list is emitted by canonical rank.
- Dictionary duplicate resolution is canonical (min by (tag, position bits)),
  never first-writer-wins.
- Rupture/forced-cut/liq decisions are pair-symmetric pure functions →
  symmetric halves stay consistent with zero coordination.
- Formation contention (slot capacity) goes through the F13 canonical
  propose + serial per-domain executor.
- liq quantization (8-bit) is identical on both halves — deterministic.
- NAMED INVARIANT (2026-07-16): the Verlet build traversal order (chunk
  ids ascending y-outer/x-inner × prefix-sum starts) keeps the partner
  segment SORTED — the splitter's merge-based bonded test stands on it;
  tripwire = debug assert (decoded indices ascend). Any build reorder must
  update the splitter in the same commit.

---

## 7. Staging ladder

0. **PREREQUISITE (owner decision 2026-07-11, from the toy-stand debugging):
   a V-inclusive exact energy ledger in the engine BEFORE any bond work.**
   The Python stands caught two silent linear leaks in one evening (a wrong
   exchange-equilibrium convention ×2, and a half-step impulse pump — events
   touching velocities at kick-drift half-steps correlate with contact
   forces via the sign rule and pump energy systematically; cured by a
   synchronized frame: half-kick in → events → half-kick out). Both were
   invisible without the ledger. Engine work items: (a) an LJ-ON ledger leg
   in `energyledger` (debug pair-potential sum; gate the TREND of
   Σ(T+V+E_int), oscillation of V is fine); (b) measure the half-step pump
   that may ALREADY exist in production X1/X2 (drift slope vs β, LJ ON);
   remedy if needed = synchronized frame at one extra force evaluation per
   update. Every bond event class (formation, rupture, Δliq, forced cut) then
   lands under this gate.

   **FULFILLED BY DESIGN 2026-07-15**: the energymeter
   (`docs/energy_meter_design.md`) IS this prerequisite — U/T/E_buf stock
   columns, the NVE trend gate (§10.2 there), and item (b) (the production
   X1/X2 half-step pump measurement) is its first post-v1 case. Bond-stage
   extension path: the meter's P-pass follows the splitter lists under the
   same antiderivative rule (u_wall + liq·u_attr + u_bond per §4's
   three-list blend). Note the balance structure: formation / Δliq / rupture
   are INTERNAL U↔E_buf moves — invisible to E_total, so no new flow
   columns are needed, and any unbooked residue (e.g. the forced-cut debit,
   §5) shows up directly as E_total drift. The meter is the tripwire.

0.5. **PRE-STAGE (⚠ superseded 2026-07-16: list scheme = THREE lists per
   the D3 amendment; lands as PHASE 2 of the owner's implementation plan
   — phases: 1 storage+migration, 2 lists, 3 forces): the WCA split in
   production — one always-on architecture, no bond code.** Splitter
   after Verlet build (WallList by canonical rank, r < 1.622σ;
   AttractionList = in-place alias of lj_verlet_list while liq ≡ 1) + the
   two-loop force kernel (wall: σ + λ + global ε_w; attraction:
   σ + ε + λ, piecewise ε/(ε−ε_w)) + the ε_w ≥ ε_max validator + the
   dormant liq hook. Gates: ulp-tolerance dump vs the fused kernel,
   golden regen ("identity decomposition"), the new bit baseline, ncu
   Duration ≥4 runs. Details: the D3 pre-stage block. Runs AFTER 4A
   lands and after energymeter v1 (the NVE gate watches the split).
   ⚠ The WallList builder: the owner holds an economical scheme — the
   plan author MUST ask (see the D3 pre-stage block).

1. **Static bonds**: stamped at spawn/worldgen (liq ≡ 0, no formation, no
   thermodynamics; optional rupture). Delivers ~80% of the value: non-sticky
   strong solids. Exercises: tag field, blocks, rescatter, dictionary, shadow,
   list, bond kernel, transfer/paging survival.
2. ~~**Mechanical rupture** with the energy balance (E_rad → E_strain → buffers
   priority) + forced cut.~~ **STRUCK OUT (О7, 2026-07-22)**: a separate
   mechanical rupture criterion is ABSORBED by the Г thermal channel — a stretched
   bond → |U|↓ → p↑ exponentially, "mechanics via thermics" (creep,
   fatigue, concentrators); verification — the creep stand of P4 of the patch plan.
   Forced cut (2σ) lives on and is unconditionally free (Д4).
3. **Thermal channel + calibration** (replaces "full liq(T) thermodynamics" per
   Г, 2026-07-22): two-stage thermal rupture (Arrhenius over
   |U_bond·T|/T_pair, matching by notes, ≤1/molecule per update), explicit bake
   + fade booking (spec §7.3), event bookings by the mirrored library
   (spec §7.2), emergent melting point, calibration chain 4-К
   (anchor scan → window → two-point tuning of K/P0). Execution:
   ladder P0–P4 of the patch plan.

---

## 8. Open questions

- Capacity function per substance type (slots vs site count curve) —
  PARTIALLY RESOLVED 2026-07-16: per-site cap = BOND_PER_SITE_LIMIT = 12
  (= per-molecule for single-site), symmetric reject + marker at the cap
  (§2 capacity contract); the per-type curve for multi-site remains open.
- Cross-domain formation dual-write: the executor must append halves in TWO
  domains' blocks — ownership/ordering rule needed (precedent: collision
  pipeline boundary handling).
- ~~Verify WinH1::LJ_LIMIT ≤ 65536 (u16 site refs)~~ TIGHTENED 2026-07-16:
  the packed BondList entry (12-bit site refs) requires
  `static_assert(WinH1Ops::Cfg::LJ_LIMIT <= 4096)` — currently 3072, 25%
  headroom (§3c); likewise the 12-bit molecule index if PER_DOMAIN_LIMIT
  ever grows.
- liq₈ 8-bit force-weight granularity — confirm no visible steps in the
  transition window (energy balance is exact regardless).
- Reaction type-change: physics doc's option (а) — drop all bonds of a
  transformed molecule with rupture bookkeeping.
- Interaction with `PER_MOLECULE_LIMIT` growth (16 → 32 paid by
  molecules::TYPES_LIMIT 64 → 32, byte-neutral) — ordinals already sized u8.
- Shape contracts LJ↔Bond — RESOLVED (owner Q&A 2026-07-15; supersedes the
  earlier "shared r_e" sketch). NOTE: the contracts below are the record for
  the wall's variant A (current form). Under the TARGET variant B (WCA wall,
  D3 amendment) contracts 1–2 SIMPLIFY: all terms have zero force at r_min
  individually → naive shared r_e is exact, and the depth threshold drops to
  R > 1; the stiffness ceiling counts 57ε_w/σ² + 2α_B²ε_B instead. Of
  Morse's three knobs, one is HARD-LOCKED, one is BOUNDED BELOW, one stays
  free; the unweighted wall is what sharpens all three:
  1. **Well position (hard-locked): force matching, not parameter equality.**
     Naive r_e^Morse = r_min leaves a systematic swell: at the LJ minimum
     the wall pushes out with 12ε_M/r_min (exactly canceled by attraction in
     the LJ world), and at liq = 0 the attraction is gone — a zero-force-at-
     r_min Morse lets the composite minimum drift OUTWARD; a wandering melt
     front turns the sign-definite lattice breathing into mechanical
     pumping. Contract: **F_Morse(r_min) = F_attr(r_min) = 12ε_M/r_min**
     (Morse's r_e sits slightly INSIDE r_min, derived from σ_AB, ε_M_AB,
     α_B, ε_B). Algebra bonus: total force at r_min =
     (wall+attr) + (1−liq)·(Morse − attr) = 0 + (1−liq)·0 — the well bottom
     is a liq-INVARIANT fixed point, the lattice constant never breathes at
     any liq.
  2. **Depth (bounded below): parametrize as a RATIO to the LJ pair,
     ε_B = R_AB · ε_M_AB, validator R > 2.** The wall costs exactly +ε_M at
     the bottom and the switched-off attraction was worth −2ε_M there, so
     bonded-vs-unbonded pair energy = (2 − R)·ε_M: R = 2 is thermally
     neutral freezing, R < 2 is self-melting ice (endothermic
     solidification), R > 2 releases (R − 2)·ε_M latent heat per contact —
     the calibration knob IS the margin over 2, in physical units. The
     threshold itself is fixed by LJ arithmetic. Ratio form makes any F10
     per-pair ε_M override propagate into bonds automatically; the D6
     mixing rule acts on dimensionless R (and α), not on absolute depths.
  3. **Stiffness (free, in a corridor):** floor α_B ≳ 4/(r_bond_cut − r_e)
     (both potentials ~dead at their cutoffs; the wide-well strength trick
     stays bounded to ~×1.5–2 over LJ at equal stiffness — check the actual
     Verlet build radius: 3.0σ coverage would let r_bond_cut grow to 2.5σ
     and loosen the floor). Ceiling: the dt budget counts the COMPOSITE
     curvature k(liq=0) = k_wall(r_min) + 2α_B²ε_B, with k_wall ≈ 124 ε_M/σ²
     — MORE than the full-LJ 57 ε_M/σ² (attraction contributes −67), so
     even a soft Morse yields a bond at least ~2× stiffer than LJ, and dt
     headroom is eaten from the wall side first. Blend endpoints within the
     budget suffice (convex combination — no overshoot between endpoints).
- Solid-world density budget — CORRECTED (unit slip caught by owner):
  DENSITY_LIMIT = 0.3 is per WORLD unit², and close-pack at σ_min is
  FILL_DENSITY_LIMIT ≈ 0.1403/unit² — a close-packed single-site solid fits
  the molecule cap with ×2.1 headroom. The actionable residue points the
  OTHER way: the molecule cap is deliberately generous (equalized with the
  LJ cap for single-site worlds; per-molecule structures used to be cheap);
  bond blocks scale with PER_DOMAIN_LIMIT, so the cap can be trimmed
  modestly (owner: slightly, not much — single-site condensables are exactly
  the bond-heavy case) to reclaim bond-block memory; re-verify transfer
  margins and COUNT_ALIGNMENT when trimming. Independent of budgets: dense
  solid regions still pay the full LJ pass (~15–20 live partners), fat-σ
  sites reduce site count per area.
