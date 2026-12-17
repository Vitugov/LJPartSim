# Substances Catalog v3 — Implementation Plan (bond package, part 1 of 2) [DRAFT for owner review]

*Scope: the substances.json schema v3 (bond chemistry cards, the no-defaults
policy, absolute melt windows, per-molecule heat capacity c), the §3
validators, the П3 per-site scalar bake, and the FULL migration of every
heatCapacity consumer from the global setting to the per-molecule catalog
column. **No force code changes**: every new baked value is DORMANT for
forces until the separate forces package (part 2). The engine stops using
its own derived defaults (BOND_TAU_* × mean-ε × global c) and reads the
author's absolute numbers from the file.*

*Authority chain: `docs/bond_physics_spec.md` §1–§4 + the owner's patch of
2026-07-20 (П1 degenerate-liq removal, П2 booking rule — part 2 only,
П3 per-site factorization) — the spec is the physics authority; this file
is the CONTEXT ANCHOR for the package's execution details. Companions:
docs/bond_links_worklog.md (session log), docs/bond_dynamics_plan.md
(the landed dynamics package).*

Status: Q&A ROUND CLOSED 2026-07-20 (all §9 items owner-resolved, folded
into the body). ARCHITECT REVIEW PASSED same day — plan accepted with
four fixes, all folded in: №1 the `c_sum` commutative intermediate in
the exchange seam (MANDATORY — §5), №2 stale settings key = ERROR (§5
aligned with §0), №3 no advisory layer at all (§2), №4 the inert
bondable:false sort in the bondstorage catalog (§6). Execution starts
on the owner's go, step by step.

---

## 0. Binding decisions (owner, 2026-07-20)

- **Р1**: hard version reject, no migration path, saves are expendable.
  NOTE (found during recon): a version marker ALREADY exists —
  `substance_validator.cpp` requires `"version": 2` (UNSUPPORTED_VERSION,
  the v1→v2 precedent). The owner's "we can do without it" was answered
  before this was known; the cheapest honest form is to FLIP the existing
  check to `3` (one line, the mechanism and error text pattern are
  already there). Confirm at Q&A.
- **Р2**: ALL global-heatCapacity consumers migrate to per-molecule c.
  Consumer inventory (verified by grep 2026-07-20, complete):
  1. `physics/energy/exchange_phase.cuh` — `denom = 1 + 2c`,
     `e_tgt = s_total·(c/denom)` (X2 pass);
  2. `physics/collisions/collision_tail_execute.cuh:368,493` — the
     reaction tail deposit `k_target = pool/(1 + 2c)` (two call sites);
  3. `orchestration/init/molecule_liq_bounds_builder.h` — the liq window
     derivation (replaced wholesale by file T_lo/T_hi·c);
  4. plumbing only: `ExchangeTickInput.heat_capacity`,
     `ReactionsTickInput.heat_capacity` (reactions_state.h),
     `WSM::Wiring.exchange_heat_capacity`, `simulation_initializer`
     (initialize_lookup_tables arg + wiring fill),
     `reactions_controller.cu` (validation + tick fill),
     `settings_catalog.cpp` (energyBuffers subtree write/read).
  Thermostat, energymeter, fields: do NOT read c (verified).
- **У2 = variant (б)**: `EnergySettings.heatCapacity` is REMOVED from the
  .sdef (exchangeBeta stays). Layout change → the .sdef doctrine: full
  Rebuild, Unity regenerates C# structs. A stale `heatCapacity` key in an
  old settings.json = ERROR at settings load (owner, Q&A-5): the key's
  meaning moved into the catalog — silently ignoring it would apply a
  different c than the file author intended.
- **У3 verification gate** (owner): the exchange equilibrium convention
  changes ⇒ a betascan-class stand: two gases with different c in
  contact, thermostat OFF — (a) per-species kinetic temperatures converge
  to a common value, (b) E_buf_A/E_buf_B → c_A/c_B. One section in the
  existing betascan stand class; it also closes the recorded «f(c) curve
  on 2–3 values of c» checkpoint in the honest per-species form.
- **П1**: the degenerate liq branch (span ≤ 0 → {0,0} → liq = 0) is
  DELETED, not inverted — the §3 validators (c ∈ [0.01, 100], T_lo <
  T_hi, window mandatory for bondable) make degeneracy impossible at the
  input.
  «Forever liquid» = `bondable: false` → liq ≡ 255 (constant; E_buf not
  read). «Forever solid» (static test lattices) = `bondable: true` with
  the window placed ABOVE the scene's reachable energy → liq ≡ 0
  naturally. NO special engine branches.
- **П2**: NOTHING of it lands in this package (the booking rule, the δ<0
  refusal, the taper gate = forces package). Binding consequences here:
  r_lo/ln2-correction is DEAD (never implement), the formation window
  stays pure σ-algebra forever, the rupture cut stays r² > 4σ_AB², the
  bondrupture/bondformation exact gates are INVARIANT to part 2.
- **П3**: NO pair (type×type) runtime tables. Per-site scalars only:
  `sigma_half` (exists), `sqrt_eps_B`, `sqrt_w`, `alpha_abs_half =
  ᾱ_X/(2·σ_X)`; everything else is inline algebra of σ_AB. The α mixing
  law is the MEAN OF ABSOLUTE α's (factorizable form). No per-pair
  overrides in v1 — passivation is only the molecule-level bondable bool.

---

## 1. Schema v3 (parser + policy validators)

Files: `core/substances/substance_types.h`, `substance_validator.cpp`,
`substance_catalog.cpp/.h`, `substance_shared_types.h`.

**Types** (`substance_types.h`):
```cpp
struct AtomBondDef {           // NEW — chemistry of the site when bonding
    float eps_B;               // absolute Morse depth, energy units
    float alpha_bar;           // dimensionless channel width ᾱ = α·σ
};
struct AtomDef      { ... std::optional<AtomBondDef> bond; };
struct MeltWindowDef { float t_lo; float t_hi; };            // absolute T, kB = 1
struct MoleculeDef  { ... bool bondable; float c;
                      std::optional<MeltWindowDef> melt_window; };
```

**Version**: the existing check flips `2` → `3`; the error text names the
policy («v3 requires bondable/c on every molecule — see bond_physics_spec
§1.2»). No compatibility path (Р1).

**Policy checks (§1.2, hard errors, named entities)** — new codes in the
existing Violation machinery:
- `bondable` present on EVERY molecule (bool); `c` present ALWAYS,
  `C_MIN = 0.01 ≤ c ≤ C_MAX = 100` (validation_config; owner Q&A-6 —
  SUPERSEDES the spec's c ≥ 1; the low-c floor serves the speed-
  normalization doctrine's low-c working gas). Validation runs on the
  FLOAT value BEFORE quantization; rounding to half is de-minimis — NO
  representability rule;
- `bondable: true` ⇒ `melt_window` present with T_lo < T_hi (both > 0,
  finite) AND `bond{}` present on the atom of EVERY LJ site of the
  composition (the cross-validator names the molecule and the site);
- `bondable: false` ⇒ `melt_window` FORBIDDEN (contradictory declaration
  = error, not silent ignore);
- `bond{}` fields: eps_B > 0, alpha_bar > 0 (per-atom, unconditional
  when the block is present);
- `bond{}` on an atom with no bondable consumer = legal and SILENT
  (architect finding №3, owner-confirmed: this IS the atom-type
  shareability win — nothing to report).

**Flat arrays** (`substance_shared_types.h` + `substance_catalog.cpp`):
`LJType += {bool has_bond; float eps_B; float alpha_bar}`,
`MoleculeType += {bool bondable; float c; float t_lo; float t_hi}`.
`SubstancesData` shape unchanged (counts + pointers).

## 2. Physics validators (§3.1 pair checks + §3.2 advisory)

All at load, host-only, a pair loop inside `validate_catalog` (checks,
not runtime structures). Pair values by the П3 law: σ_AB = (σ_A+σ_B)/2,
ε_AB = √(ε_A·ε_B) (the engine's factorized mixing — eps_24_sqrt
precedent), ε_B_AB = √(eps_B_A·eps_B_B),
α_abs = alpha_abs_half_A + alpha_abs_half_B, ᾱ_AB_eff = α_abs·σ_AB.
The pair domain: atom-type pairs where BOTH carry bond{} AND both are
used by at least one bondable molecule.

Hard (§3.1): 2) ε_B_AB > ε_AB (freezing exothermicity);
3) ᾱ_AB_eff ≥ ALPHA_BAR_MIN = 5 (the well dies before the taper);
4) `(57 + 2·ᾱ²)·ε_B_AB·dt²/(μ_AB·σ_AB²) ≤ STIFFNESS_BUDGET = 0.04`
(frozen-oscillator dt budget; μ_AB from ATOM masses — conservative in
the safe direction: a multi-site molecule's real inertia along the bond
is larger, so the real ω is lower than computed and the validator is
stricter than reality — one comment line at the formula; dt = TIME_STEP
— simulation_core_config is already included by the validator).

**NO advisory layer exists** (owner: the validator has ONE mode — hard
reject). The Stefan and τ_implied advisories are DROPPED ENTIRELY
(Q&A-3: "needed by no one, ever"); the unused-bond{} case is legal
and silent (finding №3). The V0 spec fold-in deletes §3.2 entirely; the
corresponding-states doctrine stays a pure authoring-side note.

New named constants live in `validation_config.h` (C_MIN/C_MAX) and
`bond_wca_config.h` (ALPHA_BAR_MIN, STIFFNESS_BUDGET — engine planks,
spec §8). `BOND_TAU_HI/LO` DIE in the same step that rewires the liq
builder (§4 below).

## 3. П3 per-site scalar bake (dormant until forces)

New lookup, the liq-bounds precedent (built for every world, tiny;
consumers arrive with part 2):
- `data_set/structures/lj_bond_scalars_lookup.h` — per LJ type:
  `float sqrt_eps_B` (0 when no bond{}), `float sqrt_w`
  (w = has_bond ? eps_B : eps), `float alpha_abs_half = alpha_bar/(2σ)`.
- `orchestration/init/lj_bond_scalars_builder.h` (LJTypePotentialsBuilder
  shape), registered in initialize_lookup_tables; slot in LookupTables.
- **NOT inside LJPotential**: the hot 5-byte struct stays untouched — the
  A1 lesson (+4.3% LJI for a widened per-site staging structure was
  rejected; bond-gated force-kernel variants read the separate array in
  part 2). This is my reading of П3's "next to sigma_half" = the lookup
  FAMILY, not the hot struct — confirm at Q&A.
- vcxproj + filters registration for both files.

## 4. liq bounds from the file (П1) — the builder rewrite

`molecule_liq_bounds_builder.h` rewritten (kernel interface UNCHANGED —
the bake stays two FLOPs per site):
- input = flat MoleculeType fields (bondable, c, t_lo, t_hi); the
  heat_capacity ctor arg dies;
- bondable: `E_lo_raw = t_lo·c·E_INT_INV_QUANTUM`, scale = 255/span —
  same float order as today (the bondformation D-gate replica mirrors
  the builder verbatim, as now);
- `bondable: false` → the SATURATING encoding: bounds such that the bake
  yields 255 for every e_int ≥ 0 (e.g. `{e_low_raw = −1.0f, scale =
  255.0f}` — f = (e+1)·255 ≥ 255 → clamp 255; exact form fixed in code
  with a comment). No kernel branch — spec §4.2 "not a single check
  of the flag in the hot path";
- the degenerate span≤0 branch is DELETED (П1): validators guarantee
  span > 0 for bondable; a defensive assert replaces the silent degrade.
- `BOND_TAU_HI/LO` removed from bond_wca_config.h (grep-clean).

Related engine guard (П1 corollary): worldgen `bondLatticeFill` on a
non-bondable molecule type = LOUD init reject (static bonds on a
never-freezing substance is a contradictory scene declaration).

## 5. Per-molecule c on the GPU + the exchange/reactions migration

**New lookup**: `molecule_heat_capacity_lookup.h` — c stored as **fp16**
(the Scalar<HalfPolicy> precedent; owner Q&A-6), converted to float at
the read site; per_type_builder family + builder + LookupTables slot +
vcxproj. Catalog/host keep the float value; quantization happens at the
bake (no representability rule — de-minimis by the owner's call).

**Exchange X2** (`exchange_phase.cuh`): the tick knob dies; per-pair:
```
c_my = lookup[type_my];  c_n = lookup[type_n];   // by my_word/n_word index —
                                                  // the inverse_mass idiom
c_sum = c_my + c_n;                               // COMMUTATIVE FIRST — bit-identical
                                                  // on both sides of the seam
denom = 1.0f + c_sum;                             // NEVER 1.0f + c_my + c_n: that is
                                                  // (1+c_my)+c_n vs (1+c_n)+c_my —
                                                  // different groupings, the В2 class
k_tgt = s_total / denom;
e_tgt_my = s_total * (c_my / denom);              // per-side targets
e_tgt_n  = s_total * (c_n  / denom);
```
Seam bit-identity (architect finding №1, mandatory): only the plain sum
`c_my + c_n` is swap-invariant; the isolated `c_sum` intermediate is
LOAD-BEARING — the dr0/off operand-order discipline extended to c. Each
side's target uses its OWN c; the self/partner swap then maps the
transaction onto itself exactly. Gate: energyledger seam tripwires.
**Bit-compat theorem (the migration gate)**: for a uniform-c catalog
c_i = c_j = c ⇒ `c + c` ≡ `2·c` (both exact in fp32) and
`c_my/denom` ≡ the old `heat_capacity/denom` — every existing
energy-enabled scene reproduces BIT-EXACTLY once its catalog carries the
old global value as every molecule's c. fp16 caveat: the theorem needs
the scene's c to survive the half round-trip exactly — test catalogs use
half-representable values (integers and small binary fractions are exact
in fp16; the existing scenes' global values qualify — verify per scene
at V1). This turns the whole migration into a byte-level regression test
(energymeter NVE included).

**Reactions tail** (`collision_tail_execute.cuh`, both sites): `1 + 2c` →
`1 + c_p1 + c_p2` with the PRODUCT molecules' c (single-product path:
its own two-body split analog — exact form fixed in code review of the
call site). `ReactionsTickInput.heat_capacity` dies;
`reactions_controller` drops the heatCapacity validation (the c bounds
are now the catalog validator's job), keeps exchangeBeta.

**Settings surface** (`.sdef` variant Б): `EnergySettings` = {enabled,
exchangeBeta}; settings_catalog drops the key (write+read); a stale
`heatCapacity` key in a loaded settings.json = ERROR (Q&A-5 — §0 is the
authority; the earlier "warning" wording here was the architect's
finding №2); initializer/wiring/WSM plumbing fields die. Full Rebuild
(the .sdef doctrine).

## 6. Test migration (the catalogs are the package's blast radius)

Two catalog sources, both migrate to v3 in the SAME step as the parser
flip (atomic — smoke must stay green through every commit):

1. **`Sim/substances.json`** (the master file; consumed via
   `load_substances_file` by ~20 scenarios + bench + the melt probe).
   Every molecule gets `bondable` + `c`; the current scenes' semantics
   pin the values: molecules used by bond scenes → `bondable: true` +
   windows per П1; everything else → `bondable: false`. `c` = the value
   the energy scenes previously set globally (uniform ⇒ the §5
   bit-compat theorem applies).
2. **Inline catalogs** (`"version": 2` grep, complete list): betascan,
   coulomb ×3, determinism, energyledger, energymeter ×6, fissioncal,
   golden ×2, mech, openworld, reactions, twolayer. Mechanical edit:
   version 3 + bondable:false + c per molecule (c = the scene's former
   global value where energy is on; c = 1 elsewhere — it is inert
   without energy).

**Gate migrations (П1)**:
- bondstorage: catalog goes bondable:true + window ABOVE the scene's
  reachable energy (the scene runs energy-off ⇒ e_int ≡ 0 ⇒ any window
  with E_lo_q > 0 gives liq ≡ 0). The В5 gate «liq ≡ 0 under c=0»
  becomes the TWO-BRANCH gate: (а) a bondable:false type ⇒ its liq
  plane ≡ 255; (б) the bondable:true lattice type ⇒ liq ≡ 0. Branch (а)
  needs a subject: **the test catalog gains an INERT bondable:false
  sort present in the scene** (finding №4 — the plan previously assumed
  it implicitly).
- bondrupture: same catalog treatment; the exact survivor gate is
  untouched (П2 — the cut is σ-algebra, no catalog dependence beyond σ).
- bondformation: T_lo/T_hi set ABSOLUTE from the already-measured
  equilibrium curve E_buf(raw) ≈ 3110·tF² (equivalently T_x =
  TAU_x·mean_ε reproduces the exact old raw window [26 624, 29 952] —
  the scene's τ ladder and cadence survive unchanged); the D-gate
  replica rewrites to mirror the new builder float order; the τ-fitting
  layer dies.
- goldens: plain scenes (no energy) — untouched by construction; a
  failing golden here = a real regression, full stop.

**New loud-error coverage**: `substances_test.cpp` (exists, host-only)
gets the v3 sections — version reject, each §1.2 policy error (missing
bondable/c, window on non-bondable, missing bond{} on a bondable site),
each §3.1 pair plank (ε_B ≤ ε_M, ᾱ < 5, dt-budget overflow), advisory
presence. Pure validate_catalog calls, no GPU.

## 7. The У3 verification stand (betascan class)

New section/mode in `betascan_test.cu` (NOT in smoke — a physics stand,
minutes-class). Points fixed by the owner (Q&A-6): **c ∈ {0.5, 3, 6}**
(single-substance equilibria for the f(c) curve) **+ the MIXED scene
c = 0.5 × 6** — two gases in contact, thermostat OFF, exchange ON,
fixed seed; run to equilibrium, then a window-averaged measurement:
- (a) per-species kinetic temperatures converge: |T_A − T_B| within a
  band calibrated on the stand's own noise floor (the no-test-fitting
  rule: soften the SCENE, not the plank);
- (b) buffer ratio gate on the mixed scene: **E_buf(0.5)/E_buf(6) →
  0.5/6 = 1/12** within a band;
- raw arrays persisted (save_data → npz per the experiment-delivery
  rule); full table + plot to the owner.
This closes the recorded «f(c) curve on 2–3 values of c» checkpoint in
the honest per-species form (0.5 exercising the low-c working-gas
regime the C_MIN floor exists for).

---

## 8. Step ladder (each step: build + gates green before the next)

- **V0 — docs**: land `docs/bond_physics_spec.md` in master with the
  2026-07-20 patch folded in (П1/П2/П3 amendments in place, §2.2
  replaced, §6.1/§7.2 rewritten) PLUS the Q&A-6 amendments: §1.2 c
  bounds `0.01 ≤ c ≤ 100` (supersedes c ≥ 1) + the fp16 storage note;
  a §1.3 row on the low-c reaction-product kick (kinetic share
  `1/(1 + c₁ + c₂)` — low-c products take the pool as motion); §3.2
  DELETED entirely (no advisory layer; unused bond{} legal and silent).
  Worklog entry.
- **V1 — schema v3 + validators + catalog migration (atomic)**: §1 + §2
  + ALL test catalogs (§6) + substances_test v3 sections. Host-only —
  no kernel rebuild concerns beyond the validator TU. Gates: full smoke,
  substances_test, bondformation/bondstorage/bondrupture (catalogs
  changed, behavior must not), goldens check.
- **V2 — dormant bakes**: П3 scalars lookup (§3) + per-molecule c lookup
  (§5's lookup only, no consumers yet) + the liq builder rewrite (§4,
  first REAL consumer of file data) + В5 two-branch + bondformation
  D-replica + the bondLatticeFill bondable guard. Gates: full smoke,
  bond scene trio, determinism (lookup uploads are init-time — plain
  worlds bit-exact).
- **V3 — the c migration**: exchange X2 + reactions tail + settings
  surface removal (.sdef, full Rebuild) + plumbing cleanup +
  BOND_TAU death (§5 remainder). Gates: energyledger (seam bit-identity
  — THE gate for the exchange edit), energymeter (NVE + exact
  cross-checks), reactions, fissioncal, full smoke; the §5 bit-compat
  theorem checked explicitly on one energy scene (byte-compare against
  a pre-step dump under uniform c).
- **V4 — the У3 stand**: §7 betascan section + data delivery. Gates:
  the two convergence gates on 2–3 c-values; full smoke unchanged.

Commit per step on the owner's command (the package rule).

## 9. Q&A round — RESOLVED (owner, 2026-07-20; folded into the body)

1. Version marker: flip the existing check `2` → `3`. AGREED.
2. П3 placement: separate `LJBondScalarsLookup`, LJPotential untouched.
   CONFIRMED.
3. Stefan/τ advisories: DROPPED ENTIRELY ("needed by no one, ever");
   deleted from the spec at V0. After the architect review (finding №3)
   the advisory LAYER is gone altogether — unused bond{} is legal and
   silent; the validator has one mode: hard reject.
4. `bondLatticeFill` × bondable:false → loud init reject. AGREED.
5. Stale `heatCapacity` key in settings.json → ERROR (not a warning).
6. c: stored fp16 (Scalar<HalfPolicy> precedent), bounds
   `0.01 ≤ c ≤ 100` validated BEFORE quantization (half rounding =
   de-minimis, no representability rule); the low-c product-kick line
   goes into spec §1.3 at V0. Betascan points {0.5, 3, 6} + the mixed
   0.5×6 scene with the E ratio gate 1/12.

## Restoration notes (facts a future session needs)

- The version check lives at `substance_validator.cpp:90` (UNSUPPORTED_
  VERSION, currently `== 2`).
- ε_AB in the engine is factorized (eps_24_sqrt per type, product in
  the kernel) — "the F10 matrix" in spec §2.1 is this geometric mean, no
  actual matrix exists.
- Exchange reads molecule type via `my_word.index()`/`n_word.index()`
  (the inverse-mass idiom, exchange_phase.cuh:206) — the c lookup rides
  the same indices.
- The liq bake kernel (`LiqBakeOperation`) and the LMOL/LBNP dump
  formats do NOT change in this package; only builder inputs do.
- bondformation's empirical anchor: equilibrium E_buf(raw) ≈ 3110·tF²,
  old raw window [26 624, 29 952] ⇔ tF ≈ 2.9..3.1.
- SMOKE_SET = 20 entries as of 6e7e547 (bondstorage/bondrupture/
  bondformation included).
