# Field Module — Self-Gravity (F11) & Electric Charges (F12): Design & Implementation Plan

Status: PLAN (owner decisions agreed 2026-07-04, Group-3 planning session).
Covers F11 and F12 of `scenarios_group3_engine_requirements.md`; supersedes the
requirement text where marked. Depends on `f10_substances_api_plan.md`
(schema v2 charge sites, validator, limits trade 16×64).

---

## 1. Concept

One long-range **field module** with two consumers. Everything is a **separate
pipeline** — not a single byte enters the existing LJ/molecules kernels (owner
rule; the fused LJ kernel is at its measured ceiling and stays untouched).

Three tiers, each consumer enables its own subset:

| Tier | Range | Coulomb | Gravity |
|------|-------|---------|---------|
| Pair zone (exact site–site pairs) | 0 → r_pair (≤ 12.5 Å = 1 chunk, hard max) | ✓ | — (softening: LJ owns the near field, F11-R4) |
| Chunk grid (precomputed-kernel convolution) | r_pair → 75 Å | ✓ | ✓ |
| Domain-COM (all-pairs domain centers) | 75 Å → whole active set | — (screened by design) | ✓ |

Cutoff 75 Å = exactly one domain → the grid convolution for a domain needs only
itself + 8 neighbors (3×3 gather), and the domain-COM tier picks up the rest for
gravity.

## 2. Owner decisions (fixed)

| # | Decision |
|---|----------|
| G1 | Separate pipelines only; existing kernels untouched (bit-exact when dormant). |
| G2 | Grid formulation = **variant (б)**: precomputed truncated Green-function kernel table ("Poisson matrix"), translation-invariant → adjacent domains agree bit-exactly on shared points, no seams, no iterative solver. |
| G3 | Grid resolution: start **24×24 cells per domain** (~3.125 Å); resolution is an **init parameter** (kernel table rebuilt at init for the chosen resolution). |
| G4 | Pair zone radius r_pair ≤ **one chunk (12.5 Å)**, runtime-configurable below that, never above (candidate search stays own-chunk + 8 neighbors). |
| G5 | Cadence: **grid once per update** (in prep; displacement ≤ ~1.3 Å per update makes it safely stale-tolerant), **pair kernel every narrow iteration** (contact-scale ion forces must track the integrator). |
| G6 | Coulomb short-range singularity: **distance cap** — `MIN_COULOMB_DISTANCE` constexpr (1.0–1.5 Å), exactly like the LJ clamps. No softening function. |
| G7 | Gravity applies **force at COM only, no torque** (field is uniform at molecule scale; per-site sampling would only inject interpolation noise into ΔL). Coulomb samples **per charge site** → force + torque (dipole/orientation physics emerges; no dipole approximation). |
| G8 | **Both force laws** p ∈ {1/r "true 2D", 1/r² "3D-like"} live permanently as two kernel tables, selected at init. The first F11 milestone is a collapse-scene prototype; the owner picks the **default** by look (F11-R2). Neither is removed. |
| G9 | Grid stores **E directly (Ex, Ey)** — the force law + switching baked analytically into the table; no φ + numerical gradient. The optional φ debug pass (energy diagnostics) is **deferred entirely**. |
| G10 | F12-R8 is **replaced**: the budget is "a scene where ALL particles are ions runs ≤ 2× slower end-to-end than baseline; a catalog with no charged substances pays exactly 0". (The old "LJ-phase ≤ 15%" metric is meaningless for a separate pipeline.) F11-R10 (≤ 30%) and F11-R11 (G=0 dormant) stand. |
| G11 | Implementation order: **gravity first, then Coulomb**. Tier 1 (uniform external field E(t)) is NOT scheduled — it becomes a cheap appendix of the Coulomb work whenever wanted (sampling kernel adds a constant; one API setter). |
| G12 | Polarity representation (closes F12-R1 [DECIDE]): **per-site charges** `{q,x,y}` in the catalog (schema v2, F10). No "Coulomb types" indirection. Net-charged molecules (ions) allowed. |
| G13 | Field features require a **constant-active zone**; the grid is a dense 2D array over the const-active bounding rect (F11-R5 already defines scenarios this way). Enabling a field feature without a const-active zone is an init error via error_sink. Inactive domains contribute nothing (documented scenario-contract boundary). |

## 3. Shared infrastructure ("field core")

New directory `Sim/physics/fields/` (namespace
`particle_craft::physics_engine::fields`), subdirs `grid/`, `gravity/`,
`coulomb/`. All new files registered in `Sim.vcxproj` + `.filters` (mirror).

### 3.1 Grid geometry & storage

- Dense cell grid over the const-active rect: `cells_per_domain = 24×24`
  (G3, parameter `CELLS_PER_DOMAIN_AXIS`), cell ≈ 3.125 Å.
- Reference scene (~10³ domains): ~576k cells. Buffers: source (ρ: mass or
  charge, 1 float) + field (Ex, Ey: 2 floats) per instantiated consumer →
  ~7 MB total. Rect addressing (domain grid coords → tile offset), same
  convention as the snapshot rect mapping.
- Kernel table: offsets Δ ∈ [−24..24]² → `(Ex, Ey)` per unit source =
  49×49×2 floats ≈ 19 KB, built on host at init (resolution- and law-dependent),
  uploaded once. `table(0,0) = 0` (no self-cell interaction); the switching
  window (§3.4) and the force law are baked in analytically.

### 3.2 Pipeline placement

```
update():
  molecules::PreparationPhase
  lj::PreparationPhase
  fields::PreparationPhase          ← NEW, once per update, own kernels:
      splat (sources → cells)          gravity: molecule mass at COM
                                       coulomb: per charge site (COM + rotated rel pos)
      convolve (cells → E cells)       3×3-domain gather, kernel table, shared-mem tiled
      [gravity] domain-COM tier        per-domain (COM, M) reduction + all-pairs
      sample (E cells → per-molecule cached accel)
  verlet build
  narrow loop × N:
      lj::IntegrationPhase
      fields::ApplyPhase            ← NEW, per iteration:
          add cached field accel (gravity: ax,ay; coulomb: ax,ay,ang)
          coulomb pair kernel (exact pairs, accumulates force+torque)
      molecules::IntegrationPhase   (consumes + zeroes accelerations — unchanged)
```

- Splat uses CIC (bilinear) deposition with `atomicAdd`; sites near a domain
  border legally deposit into the neighbor's tile (global rect grid — no seams).
- Sampling is bilinear over 4 cells. Gravity: one sample at COM (G7).
  Coulomb: one sample per charge site; per-molecule Σ gives force, Σ r×F gives
  torque. The runtime scalar (G, and later external E) multiplies **at
  apply time** — the grid itself is source-linear, so the G slider and E knob
  never trigger a grid rebuild.
- Cached per-molecule field acceleration lives in a small fields-owned buffer
  (not in `Domain` molecule arrays — separate pipeline, separate storage),
  rebuilt each update, added each iteration by `ApplyPhase`.
- Dormancy is host-side: no gravity (G == 0) and no charged substances in the
  catalog → **zero launches**, bit-exact with today (F11-R11 / G10; guarded by
  self-variance in §7).

### 3.3 Convolution kernel

Per output cell: gather source cells within the 24-cell radius (49×49 window,
ring-clipped), multiply by the table, accumulate (Ex, Ey). Block = one domain
tile (24×24 outputs), input staged through shared memory (3×3 domain tiles of
sources = 72×72 floats ≈ 20 KB — fits comfortably; exact bytes via the shmem
smoke). Cost ≈ 576k cells × ~1.8k in-radius taps × 2 MAC ≈ 2 G MAC once per
update — sub-ms on the reference GPU; measured by ncu per standing rule.

### 3.4 Zone stitching (Coulomb)

Complementary smooth switching S(r) over [r_switch, r_pair]: the pair kernel
computes `F_coulomb(r) · S(r)`, the grid table bakes `F_coulomb(r) · (1 − S(r))`
(zero below r_switch, full strength above r_pair up to the 75 Å cutoff taper).
Total force is continuous by construction (a G9 benefit — nothing to
re-differentiate). Gravity needs no stitching: its table is softened below
ε_soft (F11-R4) and full-strength out to 75 Å, where the domain-COM tier takes
over (its own taper mirrors the grid's outer cutoff so the sum is smooth).

### 3.5 Accuracy knobs (recorded, not up-front work)

Monopole lumping error at the inner edge of the grid zone is ~(cell/r)² ≈ 5–6%
— acceptable for visual physics. If a scene ever reads wrong: (a) finer grid
(G3 parameter), (b) widen the pair zone within the chunk bound, (c) per-cell
dipole correction (second table). Self-force from own-splat: expected ≈ 0 by
CIC/bilinear symmetry with `table(0,0)=0`; measured in the harness (§5.3), the
standard positional-fraction subtraction is the fallback.

## 4. Gravity consumer (F11)

- **Sources**: every molecule's mass at COM, **including frozen skin** (mass
  sources, never accelerated — consistent with pinning, F11-R1).
- **Domain-COM tier**: per-domain reduction → (Σm, COM); all-pairs over active
  domains (~10⁶ pairs at 10³ domains — trivial); result = one far-field vector
  per domain, added to every molecule's sampled E. Uses the same force law p.
- **Parameters**: `G` — runtime (`SimAPI_SetGravityG(float)`, 0 = fully dormant);
  `epsSoft`, `pLaw` (1 or 2) — init, in a new `SelfGravitySettings` subtree of
  `SimSettings` (.sdef + settings.json; persisted on save per F11-R12).
  No per-particle state → save/load untouched otherwise.
- **Safety**: kernel table construction clamps so that no configuration exceeds
  MAX_ACCELERATION per step at the softening floor (F11-R4); the existing
  integrator clamps remain the backstop.
- **Composition**: adds to uniform g (existing per-world gravity) — they are
  independent acceleration contributions (F11-R12).

### 4.1 Prototype milestone (first thing built after the core)

Collapse scene: dilute rotating cloud (≥ 3×10⁵ molecules, spec fixed during
implementation). Run with p=1 and p=2, owner picks the default **by look**
(G8). Both tables remain supported forever.

## 5. Coulomb consumer (F12 Tier 2)

- **Catalog → GPU**: host builds charge lookups from schema-v2 defs:
  `[molecules::TYPES_LIMIT × CHARGES_PER_MOLECULE_LIMIT]` rel-pos + q tables +
  per-type charge counts; a host-side `has_charges` flag drives dormancy
  (no charged substances → none of the Coulomb kernels launch, list not built).
- **Charge site instances**: built in `fields::PreparationPhase` (COM + rotated
  rel pos), analogous to `UpdateLJPositions` but fields-owned storage.
- **Charge-Verlet list**: own neighbor list over charged sites only (G4);
  candidates via chunk grid (own + 8), radius r_pair + skin (same skin
  discipline as the LJ Verlet machinery), rebuilt every update. Capacity scales
  with **charged**-site density — the all-ion worst case is bounded by the LJ
  Verlet budget shape (r_pair ≤ LJ cutoff), which is what makes the ≤ 2×
  worst-case budget (G10) attainable.
- **Pair kernel** (every narrow iteration): site–site Coulomb with the G6
  distance cap and the S(r) switch; same-molecule pairs excluded (as LJ);
  accumulates force + torque into the acceleration arrays (atomicAdd, same
  convention as the fused kernel's output path — but a separate kernel).
- **Grid part**: charge splat (signed) → convolution (Coulomb table) → per-site
  sampling → force + torque (§3.2).
- **Validation**: charge ranges are F10's validator job (`CHARGE_RANGE`,
  `CHARGES_LIMIT`, `NAKED_CHARGE` warning). `CHARGE_LIMIT` gets calibrated here:
  max |q| such that a capped-distance opposite pair stays within force/velocity
  clamps — the constant lands in `validation_config.h` with the derivation
  comment (F12-R7).
- **Tier 1 appendix** (unscheduled, G11): `SimAPI_SetExternalField(ex, ey)` —
  a constant added at sampling time; zero cost while (0,0) and dormant scenes
  skip the apply kernel anyway. Acceptance (LC pixel scene) happens when the
  owner schedules it.

## 6. Implementation steps (commit order)

Phase order is G11: core → gravity → Coulomb. Each step leaves the tree green;
gates after every kernel-bearing step: build (0 spills tolerated per kernel
budget), smoke set, ncu Duration of new kernels, self-variance bit-exact with
features disabled.

1. **Core-1**: grid storage over const-active rect + rect addressing + init
   plumbing (settings subtree, error_sink on missing const-active zone).
2. **Core-2**: splat kernel (CIC, atomics) + kernel-table host builder (both
   laws, switching/softening baked) + convolution kernel (tiled) + sampling
   into the cached-accel buffer + `ApplyPhase` add-kernel in the narrow loop.
   Directed test: single point source → sampled E matches the table
   analytically (SimTests `fieldcore`).
3. **Gravity-1**: mass splat + COM sampling + G runtime setter + softening +
   domain-COM tier. SimTests `gravity` smoke: two-cluster attraction sanity,
   G=0 bit-exactness vs baseline dump.
4. **Gravity-2 (prototype milestone, §4.1)**: collapse scene, p=1 vs p=2 runs,
   owner picks default. Measurement harness (§5.3 below → R7/R8/R9 numbers).
5. **Gravity-3**: acceptance + budgets (F11-R10 ≤ 30% end-to-end wall-clock at
   reference load; R11 zero-overhead check), soak ≥ 1 min, sanitizer.
6. **Coulomb-1**: charge lookups + site instances + charge-Verlet build
   (overflow tic-tac + log signal, code-77 convention).
7. **Coulomb-2**: pair kernel (per-iteration) + grid consumer (splat/convolve/
   sample with torque). Directed tests: two opposite ions bind at the cap
   distance and stay clamped; dipole in a hand-set grid field torques correctly.
8. **Coulomb-3**: acceptance (opposite-charge aggregation vs uncharged control;
   like-charge gas dispersion), G10 budget measurement (all-ion scene ≤ 2×),
   dormancy proof (no-charges catalog bit-exact), soak + sanitizer + smoke set.

### 5.3 → Measurement harness (built in step 4, kept as SimTests modes)

- **ΔP / ΔL**: gravity-only test mode (SimTests-side flag that skips the LJ
  interaction launch — debug path, not API) over 10⁴ updates on the collapse
  scene: |ΔP| ≤ 1% of Σmᵢ|vᵢ| (F11-R7), |ΔL/L| ≤ 5% (F11-R8).
- **RMS force error**: frozen configuration N ~ 10⁴, exact pairwise reference
  computed brute-force on GPU (one-off kernel in SimTests), module vs reference
  RMS ≤ few % (F11-R9) — regression anchor, rerun on solver changes.
- Self-force check (§3.5): single molecule in an empty world, sampled force
  must be ~0 at arbitrary sub-cell positions.

## 7. Verification (module-wide)

1. Full smoke set + self-variance bit-exactness with **both features disabled**
   after every phase (F11-R13 / G1 non-intrusion guarantee).
2. Dormancy: G=0 + uncharged catalog → zero new kernel launches (nsys/ncu
   confirms), wall-clock delta = 0 within noise.
3. Budgets: F11-R10 (≤ 30%), G10 (all-ion ≤ 2×) — end-to-end wall-clock;
   kernel-level numbers via Nsight Compute Duration only (standing rule).
4. Sanitizer clean on the heaviest scene of each consumer (collapse; all-ion).
5. New-kernel register/spill report from the build (`-warn-spills` already on).

## 8. Non-goals / recorded options

- Gravity from inactive (paged-out) domains; mass ledger across paging.
- Periodic/toroidal fields; magnetism; induced dipoles (polarizability);
  spatially varying external E.
- φ (potential) debug pass for energy diagnostics — deferred entirely (G9);
  trigger to revisit: F13 ΔE-ledger debugging or cluster-binding diagnostics.
- True long-range Coulomb (unscreened beyond 75 Å): if a scenario ever needs
  it, the gravity path (signed domain-COM tier) is the prepared extension —
  explicitly NOT built now.
- Per-cell dipole correction / finer grid — accuracy knobs of §3.5, on demand.
