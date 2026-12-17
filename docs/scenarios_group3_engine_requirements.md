# Group 3 Engine Features — Requirements (F10–F13)

Status: REQUIREMENTS. Interfaces and implementation are deliberately out of scope —
each feature gets its own design/implementation task later. This doc fixes WHAT the
engine must do, the invariants it must keep, and the acceptance gates.

Requirement IDs are stable (`F11-R3`) for referencing from future design docs.
**[DECIDE]** marks decisions reserved for the owner before the respective design task.

Shared conventions used below:
- "update" = one `WorldSimulationManager::update()` (prep + N narrow-phase iterations).
- "reference load" = 1M particles on screen, constant-active scene, Release build,
  the standard perf machine.
- Baseline for overhead budgets = end-to-end update wall-clock of the same scene with
  the feature disabled (all budgets are owner-adjustable; stated values are defaults).

---

## F10 — Runtime-defined substances (engine side of the Molecule Editor)

### Purpose
"Invent a Molecule": user draws a molecule in Unity (≤ site limit, arbitrary
geometry), presses Spawn 50 000, and observes the new substance behaving in a test
world. The engine's job is to make arbitrary *valid* user catalogs safe, validated,
and fast to (re)load. The editor UI itself is a ParticleCraft task, not engine.

### Functional requirements
- **F10-R1** The engine accepts a substances catalog supplied as a JSON *string* (not
  only a file path) at world creation. Rationale: the editor composes catalogs in
  memory; forcing temp files is acceptable as fallback but string input is required.
- **F10-R2 Dry-run validation.** A validation entry point checks a catalog WITHOUT
  initializing a world and returns a machine-readable list of violations (per
  molecule/atom, with reason). Must cover at minimum:
  sites count ≤ PER_MOLECULE_LIMIT; every site radius ≤ RADIUS_LIMIT (12.5 Å);
  σ within [SIGMA_MIN, SIGMA_MAX]; ε > 0 within a documented sane range; mass > 0;
  MoI ≥ 0; type count ≤ TYPES_LIMIT; duplicate names; malformed JSON.
  The editor uses this for live feedback while the user draws.
- **F10-R3 Queryable limits.** All constants the editor UI needs to constrain its
  controls (site limit, radius limit, σ/ε ranges, types limit, velocity cap, density
  helpers) are queryable from the library at runtime — no duplicated magic numbers in
  C#. (`GetLibraryConstants`/`GetMoleculeSpacing`/`GetMaxFillDensity` already exist;
  requirement is completeness, whatever the final shape.)
- **F10-R4 MoI convention.** The engine must support: (a) explicit MoI from JSON
  (current behavior), and (b) auto-computed MoI = Σ mᵢ·rᵢ² from site geometry and
  atom masses. The current overload "MoI = 0 ⇒ rotation disabled" must remain
  expressible. **[DECIDE]** the JSON convention that separates "auto" from
  "no rotation" (e.g. absent field = auto, 0 = disabled).
- **F10-R5 Catalog composition.** A user catalog may EXTEND the base catalog (standard
  substances + user molecules coexist in one world) — required for test-polygon
  scenarios where invented molecules swim among standard solvents. Pure-replacement
  catalogs remain possible.
- **F10-R6 Fast recreate loop.** Full cycle "shutdown world → init with new catalog →
  spawn 50k molecules" completes in ≤ 3 s wall-clock on the reference machine.
  Hot-swapping substances inside a RUNNING world is a NON-goal (see boundaries).
- **F10-R7 Site limit.** Group 1 raises the limit to 16 (plan §A3). F10 requires
  16 as the floor; raising to 24 is desirable for star/snowflake shapes but only if
  the A3 shmem/occupancy gate passes at 24 — otherwise 16 stands. **[DECIDE]** after
  A3 measurements.

### Compatibility & safety
- **F10-R8** An invalid catalog must be rejected atomically: either the world
  initializes with the full catalog or not at all — no partially-registered types.
- **F10-R9** Save/load round-trip: a world created from an in-memory catalog saves
  the exact catalog text into the save folder and reloads self-contained (existing
  mechanism; requirement is that string-input catalogs are not exempt).
- **F10-R10** No stability regression: any catalog passing F10-R2 must not be able to
  crash kernels or trip the sanitizer purely via parameter choice (extreme-but-valid
  σ/ε/mass combinations clamp to the documented force/velocity limits like standard
  substances do).

### Non-goals
- Editing substances of a live world (recreate instead).
- Per-instance (per-molecule) parameter overrides.
- Flexible/non-rigid intra-molecular bonds.

### Acceptance
1. Validation catches each violation class in F10-R2 (directed negative tests).
2. A 16-site ring, a 6-site star, and a 1-site heavy grain — authored as user JSON —
   spawn 50k each and run the standard soak (≥1 min, no code-77, clean sanitizer).
3. F10-R6 timing measured and logged.
4. Full smoke set green.

---

## F11 — Self-gravity (long-range mass attraction)

### Purpose
"Birth of a star system": a rotating dilute cloud (~10⁵–10⁶ molecules) collapses
under its own gravity into clumps/protoplanets with orbiting debris. Gravity is a
VISUAL-physics feature: qualitatively correct collective dynamics, not astrophysics.

### Functional requirements
- **F11-R1** Every non-frozen molecule attracts every other with a pairwise
  long-range law acting on centers of mass; frozen-skin molecules contribute mass as
  sources but are not accelerated (consistent with pinning).
- **F11-R2 Force law.** F = G·m₁·m₂ / r^p with **[DECIDE]** p ∈ {1 (true 2D), 2
  (3D-like)}. Requirement on the design task: prototype both on the collapse scene
  and let the owner pick by LOOK (orbit stability vs binding strength differ
  qualitatively). The chosen p may be a compile-time constant; G must be a runtime
  parameter (see R3).
- **F11-R3 Runtime control.** G is settable at runtime from the client (scenario
  slider "gravity strength", including 0 = off). Softening length ε_soft (see R4)
  settable at init.
- **F11-R4 Softening.** Short-range divergence must be softened so that at distances
  where LJ dominates (r ≲ cutoff) gravitational acceleration is negligible relative
  to LJ forces — LJ owns the near field, gravity owns the far field. No configuration
  may push per-step acceleration past MAX_ACCELERATION limits.
- **F11-R5 Scope of action.** The solver must cover the entire ACTIVE set (up to the
  constant-active capacity, ≥ 1M particles across ~10³ domains). Inactive (paged-out)
  domains do NOT contribute mass — a Group-3 scenario runs inside a constant-active
  bbox by definition. This boundary must be documented in the scenario contract.
- **F11-R6 Update cadence.** The gravity field may be refreshed once per update (in
  prep), held constant across the narrow-phase iterations — far-field varies slowly.
  Design may choose finer cadence but is not required to.

### Physics invariants (measured on the collapse reference scene)
- **F11-R7 Momentum.** Total linear momentum drift from the gravity module alone:
  |ΔP| ≤ 1% of the cloud's characteristic momentum scale (Σmᵢ|vᵢ|) over 10⁴ updates.
- **F11-R8 Angular momentum.** A rotating cloud must not visibly spin up or down due
  to solver artifacts: |ΔL/L| ≤ 5% over 10⁴ updates with LJ interactions disabled
  (gravity-only test mode required for this measurement).
- **F11-R9 Force accuracy.** Approximate solvers (mesh/tree — implementation's
  choice) must keep RMS force error ≤ a few % of exact pairwise on a frozen test
  configuration (exact reference computed offline, N ~ 10⁴). Visual plausibility is
  the goal; the number is a regression anchor, not a physics claim.

### Performance
- **F11-R10** End-to-end update overhead ≤ 30% vs baseline at reference load with
  gravity enabled. (Kernel-level measurement via Nsight Duration only, per standing
  rule; end-to-end via wall-clock.)
- **F11-R11** Zero measurable overhead when G = 0 (feature fully dormant).

### Compatibility
- **F11-R12** Composes with uniform gravity g (they add), boundary bands, and all
  Group-1/2 features. Save/load: no per-particle state — only config (G, ε_soft, p)
  persisted in settings.
- **F11-R13** Full smoke set + self-variance bit-exactness must remain green with the
  feature DISABLED (guaranteed non-intrusion into existing paths).

### Non-goals
- Gravity from paged-out (inactive) regions; mass ledger across paging.
- Periodic/toroidal gravity; relativistic anything.
- Two-way coupling with the F12 long-range solver (sharing infrastructure is
  encouraged but not required).

### Acceptance
1. Collapse scene: dilute rotating cloud (≥ 3×10⁵ molecules) forms ≥ 2 bound clumps
   with visible orbital motion within a defined update budget (exact scene spec fixed
   in the design task; the requirement is "collapse + orbits happen, no explosion").
2. F11-R7/8/9 measurements logged; F11-R10/11 measured.
3. Soak ≥ 1 min at reference load, no code-77, sanitizer clean.

---

## F12 — Electric charges & fields

Two tiers with separate value; Tier 1 must not wait for Tier 2.

### Purpose
Tier 1 (uniform external field): liquid-crystal reorientation waves — a field flips
the alignment of 10⁶ elongated polar molecules ("LC pixel"). Tier 2 (charge–charge
forces): electrolytes, salt dissolution, charge separation, discharge visuals.

### Tier 1 — external orienting field

- **F12-R1** A substance may declare polarity. **[DECIDE]** representation: per-site
  charges q_i (Σq_i = 0 for neutral-polar; dipole emerges from geometry) vs a single
  dipole scalar +axis. Per-site charges are strongly preferred as they also serve
  Tier 2; decide once.
- **F12-R2** A world-uniform field vector E(t) is runtime-settable per frame at
  negligible cost (client may oscillate/ramp it every frame — the "voltage knob").
- **F12-R3** A uniform field exerts torque τ = p × E on polar molecules (and zero net
  force on neutral ones). Torque enters the existing rigid-body integration path and
  respects existing angular-velocity/acceleration limits.
- **F12-R4** With E = 0 the feature is fully dormant (zero overhead, bit-exact with
  today's physics).
- **F12-R5 Acceptance (Tier 1):** an elongated 2–4-site polar substance at liquid
  density visibly aligns within a bounded time when E is applied, relaxes to disorder
  when released, and the alignment wave reads on camera at 10⁵–10⁶ molecules.
  Standard soak + smoke set green.

### Tier 2 — charge–charge interaction

- **F12-R6** Charged sites (net-charged molecules allowed) interact pairwise.
  **[DECIDE]** the range model:
  (a) **screened Coulomb** (Yukawa-style) truncated at the existing LJ cut radius —
  rides the existing neighbor machinery, no long-range solver, physically defensible
  for dense/screened scenes; or
  (b) **true long-range** via the F11 solver generalized to signed sources.
  Requirement: the design task must present (a) as the default and justify (b) only
  if a target scenario demonstrably needs it. These are not mutually exclusive
  long-term, but only one ships first.
- **F12-R7** Charge parameters live in the substances catalog (validated per F10-R2
  machinery: documented q range such that combined LJ+Coulomb acceleration stays
  within limits).
- **F12-R8** Performance: with charges present, LJ-interaction phase overhead ≤ 15%
  vs baseline at reference load (the pair loop is the 67%-of-frame hot path — this
  budget is the feature's make-or-break gate). Zero overhead when no charged
  substance is present in the catalog.
- **F12-R9** No per-particle dynamic charge state: charge is a property of the
  substance (type), not the instance. Ionization/charge transfer is F13-adjacent and
  out of scope.
- **F12-R10** Save/load: nothing new to persist beyond the catalog (follows from R9).
- **F12-R11 Acceptance (Tier 2):** opposite-charged species form visible ordering /
  aggregation vs the uncharged control scene; like-charged gas shows visible mutual
  repulsion (dispersion); soak + sanitizer + smoke set green; F12-R8 measured.

### Non-goals (both tiers)
- Magnetic fields, induction, currents.
- Spatially varying external fields (uniform only; gradients would add net forces —
  revisit only if a scenario demands it).
- Polarizability (induced dipoles).

---

## F13 — Reactions A+B ⇄ C

### Purpose
Combustion fronts ("fire runs along the fuel"), explosives with chain reactions,
visible molecule assembly/dissociation at atom-level zoom. Reactions are the only
Group-3 feature that changes world TOPOLOGY at runtime.

### Rule model
- **F13-R1** Reactions are declared as data (per-scenario reactions catalog alongside
  substances): a list of rules over substance types. Two rule shapes are required:
  - **Fusion:** A + B → C (+ ΔE), with A = B allowed (dimerization).
  - **Fission:** C → A + B (+ ΔE).
  Products limited to what these shapes express; A + B → C + D is a non-goal for the
  first version **[DECIDE]** — note that combustion reads fine as fuel+oxidizer→product
  with exothermic ΔE.
- **F13-R2 Fusion trigger:** two molecules of matching types whose centers approach
  within a rule-defined reaction radius r_react (validated ≤ LJ cut radius, so the
  existing neighbor machinery sees every candidate pair) AND whose relative kinetic
  energy ≥ rule-defined activation energy E_a, react with rule-defined probability
  P per contact-step. E_a = 0 and P = 1 must be valid (barrierless, deterministic).
- **F13-R3 Fission trigger:** **[DECIDE]** the first-version model, at least one of:
  (a) collision-induced — an impact delivering relative KE ≥ E_diss;
  (b) stochastic rate — probability per step (thermal decay proxy).
  Requirement: (a) is mandatory (it makes "break molecules by shooting them" work);
  (b) is desirable and cheap. Both are rule parameters.
- **F13-R4 Mass conservation as validation:** the catalog validator must enforce
  mass(C) = mass(A) + mass(B) per rule (and reject otherwise). Site geometry of C is
  free (it is a different substance).

### Mechanics & conservation
- **F13-R5 Fusion event:** A and B are atomically replaced by one C at the pair's
  center of mass; linear momentum exactly conserved; angular momentum about the COM
  mapped into C's angular velocity to the extent C's MoI allows **[DECIDE]** exact
  convention; ΔE > 0 (exothermic) is injected as kinetic energy of C and/or local
  neighbors — convention fixed in design; ΔE < 0 (endothermic) is drawn from the
  collision energy (reaction only proceeds if available — folds into E_a).
- **F13-R6 Fission event:** C replaced by A + B placed within C's footprint with
  separation velocity consistent with momentum conservation and ΔE bookkeeping;
  products must not overlap existing molecules catastrophically (post-placement
  forces bounded by the standard clamps).
- **F13-R7 Exactness:** linear momentum conservation per event is exact (not
  statistical). Energy follows the explicit ΔE ledger; no silent energy creation
  beyond declared ΔE (this is what makes chain reactions controllable).
- **F13-R8 Event atomicity under parallelism:** a molecule participates in at most
  one reaction per step; candidate conflicts (A matched by two Bs) resolve
  deterministically; no molecule may be consumed twice or duplicated. This is THE
  correctness invariant of the feature.
- **F13-R9 Determinism:** given a fixed seed, reaction outcomes are reproducible
  run-to-run (required for regression testing; the standard self-variance methodology
  must extend to reaction scenes).

### Integration constraints
- **F13-R10** Reactions execute in the preparation phase (between narrow loops), not
  inside narrow-phase iterations — topology is stable during integration.
- **F13-R11** No reactions in the frozen skin (consistent with content-edit rules);
  molecules straddling domain boundaries react correctly via the same halo/window
  machinery that LJ uses (no missed pairs at seams, no double events).
- **F13-R12** Per-domain molecule capacity: fission increases counts — events that
  would overflow MOLECULES_LIMIT are dropped WITH a visible log signal (never silent;
  parallels the code-77 convention).
- **F13-R13** Save/load: a molecule's current type persists (already does); the
  reactions catalog is persisted with the save like substances are.
- **F13-R14** Dormant cost: a world with an empty reactions catalog runs bit-exact
  and with zero measurable overhead vs today.
- **F13-R15** Active cost: a burning-front reference scene (front sweeping through
  10⁵ fuel molecules) sustains ≥ 70% of the baseline integration rate.

### Non-goals
- Rules with >2 reactants or >2 products; catalysis; reaction networks with shared
  intermediates beyond what chained rules express naturally.
- Intra-molecular chemistry (bond-level changes inside a rigid body).
- Charge transfer / ionization coupling with F12 (revisit after both ship).

### Acceptance
1. Directed unit scenes: single A+B pair fuses exactly once with exact momentum
   conservation (numeric check); single C fissions on impact; conflict scene (A
   between two Bs) produces exactly one event.
2. Combustion front scene: ignition at one edge propagates a self-sustaining front
   through premixed fuel/oxidizer with declared ΔE; front speed responds to E_a and
   P monotonically (sanity sweep, 3 points).
3. Chain-reaction scene (explosive crystal): detonation consumes the crystal without
   code-77 within tuned parameters; overflow-drop signal (F13-R12) demonstrated in a
   deliberately overloaded scene.
4. F13-R9 determinism: two seeded runs bit-identical; F13-R14/15 measured; full smoke
   set + sanitizer green.

---

## Cross-feature notes

- **Ordering.** F10 → F12-Tier1 → (F11 | F12-Tier2) → F13 is the dependency-natural
  order: F10's validation machinery serves F12/F13 catalogs; F12-Tier2 may want F11's
  solver; F13 is independent but benefits from F10's validator. Owner schedules each
  as a separate task **[OWNER]**.
- **Shared budget philosophy.** Every feature must be exactly free when disabled
  (F11-R11, F12-R4/R8, F13-R14) — scenarios that don't use a feature must not pay
  for it, and the existing smoke/self-variance harness keeps guarding the core.
- **[DECIDE] queue** (one line each, needed before the respective design task):
  F10-R4 MoI JSON convention; F10-R7 site limit 16 vs 24 (after A3 data);
  F11-R2 force-law exponent (after prototype); F12-R1 polarity representation;
  F12-R6 screened vs long-range Coulomb; F13-R1 whether C+D products are needed;
  F13-R3 fission trigger set; F13-R5 angular-momentum & ΔE injection conventions.
