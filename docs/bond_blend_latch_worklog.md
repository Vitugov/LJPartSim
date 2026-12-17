# Scheme Б′ (blend substitution with a latch) — Implementation Worklog

*Companion to `docs/bond_blend_latch_plan.md` (THE normative action guide —
scheme, formulas, constants, the Г audit verdicts, the ladder, the deletion list,
the engine invariants; it is self-contained and wins on every conflict) and
`docs/bond_blend_latch_concept.md` (the concept anchor — the derivation history,
optional reading).*

*This file records what was actually DONE and the decisions made along the way.
Work mode: collaborative, step-by-step; steps are defined by the OWNER, each step
starts only on owner's go. Deviations from the plan's letter are FLAGGED
IMMEDIATELY, not smoothed over (owner's standing rule).*

Started: 2026-07-25. Predecessor package: variant Г (P0–P4 + Ф′-1/Ф′-2) — its
history lives in `docs/bond_links_worklog.md`.

---

## Baseline decisions (closed BEFORE execution, owner 2026-07-24/25)

*(the plan's §4 carries the full 30-row audit; these are the five rulings that
shaped it and must not be silently re-litigated)*

- **БР-1: there is NO mechanical rupture criterion and there will not be.** Г absorbed E_load
  into the thermo channel (О7); the thermo channel dies, and the correspondence rule R1′ under the blend
  degrades to "never" (beyond r_e `U_W = 0`, `B < 0` always). The only reaper is
  the geometric 2σ cut. The material is perfectly brittle-elastic: no creep, no
  fatigue, no concentrators; cold bonds are immortal. ACCEPTED.
- **БР-2: spawned bondable matter = quenched dust.** The lazy-birth rule
  "e==0 ⇔ birth" stays UNCHANGED: `e=0` → `p16=0` → `liq=0` →
  non-sticky solid without bonds. Physically this is an instantaneous arrival at the end
  point of a quench, bypassing the window; the player must heat it. `bondable=false` gives
  the saturating encoding (`liq ≡ 1`) = ordinary matter, NOT dust. The marker
  `BOND_BIRTH_HOT` stays at all three birth sites — it is the condition
  for revisiting, should a spawn-with-temperature appear.
- **БР-3: `BondSettings.rupture` is deleted** (the cut is the only reaper and must
  always be on; `BOND_DELTA_OVERFLOW` becomes unconditionally loud).
  `thermalRupture` dies with the channel. `enabled` and `formation` stay
  (`formation` is needed by scenes to isolate channels — the whole
  attribution ladder stands on it).
- **БР-4: the notion of the "mean ε_M of a molecule" (В6) is deleted** — all its consumers
  were estimate-based and go away; κ_exo compares `ε_B_AB ≥ 1.5·ε_AB` pairwise.
- **БР-5: the BOUNDARY RULE on fade estimates.** An ESTIMATE of `|fade|` ex ante (a sum over
  the assumed coordination: `3–4.5·ε̄_M`, `9·ε_AB·k_attr`) — **into the trash in
  any role**: a validator, a soft directive, a "character classifier",
  passport diagnostics. The ACTUAL solvency of a step (the measured `S_i`
  against the real `e_i`, not enough → stall) — stays. The distinguishing criterion:
  `St` inside the latch is computed from the MEASURED `S_i` → load-bearing; `|St|` as
  a catalog characteristic → trash.

## Standing markers (watched every step)

- **`u_fade_shortfall` ≡ 0.** Under Б′ a stall DEFERS the step, it does not inject →
  the column must be identically zero. Any nonzero value = a BUG, not a
  "named mode". A gate of EVERY step of the ladder, not only the final one.
- **Occupancy of the bond force kernel.** The numbers from the docs (≈28.3 KB, 3 blocks/SM, threshold
  102400/3 = 34133 B) are NOT to be taken on faith — re-measure with the shmem gate at step 3
  (the u8→u16 plane adds 3072 B; the computed margin is ~2 KB).
- **Rewrite the rationale of В3 (one bond/site/round) IN A CODE COMMENT.** The old one
  ("an energy fuse against ε_B/2 credits") is dead; the new one is a throttle of
  sub-band recalescence + the band gives time. Otherwise the throttle will be removed at the first
  optimization, citing the wrong rationale.
- **"The dump never mutates" became CRITICAL**: the latch mutates `e_int` →
  the dump path must run ONLY the p16 dispenser, never the full bake. A precedent of
  the trap: the bondformation D gate caught a double booking through repeated dumps.
- **The stale-kernels trap.** ANY edit of `.cuh`/`.h` → `touch` the instantiating
  `.cu` BEFORE Build (`world_simulation_manager.cu` + the relevant `SimTests/*.cu`);
  check the fact of recompilation by the `ptxas -v` lines.
- **Plain worlds are bit-exact throughout** — goldens `d0_star` /
  `mech_tunnel` / `react_energy` ×3 after every step. The goldens of bond scenes
  are regenerated only by a commit that EXPLAINS the change of physics.
- **A recorded option, do not introduce without data**: a soft floor `liq_pair > 0.1` at
  birth (cuts the credits at the bottom of the window, an excursion up to 30%) — the first thing to try
  at recalescence spikes.
- **Out of the package**: the substrate pump of standing lattices (~k^1.25 in ε_B; the mechanism is NOT
  identified — positions were refuted by a 32-bit experiment, accelerations by a
  float32 experiment). A standalone non-urgent task, here just do not
  confuse it with the scheme's drift.
- **A DEFERRED TASK (owner 2026-07-27, from the Ф4 question В2): rework
  the newborn rule.** `e == 0` as a sign of birth is the wrong carrier
  (a sensor value instead of an explicit event); the owner: formulate a rule
  of the form "the energy must be WRITTEN at birth". The direction: all three birth
  sites are already marked (`bond_birth_guard` — spawn / E1 products / T2 tunnel);
  the right fix — the birth site itself writes the initial e and phase
  (f(e_birth)), the lazy branch in the bake is deleted entirely. For Ф4 — a temporary
  simple solution (the owner's choice 2026-07-27): **a stall never drains
  the wallet to zero — it leaves at least 1 quantum of e**; the lazy branch `e == 0` is
  not changed. This closes the NEW leak-teleport channel that the stall introduced
  ("drained → the molecule passed for a newborn → the deferred debt was written off
  for free"). An old channel of the same class (another door brings e to exactly 0 —
  e.g. the clamped subtraction of X2 — with liq > 0) existed already in Г and stays
  as it is until the rule is fully reworked.

---

## Log

### 2026-07-27 — POST-PACKAGE TESTING: the bondbody stand (a gameplay body) + the investigation of the "pump" = TWO TEMPERATURE SCALES

**The stand (commissioned by the owner):** `SimTests.exe bondbody [ramp]` — a gameplay
route of a solid body: lattice fill 1.0 (latticeBonds = 0), cutting off the upper
third (a free surface), gravity g = −1, charging up through the window, a
linear cooling ramp (the rate knob), cold parking; catalog R = 3,
c ∈ {10, 25, 50}. Plus `bondbody pump [target] [coupling] [hold] [nve] [cut]
[g]` — a discriminator rig for the pump (NVE tail, full box, kinetics in the
field). The report tool `tools/bondbody_report.py` (interior/surface by
geo-coordination, a defect map, npz). The scene is NOT in smoke; the engine is untouched.

**Finding A (a product hole, the owner's decision — do NOT fix):** `UniformFill`
does not stamp `bond_tag` → the dedup gate rejects every birth → bondable
matter from an ordinary worldgen fill is FOREVER inert (measured: 0 bonds over a
full transit of the window). Tags are stamped only by `BondLatticeFillStrategy`
(`latticeBonds = 0` = "gas with tags" — use it). Spawning via
`SpawnMolecules` is fine (`bond_birth_guard`).

**Finding B (THE MAIN ONE — an authoring rule): the "buffer pump" = a discrepancy of two
temperature scales, the engine is correct.**
- The thermostat target (`SimAPI_AddThermoZone`, `temperatureFactor`) is a SPEED:
  `target_kin = target²` (tools_state.h:13), the rescale keeps v_rms ≈ target.
- The melting window `{T_lo, T_hi}` is the T_buf = E_buf/c scale.
- The X1/X2 exchange honestly EQUIPARTITIONS the buffers to the energy per degree of freedom:
  **T_buf(equil) ≈ ¼·m·v_rms²** — measured with targets v 13/16/24 + an NVE control
  (plateaus 451↑/700/1417↑ against predictions 464/723/1570, ~3%); in the bonded
  phase inside the window the factor is ~0.53 of the ideal (positive control:
  v 2.31 → T̄ 9.1, slope +0.00001 — stands rock-still).
- The scenes (bondbody v1-v3 AND the bondheat idiom "target = t_hi + 4") put
  window numbers into the speed knob: for m = 12 "target 16" = kBT ≈ 720 = ×44
  above the window. The "pump" was a slow (~10-20k upd at density 1.0)
  seeping towards this honest equilibrium; the thermostat is the source (the NVE leg:
  the slope falls ×30 without it), the rectifier is the exchange. The adaptive stops of bondheat
  (by the measured T̄_buf) stopped halfway and hid the effect.
- **CONVERSION RULE: the zone target v = 2·√(T_intent/m)** (mixtures — the mean
  mass; a heavy substance heats ∝ m more at the same knob). The inertia of the
  buffers is huge: equilibrium takes thousands to tens of thousands of updates, the overheated
  shelf then drains just as long. The kinetic readback
  (`GetDomainTemperatures`) is √T_kin; there is no buffer readback in the API (a candidate).

**The body on the honest scale (ramp 2000):** the transit of the window completes INSIDE the ramp
(cold legs 350/50/400 upd) — the rate knob owns the quench. Interior
(geo ≥ 6, skin excluded): n_b mean **5.999 / 5.89 / 5.65**, median 6,
defects (n_b < 6) **6.4% / 8.0% / 14.6%** for c 10/25/50; n_b ≥ 6 for the fluid
89.3/88.4/80.6%. The trend "slower transit → fewer defects" + recalescence
at small c self-slows the transit and improves the binding (§3.4 live).
`u_fade_shortfall ≡ 0` in all runs.

**Loose ends:** melt incomplete (a residual skeleton ~1-1.5 bonds/mol at T̄~23 over
15k upd — diffusion is slow; the ramp partly re-crystallizes around the
backbone); the owner's questions on the map — 5-bonded at the full comb and 7-bonded
(hypothesis: the second coordination shell of the lattice √3·r_e = 1.943σ < 2σ
of the cut — stretched "ghosts" inside the cut; diagnostics as the next step);
re-checking F2/low densities against the equipartition law; the ramp ladder
rate 2000→1000→500.

**ADDENDUM (same session): a clean 3-phase experiment + the drift passport.**
- The owner's clean protocol (spawn hot with a `DebugSeedEInt` seed → hold in the
  ordering band [12.8, 14.2] = the ONLY knob → a fast drain
  of 1000 upd), c = 10, the hold ladder 0/2k/8k/24k: **the bulk under-bonding
  n_b < 6 = 0.86/0.47/0.23/0.40%** (the goal "an almost perfect crystal"
  achieved); the hold cures OVER-BONDING (ghosts n_b = 7: 25.5% → 16.5%,
  saturating at ~8000 — the owner: do not run longer than 8000). A FINDING: the invariant
  "no bonds above t_high" is physically unattainable — the per-molecule e
  is BOLTZMANN (an exponential distribution, spread = mean): at the hold
  55-64% of the fluid is instantaneously below t_high (= the 1−e^(−12/13.5) prediction),
  the state = an equilibrium churn of weightless bonds, the graph converges to
  the crystalline one already at the hold. A hot seed of the skin blocks welding-on
  to the walls (the skin is forever p = FULL) — the wall layer is "defective" by
  construction, an artifact of the protocol.
- **The drift passport (`bondbody drift`, NVE 6000 upd, extrapolated to 360k
  upd/hour at 100 upd/s, the owner's threshold 20%/hour):** a cold body
  under gravity **+13.1%/hour** (0/6 churn — only finishing off the ghosts); a cold one
  without gravity **+17.0%/hour** (the balance closure +0.04 u/upd ≈ zero —
  the metrology is clean); a body in the middle of the window **−86%/hour = it COOLS**
  (the self-ignition of the pre-Б′ class is dead; gravitational creep re-densification is going on,
  mgh +10 u/upd). ALL WITHIN the threshold — we do not dig deeper (the owner's
  decision). Incidental facts: (1) the body does not cool below ~T_lo over practical
  times — the exchange door freezes together with the material (the flow ∝ the impulses
  of collisions), the buffer heat is LOCKED in the solid; (2) the meter's `gy` mirror
  does not see uniform-Y gravity (u_ext ≡ 0 with a live phys.gravity) — closing the
  balance of gravity scenes requires a manual mgh correction (a candidate for a fix
  of the meter); (3) the linear extrapolation is an upper bound: the source of the cold
  drift is mostly creep, decaying as the re-densification proceeds.

### 2026-07-25 — package start (docs only, no code)

- The Ф′/Г reassessment session is closed: thermal rupture as an ordering engine rejected
  as incompatible with low `c`; the wallet directive `c·t_hi ≳ |fade|`
  dismantled; R1′ (excluding a pair from LJ + the θ line) rejected for the asymmetry of
  melting; Variant 1 chosen (LJ orders — bonds fix) and scheme Б′
  (blend weights + a latch), that is, a return to the ORIGINAL variant of the spec with the forces of Г.
- Created: `docs/bond_blend_latch_concept.md` (the concept anchor, a registry of rejected
  moves) and `docs/bond_blend_latch_plan.md` (the normative full guide:
  scheme §2, arithmetic §3, the Г audit §4 — 30 rows of verdicts, deletions §5,
  ladder §6 — 7 steps, constraints §7, invariants §8).
- Step 0 (the audit of the Г decisions) DONE — the result is in plan §4; the owner's five verdicts
  are closed (БР-1..БР-5 above).
- This worklog was created.
- **The state of the tree at the start:** Ф′-2 is NOT committed (the scene
  `SimTests/scenarios/bondheat_test.{h,cu}`, `tools/bondheat_report.py`, the command
  in `main.cpp`, the vcxproj/filters registrations, the erratum comment of section E
  of bondthermal); three new docs (concept/plan/worklog) are also in the working tree.
  Not a single line of the Б′ scheme's code has been written.
- Next step: **Ф1 — catalog v5 + validators** (plan §6, row 1) — on the
  owner's command.

### 2026-07-25 — Ф1 DONE (catalog v5 + validators; all gates green)

**The validator (`substance_validator.cpp`):**
- version 4 → **5** (a hard reject without a migration path — the precedent of Р1);
- parsing of `rupture{K, P0}` and the family `RUPTURE_MISSING / FORBIDDEN / K_RANGE /
  P0_RANGE` DELETED;
- §3.1.5 `PAIR_FORMATION_CLAP` DELETED (birth at the weight (1−liq_pair) = 0 does not
  give a drop to the bottom of the well; plus the bar was estimate-based — БР-5);
- §3.1.6 `PAIR_CORRIDOR_COLLAPSED` DELETED entirely together with `mean_eps`
  (it gated the thermo corridor + an estimate-based bar — БР-4/БР-5);
- §3.1.4 dt budget: **SUM → MAXIMUM** (`max((57+2ᾱ²)·ε_B, 57·ε_M)`) — the
  blend weights are convex, the Д7 additive died. The bar is RELAXED, so not a single
  previously valid catalog broke.

**Config (`bond_wca_config.h`):** deleted `CLAP_VLIMIT_FRACTION`, `TAU_EST`,
`T_EST_MARGIN`, `CORRIDOR_MIN_LOG` + their static_asserts.

**Catalogs → v5:** the master `Sim/substances.json` (+ the `rupture` block removed from Water)
and 15 files of inline catalogs (betascan, coulomb, mech, golden, energymeter,
energyledger, fissioncal, openworld, determinism, reactions, twolayer,
bondthermal, bondphys, bondheat, substances_test).

**Test `substances_test.cpp`:** the RUPTURE_*/CLAP/CORRIDOR sections deleted; a NEW
positive reject `UNSUPPORTED_VERSION (v4)` (a near miss after the bump);
a NEW section `RUPTURE_REMOVED`; the dt-budget comment re-derived for MAX.
**178 checks / 0 failures** (was 198 — minus the removed classes, plus two new ones).

**Gates (all green):** `substances` 178/178; **FULL smoke 20/20**; goldens
`d0_star` / `mech_tunnel` / `react_energy` — **all three BIT-EXACT**. The build is
incremental (not a Rebuild, see deviation О-1), with a touch of
`world_simulation_manager.cu` before Build.

**DEVIATIONS FROM THE LETTER OF THE PLAN (flagged immediately):**
- **О-1. The carriers of the rupture law are LEFT alive-but-dead.** Plan §6 row 1
  required deleting `RuptureLawDef`, `MoleculeDef.rupture`,
  `MoleculeType.ruptureK/.ruptureP0`, `MoleculeRuptureLookup` + the slot and the builder
  already at Ф1. NOT DONE: `MoleculeRuptureLookup` is consumed by the thermo-verdict
  kernel, so deleting them would have dragged the deletion of the kernel file (the work of step Ф2) into
  Ф1. Since the parser no longer fills `def.rupture`, the branch
  `if (mol.rupture.has_value())` in `build_flat_arrays` never fires →
  `ruptureK/P0` stay 0. They die at Ф2 together with the channel. **Consequence: the size of
  `MoleculeType` did NOT change → a Full Rebuild was not required** (the plan
  predicted it).
- **О-2. `P_MAX` is left** in `bond_wca_config.h` — it is consumed by the thermo kernel,
  dies at Ф2. Only the four estimate-based bars were removed.
- **О-3. The NEW violation code `RUPTURE_REMOVED` is an addition beyond the plan.**
  The plan said only "delete the RUPTURE_* family". A `rupture{}` block remaining in a catalog
  is now LOUDLY rejected rather than silently ignored — this is
  the doctrine of §1.2 ("a contradictory declaration is an error, not a silent
  ignoring") and a migration safety net. **Requires the owner's confirmation.**
- **О-4. `bondheat` — a compile-only minimum.** `rupture` was removed from three
  inline catalogs, the argument `K` of `make_sweep_json` that became dead was removed. Its
  §0 gates of the wallet/St/corridor (`FADE_LO_K`, `FADE_HI_K`, `cc.K`) REMAINED and
  are now doomed to fail — the scene is not in smoke, its reformulation is Ф6 per
  the plan. I did not fix it, so as not to blur the step.
- **О-5. `bondthermal` — by the owner's option (а)**: the catalog is migrated, the scene
  builds and loads; its thermo sections will lie down (P0 = 0 → no thermo-kills).
  Deleting the scene is Ф2. It is not in smoke, it does not affect the Ф1 gate.

Committed as **17c73a9** (О-3 confirmed by the owner), not pushed.
Next step: **Ф2 — the death of the thermo channel + removing the flags** (plan §6, row 2).

### 2026-07-25 — Ф2 IN PROGRESS (the tree DOES NOT COMPILE — an unfinished refactoring)

**A PROBLEM WAS FOUND THAT WAS NOT IN THE PLAN — and a decision (requires the owner's
knowledge).** The plan said "the 2σ cut becomes unconditional". But the cut is the
ONLY mutation of the catalog that the resolve chain makes, and the dump path
(`debug_resolve_bonds`) runs the same chain. In Г this was cured by forcing
`bond_rupture = 0` on the dump path. By making the cut literally unconditional we would
**break the standing marker "the dump never mutates"** — and with it the
byte determinism of dumps, the pair-multiset preservation gates in `bondstorage` and
the discipline "polling does not tick".
THE DECISION: the user flag `BondSettings.rupture` DIES (БР-3), but
an INTERNAL hygienic switch `KernelDataSet::bond_cut` appears —
1 in every real update (hard-wired at the place where the KDS is assembled, NOT plumbed from
settings and NOT a catalog knob), 0 ONLY on the dump path. This is not
a return of the flag: it has neither authoring nor scene access.

**Done:**
- `bond_preparation_phase.cuh`: the include and the launch of the thermo verdict removed.
- `3_bond_resolve_fused_operation.cuh`: the locals `rupture`/`thermal` → `cut_on`
  (from `bond_cut`); the thermo-matching branch (~50 lines: hash, notes, cost, signed
  atomicSub/atomicAdd into e_int) DELETED entirely; the cut and the marker
  `BOND_DELTA_OVERFLOW` are no longer gated by a settings flag; the header comment
  and the dump discipline re-derived.
- `kernel_data_set.h`: `bond_rupture` → `bond_cut` (with an honest comment
  "dump-hygiene only"); `bond_thermal` and `bond_thermal_presample` deleted.
- `world_simulation_manager.h`: `SystemsWiring` — deleted `bond_rupture`,
  `bond_thermal`, `bond_thermal_presample` (`bond_formation` remained).
- `world_simulation_manager.cu`: the KDS assembly `.bond_cut = 1`; the dump path
  `.bond_cut = 0`.

**BROUGHT TO A BUILD (2026-07-25, the second half of the session).** All 13 items of
the list below are executed; the Full Rebuild is CLEAN (Sim.dll + SimTests.exe).
Deleted files: `2_bond_thermal_verdict_operation.cuh`,
`molecule_rupture_lookup.h`, `molecule_rupture_builder.h`,
`bondthermal_test.{h,cu}` (+ all vcxproj/filters registrations + the main.cpp command).
Closed О-1 (the carriers of the rupture law: `RuptureLawDef`, `MoleculeDef.rupture`,
`MoleculeType.ruptureK/P0`, the lookup slot, the builder, the filling in the catalog) and О-2
(`P_MAX`/`MAX_P0`). Removed the `.sdef` `BondSettings.{rupture, thermalRupture}` +
the json keys + the initializer rejects + the MAX_P0 computation + `thermal_notes` +
`BOND_THERMAL_NOTE_NONE` + `bond_thermal_hash` + the STAGE-0 rider + the scene
settings.
A TRAP THAT COST ONE BUILD: replacing `{` with `if (cut_on)` ate the opening
brace — 30 "identifier undefined" errors further down the loop body. Check the brace
balance right after block edits.

**GATES OF Ф2:** goldens `d0_star`/`mech_tunnel`/`react_energy` — **all three
BIT-EXACT** (plain worlds untouched: neither the `.sdef`, nor the change of the size of `MoleculeType`,
nor the death of the channel moved a byte). FULL smoke **19/20**; `bondrupture` PASS,
`bondformation` PASS. **`bondstorage` RED — 62 passed / 3 failed**, all three
of one class: "bond pair multiset EXACTLY conserved" through drift (B), paging
(D), save/load (E).

**THE CAUSE OF THE RED IS EXPECTED, the plan foresaw it** (§6 row 2: "the expectations
re-derived where the always-on cut moves them"). `bondstorage`
never set `bond.rupture`, i.e. it lived with the cut OFF, and its
invariant "no record dies" was legitimate. Now the cut is always on,
and bonds stretched beyond 2σ die LEGALLY. I did not fit the bar (the rule
no-test-fitting) — re-deriving the expectation requires the owner's decision, see the report.

**THE OWNER'S DECISION on the red `bondstorage` (2026-07-25): OPTION (а) —
soften the scene, do not touch the bar.** The owner's wording: "make a normal
solid body of monatomic molecules and give all molecules the same velocity in
one direction — that way molecules will move from domain to domain. Only the bonds have to be created
meaningfully (a comb layout of the molecules, 6 bonds per molecule)".

WHY THIS IS STRONGER THAN MY OPTION (в): a rigid TRANSLATION of the whole block gives
inter-domain migration at ZERO relative motion → no bond
reaches 2σ → the exact bar of multiset preservation lives, AND the
proof of migration (section C) is not lost. The fork "accuracy versus
migration" that I described dissolves — no compromise is needed.

**WHAT EXACTLY TO DO (not re-derived — execute):**
1. `Sim/domains/worldgen/bond_lattice_fill_strategy.cu`,
   `stamp_bond_lattice_kernel`: currently the graph is SQUARE (`i = idx % w`,
   `j = idx / w`, four neighbours, `uint32_t tags[4]`, degree ≤ 4). HEXAGONAL
   adjacency is needed: (i±1, j), (i, j±1) and (i∓1, j±1) by row parity
   → `tags[6]`, degree 6; the canonical insertion sort by partner_tag stays
   as it is (just on 6 elements).
2. Positions come from the REUSED `UniformDomainParticleFiller`
   (a square grid) — a hex variant of the layout is needed: odd rows
   shifted by half a step, the row step = step·√3/2, and the step itself = **r_e = 1.122462·σ_AB**,
   so that the bonds stand at the bottom of the well (zero force, nothing to stretch).
3. Velocity: the same vector for ALL molecules (a new parameter of
   `BondLatticeFillStrategyParameters`, e.g. `driftVx`/`driftVy`);
   `temperatureFactor` for the transport world = 0 — any thermal relative
   motion is itself the source of stretching.
4. `SimTests/scenarios/bondstorage_test.cu`: the transport sections B/D/E are moved
   to this world; **do NOT touch the bars "bond pair multiset EXACTLY conserved"** —
   that is the whole point of option (а).
5. Gates: `bondstorage` green in full, FULL smoke 20/20, goldens ×3 BIT-EXACT
   (the latter are already green and do not depend on the scene).

**Ф2 WAS NOT COMMITTED** — the commit comes after `bondstorage` is closed.

### 2026-07-25 — Ф3 DONE (the liq_t thermometer, BAND = 0) + the rework of section D

**The type by the project convention (the owner's directive):** `using liq_t = uint16_t` +
`LIQ_FULL = 65535` were introduced in `base_types_declaration.h` next to `e_int_t` /
`tracked_id_t` and carried EVERYWHERE. The type's comment records why the width is
load-bearing and not stylistic: u8 fails twice — the latch step is sub-byte by
construction (rounds to zero → a thermometer deadlock) and an 8-bit APPLIED weight
brings back ringing on the quantization floor (one tick of 1/255 books S_i/255 = St steps
of the phase; at St > 1 an overshoot). fp16 is worse: coarsest at 1.0, exactly where the band is.

**Carried through:** `BondCatalog.liq8` → `phase` (liq_t); the window plane
`BondWorkspace.liq` u8 → liq_t; `BondTransfer.liq8` → `phase`; the scale of the table of
bounds 255 → LIQ_FULL (both branches, including the saturating one for `bondable:false`); all
four launches of the bake; the force kernel and the meter (`0.5/255` → `0.5/LIQ_FULL`, the shared
Slots); the formation notes; fused (the δ gate); the WCA list; row scatter and transfer
export. **The formation gates were moved to the PHASE, not to the derived weight** — with
the ramp-up band the weight saturates over its whole width, and a check "weight < 1" would have forbidden
formation exactly where it must go.

**`BOND_PHASE_DEADBAND = 256`** — a new named constant: it keeps the
PHYSICAL width that u8 had (1/255 of the window), so that Ф3 stays a clean step of
attribution (only the resolution changes). Ф4 will lower it to units, shrinking
the unbooked remainder ~64 times.

**A SILENT CORRUPTION OF THE DUMP FORMAT WAS CAUGHT.** `dump_array` is a template: after widening the
plane it began writing 2 bytes per element, while the reader of `bond_dump.h` expected 1 —
everything that follows in the file silently shifted. LBNP bumped v2 → **v3**, the reader
extended. A lesson of a general class: a change of the width of a field dumped by a template
writer MUST be accompanied by a version bump — the compiler does not catch this.

**REWORK OF SECTION D OF `bondformation` (the owner's analysis).** The old gate compared
the distributed plane with the CPU replica `f(e)`, tolerating a fixed percentage
of "event-touched". The owner pointed at two errors in the very premise, both confirmed:
1. **The phase is NOT a pure function of `e`.** The bake ANCHORS it: inside the deadband
   the stored value FREEZES and does not follow `f(e)` at all (intentionally — an unconditional write
   leaks, the lesson of P3). So it depends on its own previous value, and
   it cannot be restored from outside from `e` alone.
2. **The tolerance in fact bounded |f(e_at_bake) − f(e_now)|**, that is, the COOLING
   RATE of the scene, not the correctness of the mechanism. The percentage was a calibration for the
   old byte resolution and drifted as soon as the phase became more precise.

The section is split into two questions that it was mixing:
- **D1 — DISTRIBUTION, EXACT** (a new gate): "every window cell carries the phase
  of EXACTLY its own molecule" — pure addressing, zero tolerance, zero dependence on
  the scene. It had not been checked at all before, and this is the most dangerous class (a cell
  holds the value of someone else's molecule). For it a persistent phase was added to LBND,
  the dump bumped v1 → **v2**. **PASSED** — incidentally refuting my working hypothesis
  of a pairing desync between dumps.
- **D2 — A REPORT, not a gate**, and here is why.

**FINDING D2 (a defect nobody had seen).** In `HomeBake` the order is this:
compute `liq_new` from the CURRENT `e` → book (changing `e`) → write
`phase := liq_new`. That is, what is stored is `f(e BEFORE the payment)`, while the dump holds `e`
AFTER. For any molecule that has gone through a transition they diverge by exactly the size of
the payment — **the invariant that D2 supposedly checked does not exist**. Confirmation
from the data: over the measured update ZERO bonds were born, yet 97 molecules out of 4875
are still out of band (the worst: the phase is saturated against `f(e)` at the bottom of the window) — it
cannot be put down to events.
And this is exactly the defect for the sake of which the LATCH is introduced: the explicit bake aims at the
pre-payment `e`, the payment moves `e` away, the next update catches the front again — the
ringing λ = −St, alive in the current code. The latch solves the self-consistency, after which the phase and
`e` are consistent BY CONSTRUCTION. **D2 is re-armed as an exact gate with zero
tolerance at Ф4** — the instruction is written right in the body of the test.

**Gates of Ф3:** `bondformation` **19/0** (there were 18 checks — D1 was added);
`bondstorage` 64/64; `bondrupture` 26/26; **FULL smoke 20/20**; goldens
`d0_star`/`mech_tunnel`/`react_energy` — **all three BIT-EXACT**; shmem ALL OK.
Full Rebuild + a version bump of the bond section (the size of `BondCatalog` changed — old
bond saves are rejected by the block-size guard).

**Mistakes of the step, so as not to repeat them:** (1) I built `Sim\Sim.vcxproj` directly —
CLAUDE.md explicitly orders building the `.sln`, otherwise the GCore include paths break; (2)
I did the edit of the replica in the test by half (left the saturating branch at 255), which
led to a false hypothesis about "someone else's sort" — on a change of scale edit ALL branches
of the formula; (3) `Set-Content -Encoding utf8` in PS 5.1 adds a BOM — check and
strip it.

### 2026-07-27 — Ф7 DONE: documents synchronized with the code. THE Б′ LADDER IS CLOSED IN FULL (Ф0–Ф7)

**The spec `bond_physics_spec.md`** was brought to Б′ by surgery on sections (the normative
one in a conflict is the Б′ plan, built into the new preamble): a Б′ patch preamble;
§1 → schema v5 (the rupture{} block removed from the example/policy/registry); §1.4 →
a graveyard of the wallet directive (БР-5); §2.3 — K/P0 removed; §3.1 — the row of
schema v5, the dt budget SUM→MAXIMUM, the clap (§3.1.5) and corridor
(§3.1.6) validators → graveyards; §4.2 rewritten (the u16 thermometer, the band + cap +
threshold rule, a reference to the latch); §5.2/5.3 returned to the BLEND (the bond leg
(1−liq_pair) without λ; the properties of the blend; saturation per site); §6.1 — gates
by COORDINATE + δ with the blend weight; §6.2 → ONE reaper + the reciprocity sweep; §6.3 —
the thermo stage of the map removed; §7.2 — the thermo cost → "does not exist"; §7.3
rewritten entirely (the latch: the incremental form, integer-first + the
segment rule, the stall, the time convention, sharp gates); §8 — the dead constants
(K/P0/P_MAX/MAX_P0/τ_EST/T_EST_MARGIN/CORRIDOR_MIN_LOG/CLAP_VLIMIT_
FRACTION) replaced by the constants of Б′ (BAND/BASE/N_MIN/CAP/DEADBAND/
DENOM_MIN), the dead "recorded options" of the thermo channel removed.
**The concept** is already clean (the dismantling of the wallet in §5 row 2 is explicit; no estimates of |fade|
remain), required no edits. **`fade_ledger_fix_plan.md`** —
a closing header "a historical registry of a dead end": only
the lesson of §0.1 (close the loop in E_phys) and the pump's ksweep (the open task §7.6) are declared alive.
**CLAUDE.md**: the Stage line of the ring was brought to the order (б) (wall_list →
K0/K1 → X1/X2 → resolve (dict → mutual prune → notes → fused) → latch+WCA →
measure.bond → K2); SMOKE_SET = 21 entries (+bondlatch with a description).

No live references to the |fade| estimate remain in the normative docs (all
mentions are graveyards/registries with the explicit verdict БР-5).

**THE RESULT OF THE Б′ PACKAGE (Ф0–Ф7, all steps closed, 5 commits of this session
17c73a9..HEAD, not pushed):** catalog v5 → the death of the thermo channel → the u16
thermometer → BLEND+LATCH (integer-first, stall, order (б), sweep... the sweep is
Ф5) → the ramp-up band with the cap and the threshold rule → scenes (the band passport
MEASURED: residence min 72 ≥ 60, median n_b = 4 = z/R on the κ_exo floor;
quench regimes: glass 3.73 bonds/mol ↔ dust class 3.19/3.14) → documents.
Five defects beyond the plan were found and closed by the stands: the store teleport at
clamps, a defect in the direction of the guard (the plan's formula was corrected by the incremental
form), the seam "sleep versus cut" (the reciprocity sweep), the u8-cast bug
of the Ф3 replica, the drain channel of the lazy branch. Open loose ends (planned, §9):
calibration of BAND/N_MIN/DENOM_MIN/DEADBAND by stands, a soft floor of liq_pair
at birth (by data), the substrate pump (ksweep is alive), kinetic
booking of the latent heat (PHASE 2), reworking the birth rule (the deferred
task В2 above), transport of bonds through motion (a separate task of the
owner), the 16 B spill of the bond kernel (+2.0% ncu — to be returned if needed).

### 2026-07-27 — Ф6 DONE: scenes for Б′ (the band passport measured, quench regimes reproduced)

**bondheat rebuilt (surgery per the agreed В4):**
- DELETED: §0 "catalog discipline" (all bars based on an ex ante estimate of |fade| —
  БР-5), S1 (the pump stand on classes A/B), S2 (reheat cycles), S3
  (quench-into-dust per Д10), class A (the wallet violator — died with the directive),
  the `K` field of the catalog class, the constants TAU_EST/T_EST_MARGIN/CORRIDOR_MIN/
  FADE_LO_K/FADE_HI_K. In total −330 lines of dead Ф′ semantics.
- NOT TOUCHED: **ksweep** (the pump ladder vs ε_B — feeds the open task §7.6)
  and **formon** (the formation passport, three legs).
- THE NEW DEFAULT = **THE BAND PASSPORT**: a hard quench of a bondable liquid
  (density 0.9) on the catalog of the κ_exo FLOOR (ε_B/ε_M = 1.5 — the lesson of §3.1: gate on
  the guarantee, not on a favourable ratio), per-molecule tracking by tags:
  the time in the band + n_b at the exit downwards; the raw series into CSV → npz + a plot
  (`tools/bandpass_report.py`); the meter opens ON THE SLAM (the Ф′ discipline:
  the balance covers the transit, not the population storm).

**MEASUREMENTS (11500 molecules, three regimes by one constant, rebuilds):**
| regime | residence min/p50/p90 | n_b at exit p10/p50/p90 | final bonds/mol |
|---|---|---|---|
| BAND 0.3, N_MIN 60 (prod) | **72** / 111 / 277 | 2 / **4** / 5 | **3.73** |
| BAND 0.3, N_MIN 1 (no cap) | 1 / 29 / 83 | 0 / **2** / 4 | 3.19 |
| BAND 0 (no band) | — | — | 3.14 |

- **The Ф5 gate "residence ≥ 60" holds with a margin**: min 72 (the floor division
  of the cap makes the guarantee a true minimum).
- **The Ф5 gate "n_b ≥ z/R = 4" holds AT THE MEDIAN on the κ_exo floor** — the load-bearing
  rationale of the band (§3.1) MEASURED for the first time. The cap buys binding: without it the
  median falls to 2 (an endothermic start of the descent), without the band — the bonds
  get completed already on the ramp (final 3.14 against 3.73).
- The scene's honesty: on gas 0.4 the median n_b was 2 NOT because of the band but because of
  the absence of neighbours — the scene was softened to 0.9 (the no-test-fitting rule:
  the bar z/R = 4 was not touched).
- The balance bar of bandpass = 0.6% of the thermostat door's flow (the furnace drain
  ~13M units; the remainder −75k = 0.5% = the class floor of the v2 NVT door 0.4%, not
  a bond leak; the bond zeros are held by the sharp gates: shortfall ≡ 0, bondlatch L2/L4,
  NVE bondformation −762 on a low-flow scene).

**bondlatch added to SMOKE_SET (21 entries; the owner's В3).** bondphys
checked under Б′ without edits (the scene's gates are compatible with the scheme). CLAUDE.md
is synchronized in Ф7.

### 2026-07-27 — Ф5 DONE: the ramp-up band + the cap (all gates green; three defects found and closed)

**Agreed with the owner BEFORE the step:** the rule "a border step stops
at the border" ("the door threshold") — the bake branch is chosen by where the molecule
STANDS (not the OR condition of the letter of §2.6): the band (p > BASE) steps freely with the cap and
is clamped at the border from above; the ramp (p ≤ BASE) books by the latch with a target
clamped at the border from below. A crossing costs +1 update; in return no
share of the weight moves without payment (the OR branch would leave up to CAP/BASE ≈ 0.7%
of the weight × S unbooked at every crossing).

**Config:** `BOND_BAND_FRACTION = 0.3`, `P_BAND_BASE = 45875`,
`BOND_BAND_MIN_UPDATES = 60`, `BOND_BAND_CAP = floor(19660/60) = 327` (floor —
the guarantee of ≥ 60 is minimal); test regimes by one constant (N_MIN = 1 → CAP =
width = "no cap"; BAND = 0 → the band is unreachable = Ф4 byte for byte).
**Weight:** w = min(p, BASE)/BASE — saturation PER SITE at staging (u16 min,
zero growth of shared); the wca saturation predicate `>= BASE`; the birth δ on
the clamped halves (in the band δ ≡ 0 = the neutrality of the band).

**THREE DEFECTS FOUND BY THE Ф5 GATES (all closed; the hunt — through the new leg
L4 in bondlatch: an isolated latch step under the meter, all external doors closed):**
1. **Store teleport at clamps.** The Ф4 integer-first formula "store :=
   f(e_after)" is correct ONLY on the interior of the solution (the algebra of the identity); Ф5
   put the target clamp in the middle of the window (the band's door), and the store jumped to BASE,
   releasing the remainder of the bond→LJ swap for free (+10k units/record on reheat,
   the sign agreed with the S>0 channel). Closed by **THE SEGMENT RULE**: the store does not leave
   [liq_prev, liq_new] ± the backlash of the payment's rounding; on the interior — the behaviour of
   Ф4 bit for bit. The Ф4 run did not catch this, because at BAND = 0 the clamps
   coincided with the edges of the window, where f is clamped identically.
2. **A defect of direction in the formula of the PLAN's guard.** The letter of §2.6
   "(f + St·prev)/max(1+St, DENOM_MIN)" with the guard triggered steps AGAINST
   the drive (the weight flapped prev→0→1 in two updates — a force spike). The
   **incremental form** "prev + (f − prev)/max(1+St, DENOM_MIN)" was implemented —
   algebraically identical on the interior, correct under the guard; this is also
   the plan's prose ("the guard limits the GAIN ×4/update" — a response to the drive, towards
   the target). A DEVIATION FROM THE LETTER OF THE PLAN, marked here; the spec of Ф7 fixes
   the incremental form as the norm.
3. **The Ф2 seam "sleep versus cut" materialized.** The cut is two-sided only
   when both halves resolve; a diverging pair is cut by the side that
   still sees the partner, while the sleeping half stays a CORPSE — and on
   re-approach wakes up with a ONE-SIDED force (non-conservative; caught by the
   E-mirror of bondformation at 4.24 Å — inside the cut). Closed by **THE RECIPROCITY
   PASS** (`2_bond_mutual_prune_operation.cuh`): a record is alive only
   while it is in the partner's row; a resolve without reciprocity = a drop. TWO launches
   (MARK over stable rows → a barrier → APPLY, the mask in the workspace) — a merged
   check would tear on a race with its own write-backs and break D1.
   Gated by `bond_cut` (the dump does not mutate). A sleeping corpse (unresolvable)
   is legal and powerless; the E-mirror became corpse-aware: an odd count is permitted ONLY
   beyond the cut.

**Re-formulation of D2 (bondformation).** The Ф4 identity "p == f(e) in the snapshot"
held ON THE TELEPORT (the unconditional store) and in the general case is
unattainable by a snapshot: a bonded molecule under a live drive legitimately CHASES the target with
the gain 1/(1+St) — the latent plateau of §3.2 (the trace of a single molecule: p==f for eight updates
at S≈0, then it bonded → a lag). The per-update accuracy is now held by bondlatch
(L2 bit-freeze + the NEW L4: booked == −Δu_lj, the remainder −6.8 on a flow of 62k =
0.01%, the tail is quiet: e_buf exactly 0, u_lj = float noise ~2 units). D2 in the live scene =
the law "settled-or-converging" on TWO dumps with classes: settled (98.9%),
converging (to the CURRENT target), credits (the re-aim of birth), band, stall,
bonded-chaser (a plateau chase, cap 2% — an unbonded lag is impossible: |St| is small
or gain ≥ 1 — and remains a bug), dup-tags (collisions of the birth hash poison
the matching — excluded).

**NVE bondformation:** cumulative +31k (before the fixes) → **−762 units** per
run; the worst window within the bar of 5000. The Ф4 attribution "the reheat tail = the pump"
is PARTLY REVISED: the larger part was latch clamps (defect 1), the background
~±500/record remains a pump-exchange class.

**Gates (all green):** bondlatch 46/46 (the St labels → 4/15/74 — the ramp span
(1−BAND)); bondformation 27/27; bondstorage 64/64; bondrupture 26/26; shmem
OK; **FULL smoke 20/20**; goldens ×3 BIT-EXACT. The band passport (residence ≈
60, n_b at exit ≥ z/R) and the three quench regimes — in the next commit (Ф6, one
surgery of bondheat), the results will be put here.

### 2026-07-27 — Ф4 DONE: BLEND + LATCH, in one commit (all gates green)

**Preliminary Q&A (closed by the owner BEFORE the start, three questions):**
- **В1 → option (б)**: the bake goes AFTER resolve. The deciding argument, found
  during the check (beyond the owner's memory, which was confirmed): the bond leg S_i
  must walk the packs of THIS update = an exact mirror of the applied-force
  composition — a sleeping record (a dictionary miss/out of the window/an inexpressible delta) does not
  apply a force and is not booked BY CONSTRUCTION; under (а) all the "sleeps" conditions
  from fused would have had to be duplicated. The time convention re-derived:
  events book the change of composition by the OLD liq (fused reads the home catalogs
  directly), the bake books the change of liq by the NEW composition — an exact decomposition of the path,
  no circularity. Deaths are clean in any order (beyond 2σ B ≡ 0 by the taper).
  The early dispenser WAS NOT NEEDED (the owner's question "make do with one
  builder" — yes): notes switched to peer reads of liq from the catalogs (in
  the peer stage, where tag/capacity/dedup are already read; −1 shared slot), the plane of the
  window H1 is filled ONCE per update, after the bake, and always carries the
  applied weight. The WCA builder was split into a separate phase and goes AFTER the bake (its
  membership must read the same liq as the force kernel); the dump path: distribute
  → prepare → wca (the byte completeness of LBNP is preserved).
- **В2**: a stall with a floor of 1 quantum (the owner's choice, "simpler and more transparent");
  the task of reworking the birth rule is recorded above. ADDITIONALLY (a flag
  of deviation): the lazy branch got a drain guard `e == 0 ∧ liq == 0` — the channel
  "another door (the clamped subtraction of X2) drains e to exactly zero → the drained
  debtor passes for a newborn → a teleport of liq to f(0) without a booking"
  structurally exists and must be closed under the closed-NVE gate.
  The honesty of the measurement: the initial hypothesis that the measured drift of the scene =
  this channel was NOT confirmed (the drift is bit-identical before/after the fix — in this
  scene the channel did not fire); the guard stays as a structural closure of the class.
- **В3 → integer-first**: the integer payment de_q is decided first, the stored liq
  is DERIVED from the post-payment e by the same f that the gates and tests read — the pair
  (liq, e) is consistent on the integer lattice by construction; the rounding
  error of the payment (≤ ½ quantum/step) settles into the size of the step, not into a
  mismatch of the pair.
- **Naming (the owner's decision)**: there are two notions (the thermometer saturates in
  the band, the weight is pinned to 1 from 70% of the window — they diverge with Ф5), but the stored quantity
  got the name **liq** back (catalog/plane/transport/dumps; `BondCatalog.
  phase` → `liq`, `BondTransfer.phase` → `liq`), while the derived weight is only
  a local `w_pair` in the kernels, not written to memory. The gates read the COORDINATE
  (== LIQ_FULL etc.) — fixed by comments.

**Engine:**
- `bond_book_math`: δ = ½(1−liq_pair)(U_W(ε_wall) − B) — the blend weight of birth;
  at liq_pair = 1 δ ≡ 0 (the freeness of the band = this line).
- Force kernel: walk 3 = (1−liq_pair)·F_bond (λ is not read — the invariant of
  maturity); the METER — the same blend formula on the packs (Д6 died). Hoisting the own half of
  the weight in all three walks (one FMA/pair).
- The bake rewritten entirely (`1_liq_bake_operation.cuh`): FrontMark (deadband anchor
  4, the lazy branch with the drain guard) → **LiqSAccum** (three legs of the price: +½λU_L over
  base_pairlist, −½λU_W over wall∖bonded, −½U_bond over the FRESH packs; U is linear in
  liq ⇒ S_i does not depend on liq — that is why the latch is solved in closed form) →
  **HomeBake = THE LATCH** (liq_new = clamp((f + St·liq_prev)/max(1+St, DENOM_MIN)));
  integer-first; a STALL instead of the Д10 clamp: an unpayable debit pays down to a floor of
  1 quantum, liq moves exactly by the paid share, `BOND_PHASE_STALL`
  (informational, payload = the deferred remainder; at pay == 0 — silence, a retry
  every update until energy arrives) → the dispenser (the only filling of the
  plane). The feed `u_fade_shortfall` DELETED — the column became a pure tripwire.
- Config: `BOND_PHASE_DEADBAND` 256 → **4**; `BOND_LATCH_DENOM_MIN = 0.25`.
- Workspace: `fade_front`/`fade_q` → `front`/`s_q`; `BOND_FADE_*` → `BOND_S_*`.
- Marker 106: `BOND_FADE_FLOOR_CLAMP` → `BOND_PHASE_STALL`.
- WSM: `REC_BOND_PREP` ← → `REC_LIQ_BAKE` (resolve first), wca at the tail of
  the bake's record.

**Scenes/gates (all green):**
- **bondlatch (NEW, 39/39; not in smoke — the composition of Ф6)**: a bond hex lattice at
  rest (temp 0, β=1e-6 — a sub-quantum flow, the integer door of X2 rounds to
  zero; β=0 is rejected by the validator), `DebugSeedEInt` uniform into the middle of the window
  → the latch answers in ONE step and the system freezes: liq and e_int are bit-identical
  after 20 updates at St ≈ 3/10/50 (the old explicit bake would have rung on this stimulus
  with an amplitude ∝ St); ×2 determinism leg by leg. LESSON: comparison by
  slot indices falsely goes red — edge creep re-sorts the molecules;
  comparison BY IDENTITY (bond_tag), sorted triples.
- **bondformation 22/22**: D2 RE-ARMED by an exact gate — |liq − f(e)| ≤
  DEADBAND(4), beyond this zero tolerance; the stall class (e ≤ 1 quantum ∧ liq > f)
  is excluded explicitly; there are NO event exceptions (under (б) between the latch and the tail
  dump nobody writes e). Incidentally a BUG OF THE Ф3 REPLICA was caught: `liq_replica`
  cast the result to u8 (the comparison silently went modulo 256). A NEW section F:
  a meter session over the whole scene — `u_fade_shortfall` IDENTICALLY 0 over all records;
  closed NVE: |Δ(E_total) − Δ(sources)| ≤ 5000/100-update window.
  **Attribution of the bar (measured)**: the quiet phase ~±100/record, the window transit
  +400..+1100, reheat ±1700, the worst window 3358, cumulative +5.8k over 1150 updates
  on a sink of ~1.4M (0.4%) — the profile matches the KNOWN substrate pump of standing
  lattices (plan §7 row 6, an open task; the class ~6.3k from Ф′) + the noise of the
  exchange rescale; the predecessor bondthermal gated the same class with bars of
  1500–3150. The accuracy of the latch ITSELF is not covered by the bar and is proven by sharp
  gates: bondlatch (bit-freeze = literally zero leak), D2 (an exact integer
  identity), shortfall ≡ 0. Re-derive the bar when the pump task is closed.
- bondstorage 64/64, bondrupture 26/26, shmem ALL OK, **FULL smoke 20/20**,
  goldens `d0_star`/`mech_tunnel`/`react_energy` — **all three BIT-EXACT**.
- **ncu A/B of the bond kernel** (bondstorage, 8 runs, Duration): A = 36.16 µs →
  B = 36.90 µs (**+2.0%**; before the hoist it was +2.8%). The cost = reading the liq plane
  + the weight FMA in walk 3 in the worst case "everything is bonded"; a 16 B spill
  appeared (a ptxas warning) — not removed by the hoist, a candidate for a separate pass if
  it is ever needed to win back the 2%.

**Loose ends outside Ф4**: `bondheat`/`bondphys` — the reformulation of Ф6 (as
planned); goldens of bond scenes do not exist — nothing to regenerate.
**A build oddity (repeated twice)**: the first MSBuild run after a
touch fails with code 255 without a single line of error, the repeat immediately builds
cleanly — it looks like a race of the parallel build; cured by re-running,
not a code error.

### 2026-07-25 — `bondstorage` CLOSED by option (а); Ф2 ENTIRELY GREEN

**What was done (by the owner's scheme, the bar was not touched):**
- `bond_lattice_fill_strategy.cu`: the bond graph was completed from 4 to **6 neighbours** —
  the full set of nearest neighbours of the filler's triangular lattice
  (`(i±1,j)`, `(i,j±1)`, `(i±1,j±1)` by row parity, `tags[6]`,
  `BondStampParams += h`). The filler WAS ALREADY hexagonal
  (`y = j·d·√3/2`, even rows shifted by d/2) — the "comb layout" was
  in place, only the graph did not match.
- Uniform drift: `FillDomainParams += drift_vx/drift_vy` (an ordinary structure,
  not .sdef), a branch in `initialize_particles_kernel` (the thermal part + the drift),
  a NEW overload `fill_domain(domain, FillDomainParams)`;
  `.sdef BondLatticeFillStrategyParameters += driftSpeed/driftDirection`
  (additive, absence = 0 = the previous behaviour); parsing in
  `strategy_factory.cpp`, emission in `worldgen_json.h` (the buffer 256 → 384).
  The drift is set in **prepare_template**, not in generate_domains: domains
  created later (the frontier) must carry the same vector, otherwise the translation
  stops being rigid.
- The scene: `init_world(temp, drift, density)`; the transport world = `temp 0`,
  `density 1.0` (**SOLID_DENS**), `drift 1.5`. Diagnostics of pair losses — in
  section B for good.

**MEASUREMENTS (300 updates, density 1.0) — a window with a cliff on both sides:**

| drift | pairs lost | migrations |
|---|---|---|
| 0.0 | **0** (64750 → 64750) | 0 |
| 0.5 / 1.0 | 0 | 0 |
| **1.5** | **0** | **84** ← chosen (the center of the window) |
| 1.75 | 0 | 107 |
| 2.0 | 6 | 196 |
| 3.0 | 458 | 372 |
| 6.0 | 1108 | 1333 |

**THE MECHANISM (established by a discriminator, not a hypothesis):** zero drift on a
dense lattice preserves the multiset EXACTLY → the losses are given not by the lattice but by the
drift. The upper cliff is the **FROZEN SKIN**: its molecules are PINNED, the volume
translates, so the bonds that cross the skin get shifted and reach
the 2σ cut when the total displacement exceeds ~(2σ_AB − d) ≈ 2.8 units. The lower edge is
the filler's centering offset (≈ d/2), which a molecule must traverse before it
changes domain at all. The window ≈ [1.2, 1.9]; the table and the mechanism are written into the scene,
so that the value is not changed at random.

**A CORRECTION OF MY OWN WORDING:** at first I recorded in a comment that
the previous square graph linked pairs at `d·√3` (i.e. structurally stretched
records) — **THIS IS WRONG**. A check of the geometry: `idx ± w` with the row shift gives
Δx = ±d/2, Δy = d·√3/2 → the distance is exactly `d`. The previous graph was a correct but
INCOMPLETE subgraph (4 contacts out of 6). Completing it to 6 is the owner's requirement for a
solid body, not a cure for stretched records. The comments in
`bond_lattice_fill_strategy.cu` and in `.sdef` are corrected.

**GATES OF Ф2 (all green):** `bondstorage` **65/65**; FULL smoke **20/20**;
goldens `d0_star`/`mech_tunnel`/`react_energy` — **all three BIT-EXACT**.
The absence of a BOM was checked in all files edited via PowerShell (PS 5.1
`Set-Content -Encoding utf8` adds a BOM — once added and stripped);
the vcxproj/filters diffs are line by line, not for the whole file.

**WHAT REMAINED (executed — the list is kept as a map of edits):**
1. `world_simulation_manager.cu` ~:959 — the comment about the forced flags.
2. `SimSettingsStructures.sdef` — remove `rupture` and `thermalRupture` from
   `BondSettings` (NOT an additive edit → Full Rebuild + regeneration of C# in Unity).
3. `settings_catalog.cpp` — two json keys (write + read).
4. `simulation_initializer.cu` — the rejects of `rupture`/`thermalRupture` without
   `enabled`, the computation of `MAX_P0`, the assignments in the wiring, the include
   `molecule_rupture_builder.h` (the О10 reject bond⇒energy STAYS).
5. `bond_workspace.h` — the plane `thermal_notes`.
6. `bond_canonical_frame.cuh` — `bond_thermal_hash`.
7. `0_bond_dictionary_build_operation.cuh` — the STAGE-0 sentinel rider of the thermo notes.
8. DELETE `Sim/physics/bond/resolve/2_bond_thermal_verdict_operation.cuh`
   + `Sim.vcxproj:112` + `Sim.vcxproj.filters:441`.
9. Close О-1: `RuptureLawDef` (`substance_types.h`), `MoleculeDef.rupture`,
   `MoleculeType.ruptureK/.ruptureP0` (`substance_shared_types.h`), the filling in
   `substance_catalog.cpp:111-115`, the slot in `lookup_tables.h`, DELETE
   `molecule_rupture_lookup.h` + `molecule_rupture_builder.h` + the registrations.
   **Here the size of `MoleculeType` will change → a Full Rebuild is mandatory.**
10. Close О-2: `P_MAX` from `bond_wca_config.h`.
11. DELETE the scene `bondthermal_test.{h,cu}` + the command in `main.cpp` +
    the SimTests registrations (forced earlier than the plan: the scene sets
    `thermalRupture`, without it does not compile — Ф6 owned this per the plan).
12. Remove `phys.bond.rupture = 1` / `thermalRupture` in the scenes: bondstorage,
    bondrupture, bondformation, bondheat, bondphys.
13. Build (Full Rebuild) + gates: bondstorage / bondrupture / bondformation,
    FULL smoke, goldens ×3 BIT-EXACT.
