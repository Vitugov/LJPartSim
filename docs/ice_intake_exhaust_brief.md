# ICE Design in the 2D×2 World — Brief: Intake and Exhaust (design task)

*Hand-off for the design session that designs the ICE together with the owner.
Written 2026-11-04 by the producer session; the owner launches the task himself.
First topic: the intake and exhaust system.*

---

## 0. Scope — read this twice

This is a **design** task, in dialogue with the owner. The owner builds the parts
himself in the editor (ParticleCraft blueprint editor); this session supplies the
concept, the arithmetic, the pictures and the list of what the engine lacks.

- **First deliverable:** `docs/ice_intake_exhaust_design.md` — layout (SVG
  picture), the chosen valve mechanism, the flow / timing arithmetic, the engine
  gaps (missing APIs, caps), and a small ladder of stands that would prove it.
- **Not in scope without an explicit owner command:** code edits, builds, long
  stand runs. The default is dialogue: "what do you think" means an answer, not work.
- **Goal it serves:** an ICE completing **100 revolutions** for a video.
  Design for that, not for "forever".

## 1. The space: 2D×2

The world is two 2D layers at the SAME (x, y) coordinates. Verify each item in the
code before building on it (sources named; numbers as of 2026-11-04).

- **Layers do not interact** through LJ: a molecule feels only its own layer.
- **Mech bodies** (`sim_api.h` §MECH, `docs/mech_v2_design.md`) are the ONLY
  coupling: body = anchor mask {X,Y,Θ} × payload per layer (type | none) ×
  [drive] × [aperture circle ⌀d]. A twin payload (front + back) is one body glued
  across both layers. Registry: 64 bodies.
- **Aperture = an INTER-LAYER tunnel**, not a spatial portal. A molecule inside the
  circle jumps to the same (x, y) of the OTHER layer, carrying its full state.
  - Probability per update is `p = 1 − exp(−K·|a|·Δt)`, where `K = 0.005` and
    Δt = TIME_STEP × 10 (`mech_config.h`). |a| is the molecule's full accumulated
    acceleration. Thermal |a| ~ 10²…10³ gives p ~ 0.005…0.05 per update; at the
    acceleration clamp p ≈ 0.95.
  - The exchange is **two-way**: molecules of the other layer jump back just as
    readily.
  - What never jumps:
    - mech payloads;
    - bonded molecules — an aperture refuses them (О9 lift, `molecule_is_bonded`);
    - frozen skin.
  - At most 1024 jumps per update (`MAX_JUMPS_PER_UPDATE`); overflow is cancelled
    and logged.
  - Aperture sizes: an anchored (payload-less) aperture may be up to the domain
    size (75); a mobile one up to `MAX_MOBILE_APERTURE_D`.
  - A matterless body is legal only with the FULL mask + an aperture (a "static
    tunnel").
  - Creating and removing bodies at runtime is allowed: `AddMechBody` /
    `RemoveMechObject`. Pose telemetry comes from `GetMechObjects` and is one
    update stale.
- **Drive** = a regulator on one free DOF (starter, brake, dynamometer, linear
  actuator) — `SetMechDrive`.
- **Implication for the gas path:** gas does not flow *through* a pipe in one
  layer. It changes layers at an aperture, and the aperture must sit where the
  cylinder (one layer) overlaps the reservoir (the other layer).

## 2. What is already decided (read the sources, don't re-litigate)

Sources: `docs/ice_engine_worklog.md` (§0, Э3-ФИНАЛ, Э4-ФИНАЛ, Э5.0).

- **Four-stroke.** About 90 molecules of charge are no continuum, so two-stroke
  scavenging is physically impossible here. Four-stroke gas exchange is volumetric
  displacement by the piston and works in any regime (Э5.0).
- **Kinematics** = classic slider-crank, built and alive under load (Э4-ФИНАЛ,
  `engine assembly 6000`):
  - piston in layer A;
  - connecting rod in layer B;
  - hinges = mech bodies (mask Θ free, payloads in both layers);
  - crank disc.

  A charge of 88 molecules gave ONE power stroke; there is no flywheel or starter
  yet.
- **Layout agreed in 2026-07** (§0 of the worklog): layer A holds the cylinder,
  piston, crank and main axis. Layer B holds the conrod, a **tank under the intake
  window** and an **exhaust pit under the exhaust window**.
- **Valve candidates on record.** Two exist and the choice is OPEN:
  - (v1) the client CREATES / REMOVES a matterless tunnel by crank angle read from
    telemetry, with zero engine changes;
  - (Э5.0) an OHV branch: a shutter sliding in a slot + a pushrod + a lower cam, all
    native, with the camshafts programmatic for now. A spring for it was studied
    (`engine springcell`; passport in Э5.0, not finished).
- **Supply / removal APIs agreed but NOT implemented.** `sim_api.h` has neither as
  of 2026-11-04:
  - a persistent despawn zone (RemoveMolecules every update, no filters);
  - a density-maintenance zone (one whole domain: count every molecule, top up by
    spawn probabilities, single-site gases/liquids only).

  The pump injects energy, accepted knowingly: the energymeter stops measuring the
  cycle's efficiency.
- **Geometry rule 2:3.**
  - Piston atom `S23`, σ 4.481220; housing atom `P23`, σ 2.988038.
  - Bore = 3(N−1)/2 + 2 for an odd piston width N; cold clearance 0.17–0.21 Å per
    side.
  - Bond values: S23 ᾱ 2.5 / ε_B 128 000; P23 ᾱ 2.5 / ε_B 500 000.
  - Nails `PinSpline23` (θ₀ = 90°); hinges `Pin1_23` in `Bearing6_23`.
  - The friction stand (`piston_friction_stand_brief.md`) may still revise this;
    its session reports to the owner directly.
- **Housing:** a closed box, wall 4 rows with welded nails (Э5.0). Cold bodies are
  WCA: what holds a joint is the closure of the pocket, not cohesion.
- **Ignition:** an honest diesel, self-igniting from compression through the
  reactions' rel-KE gate. Not done yet (Э6). The editor has no reactions yet.
- **Speed / timing:**
  - VELOCITY_LIMIT 63.9; working gas speed v ≈ 30.
  - Target ≤ 10 s per revolution (longer is acceptable), roughly 10⁴ steps per
    revolution.
  - Piston speed ≤ ~30% of the gas thermal speed.

## 3. The questions this design must answer

Do the arithmetic before proposing machinery (memory: «prove before machinery»).

1. **Valve mechanism.** Choose between programmatic tunnel valves, native OHV, or a
   hybrid. A hybrid worth evaluating: a PERMANENT anchored aperture plus a bonded
   solid shutter that slides over it. Bonded molecules don't jump, and gas cannot
   be where the shutter is. Check whether partial coverage leaks: gas in the
   uncovered part of the circle still jumps.

   Criteria:
   - true closure during compression and expansion (p must be 0, not small);
   - determinism;
   - what the owner can build in the editor (editor v1 has no aperture tool,
     although the data model carries `ApertureD`);
   - what looks right on video.
2. **Flow arithmetic.** Over an intake stroke (≈ ¼ revolution, ~250 updates), how
   many molecules cross an aperture of diameter d? Estimate from the
   molecules-in-circle count × p(|a|) per update, for both directions. The jump is
   driven by |a|, not by pressure.
   - Does the intake fill the cylinder in time?
   - Does the exhaust empty it? Hot burnt gas has a larger |a|, so it helps.
   - What equilibrium does the two-way exchange settle at?
   - What d fits the cylinder head?
3. **Reservoirs for 100 revolutions.** Intake consumption is ≈ 100 × the charge
   (~9 000 molecules at 88 per charge). Options:
   - a finite tank big enough;
   - the density zone (needs the API);
   - a closed loop: exhaust pit → cooling → tank?

   The same three questions apply to the exhaust: where 9 000 hot molecules go.
   Also check whether the tank and pit in layer B collide with the conrod's sweep.
4. **What the engine lacks.** List the APIs, caps and behaviours that must change,
   each with the smallest version that suffices for the 100-revolution goal.
5. **Proof ladder.** The smallest stands, each with a gate, in order. Example:
   aperture flow through a fixed window → a valve opening/closing by angle →
   intake + compression without ignition under the starter → …

## 4. Traps learned the hard way (each cost hours)

- **Intro-λ ghosts:** a non-bonded spawn is born with λ = 2⁻³³ and matures over 33
  updates, flying ~10 Å through everything. Spawn gas ≥ 11 Å from lattices; bonded
  batches are born mature.
- **Active-zone skin** eats 37.5 Å per edge. The construction must fit inside the
  world zone; a spawn outside the world poisons the CUDA context.
- **A BondZone over a body is a heat bomb.** Weld with explicit bonds at birth.
- **Two temperature scales:** a thermostat target is a SPEED. To park material at
  T_buf = T, use v = 2·√(T/m).
- **Dump trap:** the LMOL type word carries the mech bit A in bit 15 — mask it with
  & 0x7FFF.
- **A nail must match the pocket lattice's pitch AND phase** (vertical comb:
  30° + 60k, phase 90°).

## 5. Working rules with the owner

- Answer in Russian; code and docs in English. No commits without consent, no
  push without asking, no attribution trailers in commits.
- **Pictures are the shared language.** SVG sketches sent with
  `SendUserFile display=render`, up to 4 at a time. The owner judges geometry by
  pictures and corrects in small steps.
- **Ask early.** If 2–3 approaches give no clean solution, stop and ask with
  context and trade-offs. A question to the owner is a stop: don't answer it
  yourself.
- **Direct invariant callouts:** on an owner proposal, say plainly "violates X" /
  "does not violate". Never silently rebuild the owner's scheme.
- **Builds and runs:** MSBuild strictly alone (VS2022 MSBuild, the `.sln`; touch
  the instantiating `.cu` after any header edit). SimTests only after the build;
  don't kill processes you didn't start. One Unity/GPU job at a time.
- Verify every number in this brief against the code before relying on it.
