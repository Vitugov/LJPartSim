# Group 2 Engine Features — Requirements F4–F7

Status: REQUIREMENTS (input for the F4–F7 planning task). F4 and F6 are
requirement-clear from one paragraph each — only their non-obvious nuances are
fixed here. F5 carries a full requirement set and interface sketches.
**F7 was DROPPED on 2026-07-04** (owner decision; §F7 keeps the rationale).
**[DECIDE]** marks owner decisions; **[VERIFY]** marks facts the planning task must
check in code before designing.

Shared conventions (same as the Group-3 requirements doc):
- "update" = one `WorldSimulationManager::update()`; "reference load" = 1M particles
  on screen, Release, standard machine.
- Every feature must be exactly free when unused: dormant paths bit-exact with
  today's physics, standard smoke set + self-variance stay green.
- All new runtime controls follow the established client→sim command path
  (owner inbox pattern); applied-latency requirement everywhere: ≤ 1 update.

---

## F4 — Velocity coloring (requirement-clear; nuances only)

Purpose: speed-mapped colors (blue→green→yellow→red) — the make-or-break visual for
Karman streets, shocks, convection, Maxwell demon.

- **F4-R1** Per-particle speed |v| of the molecule COM is delivered in the render
  snapshot; atoms of one molecule share the molecule's speed (rotation display is a
  non-goal).
- **F4-R2** Third display mode (Molecules / Atoms / Velocity), switchable at runtime
  like the existing mode toggle; gradient + range (v_min, v_max) are client-side
  visual settings (shader LUT), NOT engine state — engine ships raw speed.
- **F4-R3** Quantization allowed (8-bit against a settable v_max is fine; banding at
  1M particles is acceptable, NaN/overflow must clamp).
- **F4-R4** Interop format change (snapshot struct + Unity buffer + shader) is a
  coordinated two-repo commit pair; snapshot always carries the speed channel
  (no dual formats). **[VERIFY]** current `RawParticle`/vis_pos_t packing headroom —
  whether a spare byte/bits exist or the stride grows.
- **F4-R5** Overhead budget: snapshot build (Publisher gather) ≤ 5% vs baseline.

## F6 — Runtime gravity (requirement-clear; one real nuance)

- **F6-R1** Gravity becomes a runtime-settable **2D vector** (gx, gy), not the
  current init-only scalar `acc.y += g` — the "tilt the world" scenario is the whole
  point. Magnitude range as today; applied from the next update.
- **F6-R2** Persisted in save settings (a tilted world reloads tilted).
- **F6-R3** Zero-cost when (0,0); bit-exact with today when gy = old g, gx = 0.

---

## F5 — Runtime region tools: thermostat zones, thermo brush, force hand

### Purpose
Three DISTINCT player/scenario primitives sharing one machinery family
(region predicate + velocity/force op in the prep/kick path), but with separate
lifecycles and APIs **[OWNER: keep them clearly separated — different scenarios]**:
- **Thermostat domain marks** (static, scenario boundary conditions): rects of
  domains held at a target temperature — hot floor / cold ceiling for boiling,
  freezing front, convection cells, lava lamp, conduction demo, Maxwell-demon
  scoring.
- **Thermo brush** (moving, player hand tool): heat/cool under the cursor while the
  button is held — melt, ignite plumes, freeze a lake ("weather god", sandbox).
- **Force hand** (moving, player hand tool): a finite-radius push/pull potential at
  the cursor — sweep a hand through matter, stir, poke, pinch-and-drag a droplet.

### Functional requirements — thermostat domain marks (static)
- **F5-R1 Shape & lifecycle [OWNER 2026-07-04].** Thermostatting is a per-DOMAIN
  mark, controlled incrementally by domain-grid rects — mirroring the existing
  constant-active API and drawer zone-tool UI: mark a rect of domains with an
  absolute target temperature / clear the mark from a rect. State lives on the
  domain (one target value per domain, last mark wins); no zone list, no zone-count
  cap, no per-molecule point-in-rect scans — the kernel reads its own domain's
  mark. Coupling κ is a global config constant for now (not a per-mark parameter).
  75 Å granularity is sufficient for boundary conditions (floors/ceilings/walls);
  fine-grained local heating is the brush's job.
- **F5-R2 Temperature definition.** Engine temperature proxy = mean kinetic energy
  per molecule over the region. Target values use the SAME temperature scale as
  worldgen (`temperatureFactor` convention) — one scale across the whole product.
  **[DECIDE]** whether rotational KE is included in the proxy and rescaled
  (recommended: yes for measurement, yes for rescaling — molecules visibly "calm
  down" when frozen; but the planning task must check cost).
- **F5-R3 Thermostat algorithm.** Berendsen-style rescaling toward target each
  update: per marked domain, measure T_current, scale velocities by
  √(1 + κ·(T_target/T_current − 1)), global coupling κ ∈ (0, 1]. Robustness: empty
  domain or T_current = 0 → no-op, never NaN.
- **F5-R4 Thermal component only.** Rescaling applies to velocities RELATIVE to the
  domain's mean velocity (subtract bulk, scale, restore). Rationale: a naive
  rescale damps bulk flow and would kill the very convection currents the marks
  exist to drive. This is a hard requirement, not a preference. Acceptance includes
  a bulk-flow-preservation test (uniform stream through a marked domain keeps its
  mean velocity).
- **F5-R5 Thermo brush semantics (moving disk, dedicated channel).** The brush is
  NOT a one-shot impulse and NOT a zone in the replace-set: it is a single
  engine-side "brush state" (active flag, cx, cy, r, target temperature, coupling)
  that the client updates every render frame while the button is held and clears on
  release. Thermostat math is the SAME as zones (target + coupling per update,
  thermal-component-only rescale) — this makes the brush frame-rate independent
  (relaxation lives in sim time, not in client frames) and saturating (heats TO the
  target, never exponentially past it). Rationale recorded 2026-07-04: a repeated
  multiplicative KE impulse would make heating rate depend on client fps and grow
  unbounded until the velocity cap.
- **F5-R5b One-shot impulse (OPTIONAL, second priority).** A niche primitive kept
  for effects a relaxing thermostat cannot express: instant detonation kick
  (KE × f at a point) and true full-stop (zero velocities INCLUDING bulk — the
  thermal-only brush with target 0 stops jitter but preserves drift). Ships only if
  a scenario demands it; not part of the core F5 delivery.
- **F5-R6 Stability.** Post-thermostat speeds and angular velocities must respect
  the existing VELOCITY/angular caps — the thermostat clamps rather than violating
  stability; heating a zone can never produce code-77-class blowups by itself
  (density migration is the scenario author's problem, documented).
- **F5-R7 Frozen skin.** Skin molecules are never touched (pause-not-quench
  invariant preserved).
- **F5-R8 Pipeline point.** Applied at ONE fixed point in the prep phase, every
  update (determinism: no RNG, pure function of state → self-variance methodology
  still applies to scenes with active zones). **[VERIFY]** the correct spot relative
  to leapfrog half-step velocities (rescaling half-step velocities is acceptable for
  our purposes; the task confirms no interaction with the kick).
- **F5-R9 Readback.** Measured temperature of thermostatted domains is host-visible
  (count_event pattern) — thermometer HUD, demon scoring. Budget: no extra sync
  stalls (piggyback existing event-ordered readback).
- **F5-R10 Dormant cost.** No zones and no pending impulses → zero overhead,
  bit-exact.
- **F5-R11 Save/load.** Thermostat marks and tool states are NOT persisted by the
  engine; the scenario (client) re-applies its marks after Load, tools are
  transient by nature. (Keeps save format untouched; scenario owns its boundary
  conditions.)

### Functional requirements — force hand (moving push/pull potential)
- **F5-R12 Primitive.** A single engine-side "hand state" (active flag, cx, cy,
  radius R, signed strength S): a finite-support radial potential centered on the
  cursor. S > 0 pushes (sweep/stir/poke), S < 0 pulls (pinch-and-drag a droplet).
  Client updates the state every render frame; cursor position is latched once per
  update and held across the narrow-phase iterations; the force is applied in the
  integrator kick (same site as gravity) every integration step — a fast-moving
  hand imparts impulse continuously, not once per update.
- **F5-R13 Profile [DECIDE].** Candidates:
  (a) **soft bump** (default recommendation): |F|(r) = S·b(r) with b(0) = 0, peak at
  mid-radius, b(R) = 0 (e.g. b(r) = 4·(r/R)·(1 − r/R)), zero outside R, bounded by
  construction — "hand/wind" feel, matter parts and swirls in the wake.
  The zero AT THE CENTER is required by the pull mode (both modes use the same
  profile, only the sign flips): max-pull-at-center has an undefined direction at
  r = 0 and molecules shoot through the center and jitter, whereas a bump makes
  attraction a stable harmonic-like trap (calm inside, drawn in from the rim) — and
  as a bonus softens push mode (the molecule exactly under the cursor is not
  violently ejected);
  (b) **stiff WCA-style repulsive core** (purely repulsive LJ wall of radius
  σ_finger) — "poke with a stick" feel; steep near center, push-only, relies on the
  standard force clamps. Recommendation: ship (a); (b) only if the sandbox wants a
  second tool feel.
- **F5-R14 Force vs acceleration [DECIDE].** Apply as force (a = F/m — heavy
  matter resists the hand, Solid barely moves, gas flies; physical, recommended) or
  as acceleration (mass-independent, uniform response). Decide after a prototype
  feel-test; the math cost is identical.
- **F5-R15 Stability & exemptions.** |S| validated so the resulting acceleration
  respects MAX_ACCELERATION at every r; frozen-skin molecules are exempt (same
  predicate as F5-R7). Dormant (inactive hand) = zero overhead, bit-exact.

### Interface sketch (final shape negotiable in the design task)
```c
// Static thermostat marks: incremental per-domain marking by world-space rect,
// mirroring SimAPI_SetDomainsConstantActive / Clear. Last mark wins per domain.
// target_temperature: absolute (temperatureFactor scale), >= 0. Coupling is a
// global config constant for now.
API_EXPORT int SimAPI_SetDomainsThermostat(float x1, float y1, float x2, float y2,
                                           float target_temperature);
API_EXPORT int SimAPI_ClearDomainsThermostat(float x1, float y1,
                                             float x2, float y2);

// Thermo brush: single moving-disk channel, updated per render frame while held.
// active = 0 clears the brush. Same thermostat semantics as zones (F5-R5).
API_EXPORT int SimAPI_SetThermoBrush(int active, float cx, float cy, float radius,
                                     float target_temperature, float coupling);

// Force hand: single moving-potential channel, updated per render frame.
// strength signed: > 0 push, < 0 pull. active = 0 clears.
API_EXPORT int SimAPI_SetForceHand(int active, float cx, float cy, float radius,
                                   float strength);

// OPTIONAL (F5-R5b, second priority): one-shot impulse, queued to next update.
// API_EXPORT int SimAPI_ApplyThermoImpulse(float cx, float cy, float radius,
//                                          float factor);

// Measured temperature readback for thermostatted domains from the last completed
// update (exact shape — per-domain vs region-average query — settled in the
// design task per F5-R9).
```

### Acceptance
1. A marked region heats a liquid to target within the relaxation time implied by
   κ (measured via F5-R9), a cold mark crystallizes it; re-marking with a new
   target melts/refreezes.
2. Bulk-flow preservation test (F5-R4) passes numerically.
3. Convection reference scene: hot floor + cold ceiling + gravity ⇒ visible
   circulation sustained ≥ 1 min soak, no code-77.
4. Brush frame-rate independence: identical heat-up profile (measured T(t) of a
   fixed region) when the client updates the brush at 30 vs 144 calls/s.
5. Force hand: sweeping through a liquid bath produces a wake/swirl (visual); pull
   mode gathers and drags a droplet; a Solid block visibly resists (if F5-R14 =
   force). Hand skips the frozen skin (directed check).
6. Dormant bit-exactness + full smoke set.

---

## F7 — Kinematic solids: DROPPED (owner decision 2026-07-04)

Prescribed-motion bodies (pistons/gates/stirrers driven by the client) are REMOVED
from Group 2. Do not design or implement them.

**Rationale.** The product's core promise is "everything you see is honest
computation". A body moved by an invisible hand breaks that: the viewer rightly
asks "who is pushing the gate?". A heavy body GIVEN momentum that flies, compresses
gas and honestly decelerates is both understandable and sufficient — and its
deceleration is the beautiful part of the demo, not a defect. Every scenario F7
served has a more natural replacement using existing or already-planned features:

| Former F7 scene | Replacement |
|-----------------|-------------|
| Piston / shock wave | **Ballistic piston**: heavy slab spawned with velocity (forge layout `velocity` field / runtime spawn — the spawn path already takes per-molecule velocity) |
| Player fires a projectile | Spawn-with-velocity via the client spawn tool (toolbox gains a bulk-velocity parameter next to the existing temperature — client-side only, engine ready) |
| Oscillating wall (waves) | Force hand (F5-R12) sweeps; drops; gravity tilt (F6) |
| "Shake the vessel" (immiscibles) | Rock the gravity vector (F6) back and forth — literally shaking the jar |
| Maxwell-demon gate (G2/G3 games) | Spawn/remove a Solid wall segment with existing content editing |
| Drag the wing | Force hand pull mode (F5) on a heavy body |
| Driven turnstile / stirrer | Dropped with pleasure — the honest windmill scenario (gas spins the wheel) is the product's point, a motor-driven one would undermine it |

**Also rejected**: the interim "F7-lite" idea (one-shot velocity impulse to a
region). Analysis showed every use case reduces to spawn-with-velocity, gravity
tilt, or the hand — each of which is MORE natural than matter jerking from nowhere
(the same "who pushed it?" test). Parked as a one-line backlog item: implement only
if a concrete scenario proves it necessary (it is cheap — a remove-style region
kernel — and loses nothing by waiting).

Revisit true kinematic bodies only if a Group-3 game demonstrably cannot be
expressed with spawn/remove + hand.

---

## Cross-feature notes for the planning task

- **Suggested order** F6 → F4 → F5 (F7 dropped): F6 is near-trivial and unblocks
  tilt/shake scenarios; F4 is a two-repo format change best done early while
  Group-1 scenes are few; F5 is the largest remaining item. Within F5, the force
  hand is small and rides the same cursor-channel/inbox machinery as the thermo
  brush — plan them together.
- **[DECIDE] queue:** F5-R2 rotational KE in the temperature proxy; F5-R13 hand
  profile (soft bump vs stiff WCA); F5-R14 hand as force vs acceleration (prototype
  feel-test). Everything else in F4/F6 is fixed by this doc.
- **[VERIFY] queue:** snapshot format headroom (F4-R4); leapfrog half-step
  interaction (F5-R8).
