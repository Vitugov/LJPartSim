# ICE intake / exhaust system — design notes (DRAFT, discussion in progress)

Status 2026-11-05: working notes kept during the design dialogue so that settled
points survive context loss. Nothing here is built. Items marked ✔ are settled
with the owner, ✎ are my proposals awaiting the owner's word, ✗ are open.
Decision candidates are drafted in §8. Sketches 1–12 live in the session scratchpad; the final
dimensioned SVG goes next to this file when the layout is frozen.

## 0. World facts this design leans on (verified against the code)

- Aperture = inter-layer tunnel. Jump probability per update
  p = 1 − exp(−K·|a|·Δt), K = 0.005, Δt = 0.01 (TIME_STEP 0.001 × 10
  iterations). |a| = 100 → 0.005, 1000 → 0.049, clamp at 61 000 → 0.953.
  Collision-driven (free flight |a| ≈ 0). Two-way. Bonded, frozen-skin and
  mech payloads never jump. Cap 1024 jumps per update per layer. Anchored
  aperture ≤ 75 Å, mobile ≤ 72.4 Å (`mech_config.h`, `tunnel_weigh_operation.cuh`).
- A jump is the full slot copy to the same (x, y) of the other layer, no
  landing-site check, λ copied unchanged (`tunnel_commit_operation.cuh`,
  `domain.h::copy_from`). Only gas may sit under an aperture circle in either
  layer. A shutter sliding over an aperture violates this → apertures sit
  INSIDE the ports, behind the closure.
- Two layers A and B share (x, y); no LJ between layers; mech bodies are the
  only coupling. Torque across layers needs a splined payload (PinSpline) on
  both sides; Pin1 is a free hinge.
- **2D connectivity rule** (sketch 15). Every part is one connected body in
  its layer and must reach its axis without crossing its own working surface.
  A closed track around an axis splits the body; grooves, keyways and
  backing plates do not exist. Check per part, before drawing: (1) connected
  and attached; (2) one part per layer per axis; (3) what sweeps each layer
  around the axis and what already sits there.
- **Axis-with-crank-pin rule** (sketch 12). A hinge pin takes both layers at
  its (x, y): bonded into the arm/disc in one layer, the rod's free end in the
  other. Hence an axis that carries a crank pin can host, in the disc layer,
  teeth only on the disc itself, and in the rod layer nothing within
  r_c + ~5 Å of the axis (the rod end sweeps that ring; a gear small enough to
  sit inside the ring cannot reach a partner outside it). Two things per such
  axis, never three. Consequence: 2:1 reduction at the head is impossible when
  the sector sits on the same shaft as the coupling-rod pin (sketches 8 and
  11-B withdrawn).
- Engine as built (worklog Э4.2–Э4.3): crank = round bonded disc R 25.2 Å of
  piston material in layer A, main axis one-sided (payload in A only, the
  conrod in B passes over it), crank pin r 14.99 Å, stroke 29.97 Å, conrod
  5×18 in B with two full-ring heads, piston 11×4 in A, open-bottom housing.
  Charge 88 molecules, gas σ 2.556, m 4, ε 25, v ≈ 30, ~10⁴ updates/rev.

## 1. Layout ✔

- Ports on both sides at the top of the chamber. Exhaust on the left, intake on
  the right. Throat ≥ 30 Å: the whole left side of the chamber is the exhaust
  channel. Chamber : swept area ≈ 1 : 1 (CR ≈ 2); the ignition threshold is
  the Э6 reaction-gate knob, not compression.
- Permanent apertures inside the ports behind the closure. Pit (exhaust) and
  tank (intake) in layer B, above the TDC crown line and outside the conrod
  band; ≈ 9 000 molecules ≈ 75 000 Å² each; more than 4 domains is fine.
- Exhaust is conductance-limited (2D effusion n·v̄·w/π; piston compression
  outruns a 10 Å port 5.3×, 20 Å 2.7×, 30 Å 1.8×; τ63 ≈ 2400/1200/800 updates
  for w = 10/20/30 Å). Port width is the main lever; the closure must clear
  the whole throat when open.

## 2. Closure ✔ — half-hidden rotating bar (sketch 7)

- Two-blade bar, axis in the channel's top wall, R = channel width = 30 Å.
  Upper half in a semicircular recess of the housing; closed = vertical,
  seats on two flat facets (bottom wall, recess apex), WCA contact; open =
  horizontal, full 30 Å throat free. 180° per stroke (closed → open → closed).
- Seat tolerates ±25° (gap R(1 − cos θ) < 2.8 Å). Pressure torque P·R²/2
  tends to open the bar → a mechanical lock is required (differential
  pressure changes sign over the cycle, so pressure alone cannot hold it).
- Lower blade sweeps πR²/2 ≈ 1 400 Å² per half-turn from chamber to port.
- Multi-turn fan variant postponed (molecule velocity limit 63.9).
- Withdrawn: sliding gate (needs a 30 Å cam lobe or large stroke), poppet
  (baffle halves conductance, poor emptying), rotor as cell carrier.

## 3. Valve drive ✔ — intermittent sector gear 2:1, Geneva as backup

- Uniform crank motion cannot give four-stroke timing (would need ~7×
  overlap); intermittent motion does. Base: sector gear on a half-speed shaft
  (teeth on 90°), driven gear on the bar axis turns 180° per stroke, dwells 3
  strokes. Geneva cross (sketch 10) kept as backup, postponed.
- Tooth count: sector teeth = driven teeth on half its circumference, common
  module. Pitch 10 Å (two molecules): half-shaft r 39.8 Å → 25 teeth per
  circle, 6 on the 90° arc; driven r 19.1 Å → 12 teeth, 6 per half-turn.
- Lock (sketch 11-A): lock arc ON the pitch circle of the half-shaft (r 40).
  Driven misses one tooth per notch (two notches, 180° apart); the neighbours
  at ±30° straddle the arc; play ≈ ±4° against a seat tolerance of ±25°.
  Pickup: the first sector tooth enters the empty notch, passes the line of
  centres and catches the neighbour's tip. Margin ≈ 1 Å, below one molecule
  → **stand С3 decides**. Fallback if it fails: full-toothed driven + a
  detent spring (flexible bonded strip) — unproven.
- Withdrawn: sketch 9 lock arc above the pitch circle (teeth never meet);
  sketch 11-B lock disc in layer A on the half-shaft (three parts on one axis,
  violates the axis rule).
- Geneva cross in two layers (sketch 13): the 4-slot cross turns 90° per
  index, the bar needs 180°, so a 2:1 step-up gear pair must sit between the
  cross axis G and the bar axis D. The cross and the bar share layer A
  (GD ≥ R_cross + 30), the pair goes to layer B (gear 2(R+30)/3 at G). The
  driver sits at a = √2·R from G and needs its input in B at G0 (coupling-rod
  end r_c + 5, or a 2:1 wheel), which lands inside that gear unless
  √2·R ≥ 2(R + 30)/3 + 4 + r_c + 5, i.e. R ≥ 59 Å at r_c = 15 — a cross wider
  than the cylinder bore. The mirrored placement (cross in B) needs an A→B
  idler that is squeezed between the bar sweep (A) and the cross (B) at every
  radius. Two-pin or 3-slot variants give wrong lift profiles (open ramp over
  one stroke, close ramp over the next). Geneva is therefore **not a backup
  any more**; the sector chain is the only drive that fits.
- Comparison kept for the record: the Geneva would have given a positive
  lock and a radial, impact-free pickup; the sector gives a notched lock with
  ~1 Å pickup margin and a tooth-on-tooth pickup. The pickup "impact" is
  quasi-static: pitch-line speed 40 Å × (π/2)/2500 updates ≈ 0.025 Å per
  update against a thermal 0.3 Å per update, so geometry (С3), not dynamics,
  decides.

## 3a. Rocking closure ✗ — owner's proposal 2026-11-05, examined in sketches 14–15

The bar need not rotate: 90° forth and back would do. Findings:

- A groove (face) cam is impossible in 2D: a track that the follower must
  stay in for a full turn encircles the axis, so the cavity cuts the disc into
  an island (on the axis) and a ring attached to nothing. The ring cannot be
  held from the other layer either, because the follower reaches the cam with
  one payload only (the other is bonded into the flap). Sketch 14 withdrawn —
  I checked its kinematics and not its topology. 2D positive two-way motion
  comes only from meshing (while engaged), a linkage, or a Geneva; an edge cam
  is one-sided and returns only by pressure.
- Rocking drives with 3:1 dwell, all rejected: crank-rocker at half speed
  (within the ±25° seat band 34% of the cycle); crank on the sector-driven
  shaft (180° index = closed→open only; 360° index closes at 64% of intake);
  one-slot pin drive (no return stroke); one-sided edge cam with gas return
  (an outward flap is held against combustion pressure by a lattice cam edge,
  an inward flap cannot be pulled).
- The only positive two-way rocking chain that respects the layers
  (sketch 15): sector (H, B) → notched driven (E, B, 180° per stroke) →
  crank-pinion r 19 with its pin r 10 inside (Q, B; 2:1 from E, 360° per
  stroke) → small rod (A) → arm (B) on the flap axis D, splined twin → flap
  (A). Lift ≈ sine like the bar; dwell lock through the sector arc. Cost
  against sketch 12: +1 axis, +2 pins, +rod, +arm; the pickup margin stays.
  Gain: no recess in the housing, flap pressure-seated on a long seat.
- Verdict: rotating bar + sector (sketch 12) stays the base; the rocking
  flap is the fallback if the bar recess fails stand С1.

## 4. Drive train ✎ — proposal of sketch 12, awaiting the owner

Chain (one bar; every axis holds one part per layer):

| axis | layer A | layer B | torque A↔B |
|---|---|---|---|
| crank K | disc R 25 with 16 teeth (r 25.5), crank pin r 15 inside | — (one-sided axis, as built) | no |
| idler I | gear 12 (r 19.1), meshes K | gear 9 (r 14.3), meshes C | **yes — splined** |
| camshaft C | rod-end sweep only (r 15 ± 5) | gear 24 (r 38.2), ω = ½ crank; coupling-rod pin r 15 bonded inside | no |
| pins P2, P3 | hinge of the coupling rod | bonded into C / into the sector body | — |
| half-shaft H | rod-end sweep only | sector 25 teeth, 6 on 90°, lock arc = pitch circle | no |
| bar axis D | bar | driven 12 − 2 teeth | **yes — splined** |

- Speeds: K 1 → I 4/3 → C ½ → H ½ (coupling rod, parallel crank, equal
  r 15) → bar 180° per stroke.
- Coupling rod in layer A, outside the cylinder wall and the port housing
  (x ≈ 84 Å from the cylinder axis vs housing edge ≈ 75.5 Å). Dead points of
  the parallel crank fall in the dwell if the index occupies arm angles
  45°…135° from the line of centres.
- Clearances (Å): rod sweep at H 20 + bar 30 = 50 < 60 (H–D distance);
  rod sweep at C 20 + idler-A reach 23 = 43 < 52.5 (I–C); crank gear reach
  29.5 vs piston bottom at BDC (pin at K + ~70 with conrod ≈ 85 Å) — fine,
  but to be re-measured from the blueprint when the conrod length is final.
- Positions used in the sketch (Å, crank centre = origin, y up): I (42.8,
  −12.6), C (84, 20), right bar axis D (42.5, 140), H (83.7, 183.6).

✗ Second (exhaust) bar: either a mirrored chain on the left, or a second
driven gear on the SAME sector 90° away (the two bar axes are 85 Å apart and
subtend 90.2° from a half-shaft placed 42 Å above their line — exactly the
adjacent stroke) linked to the left bar through two idlers in layer B along
the head top. The shared-sector variant halves the long parts but puts gears
where the tank/pit want to be in B. To decide in §1 layout freeze.

## 5. Engine gaps (what the running engine lacks for this system)

- No lattice gear pair has ever carried load (mech-driven lattice gears,
  tooth contact, backlash, wear of a 2-molecule tooth).
- No long bonded rod has been bent sideways (coupling rod ≈ 160 Å).
- Pins bonded into a rotating lattice gear: same mechanism as the crank pin
  (Э4.2 disc with joints) — reuse `spawn_disc_with_joints` with teeth.
- Twin drift of free mech bodies (Э4.3 root cause) must stay fixed for the
  idler and bar twins (both anchored axes → re-pinned DOF, so drift is masked
  as before; to confirm).
- Reaction gate (Э6) and the aperture-in-port plumbing are outside this doc.
- ✗ Aperture throughput per stroke is NOT yet computed: the jump rate under a
  ≤ 30 Å circle at tank density vs the 88-molecule charge in ~2500 updates.
  A rough estimate at chamber-like density (0.03 /Å²) gives ~50 per stroke,
  i.e. marginal; a denser tank fixes the flux but then the tank pressure
  exceeds the exhaust-stroke chamber pressure (matters for any self-acting
  valve). Also the pit: 100 cycles × 88 molecules must stay below the
  exhaust-stroke chamber density (~0.03 /Å²) → pit ≳ 300 000 Å², not 75 000.
  Both to be settled with the tunnel formula before the layout freeze.

## 6. Stand ladder (draft)

- С1 — bar seats: bar on an anchored axis in a 30 Å channel with recess, gas
  on one side, measure leak at closed (molecules/update through the seat) and
  the opening torque; no drive, SetMechDrive theta as a stand-in.
- С2 — lattice gear pair under load: two gears on anchored splined axes, one
  driven by SetMechDrive, the other braked; tooth survival, backlash, slip.
- С3 — sector handover: sector + notched driven, 20 indexes; pickup success,
  lock play, impact at the last tooth.
- С4 — coupling rod at half speed: camshaft gear → rod → sector body, through
  both dead points, rod bending.
- С5 — full head on the motored engine (SetMechDrive on the crank), both
  bars, timing read from the bar angles vs crank angle.

## 7. Open questions for the owner

1. Accept the sketch-12 chain (2:1 at the crank, half-speed coupling rod into
   the sector body) as the base drive train?
2. Second bar: mirrored chain or shared sector + B-layer idlers?
3. Pickup margin: run С3 first, or go straight to the detent fallback?

## 8. Decision candidates

- Ports both sides at the top of the chamber, exhaust left ≥ 30 Å,
  CR ≈ 2; apertures inside the ports behind the closure; tank/pit in B.
- Closure = half-hidden two-blade bar, R 30 Å, 180° per stroke, flat
  seats, mechanical lock required.
- Drive = intermittent sector gear 2:1 on a half-speed shaft; lock arc
  on the pitch circle with notched driven (stand-gated). Geneva dropped: does
  not fit two layers below R_cross ≈ 59 Å.
- Axis-with-crank-pin rule: two parts per such axis; 2:1 reduction
  lives at the crank, phase reaches the head by a half-speed coupling rod.

## 9. Reference frame — mechanics vs molecular machines (owner's question)

Cell machinery has no central timing shaft. Its moves are triggered by local
state and paid for locally: passive gates driven by pressure or tension
(porins, mechanosensitive channels), bistable snap-through switches
(conformational change), ratchets rectifying thermal motion (kinesin), rotary
motors on gradients (ATP synthase, flagellum). What maps onto this engine:

- Local-state triggers we already own: gas pressure and piston position.
  Pressure alone can time the intake (vacuum opens, compression closes) but
  not a four-stroke exhaust: compression and the end of the power stroke both
  show chamber > pit, and a pressure threshold high enough to skip compression
  opens at ignition. Position can time both — that is the piston-ported
  two-stroke, where the moving part we already have is the valve. Within a
  four-stroke the exhaust needs crank phase, and in 2D×2 the lean positive
  phase carrier is the sector gear.
- Bistability and ratchets are 2D-native (a buckled bonded strip has two
  states; a pawl and a toothed wheel are connected bodies) and may serve as
  locks or detents, but each still needs a phase input for a 3:1 dwell.
- Thermal rectification is real here: thermal speed 0.3 Å/update vs 0.025
  for the gear pitch line, so the drive is quasi-static and gas pushes
  everything; this is why pressure-assisted seating (inward flap) is worth
  keeping even in the bar design (seat facet placed so chamber pressure loads
  the closed bar onto its stop).

Open to the owner: keep the four-stroke with a sector-timed exhaust and a
possibly self-acting intake, or revisit the engine type toward piston-ported
two-stroke timing (changes the passport, not this document alone).
