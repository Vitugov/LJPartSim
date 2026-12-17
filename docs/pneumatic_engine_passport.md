# Pneumatic engine — passport (DRAFT, 2026-11-05, rev. 2 after sketch 17)

Status: design dialogue, nothing built. Supersedes the valve-train work of
`ice_intake_exhaust_design.md` for the near term: the ICE is paused,
the first self-running machine is a single-acting pneumatic engine fed from a
layer-B tank through an aperture, with a D slide valve driven 1:1 by an
eccentric. Sketch 17 (session scratchpad) is the picture; sketch 16 is
withdrawn (see §1a). This file holds the numbers and the stand ladder.
Everything measured so far is estimate, stand П0 verifies the two fluxes
before anything is built.

## 0. Why this machine first

- Four-stroke timing needs intermittent motion (3 strokes dwell, 1 stroke
  open). In 2D×2 that costs a sector gear with a lock whose pickup margin is
  one molecule, or a Geneva that only fits at R ≈ 60 Å. A steam-type engine
  needs none of it: its valve moves continuously, 1:1 with the crank, 90° + δ
  ahead. The "uniform crank drive" that violates the four-stroke is the
  textbook drive here.
- Nothing from Э3/Э4 is lost: piston, bore, crank disc, conrod, open-bottom
  housing, tank and pit in B, apertures — all reused. Compression, ignition
  and the Э6 reaction gate are deferred, not abandoned: a boiler heated by a
  reaction turns this into a true steam engine later.
- Budget check against the stored charge (rev. 2 numbers): ≈ 150 molecules
  per revolution at 83 % cutoff → a 15 000-molecule tank for the 100
  revolutions of the goal; ≈ 120 per revolution at 73 % cutoff (travel ±20).

## 1. Layout (Å, crank centre = origin, y up; sketch 17)

Lattice pitch is 5 Å: every wall, lap and port below is a whole number of
molecules (port 10 = two molecules removed, lap 5 = one molecule).

| element | layer | geometry |
|---|---|---|
| crank | A | existing bonded disc R 25.2 (Э4.2) + 16 teeth at pitch 10 (r 25.5); crank pin r 15 inside |
| conrod | B | 5×18 as built (25 wide, ≈ 85 long), two ring heads r 20 → its big end sweeps a disc **r 35** around the axis in B (nothing else of B may enter it) |
| piston | A | 11×4 S23 as built; TDC body y 90…110, BDC 60…80 |
| cylinder | A | walls x ±27.5…±35.5, y 35…112, open bottom |
| head | A | y 112…150 over the bore; **cylinder port P** = notch in the bore's top-right corner x 17.5…27.5 + passage through the wall to the valve face, y 112…122 (dead volume ≈ 150 Å² incl. the 2 Å crown clearance) |
| exhaust passage | A | y 132…142 from the valve face leftwards through the head to a bay x −72…−40, y 125…150; **pit aperture** d 24 at (−56, 137) |
| valve face | A | vertical wall x 35.5…42, y 88…200; ports P (y 112…122) and E (y 132…142) open in it |
| steam chest | A | interior x 42…90, y 88…195 (walls 5); **tank aperture** d 24 at (70, 175), 18 Å clear of the valve's travel |
| slide valve | A | block 60×10 (12×2 molecules) at x 42…52, y 107…167 at mid; cavity 30×5 at y 127…157 open to the face; moves in **y**, travel ±13; mech pin bonded at its centre (47, 137), B payload = rod hinge |
| valve slot | A | the valve runs in a slot x 42…55 (gap 3, the piston-in-bore fit) between the face and two **guide rails** x 55…60: lower y 88…125 on the chest floor, upper y 149…195 from the chest ceiling; the **window** y 125…149 between them admits the chest gas that loads the valve onto the face. The 60-long valve overlaps both rails at every s in ±13 (owner's correction, sketch 19) |
| idler | A | gear 16 teeth r 25.5 at (51, 0), meshing the crank gear; carries nothing |
| gear 2 | A | same gear at (58, −50.5) (51 from the idler, 77 from the crank axis); eccentric pin r 5 bonded at throw 13 |
| eccentric rod | B | from the eccentric pin to the valve pin, ≈ 188 long, 10 wide, ring head r 10 at the eccentric; at crank height it stays ≥ 40 Å from the axis |
| tank | B | over the chest, ≥ 15 000 molecules, covers the (70, 175) aperture circle |
| pit | B | beside the bay, ≥ 330 000 Å² for 100 revolutions at ≤ 0.03 /Å² |

Layer budget: every axis holds one part per layer; no splined twin anywhere
(no torque crosses layers). Connectivity: the housing in A is one body — the
bay, the exhaust passage and the P passage are dead-end bays, the chest is a
closed box whose frame (bottom wall → face wall → top wall → right wall) ties
the head's top slab to the cylinder's right wall; the valve is a block with a
bay underneath, not a hole; the gears are discs. The rod in B passes "under"
the chest's bottom wall with no gland — the 2D×2 bonus. All three gears are
the same catalog part.

### 1a. Why sketch 16 was wrong (three corrections)

1. **Kinematics.** Sketch 16 had the valve sliding across the piston's
   direction (in x) with the eccentric rod coming up to it from below at an
   angle. The valve's x-position is then set by the rod's inclination
   (tens of Å, not a sinusoid), not by the eccentric. Fix: the valve face is
   vertical, the valve moves parallel to the piston and the rod is nearly
   vertical — the locomotive arrangement; angularity error ±0.5 Å at L 188.
2. **Axis rule of sketch 12.** An eccentric on the idler at (51, 0) puts the
   rod's ring head (B) at 51 − 13 − 10 = 28 Å from the crank axis, inside the
   conrod big end's sweep (r 35). Fix: the eccentric moves to a third gear at
   77 Å from the axis: ring ≥ 54 Å, rod ≥ 40 Å.
3. **Numbers.** Travel ±13 with lap 5 gives cutoff at 83 % of the stroke, not
   the 65 % claimed; the consumption and tank figures below are corrected.

## 2. Valve events (D valve, single acting, sketch 17 right panel)

- s = valve displacement from mid, positive upwards; s(φ) = 13·sin(φ + δ),
  φ = crank angle after TDC, δ = 25° set by the eccentric's angle at assembly
  (gear 2 turns with the crank: two meshes).
- **Admission** while s > +5 (the block's lower edge above P's top edge):
  φ 358° → 132°; cutoff at 83 % of the down stroke; max opening 8 of 10 Å at
  φ 65°.
- **Closed both ways** while |s| ≤ 5: expansion 132° → 178° and compression
  312° → 358° (small cushion before TDC).
- **Exhaust** while s < −5 (the cavity's lower edge below P's top edge):
  φ 178° → 312°; at s = −13 the cavity y 114…144 covers P by 8 Å and E
  entirely; cylinder → P → cavity → E → passage → bay → pit.
- Why the two paths are never open at once: the bar between the block's
  lower edge and the cavity is 20 Å = port 10 + two laps of 5. Whichever side
  is open, the other is covered with ≥ 5 Å to spare; E lies under the block
  at every s in ±13.
- Earlier cutoff: travel ±20 with lap 10 → cutoff 73 %, same 10 Å opening.
  Gear 2 allows it (77 − 20 − 15 = 42 > 35). Decide on П3 by measured
  consumption.
- The chest pressure presses the valve onto its face (the ports below it are
  at lower pressure): the same WCA sliding fit as piston-in-bore, no spring.

## 3. Flow arithmetic (estimates; П0 replaces them with measured values)

- Per revolution: filled area ≈ 0.83 × 55 × 30 + 150 dead ≈ 1 520 Å²; at
  chest density ≈ 0.1 /Å² ≈ 150 molecules. Tank 15 000 → ≈ 100 revolutions.
  At 73 % cutoff ≈ 120 per revolution.
- Tank → chest aperture d 24 at 0.1 /Å²: ≈ 55 molecules under the circle; in a
  dense gas every molecule is colliding, |a| ~ v/τ ≈ 30/0.08 ≈ 375 →
  p ≈ 5·10⁻⁵·|a| ≈ 0.02 per update → ≈ 1 jump per update ≫ the ≈ 0.05 per
  update the engine consumes. Back-jumps from the chest are fewer (lower
  density). Not the bottleneck.
- Port 8 Å open (10 nominal), 2D effusion n·v̄·w/π per time:
  0.1 × 30 × 8 / π × 0.01 ≈ 0.08 molecules per update ≈ 190 per half-revolution
  against ≈ 150 to fill the cylinder at chest density: adequate, not
  generous. Port 15 (three molecules) if П3 shows the cylinder starving.
- Exhaust: the same port and the bay aperture d 24 into a large pit; pit
  density must stay below the exhaust-stroke cylinder density (≈ 0.03) for
  100 revolutions → ≥ 330 000 Å². Size is free in B.
- Pressure/torque order of magnitude: P = n·kT with kT from v ≈ 30, m 4
  (≈ 1 800 energy units) → P ≈ 180 at n 0.1; force on the 55 Å piston ≈ 10⁴,
  torque at r 15 ≈ 1.5·10⁵. Only friction and the valve load oppose it.

## 4. New parts and contacts (what the stands must prove)

1. Crank disc with teeth (Э4.2 disc + rim teeth, same `spawn_disc_with_joints`
   family) and a lattice gear train of three under load — never done.
2. Slide valve sliding on a lattice face under chest pressure, guided by two
   rails (sketch 19): leak through the laps, friction on face and rails, wear
   of the face. Without the rails the valve is a body on one hinge and rocks
   about its pin — never build it unguided.
3. Mech pin bonded in a two-column block (the valve) and in a gear face: same
   as the crank pin, smaller radius (5).
4. Aperture opening into a small closed box (the chest): the 1 024 jumps per
   update per layer cap and the "gas only under the circle" rule hold — the
   valve never travels under the circle (18 Å clear).
5. Rod in B passing the crank region at ≥ 40 Å from the axis (big-end sweep
   35) and the piston pin's ring at ≥ 10 Å.

Not needed any more: splined twins, sector/lock, coupling rod to the head,
reaction gate, compression ratio.

## 5. Stand ladder

- **П0 — arithmetic on a small run.** Tank, chest, aperture, one open port:
  measure jumps per update and port flux at chest densities 0.05 / 0.1; compare
  with §3. Exit: measured fluxes within 2× of the estimates, or §3 corrected.
- **П1 — slide valve on its face.** Chest pressurised, valve moved by
  SetMechDrive Y through ±13; measure leak at both laps, drag force, face
  damage after 10⁴ updates. Exit: leak below 5 % of the admission flux.
- **П2 — gear train 1:1:1 under load.** Crank gear driven by SetMechDrive θ,
  gear 2 braked by a load; then the eccentric rod attached: tooth survival,
  backlash across two meshes, phase error. Exit: phase error < 10° over 100
  revolutions.
- **П3 — motored engine.** Full assembly, crank driven by SetMechDrive θ at
  the target speed, tank charged: valve events vs crank angle, cylinder density
  trace, consumption per revolution; choose travel 13 or 20 here. Exit: the
  cylinder fills to ≥ 70 % of chest density by cutoff.
- **П4 — self-running.** Drive removed, tank charged, count revolutions until
  the tank is spent. Exit: ≥ 100 revolutions on video (the 100-revolution goal, met by
  the pneumatic machine).

## 6. Open questions

1. Travel ±13 (lap 5, 83 %) or ±20 (lap 10, 73 %) — П3 by measured
   consumption; the tank size follows.
2. Chest density vs tank density under the aperture equilibrium — П0.
3. Does the chest's cold gas need any heating to hold pressure as it expands
   (it is an isothermal reservoir only if the tank is large) — П3 trace.
4. Heat pump as the second demo: the same piston driven by SetMechDrive,
   valves re-timed, pumping from pit to tank; defer until П4 is on video.
5. Uniflow alternative (exhaust ports in the cylinder wall uncovered near BDC,
   plain admission plate instead of the D valve): shorter valve, but the
   trapped charge is recompressed against a 2 Å clearance — not pursued
   unless П1 shows the cavity valve leaking.
6. Chimney wheel (owner's sketch, 2026-11-05; sketch 18): tank with a narrow
   chimney venting into the pit, a cross or a paddle drum on a fixed axis at
   the mouth, axis on one chimney wall so the jet strikes one arm. One part,
   one axis, no timing. A closed chimney gives zero mean torque (equilibrium);
   an open one gives a near-sonic jet, c = √(2kT/m) = v_rms. Work ceiling per
   molecule is the same kT as the piston's (impulse: 2·m·u·(c − u), max at
   u = c/2); consumption is set by the mouth width, not by the load
   (≈ n·c·w ≈ 18 molecules/τ at n 0.06, w 10 → a 15 000 tank in ≈ 800 τ).
   Candidate stand Т0 (cheaper than П0, measures the same flux): tank, chimney
   w 10, cross on an anchored mech body at the mouth; record ω(t), torque,
   molecules vented. Not decided.
7. Variant Б, from the "puffing steam engine" LJ video (owner, 2026-11-05;
   sketch 19 panel 3): admission permanent through a narrow neck, the valve
   controls the exhaust only. The valve becomes a plain plate in a slot at pit
   pressure (no cavity, no laps, leaks irrelevant). Cost: the source blows
   through the open exhaust during the whole return stroke, so consumption per
   revolution is at least double variant A's at the same neck; the exact
   figure needs the shaft speed, which no stand has given yet. In that video
   the flywheel, crank and rods are ideal constraints, not particles, so its
   two rods from one flywheel pass through each other; in our two layers a
   second pin on the crank disc still fails (its rod crosses the conrod's band
   when the pin is on the far side) — gear 2 stays in either variant. The
   chimney wheel of sketch 18 is not pursued (owner: too few moving parts to
   watch). Choice A/Б after П0.
