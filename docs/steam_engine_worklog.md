# Steam engine — worklog (autonomous build, started 2026-11-05)

Mandate (owner, 2026-11-05): carte blanche to design and build a steam engine
(not a turbine) in the 2D×2 world. v1 source = a pre-charged gas tank, no
heating. First goal: 10 self-running revolutions. Materials: Part23 (P23,
pitch 3.354 Å) for housings, Piston23 (S23, pitch 5.030 Å) for every moving
part; Pin1_23 / Bearing6_23 / PinSpline23 for joints; the catalog Gas (σ 2.556,
m 4). Branch `steam-engine`, no push. Sim.dll untouched. Time box 5 h.

Every run is logged here with the command, the numbers and what they mean.
Sizes are in molecules; estimates are marked as estimates.

## 0. Facts read from the code before designing (≈ 40 min)

- `SimTests.exe engine assembly 300` runs in 2.2 s wall including init
  (RTX 4080 laptop) — the iteration loop can be seconds, not minutes.
- `SimAPI_SetMechDrive` is a VELOCITY regulator (τ = c·(target − ω),
  F = c·(target − v)), one per body, on one free dof. A position servo has to
  be closed by the stand each update (target velocity = Kp·error + feed-forward).
- The main axis payload (Pin1 in a Bearing6 cell) is round: it transmits NO
  torque to the crank disc (Э4 open tail). Motoring the crank must push the
  piston pin (Y drive on the free piston pin), not spin the axis.
- Lattice orientation is a VERTICAL comb (columns straight, rows half-shifted):
  vertical faces are smooth (pitch a), horizontal faces are serrated by a/2.
  Therefore sliding valves may slide only ALONG columns (vertically), like the
  piston. Every flat plate sliding horizontally on a floor (sketches 17–19) is
  ruled out by the lattice itself.
- 2:3 fit: a piston of N columns runs in a bore of 3(N−1)/2 + 2 free
  housing columns; N 11 → 17, N 7 → 11.
- Gas passages: free width = centre gap − (contact gas–wall on each side);
  contact gas–P23 = 3.11 Å, gas–S23 = 3.95 Å. A 5-column port (gap 17.4) is
  11.2 Å free ≈ 4.4 gas σ; a 7-row port (gap 26.8) is 20.6 Å free.
- Housing pieces are held by PinSpline23 nails (mech anchors to the world):
  a housing may consist of several nailed pieces; the connectivity rule binds
  MOVING parts, not nailed statics.
- Gas spawn: pitch 1.131·σ (density ≈ 0.12), 11 Å inset from every solid.
- Mech telemetry: GetMechObjects gives pose one update stale; drives on a
  body are rejected above a stability ceiling (gain c).

## 1. Design Steam-1 (decided 2026-11-05, before any run)

Layer A (front): housing P23, piston / spool / crank disc S23. Layer B: the
conrod only (Э4 geometry). Lattice column pitch of the housing 2.9047 Å
(columns k), row pitch 3.354 Å (rows j, y = 53 + 3.354·(j + ½(k odd))).

- Crank: Э4.2 disc R 25.2 at (75, 38), axis cell (0,0), pin cell (3,1) →
  throw 15.09 (stroke 30.2); parked 60° off TDC. Rod 5×18 (joints 13 a_p =
  65.4). Piston 11×4, cell (5,2). TDC piston top 123.5, BDC 93.3.
- Main bore: 17 free columns k 7…23 centred x 75; left wall k 0…6, right wall
  k 24…30. Ceiling = row 23 (y 130.1), head rows 23…28. Ceiling POCKET at
  k 19…23 rows 23…25 joins the bore to the valve port at TDC.
- Valve port: rows 19…25 (7 rows, 20.6 Å free) through the right wall into the
  VALVE BORE k 31…41 (11 free columns), outer wall k 42…48. The valve bore is
  open at the bottom (y ≈ 62, exhaust to the exterior) and open at the top
  (row 56, y 241) into the chest (admission).
- Spool: S23 plate 7×13 (L = 31.4 half-height), two joint cells at rows 3 and
  9 of column 3, two Pin1_23 bodies with mask {X, θ} (free Y). Position
  s(φ) = A·sin(φ + δ), A = 29, δ = 228°: admission while s < −18
  (φ −10°…94°), exhaust while s > +18 (φ 170°…274°), closed otherwise.
  Max opening 11 Å. Driven by a SOFTWARE eccentric (velocity drive closed on
  the crank angle each update) — the mechanical drive is the next step.
- Chest: everything above the head and the valve-bore walls, x 49…≈390,
  y 150…≈400, charged at pitch 1.131σ → several thousand molecules (zone
  7×7 domains, usable −37.5…412.5).
- Dead volume ≈ 130 (crown clearance) + 100 (pocket) + 280 (port) ≈ 510 Å²
  ≈ 50 molecules per revolution at 0.1 /Å². Cylinder charge ≈ 180.
- Flow estimate: average opening ≈ 7 Å → ≈ 6.7 molecules/τ → the engine
  fills ≈ 230 molecules in ≈ 35 τ of admission → ≈ 12 000 updates per
  revolution (≈ 30 s wall). Slow by design; the port/spool can grow later.
- Nails: PinSpline23 in 7-node cells, ≥ 2 per housing piece (the right wall
  below the port is its own piece).

Stands: `steam build` (no gas, 200 upd: everything alive, nothing drifts),
`steam valve` (chest charged, spool parked closed → leak; then held open →
fill rate; then exhaust → emptying), `steam run` (kick + self-run, count
revolutions).

## 2. Runs

### R1 — `steam build 200` (first compile, 2 s wall)
Assembly accepted whole: crank 77+2, rod 76+2, piston 37+1, spool 77+2,
housing 2322 P23 in 5 pieces (each one connected body by the host BFS),
20 nails + 5 engine bodies = 25 mech, all alive after 200 updates. The spool
free-falls 2 Å in 2 τ with no drive (expected, g = 1). PASS 24/24.

### R2 — `steam valve 1500` (4740 gas molecules, 29 s wall)
Legs: closed (s 0) / admission (s −29) / exhaust (s +29), 500 upd each.
- The drive: requested gain 3000 rejected, 1500 accepted (cap = 0.25·m/dt on
  the PIN's mass 12 → 3000 exactly). Kp 1/τ: the spool reaches a held target
  in ≈ 250 upd with a 2–3 Å sag under the chest pressure (F ≈ 6000 on the
  spool face; steady-state error F/(2c)/Kp ≈ 2 Å — matches).
- Flow: at "full admission" the bore gained 21 molecules in 4 τ ≈ 5/τ.
  The free slot was only ≈ 4 Å: free opening = A − (L − p) − 3.95 − 3.1,
  the two CONTACT distances (spool face–gas, wall–gas) that my design
  formula omitted. The effusion estimate n·v·w/π = 0.1·30·4/π = 3.8/τ
  matches the measurement → the formula is trustworthy, the slot was wrong.
  Fix: spool 11 rows (L 26.4, L − p 13), A 33 → free opening 13 Å,
  closed 2·asin(13/33) = 46°, admission/exhaust 134° each.
- Leak: with the spool closed the chest lost ≈ 1 molecule/update to the
  exterior while the bore stayed at 0. The snapshot shows WHY (picture
  test_out/steam_valve_closed.png): the 4-row chest floor and the 4-row top
  wall TORE at their nail pockets (a 7-node pocket in a 4-row wall leaves
  one row of material on a side — the Э4 thin-wall lesson, which welded such
  nails with BondZones) and sagged ≈ 30 Å like a hammock under the gas load;
  gas left through the torn joints. The head (6 rows) held, the 7-column
  walls held. Fix: every nailed wall 7 rows/columns thick, nails every 15
  columns (44 Å) on the long beams, head 7 rows.
- Chest gas filled the left bay and the valve bore above the spool as
  intended; the 2:3 fits (piston, spool) show no visible leak at this scale.

### R2b — `steam valve 1500` with 7-row walls, spool 11 rows, A 33 (28 s)
- Leak with the spool closed: 1–3 molecules outside over 500 upd (was 473).
  The walls stay straight (picture test_out/steam_valve_closed.png).
- Fill at full admission (free slot 13 Å): bore 1 → 41 in 3.3 τ ≈ 12/τ;
  the effusion estimate 0.1·30·13/π = 12.4/τ. Second match — the slot
  formula with both contact distances is now the design rule.
- Exhaust at s = +33 drains the bore slowly (77 → 69 in 3 τ at bore density
  0.04 ≈ 5/τ): physics, not a defect; the exhaust slot equals the admission slot.

### R3 — `steam run 20000 33 228 0 500` — FIRST SELF-START (305 s wall, 65 upd/s)
Charge 4193 molecules. No kick. The engine started by itself from the parked
60° (admission open): 91° at 500 upd, 174° at 1000 (ω 0.35 rad/τ), 264° at
1500, 285° at 2000 with ω ≈ 0 — then it fell back and rocked around BDC
(150–170°) for the rest of the run. 0.63 revolutions max. Servo error max
6.9 Å, no rejects, all 32 mech bodies alive.
Reading: the bore held only ≈ 40 molecules during the stroke (density
≈ 0.03 against 0.1 in the chest) because the admission window lasted ≈ 6 τ
at 12/τ. The stroke's work (≈ P·A·stroke with P ≈ 50 → ≈ 80 000) did not
cover lifting the piston + rod (≈ 27 000) plus pushing the exhaust out
through the same 13 Å slot at ω 0.35 (pumping loss of the same order) plus
friction; kinetic energy at BDC ≈ ½·3·10⁵·0.35² ≈ 18 000 was not enough
to climb to TDC. Э4 saw the same with one charge ("one charge — one stroke").
Levers, in order: a bigger slot (port 11 rows, spool 13 rows, A 36 → 17.7 Å
free), a longer admission, less pumping loss (same slot on exhaust), and
inertia. A bigger crank disc (R 33, I ×2.9) does NOT fit together with the
long spool travel: the valve-bore walls must reach down to y ≈ 53 for the
spool, and a disc of R > 25.2 sweeps that corner; the two wishes compete for
the same square between the crank and the valve bore.

### R4 — `steam run 12000 36 228 0 1000` — wider slot (port 11 rows, spool 13 rows, A 36; 186 s)
Same outcome: 176° at 1000 upd (ω 0.43), 301° at 2000 (ω 0.05), falls back,
rocks around BDC; max 0.67 rev. Bore count at BDC still ≈ 35. The first
stroke starts at 60°, i.e. in the tail of the admission window
(−30°…114°), so it gets only ≈ 5 τ of admission whatever the slot.
(A patch that failed silently made me repeat this run bit-for-bit — the
library is deterministic; the lesson is procedural: patch, build and run
strictly in one guarded command, never in parallel.)

Energy budget from the numbers: KE at BDC ≈ ½·3.0·10⁵·0.427² ≈ 27 000.
Lifting piston + rod from BDC to 300° costs ≈ 1 020 (mass) · 22.6 Å
≈ 23 000 at g = 1. The same 23 000 was GIVEN by gravity on the way down
from 60°. So the gas added only ≈ 4 000 net of friction and pumping.

### R5 — `steam run 8000 36 228 0 500 0` — gravity 0, with gas-speed columns (123 s)
- GAS COOLS. Chest rms speed 30.0 → 23.7 (500 upd) → 19.1 (1500) → 16.2
  (8000); in the bore 14–16. kT falls 3.4×, every effusion rate halves.
- Without gravity the start is slower and the bore fills better (122
  molecules at 133°), yet the crank still stops at 280° and rocks: the bore
  holds 75–106 molecules through the whole exhaust window. The exhaust slot
  cannot empty the bore during the up-stroke; the piston compresses the
  remainder and is thrown back.

### R6 — hot charge `steam run 7000 36 228 0 500 -1 1 55` (109 s); energy-off world
- Gas spawned at speed 55 reads 24.8 after 500 updates and 17.8 at 7000:
  the equilibrium with the cold housing does not remember the initial
  temperature. A hotter charge buys nothing. Max 0.63 rev.
- A bond world with `energy.enabled = 0` is refused by SimAPI_Initialize;
  the buffer exchange is part of the production physics of bonded matter.

**What R3–R6 establish.** The working gas of this world, in a cold lattice
housing, lives at rms speed ≈ 16 (kT ≈ 500), not 30. Exchange time of a
chamber of area S through a slot W is t_ex = π·S/(v·W): for the Steam-1 bore
(S ≈ 1 700 Å²) and its 18 Å slot, t_ex ≈ 18 τ, while the mechanical
half-period is ≈ 9 τ. The engine cannot breathe: ratio 2, it must be ≲ 0.5.
The levers are S (a narrower bore), W, and a slower mechanism (more inertia,
less torque). The ratio dead volume / displacement must fall too (Steam-1:
≈ 0.6–1.0 after the port was widened).

## 3. Design Steam-2 (2026-11-05 22:58)

- Bore 8 free columns (piston 5×4, 2:3 fit), S ≈ 700 Å². Torque ÷ 2.2.
- Inter-bore wall 5 columns (was 7): port passage 14.5 Å long; port 5 rows
  (13.9 Å free). Dead volume ≈ 300 Å² against ≈ 790 Å² displaced.
- Spool 7×7 (L 16.35, lap 6.3), A 30, δ 207°: admission −15°…141°,
  exhaust 165°…321°; opening = port-limited 13.9 Å. t_ex ≈ π·700/(16·13.9)
  ≈ 10 τ.
- Crank disc R 29 centred 5 Å off the axis, away from the pin: flywheel
  (I ≈ ×1.8) and a counterweight balancing ≈ 46 % of the reciprocating weight
  (gravity barrier ≈ 11 000 instead of ≈ 20 000). Sweep radius 34 → cylinder
  and valve-bore walls start at row 7 (y 76.5); piston bottom at BDC 78.2.
- Pieces: the head and the upper inter-bore wall are bonded to the 11-column
  left wall (its nails hold them); the lower inter-bore wall (5 columns) gets
  two WELDED nails (Э4 thin-wall standard: BondZone ±7 Å after 40 updates);
  outer wall + chest floor + chest right wall one piece; top wall one piece.
- A host geometry check runs before every build: connected components per
  piece; minimum clearance of the crank disc over a full turn, of the piston
  at TDC/BDC and of the spool at ±A against every housing node (must be
  ≥ 4.0 Å, the S23–P23 contact is 4.19).

### R7 — Steam-2 `steam build 300`, `steam valve 1500` (2 s, 29 s)
- Host geometry check: disc sweep r 33.0, clearance to the housing over a
  full turn 7.69 Å; piston 4.36 at TDC and BDC; spool 4.41 at ±A; spool span
  y 85.9…178.6 inside its bore walls 78.2…192.2. All pieces one body.
  27/27 checks, 31 mech bodies alive, welded nails accepted.
- The counterweight works: with no gas the crank creeps from 60° to 70° and
  stops (Steam-1 kept falling toward BDC).
- Valve passport: sealed when closed (≤ 17 molecules outside, transient);
  the spool sagged 4 Å under the chest pressure at Kp 1 (lap is only 6.3) →
  servo changed to PI (Kp 3, Ki 2): tracking error ≤ 1.5 Å in the next run.
- Exhaust leg drained the bore far slower than n·v·W/π. The picture
  (test_out/steam_valve_exhaust.png) shows the flow path is right, but the
  ceiling pocket's throat is one molecule wide (3 columns → 5.4 Å free):
  the pocket was the bottleneck, not the valve slot. Fix: no pocket, the
  whole ceiling raised 3 rows (10.5 Å of full-width clearance above the
  piston at TDC), so the whole 13.9 Å port faces the bore. Dead volume
  ≈ 410 Å² against ≈ 600 Å² of free displacement — accepted for v1.

### R8 — Steam-2 `steam run 12000 30 207 0 500` (194 s)
60° → 138° at 1000 upd (ω 0.39, bore 102 molecules: the charge is now
decent) → 236° at 1500 (ω 0.22, bore 83) → 263° at 2000 (ω 0.13, bore 44)
→ falls back; max 0.56 rev. Servo error max 1.49 Å.
Reading: at 236° the bore holds 83 molecules in ≈ 680 Å² — density 0.12,
ABOVE the chest's 0.095. The piston compresses the charge faster than the
13.9 Å slot vents it (≈ 11/τ); the back-pressure work over 180°→263°
(≈ 2 600 force × 13 Å ≈ 34 000) eats the kinetic energy (≈ 44 000 at 138°).
t_ex ≈ π·680/(21·13.9) ≈ 7 τ against a half-period of ≈ 8–10 τ: ratio
≈ 0.8, better than Steam-1's 2 but still not breathing.
The symmetric sinusoid is the limit now: one eccentric gives equal
admission and exhaust windows and cannot release early. Next: the same
spool on a CAM profile (software for now): admission −10°…100°, then
straight to exhaust, held to ≈ 330°; plus a starter push on the piston pin
for the first 150 updates (Э4 planned a starter).

### R9 — cam + weak starter: `steam run 12000 30 207 150 500 -1 1 30 1 100 330 -10 -12` (188 s)
Cam: admission −10°…100°, exhaust 100°…330°. Starter: piston-pin Y drive
−12 Å/τ for 150 updates. The exhaust now works: the bore holds only 6–16
molecules on the up-stroke. The crank crept up to 317° and fell back
(0.71 rev). A 100-update trace showed no mechanical stop: it simply runs
out of kinetic energy 40° before TDC. The first charge was ≈ 29 molecules
(the start at 60° sees only the tail of the admission window) and the
starter pushed for just 26° of crank.
(The ω column is an EMA of a jittery pin angle — single readings of ±0.5
are noise; use angle differences between rows.)

### R10 — starter released by angle: `… 600 500 -1 1 30 1 100 330 -30 -6` (182 s)
Starter −6 Å/τ until 150° (released at update 597, ω ≈ 0.45), admission
opened 30° early to cover the spool's travel time. FIRST PASS OVER TDC:
331° at 1500 upd, 412° at 2000, 518° at 2500, 613° at 3000, 649° at 3500 —
then back. Max 1.64 revolutions. The second cycle ran on its own charge
(bore 76 at 158° ATDC) and stopped at 290°: back-pressure of the exhaust
(bore 43 at 253°, 30 at 289° → ≈ 28 000 of work) plus the unbalanced half of
the reciprocating weight (≈ 10 000). The engine over-fills, runs fast and
chokes on its own exhaust.

### R11 — counterweight disc + three-phase cam — THE ENGINE RUNS (199 s)
`steam run 14000 30 207 600 500 -1 1 30 1 50 330 -30 -6 0 130`
- Crank disc reshaped: hub r 12 + blob r 11 around the pin + half-disc r 33.5
  on the far side of the pin (90+2 molecules): ≈ 80 % of the reciprocating
  weight balanced; sweep r 33.0, clearance 7.69 Å (host check).
- Cam: admission −30°…50°, expansion 50°…130°, exhaust 130°…330°.
- Starter −6 Å/τ, released at 150° (update 591).
Unwrapped crank angle every 500 updates: 363, 473, 591, 677, 760, 855, 971,
1059, 1139, 1251, 1360, 1434, 1505, 1618, 1714, 1792, 1878, 1985, 2079,
2138, 2169, 2247, 2367, 2432, 2438 → stop. **6.6 revolutions**, 6.2 of
them after the starter let go; ≈ 2 000 updates (20 τ) per revolution;
bore charge 30–45 molecules per cycle; the chest went 5488 → 5160
(≈ 50 molecules per revolution — enough for ≈ 100 revolutions).
All 31 mech bodies alive, servo tracking fine (the 60 Å "error" is the
commanded step of the cam, not a tracking fault).
Why it stopped: revolution 7 crossed TDC slowly (31° in 500 updates), so
the admission window stayed open ≈ 3× longer and the bore took 65 molecules
instead of 30–45; that stroke was fast and the exhaust choked at 278°
(bore 62 → 41 → 25 on the way up). A speed instability: slow TDC →
over-charge → choke. A steam engine's answer is a governor.

### R12 — governor (admission ≤ 450 updates): 4.77 revolutions (443 s)
`… 600 1000 -1 1 30 1 50 330 -30 -6 0 130 450`. Three governor cuts; the
engine then arrived at TDC with too little energy (336° of revolution 5,
bore 5) and fell back. The window of useful charge is narrow: too much
chokes the exhaust, too little does not reach TDC. Governor dropped.

### R13 — auxiliary uniflow exhaust port in the left wall: 6.59 revolutions (450 s)
Port rows 14…17 through the 11-column left wall, uncovered by the piston
between ≈ 108° and 252°; the wall below it is its own nailed piece. Cam
admission −30°…60°, exhaust 120°…330°. The up-stroke is now clean (bore
17 → 8 molecules) and still the engine stopped on revolution 7 at 271°,
as in R11. Two different exhaust set-ups, the same number of revolutions:
suspicious.

### R14 — coast-down WITHOUT gas (control), same starter (86 s for 6000 upd)
`steam run 6000 … gasSpeed 0`. Starter released at 147.5°, ω 0.41. The bare
mechanism coasts: unwrapped 181, 236, 290, 345, 396, 447, 495, 545, 596,
645, 690, 739, 779, 832, 868, 924, 962, 1006, 1043, 1088, 1122, 1163° at
update 6000 — three revolutions and still turning (≈ 55° per 250 updates
early, ≈ 40° late). Friction is modest: ≈ 10 000 energy units per
revolution at ω ≈ 0.3–0.4.
**This changes the reading of R11–R13.** At update 6000 the powered runs
stood at 1251° (R11), 1223° (R13) — barely ahead of 1163° with no gas at
all. The "6.6 revolutions" were mostly the starter's energy; the gas cycle
contributed about as much as it lost. The engine turns over; it does not
yet sustain itself.

### R15a/b — admission timing extremes (250 s, 245 s)
- a: admission −45°…70° (lead for the spool), exhaust 120°…300°, spool
  clamp 80 Å/τ: 3.74 revolutions, then the crank bounces off the charge
  admitted before TDC and rocks between 45° and 325° — a powered gas spring.
  Without flywheel inertia, admission lead is poison.
- b: admission −5°…110° (the whole down-stroke), exhaust 115°…330°:
  5.65 revolutions, SLOWER than the gas-free coast-down at update 6000
  (1063° vs 1163°), twice the gas consumption (≈ 100 per revolution).
No cam timing so far makes the cycle clearly net-positive. Guessing stops
here: the stand gets an indicator (gas work per revolution from sampled
pressure and piston travel) and the full coast-down as the baseline.

### R16 — full coast-down without gas, and the indicator (312 s, 210 s)
- Coast-down to rest (`gasSpeed 0`, 20 000 updates): 3.59 revolutions, the
  crank stops at 271° of revolution 4 — the same angle where the powered
  runs die. 270° is where the unbalanced weight torque peaks.
  Recount of the weights: the ROD moves vertically with both ends, so its
  whole mass (1 056) counts, not 0.6 of it: reciprocating moment
  (252 piston + pin, 1 056 rod, 24 crank pin) × 15.09 ≈ 20 100, plus the
  pin-side blob ≈ 3 600; the half-disc counterweight gives ≈ 13 700. Only
  ≈ 58 % is balanced; the gravity barrier BDC→TDC is ≈ 20 000.
  Effective inertia incl. rod ≈ 8.5·10⁵ → kinetic energy at the starter's
  release ≈ 68 000 → the bare mechanism loses ≈ 20 000 per revolution.
- Indicator (gas work on the piston from sampled pressure × piston travel,
  every 20 updates), one clean revolution: **+27 800** (down-stroke
  +47 300, up-stroke −19 500), peak charge 45 molecules. The down-stroke
  is at the theoretical ceiling P_chest·w·stroke ≈ 45 000; the up-stroke
  gives back 40 % of it as back-pressure.
- So per revolution: gas +28 000, mechanism −20 000, and the crank must
  carry ≥ 20 000 over the top. Break-even with noise: a weak charge
  (25 molecules) means a stop. Powered runs with different spool speeds
  gave 2.7…6.6 revolutions from identical geometry — the count is noise
  around "starter coast plus a little".

### R17 — zero-gravity world, powered (390 s)
`gravity 0`: 4.73 revolutions, then the crank creeps to 320° and stops
with an empty bore. Without the weight barrier the engine still dies:
friction, not gravity, is the first-order loss.

### Export to ParticleCraft (2026-11-06 00:25)
`SimTests.exe steam export <dir>` writes `steam_engine.json` + parts
(crank, rod, piston, spool). The editor variant uses a 7-column inter-bore
wall (its nails seat mechanically; a blueprint cannot express a BondZone
weld). Shipped to ParticleCraft `StreamingAssets/blueprints/steam_engine.json`
and `parts/steam/`; `SteamEngineAssetTests` (Unity-free gate) — loads, 32 mech
bodies, passes the launch gate, builds a plan: 3/3.
`Assets/Scripts/BlueprintEditor/SteamCamController.cs` reproduces the stand's
cam and starter inside Unity: it binds itself to a running simulation that
shows the Steam-2 signature (two {X,θ} sliders, one single-payload axis, two
free twin pins) and drives the spool from the crank angle each frame.
Compiles against Unity 6000.0.26 managed DLLs with SimPlugin (offline check).
Not yet run inside Unity by me.

### R18 — long run of the editor variant; wide bore; cam sweep (stopped by the owner 01:10)
- Editor variant (7-column inter-bore wall), 36 000 updates: 7.70
  revolutions, stalled at update ≈ 18 500. The remaining 17 500 updates
  showed nothing — a procedural waste the owner called out. The stand now
  stops by itself when the crank makes no new progress for 2 500 updates.
- Wide bore (piston 7×4 in 11 columns): 1.59 revolutions; 75 molecules in
  the bore at BDC, the exhaust chokes as in Steam-1. Closed.
- Cam sweep, 5 200 updates each, gas work in revolution 2 from the indicator:
  base −30…60 / 120…330: +18 400 (down +28 100, up −9 600);
  long −30…90: +23 800 (down +38 900, up −15 000), charge 67;
  late −15…60 / 110…320: stalled in revolution 2;
  short −30…40 / 100…330: +12 900.
  Longer admission gives more net work per revolution; not followed up.
Work stopped here at the owner's request: the Unity scene goes to review.

## 4. Steam-3 — after the owner's review of the Unity scene (2026-11-06)

What the owner saw in Unity and I had not: (1) the 5×4 piston turns 90° in
its bore while running (it is nearly square and hangs on one pin);
(2) the piston hits the crank's counterweight at BDC; (3) once the
starter's energy is spent the mechanism stops; (4) it looks bad.
(2) was a hole in my own host check: it compared the disc and the piston
against the HOUSING only, never against each other, although they share a
layer. Rule added: every pair of moving parts of one layer is swept against
each other over the whole turn.

Owner's instructions applied:
- Piston 11×8 (2× wider, 2× taller) with a skirt: columns 3…7 lose rows
  0…2, columns 2 and 8 rows 0…1 — crown of 5 rows around the bearing cell
  (5,5), two full-height side skirts; 62+1 molecules.
- Piston height 37.7 Å against the drain port's 16.8 Å (×2.25 ≥ 2).
- Rod joints 18 a = 90.5 Å apart (5×23, dog-bone: 3-column shank): the
  skirt bottom at BDC is 85.8, the piston clears the crank disc by ≥ 20 Å
  over the whole turn (host check, minimum at crank 165°).
- No starter. Cam admission −30°…90°, exhaust 120°…330°.
- Mech molecules are NOT welded (owner: no BondZone; the API has no way to
  declare a bond between a mech payload and an ordinary molecule — bonds
  are per spawn batch, payloads are born by AddMechBody).
- The chest's top wall is bonded to its side walls: left wall above the
  drain port, head, upper inter-bore wall, outer wall, chest floor, right
  wall and top wall are ONE batch ("body", 2 800 molecules, 26 nails).
- The lower-left wall piece (below the drain port) grows left and down to
  (k −14, row −10), cut back 8 Å beyond the crank disc's sweep; 687
  molecules instead of 63; its four nails sit in the new part.
- Bore 17 free columns, inter-bore wall 7 columns (nails seat mechanically).

### R19 — Steam-3 `steam build 300`, `steam run 4000` without starter (2 s, 68 s)
Build: 29/29, 37 mech bodies alive, three housing pieces each one body.
Run, no starter: self-start from 60°: 77° at 400 upd, 106° at 800, 164° at
1200, 232° at 1600, 277° at 2000, 304° at 2400, then back — 0.68
revolution. Frame at update 1200 (test_out/steam_run_u01200.png): the
piston stays upright, the skirt passes over the counterweight with room,
gas leaves through the drain port and the valve. Bore still holds 43–37
molecules on the up-stroke.
Exported to ParticleCraft (`steam_engine.json`, parts), Unity-free gate 3/3.

### Early cut-off (owner's choice, 2026-11-06) — not tested by me
The bore above the piston does not clear: the piston sweeps volume faster
than the ports pass it (needed W ≈ π·w·v_piston/v_gas ≈ 29 Å for the 46 Å
bore at v_gas ≈ 20, v_piston ≈ 4; available 24.5 Å with the drain port
open, 13.9 Å after 267°). Of the levers discussed (second drain port,
early cut-off, shorter crank throw, taller valve port, slower shaft) the
owner chose early cut-off only and tests it himself in Unity.
Change: `SteamCamController.CutoffDeg` = 35° (live slider 10…90° on the
status bar). The crank is parked at 60°, past the cut-off, so the first
stroke keeps the admission open to 90°; from the first BDC on the cam uses
the cut-off. The blueprint is unchanged (spool parked at full admission).
The stand's cam default (admission to 90°) was NOT changed and nothing was
run; `steam run … 1 <admOff>` takes the cut-off as argument 11 if needed.

## 5. Sketch 20 — double-acting cylinder, piston valve on a second gear (2026-11-07)

Owner's request: reproduce the "Puffing Steam Engine with Lennard-Jones
Particles" video (youtube hGECxM5ijAo) with two linked gears instead of one
wheel. The video engine: horizontal double-acting cylinder, piston valve with
two heads (steam between the heads, exhaust past them to the outside at both
ends of the valve channel), valve rod from a small eccentric and conrod from
the wheel rim; their rods are massless lines through walls, so the two rods
cross and the conrod passes through the closed cylinder end.

Files: `docs/sketches/sketch20_gear_valve.{svg,png}`, generator
`docs/sketches/gen_sketch20.py` (all numbers derive from the constants at
its top). Not built, not run.

Layout (Å, crank axis at the origin, y up): vertical cylinder (lattice slides
only vertically), bore 46 free (17 columns), stroke 30, piston 11×8 S23 with
the skirt, conrod L 146 (30 rows) — pin at 131…161, cylinder faces 80.5 and
201.5, ports 17 Å (5 rows) at 83.5–100.5 and 181.5–198.5 through the 42 Å
wall between the bore and the valve channel (dead space ≈ 20 Å per end,
≈ 70 % of the swept volume — the price of simple ports; routing through the
head and the bottom removes it). Valve channel 40.7 free (14 columns) at
x = 85, from 51 to 231, open at the top (upper exhaust), closed at the bottom
(the rod is in layer B), lower exhaust through a 17 Å passage to the right
under the tank; tank inlet 20 Å at the midline y = 141. Valve: two heads 9×6
S23 (30 Å) at ±49 from the midline joined by a 2-column spine, throw ±22,
lap 6.5 → port opens up to 15.5 Å (≈ 8 free), admission −10…136°, release
153°, exhaust to 333°, compression 333…350°; the other end 180° later.
Tank 190×250 (47 500 Å²) ≈ 8 revolutions to half pressure at ≈ 3 000 Å² of
tank gas per stroke.

Gears: both 13 teeth, pitch radius 45, tip 49, root 35, centre distance 90,
gear 2 at −30° (77.9, −45); tooth = 2 columns (9.4 Å with contact), gap
12.3, backlash ≈ 2.3 Å (valve phase jitter ≈ ±3°), tooth depth 14 Å, radial
overlap 8 Å. Gear 1 = flywheel with the crank pin at r 15 and two lightening
windows on the crank side; gear 2 carries the eccentric pin at r 22. Gear 2
counter-rotates, so the eccentric is set 63° clockwise from vertical at
crank TDC and moves towards vertical (u = 22·cos(φ − 63°)).

Layers: A — housing, piston, valve, both gears; B — conrod (x −23…23) and
valve rod (x 48…115), no crossing. Four twin pins (crank, piston,
eccentric, valve), two X|Y axes (Pin1 in Bearing6, payload in A only),
PinSpline23 nails for the housing. Why a second gear at all: two rods from
pins on one disc cross in B (rule 3); an eccentric disc in B on the crank
axis collides with the conrod's big end (keep-out r 23); a spline shaft
would need a spline pocket in a Piston23 lattice, which we do not have.

Checks to script before any build: tooth sweep over a full turn (min
S23–S23 ≥ 4.6, contact kept), gear tips vs cylinder bottom and valve-channel
bottom (≥ 4.2 + 4), piston/valve vs housing at the extremes, conrod vs valve
rod over a turn, every passage ≥ 10 Å free.

## 6. Gear parts on Piston23 (owner's pick 2026-11-07: the mono-24T and the square wheel with the v3 crown)

`SimTests.exe gears export23 [dir]`: both wheels are single-substance (W,
σ 4.48), so every node is re-typed to Piston23 (S23, σ 4.48122) and the
geometry scaled by 1.000272 about the wheel centre — the designed bond graph
is kept (mono-24T 294 nodes / 696 bonds incl. its +3 % ring stretch, square
wheel with the v3 crown 93 / 189) and survives 200 updates intact.
Correction (same day): my first export carried the v1 crown (12 single teeth,
69 / 141) and my picture captions were wrong — the dyno snapshots p1/p2 of
2026-08-08 12:55 both show the SQUARE wheel (p1 with crown v1, p2 with crown
v3, classic 3-molecule teeth), not hex7-B; the owner picked p2. Crown v3 had
been removed in Р5 (owner ruling, 2026-08-08) and is restored from git
history as `build_square_wheel(..., crown_v3)` for the export only; the
stand's square/sqpair/dyno sections stay on v1 (bit-identical). Dyno catalog
(2026-08-08): square-v3 holds 0.078 eps_B at the hub, square-v1 0.003 — the
v3 pick is the stronger of the two by 26x, though both were dropped from the
strength catalog (mono24 >= 0.651, classic >= 0.326). Seat D = 74.801
(24T tip + in-row tip radius), the square's phase centres its wide notch on
the partner, the trefoil aligned with its pocket. Hubs: two new S23-site mech
molecules in Sim/substances.json — `Rotor13_23` (13 sites, the 24T spline
pocket, c 100) and `Rotor3_23` (trefoil, the square's free-fit pocket, c 40);
catalog validated. The trefoil is exported ALIGNED with its pocket (theta0 =
the wheel's phase π/12): the stand seats it 15° off and lets intro-lambda turn
it, the editor's gate reads the 3.85 Å petal–filler distance as a collision.
`bp_export::molecule_names` now tolerates the pretty-printed catalog.
Shipped to ParticleCraft: parts/gears/mono24_23.json, square12_23.json,
blueprints/gear_pair23.json, catalog copied; Unity-free
tests GearParts23 3/3, ShippedAssets 7/7 (type count +2), SteamEngine 3/3.
Not tried in Unity by me.

### The classic 12T joins export23 (owner 2026-11-07, from snapshot pair5)
The classic wheel is three substances: rim + teeth W (-> Piston23), the m=3
hex core A (sigma solved 4.3947 for the 24-ring) and six crescent supports C
(sigma 2.705). New catalog entries, all scaled by the same 1.000272: atoms
H23 (sigma 4.3959, mass 12, bond like S23) and F23 (sigma 2.7057; mass 48,
eps_B 100k, alpha 1 — the stand's support numbers: with mass 12 the P23 x F23
pair broke the validator's stiffness budget 0.0409 > 0.04); molecules
GearHex23, GearFill23 and the hub Rotor13H_23 (13 H23 sites on the H23 pitch
4.9342). `build_classic_gear` split off `assemble_gear` (stand output
unchanged). Part: classic12_23.json — 60 Piston23 + 24 GearHex23 + 6
GearFill23, 168 bonds, hub mask X|Y. The export now writes a ROW of three
(classic — mono24 — square v3, seats from the dyno: Dc = 75.122, D = 74.801)
into gear_pair23.json; the whole row had to move left (24T at x 78): at x 167
the square wheel reached into the zone-4 frozen skin (usable x -37.5..187.5)
and its 189 bonds were silently not born — the live-vs-designed graph check
caught it. Tests: GearParts23 4/4, ShippedAssets 7/7 (+3 types, +2 atoms),
SteamEngine 3/3. Snapshot docs/sketches/gears/row23_*.svg (bonds only — the
stand's SVG colours know only its own types).

## 7. Belt drive experiment (owner 2026-11-07): `gears belt`

Question: can a belt/chain transmit torque here? Stand: two mono-24T wheels
with every tooth removed (`strip_teeth`: 222 nodes / 552 bonds each, rim of
48 W at R 39.6, hub GearRotorW anchored X|Y, theta free), a closed single
chain of N molecules bonded neighbour-to-neighbour laid on the path two arcs
+ two straight runs at the belt radius Rb = hollow nest + 0.3 (W belt: 44.1;
the belt is NOT bonded to the rims), the left hub driven by the dyno ramp
(omega* 0 -> 0.15 in 10 x 300 updates, gain 4e6), the right hub free.
`gears belt [omega] [steps] [hold] [gain] [N] [stretch] [brake] [thin]`;
`stretch` = birth link / r_e (pretension), `thin` = belt of the sigma-2.556
atom, `brake` > 0 = the dyno's doubling viscous brake on the driven hub
after the ramp (not used yet). Zone 4; the drive must fit x -37.5..187.5.
Hollow pitch on the belt radius 5.77 vs W link 5.03 (ratio 1.148) — no
sprocket registration; grip = LJ adhesion + scallops + tension only.

| run | belt | pretension | right/left over the ramp | belt v / rim v at 0.15 | path dev. max | bonds |
|---|---|---|---|---|---|---|
| R1 | W x100 | 0 | 0.070 (7.5 deg vs 107.5) | 2.5 / 5.8 | 2.9 A | intact |
| R2 | W x100 | 2 % | 0.005 | 2.4 / 5.4 | 3.1 A | intact |
| R3 | W x100 | 5 % | 0.25 (26.7 vs 105.7); per step 0.2-0.33 | 3.0 / 5.6 | 4.0 A | intact |
| R5 | S x176 (thin) | 0 | 0.008 — the rim turns under a standing belt | 0.66 / 5.7 | 2.0 A | intact |
| R4 | W x92 | 10 % | 0.79 (76.0 vs 96.2); per step 0.63-1.05 | 4.5 / 5.3 | 4.3 A | intact |

Reading: a smooth rim + a bonded chain do NOT transmit without pretension
(R1 snapshot: the runs sag, the chain has gone slack on the rims and the
driver slides under it); the belt itself never tears and never leaves the
path (max 4.3 A off, i.e. it straightens its runs and shifts on the arcs).
Adhesion friction is nil (R5: a deep-nesting thin belt stands still). With
10 % pretension (bond born at 1.10 r_e, tension ~ k*0.5 A ~ 25 000 per link
at k = 2*eps_B*(alpha/sigma)^2) the drive follows at ~0.8 with 20 % slip and
moments of 1:1 — a belt drive works in this world only as a HIGH-tension
belt, and the slip will grow with load. For a slip-free drive the rim must
register the chain: a sprocket (link pitch = hollow pitch, e.g. 5.77 A needs
a belt atom sigma ~5.0 — above the validator's 4.4888 — or a rim of fewer,
larger hollows) or a toothed belt. Snapshots: docs/sketches/gears/belt_r1_*
(slack), belt_r4_stretch110_ramp (taut, following). Not loaded (brake
ladder) yet.

## 8. Toothed chain (owner's idea 2026-11-09): `gears chain` — IT WORKS

Two mono-24T sprockets (teeth kept, wheel rotated 7.5 deg so a hollow sits at
90 deg; hubs GearRotorW at pi/48 + pi/24) and a closed chain of a new stand
atom K whose sigma is SOLVED for the 15-deg pitch. Chain tooth = a rigid
triangular-lattice cell under three backbone molecules (b-, b0, b+ one link
apart): two necks under the base gaps, the tip under the necks — every
molecule on >= 2 bonds; the tip seats between the two V molecules flanking a
sprocket hollow (r 47.80, level with the sprocket tips, 1.2 A play), one FREE
link between consecutive cells (its ends are the hinges). Three links per
tooth; sigma 4.3927 closes the free link exactly on the sprocket (free link
3.7 A clear of the tip under it, necks 1.0 A clear of the neighbouring tips).
40 teeth (13 per sprocket incl. the tangent ones + 7 per run), 240 molecules,
400 bonds, every bond and every span born at rest; centre distance 8 x 14.79.
Zone 5. `gears chain [omega] [steps] [hold] [gain] [n_run] [brake]`.

R1 (single-bond tip, sigma 4.4422, 3 links = base + 2 free): the tip is a
pendulum on its neck — it swings, the chain climbs out of the hollows at
omega 0.03 already, right/left 0.2 (snapshots chain_r1_*). Lesson: every
chain molecule needs two bonds; hence the rigid cell.
R2 (rigid cell): ramp 0 -> 0.15 in 10 x 300: from step 6 on ratio 1.07 /
1.13 / 0.88 / 1.00 / 1.03, total right-left drift -6.7 deg over the ramp
(under half a tooth), bonds 1792/1792. The driver itself only reaches 0.072
at gain 4e6 (it now carries the chain + the second wheel). Snapshots
chain_r2_birth / step2 / step6 / step10: the tight run straight, the slack
run rippling — a chain, textbook.
R3 (same + the dyno brake ladder on the driven hub): c 25k -> 6.4M, every
step "ok" — ratio 1.00 / 0.99 / 1.06 / 1.09 / 1.00 / 0.98 / 0.94 / 0.90 /
0.86, no skip, no rupture; tau = c|omega_right| reaches 596 717 = 1.19 eps_B
at the ladder's end (the whole dyno catalog's best, mono24, stopped at
>= 0.65 by the brake ceiling). Under load the teeth seat DEEPER (seated
count 10 -> 23). Snapshot chain_r3_brake_end. So: a toothed chain of a
sigma-matched atom transmits more than any gear pair in the catalog, with a
few percent of slip growing with load; what limits it next is the hub gain
ceiling, not the chain.

### R4 / R5 (owner 2026-11-09): one molecule less per chain tooth
`gears chain … [variant]`: 0 = R2 rigid cell, 1 = R1 pendulum, 2 = R4, 3 = R5.
R4 = R1 minus the tip: the triangle apex itself seats in the hollow (depth
h = 4.3 A instead of L + h); R1's sigma 4.4422 kept, so the two free links no
longer close across the 15-deg pitch — the free joint is born at rest on the
outward bisector with a 2.46 A kink (3 links per tooth = 14.96 A straight vs
13.6 A of backbone per tooth on the arc). 160 molecules / 200 bonds. Result:
the chain leaves the hollows during the ramp (seated 20 -> 1..7), right/left
0.3-0.43 at speed, total drift -56.8 deg = almost 4 teeth skipped; bonds
intact. Snapshots chain_r4_*.
R5 = R2 minus the tip: the two necks rest on the two sprocket tips flanking
the hollow (the pair straddles the tip gap; lock depth only ~2.1 A vs 4.3 for
a seated tip). R2's sigma 4.3927 cannot be born at rest here (the free link
would be 7 % compressed), so sigma is re-solved for span = L: 4.2586 (link
4.78, necks at r 50.48, backbone 54.62, pitch 14.34). 200 molecules / 320
bonds. Result: engages better than R4 — ratio 0.66 / 0.86 / 0.86 at 0.075-
0.105, then 0.53 / 0.46 / 0.88 — total drift -23.5 deg = 1.5 teeth skipped;
bonds intact. Snapshots chain_r5_*.
Reading: the depth of the seated TIP is what makes R2 positive (4.3 A of
lock, one molecule that cannot pass a sprocket tip without lifting the whole
cell); a pendulum apex (R4) swings and climbs, a neck pair on the tips (R5)
has half the lock depth and hops under acceleration. Ranking so far:
R2 (1:1, 1.19 eps_B under brake) >> R5 (0.5-0.9, skips) > R4 (0.3-0.4) > R1
(0.2, tip pendulum).

## 9. Chain, ready for the editor (owner 2026-11-09: "make it easy when chains are needed")
`build_chain_r2(G, type, XL, XR, CY, n_holl, n_run)` is the production copy of the
R2 loop (two equal sprockets, horizontal axis, every link at rest, reports
worst_bond / worst_span); `gears exportchain [dir] [n_run]` builds the mono-24T
pair on Piston23 + the chain on the new shipped atom K23 / molecule Chain23
(sigma 4.3939 = 4.3927 x 1.000272, mass 12, bond as S23), scales the whole scene
about the origin by r_e(S23)/r_e(W), spawns it against the shipped catalog (graph
exact, 200 updates intact) and writes blueprints/chain_drive23.json (828
molecules, 1792 bonds, two Rotor13_23 hubs) + parts/gears/chain24x24_23.json
(240 / 400, no mech). Shipped to ParticleCraft with tests (chain part loads,
drive passes the launch gate; catalog +1 type +1 atom). Recipe, formulas,
limits and open items: docs/chain_drive_passport.md.

## 10. Sketch 21 — feeding the ICE cylinder (owner 2026-11-09)
Given: a 30-sigma (77 A) hole in the right cylinder wall under the owner's shutter;
needed: density before it. Effusion budget: cylinder 1380 A^2 fills with tau =
pi V/(v W) = 2.8 tau through 77 A (83 % of the receiver density inside the 5-tau
window; 29 % through a 15 A port), so the pump's job is the receiver density
(2..3 n0; ceiling 0.14/A^2) during the other half of the cycle. Rule: a pump's
SUCTION must not be a port (same effusion) — the mouth is the whole chamber
width into the tank, closed by a flap or by the lobe itself; delivery into the
receiver is displacement through a narrow passage. Under-piston (crankcase)
pumping rejected by the owner: the transfer passage across the cylinder is huge
in the micro-world. Drawn (docs/sketches/sketch21_pump_variants.*): A — piston
pump (17x8 piston in a 26-column bore, stroke 40, 2900 A^2 = 2.1 cylinders per
cycle) on a second shaft driven 1:1 by the R2 chain from a 24T crank sprocket,
suction through a 57 A mouth with a flap (Piston23 bar 2 cols x 56 A on Pin1;
dP*L ~ 3400 vs mass 264 -> 1 A in ~30 updates), receiver 4300 A^2; B — Roots
blower (two 2-lobe rotors r 40 in A, ~900 A^2 per pocket, 3600 A^2/rev, timing
by classic 12T gears in B on A+B hubs, intermediate A+B shaft off the chain, two
idlers in B). Gear pump rejected (a tooth hollow holds one gas molecule).
Recommendation: A first.

## 11. Sketch 22 — the owner's rotary sector valve, continuous rotation (2026-11-09)
Owner's idea: a sector of a disc on an axis at the cylinder inlet. Read as a
rotary disc valve (two-stroke style). Pluses in our world: rotation instead of
sliding; exact circular rim (ring molecules) against a lattice pocket seals
along the whole arc (gap 5..6.5 A, gas needs >= 7); no friction, so pressure
pressing the sector into the seat costs nothing. Drawn: disc r 75, solid
sector 195 deg, ring rim + Piston23 body + Rotor13 spline hub; port in the
HEAD over the full bore (46 A) through a 2-row septum (dead volume 322 A^2 =
23 %, CR ~5.3) — a 30-sigma side port above the TDC piston would cost 3527 A^2
(2.6 swept volumes, CR ~1.3) and cannot be piston-covered (77 > 40). The pocket
around the disc (8100 A^2) is the receiver; the pump feeds it from the right.
Timing at 1:1: port 35 deg wide as seen from the axis -> fully closed 160,
fully open 130, 35 each for opening/closing; opening lead 10 deg before TDC;
the window shifts by turning the disc on its hub. Drive: chain (A) to a drive
shaft whose hub carries a 24T sprocket in A and a classic 24T in B, then
24T-12T-24T-12T-24T in B to the disc hub (seats 75.1 A) = 1:1; a 12T on the
drive shaft gives 1:2 for a four-stroke; for editor trials a velocity drive on
the disc hub is enough. Load ~4500 on the sector face, ~1.7e5 torque at the
hub. To check when built: disc sweep in the pocket over a turn, closed-port
leak (gas count over 500 updates), hub torque. docs/sketches/sketch22_*.
