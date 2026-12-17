# Mech v2 — a generalized model of mechanical bodies (concept)

Status: CONCEPT, agreed with the owner (session 2026-07-27).
Implementation plan: `docs/mech_v2_plan.md` (same session; Q&A closed).
Supersedes the species model "tunnel/axis/pin" from docs/mech_objects_task.md
ENTIRELY: bodies are generalized (§3), the tunnel became an APERTURE of a body (§7) — there is no separate
tunnel class any more.

---

## 1. Motivation and requirements

The goal of the stage is a working ICE (docs memory project-ice-engine-design), the next
iteration is vehicles with an ICE. The owner's requirements for mech:

1. **Convenience of assembling an ICE** — not just "possible", but without extra actions.
2. **Relevance on the vehicle iteration** — design right away so as
   not to rework for cars.

The finding that launched the revision: in the original scotch-yoke sketch the crank is an "axis", and
an axis by the v1 concept is a pair of twins in an identical pose. So the crank
ring physically exists in the piston's layer too, exactly around the
twin pin — **the piston plate physically cannot reach the pin**.
A hidden defect of the sketch; it is cured only if "in how many layers a body lives" is an
independent knob, not an axiom.

## 2. The contract (one sentence)

> **Mech is what potentials fundamentally cannot do: gluing molecules
> across layers, gluing to the world (anchors) and transferring matter between layers
> (aperture).**

The boundary with bonds: bonds glue matter *within* a layer by a potential (elastic,
breakable, emergent); mech glues *across* layers and *to the world* by a constraint
(rigid, administrative). The niches do not intersect, neither system duplicates
the other. A rigid coupling of a pin with a part within a layer stays with bonds
("a pin can be WELDED into a crank", bond_links_design §4d) — kinematic joints
between bodies are NOT introduced in mech.

## 3. The body model

```
mech-body = anchor mask {X, Y, THETA}              (pinning of DOFs to a world point)
          × payload-per-layer (type | empty)       (the pose is shared)
          × [drive: a regulator on ONE free DOF]   (runtime property, §6)
          × [aperture ⌀d]                          (matter transfer, §7)
```

All the discussed objects are points of this space, none has its own
machinery:

| Object | Mask | Payloads | Drive | Aperture |
|---|---|---|---|---|
| Axis (v1) | {X,Y} | {A: T, B: T} | — | — |
| Pin (v1) | ∅ | {A: T, B: T} | — | — |
| ICE crank | {X,Y} | {A: T, B: —} | — | — |
| Jig (full anchor of the housing) | {X,Y,Θ} | single | — | — |
| Rail (piston guide) | {X,Θ} or {Y,Θ} | single | — | — |
| Inter-layer gearbox | {X,Y} | {A: gear R1, B: gear R2} | — | — |
| Motor / brake / dynamometer | {X,Y} | any | Θ: c·(ω*−ω) | — |
| Linear actuator (pusher) | {X,Θ} | any | Y: c·(v*−v) | — |
| Static tunnel (v1 tunnel) | {X,Y,Θ} | NONE (zero payloads) | — | ⌀d |
| Mobile portal | to taste | ≥1 ("magic molecule") | — | ⌀d |

Key identities, confirmed by the owner:
- **Axis = a fixed pin** (the difference is only the anchor mask).
- **A static tunnel = an anchored aperture without matter** (a degenerate
  case; today's AddTunnel is sugar).
- A pin **already** transmits rotation between layers (the angular DOF is coupled, a shared
  ω); for a part to transmit torque to a pin in a layer, a contact profile is needed
  (a non-round section / a key / teeth).
- The "washboard" (the discreteness of sites on a surface) from an enemy of sliding
  becomes the working principle of gear trains; the converse corollary: for
  bearings the sites are laid densely (smoothness), for gears — sparsely and convex.

## 4. The Σ convention: "two glued-together molecules"

The owner's decision: mech stops consisting of "potentials represented in
both layers" (v1: a body of mass m, seen twice) and becomes a **sum of
glued-together molecules**: the mass/inertia of a body = Σ over non-empty payloads.

The dynamics of a composite body (a weighted recombination in the gap of the narrow iteration):

```
a* = (m_A·a_A + m_B·a_B) / (m_A + m_B)
α* = (I_A·α_A + I_B·α_B) / (I_A + I_B)
```

Consequences:
- **Fixes the bookkeeping**: the energy meter counts ½m·v² in each layer; with the
  Σ convention what is measured = the truth (KE of the body = ½(m_A+m_B)v*², the per-layer
  counters add up exactly to this). The v1 convention overstated the body's kinetics
  twofold relative to the conceptual model — the twins were an accounting anomaly.
- **Changes the response of existing same-type bodies by ×½** (for equal types the formula
  gives (a_f+a_b)/2 versus today's a_f+a_b). Accepted; feel tests are
  still ahead anyway.
- **An empty payload = zero mass** — a one-layer body degenerates into ordinary
  dynamics with no special case.
- **D2 note**: today's AccelExchange is a pure integer addition
  of accumulators (exact). The weighted form loses this purity on different-type bodies;
  for same-type ones the exact "sum with a shift" path remains. Determinism
  does not suffer (one thread per body, one computation, a write to all payloads);
  rewrite the kernel's constitution comment honestly.
- **CONTRACT OF THE STATE OF FREE DOFs (learned on ICE Э4.3, 2026-07-30)**:
  "bit-identical by construction" holds exactly as long as NOBODY
  except the integrator writes the velocity/position of the twins — the Σ mix equalizes
  only the acceleration accumulators, the state of a free DOF is verified and
  repaired by nobody (for an anchored DOF the drift is masked by the re-pin). Any per-layer
  writer of velocities (exchange, thermostat, event kicks) must be excluded
  from the twin payloads by a filter OR be applied to both halves
  symmetrically. The offender was found and closed on 2026-07-30: the exchange's filter X1 read
  the parity bit A ("not your turn") instead of the mech flag — one twin
  got a one-sided velocity kick every update; replaced by
  `tracked_id != 0` (payloads are always buffer-inert — §8b of the energy doc,
  the behavior was changed there too).

## 5. Anchors

- The mechanism is the existing re-pin trick of the state (v=0 + the anchor position at every
  gap; the quantization decode(encode(−g)) ≠ −g buried the force compensation —
  see the header of accel_exchange_operation.cuh). For Θ — the same trick: ω=0 + the anchor
  orientation; the registry field `pose_orientation` goes from "informational" to
  authoritative.
- The constraint does no work (the point/guide does not move) — the ledger
  is clean by construction.
- **Deliberate limitation**: the mask is along the world axes. A rail at an arbitrary
  angle would need a direction vector instead of a bit mask; not in this
  iteration (an axis-aligned cylinder suffices for an ICE). A future extension is
  additive (a direction parameter), the interface is not broken.
- A full anchor {X,Y,Θ} (jig) replaces the scheme "2–3 parts on axes,
  jammed by contact": jamming by contact = elasticity + a potential
  vibration pump (the rotor-heating class), a rigid anchor closes the channel.

## 6. Drive

**Separated from creation** (the owner's decision): a drive is a mode of operation, not
an identity; a starter has the life cycle "switched on → cranked → switched off", and
recreating the body for this is absurd.

```
SimAPI_SetMechDrive(id, drive_dof, drive_target, drive_gain)   // set/replace
SimAPI_ClearMechDrive(id)                                      // remove
```

- **One drive per body** (the owner's limitation): one feedback loop,
  one wiring in the ledger. Set replaces, Clear removes.
- **A single form — a regulator on the generalized velocity**:
  `τ = c·(ω_target − ω)` for Θ, `F = c·(v_target − v)` for X/Y.
  It covers: a starter (ω*>0), a viscous brake/load (ω*=0), a dynamometer
  (the steady-state engine torque = c·ω at target=0), a linear actuator.
  A constant torque is emulated by a small c + a distant target; a separate mode
  is not needed.
- **drive_gain = c** — the stiffness of the regulator ("motor power"):
  - a small c — a weak motor, sags under load (equilibrium below the target,
    error = τ_load/c); a large c — a rigid servo drive;
  - c — the scale of the dynamometer measurement (without a known c the measurement cannot be built);
  - the stability ceiling: relaxation with time I/c ⇒ c·dt/I ≪ 1 is needed —
    a future validator on Set (the same logic as the dt budget of bond stiffness);
  - sugar for the future: specify the "settling time" t_relax, the engine computes
    c = I/t_relax itself.
- **Why not "just set the velocity"**: a rigid overwrite of ω is a teleportation of
  momentum: it fights the integrator, hits contacts infinitely hard, and is not
  routed through the ledger. A regulator with a finite c is an ordinary force in the leapfrog:
  capped by the existing limits, the work per step τ·ω·dt is a concrete number.
- **Ledger**: the drive power — through the thermostat's door
  (rescale_and_book / the flow slot, §E.5), the column w_mech in the energy meter.
- Commands travel through the inbox (FIFO) — under a fixed command schedule
  the determinism history does not change.
- OPEN (recommendation "yes", awaiting confirmation): the drive is persisted in
  mech.json — a loaded scene with a spinning motor keeps spinning.

### 6a. Spark (2026-11-06) — a second runtime property of a body

The spark plug is built on the model of the drive: `SimAPI_SetMechSpark(id, energy,
updates)` / `SimAPI_ClearMechSpark(id)`, persisted as an optional key
`"spark"` in mech.json. The body's payload = a material electrode; while the spark
is on, every update the buffer of each partner from the electrode's OWN Verlet lists
is topped up to the level `E` (`e_int = max(e_int, E)`), booked into
`w_thermostat`. The full design, decisions and gates — `docs/spark_plug_plan.md`.

## 7. Aperture (the tunnel becomes a function of the body)

The owner's decision (2026-07-27): there is no separate tunnel class any more —
the body gets an optional **aperture**: a CIRCLE of diameter d, center = the current
pose of the body. The circle is the **only shape, including static tunnels**
(the owner's decision: two shapes = two tests and two validation branches for nothing;
an elongated zone, if needed, is assembled from several circles — an intersection is
legal, the salt by min id).

Why a circle and not a rect:
- **θ-invariance**: the question "does the aperture rotate with the body" ceases to
  exist (for the rect it was a deferred extension — struck out, not
  carried over); a portal on a rotating carrier/vehicle has one semantics
  without caveats;
- the membership test `dx² + dy² ≤ r²` is simpler than the rect's and in the spirit of the project
  doctrine "all algebra on r², without sqrt";
- the host coverage does not change: the conservative footprint = the bounding box of the circle,
  the domain machinery stays rectangular; `d ≤ domain size` ⇒ the footprint
  ≤ 2×2 at any position;
- it matches the carrier frame: the opening of a ring molecule is round by construction.

The T1/T2/T3 jump pipeline (weighting p(|a|), serial commit, removal
buffers, backpressure, the draw's salt by id — an intersection is resolved by min id)
**survives as is**: only the producer of footprint records and the
rect test → r² test change.

- **A static tunnel** = a full anchor {X,Y,Θ} + an aperture + zero payloads
  (the only legal case of a body without matter). `AddTunnel` is sugar
  (by diameter) or removal, decided together with the other wrappers.
- **A mobile portal (v1)** = a body with ≥1 payload + an aperture. A refinement
  of the "molecule in the center" variant: the carrier is a **frame surrounding the opening**
  (a ring of sites, like the crank ring), the aperture is inscribed in the opening (the inner
  radius of the frame = the radius of the aperture; the engine does not check the shape — the same doctrine
  as for the axis ring). The influence of the carrier on the transition is emergent (LJ at the edge),
  zero special code.

**THE APERTURE DOCTRINE: an aperture must not cover its own fasteners** —
otherwise the portal teleports its own holders and the construction eats itself.
(This is a special case of the old property "a tunnel transfers any matter in the
zone" — static v1 tunnels were simply placed above gas; mobility makes the
property sharp: a portal carries the zone with it.) The hierarchy of guarantees:
1. **Load-bearing — the carrier frame**: the frame material = a mech payload → excluded from
   T1 by mech's OWN rule (part of the body contract); the holders are pressed to
   the frame from outside — outside the circle. Cost: a mobile portal is limited to the scale
   of a molecule (an opening ≤ ~2·RADIUS_LIMIT).
2. **Second line — the bond gate** (bond_links_design §4d, stage 0: bond-count>0
   → refusal in T1): bonded (solid) matter does not tunnel → any bonded
   fastener is safe regardless of geometry; in practice it will lift
   the size limit and close the vehicle case (a portal on a bonded chassis). BUT the
   aperture contract does NOT RELY on the bond gate (the owner's decision: a rule
   of someone else's system, accepted for ledger reasons; its evolution — the cluster
   tunnel — is beyond mech's control).
3. **Stand scenarios without holders**: a rail {X,Θ} + a linear drive
   (a scanning portal), a free body + a drive (cruising). For
   VEHICLES IT DOES NOT WORK (a car has no world anchors — the owner's
   verdict); struck out of the vehicle answer.

Other:
- **decay is inherited by the body**: the magic molecule reacted /
  got lost → the portal collapsed. Destructibility of portals by the same chemistry is
  not a side effect but a feature.
- **Integrity rules**: an aperture without payloads ⇒ a full anchor (a free
  aperture without matter has nothing to move with); `0 < d ≤ domain size`.
- **Deliberate v1 limitations** (additive extensions later): jumps do not
  push the carrier (no back-reaction — as with the v1 tunnel); a "portal between
  two carriers" is DEFERRED (the dynamic form = degeneration rules + two
  decay sources); an offset aperture (a carrier-"projector" projects the zone
  next to itself) is a SPARE variant, if the frame gate turns out to be too tight before
  bonds arrive.
- The interaction with bonds does not change (§4d; the cluster tunnel is the future).

**The determinism of the mobile aperture is the only real subtlety.**
The footprint resolve cannot be driven from the host mirror: the async readback arrives "when
it arrives", and physics that depends on whether the mirror made it in time is a race against wall
time. The split of responsibility:
- the host computes a **conservative coverage** (which domains the tunnel MAY
  touch: the stale pose + a margin for the maximum drift; velocities are capped —
  the margin is finite). The coverage gates only where to launch scans; conservativeness
  does not change the physics;
- **the exact rect test — on the device by the fresh pose of the body** from the registry (T1 reads
  it anyway). The physics depends only on the device state ⇒ determinism by
  construction.

## 8. Creation API

Creation = a pure structure (pose, mask, payloads, aperture); the drive is
separate (§6).

```
SimAPI_AddMechBody(
    cx, cy,          // installation point (anchor and/or spawn point)
    theta0,          // initial orientation — NEW (gears need the meshing phase)
    anchor_mask,     // bits X | Y | THETA
    type_front,      // type | NO_PAYLOAD
    type_back,       // type | NO_PAYLOAD
    aperture_d       // diameter of the aperture circle; 0 = no aperture
) → id
```

Validation is compositional (invariants instead of per-kind rules):
- payloads: at least one is non-empty, OR an aperture + a full anchor (§7);
- a payload on a layer ⇒ the layer exists (a two-payload body ⇒ a two-layer world;
  the global two-layer reject ceases to exist as a rule; an aperture ⇒
  a two-layer world — there is nowhere else to jump);
- aperture: 0 < d ≤ domain size;
- on Set: `drive_dof ∉ anchor_mask` (a drive on an anchored DOF — a loud reject);
- the types are valid, the point is in the active zone, the registry cap (MAX_BODIES).

Other: `RemoveMechObject` unchanged (the id space is single anyway);
the old `AddAxis`/`AddPin`/`AddTunnel` — presets of the new formula (sugar in
the Unity wrapper or removal; breaking is cheap until the Editor run has taken place).

## 9. The client/library boundary (id, snapshot, picking)

The principle: **the library is the only truth about existence and pose, in world
coordinates; the client is everything about the screen** (transform, selection, names,
UI state).

- **The id is issued by the library**, synchronously at the moment of Add (host registry,
  next_object_id); the client stores the id but does not assign it. Uniqueness,
  surviving save/load, safety of reuse — are on the library.
  Game names/labels = a client dictionary `name → id`.
- **A client list cannot be the truth**: mechs die asynchronously
  (decay, open boundary; statuses are optimistic, there are no receipts) and move
  every update. The missing API is a bulk snapshot:

  ```
  SimAPI_GetMechObjects(buffer, capacity) → count
  // {id, mask/payloads/aperture, world pose (x, y, θ), ω, state}
  ```

  It reads the host mirror (the already existing async readback once per update,
  generation-guard) — zero additional GPU traffic, staleness of 1 update.
  A refinement: pose-stamp of the free bodies into the registry once per update (the return of a piece of
  the cut-out PoseCapture in the role of telemetry, not of identity).
- **Commands — by id only; a coordinate is a gesture, not an address**: several mechs
  live at one world point (a pin inside a crank ring; payloads
  of different layers in one pose), and an object moves away between the click and the command.
  The resolution "coordinate → id" (picking: pick radius, layer, confirmation of
  ambiguity) is the client's work on the frame snapshot; "id → coordinate" is
  the library's work (the snapshot). Each side is responsible for its own direction
  of the arrow.
- **The client cache = a hint, not the truth**: a poll once per UI frame (64 records —
  pennies); an id that vanished from the snapshot = the mech died (a soft closure of the problem
  "death without notification" — reconcile by polling, without push machinery).
  After save/load the list self-restores from the library.
- Both game scenarios are closed: "a tap on the screen at a mech" (click → world → nearest
  within the radius → id → SetMechDrive/Remove) and "a list of mechs with positions"
  (the snapshot is the list).

## 10. Reconciliation with the current implementation (checked against the code 2026-07-27)

**Survives without structural edits:**
- tracked addressing of payloads (pair-id, per-layer tables, RegistryRefresh by
  epoch freshness) — an empty payload = no record on the layer; refresh must know
  the payload mask so as not to count absence as a loss;
- the EMPTY/ALIVE/DYING/DORMANT life cycle — generalized verbatim:
  "a twin is lost" → "any existing payload is lost" (the owner),
  "both beyond the border" → "all payloads" (a DORMANT zombie);
- the insertion points into ring 4A (MechRefresh in Settle, AccelExchange in Couple,
  the tunnel Tail, CollectDying) — do not move;
- **the T1/T2/T3 jump pipeline as a whole** (only the producer of footprint
  records changes, §7);
- removal buffers, drain, spawn through the content editor, inbox,
  the host mirror's generation-guard.

**Changes, locally:**
- Registry POD: `kind` → `anchor_mask`; a single `type_id` → type-per-layer (the place is
  the existing `twin[2]`); + drive and aperture fields. The tunnel registry
  (`MechTunnelHost`) is merged into bodies. mech.json — a version bump.
- The AccelExchange body: the branch `kind == AXIS` → a mask-driven constraint +
  a Σ-weighted sum + a drive term. A semantic shift: the kernel goes from an "exchange"
  to a "resolve of body dynamics" (a one-layer body has no exchange,
  but has work).
- The footprint resolve of tunnels: an event-driven host recomputation → a conservative
  coverage (host) + an exact rect test by the fresh pose (device), §7.
- The API surface and the save section (see §8, §6).

Conclusion: the generalization is a parameterization of what is already built, not a rebuild. The axis,
pin and tunnel are hardcoded points of a space that the machinery
de facto already serves.

## 11. Plan skeleton (order of packages; each leaves the tree green)

1. **Generalization of the registry and data**: anchor_mask, type-per-layer, drive and
   aperture fields; RegistryRefresh/decay by the payload mask; merging the tunnel
   registry; mech.json bump.
2. **AccelExchange → body resolve**: a mask constraint (re-pin of position and/or θ),
   a Σ-weighted sum (an exact int path for same-type bodies), an honest rewrite of the
   kernel's D2 comment.
3. **Drive**: the regulator + the ledger wiring of w_mech through the thermostat's door +
   a column in the energy meter; SetMechDrive/ClearMechDrive through the inbox;
   the c·dt/I validator.
4. **API + telemetry**: AddMechBody (+theta0, +aperture), compositional
   validation, the fate of AddAxis/AddPin/AddTunnel, GetMechObjects (bulk snapshot +
   pose-stamp of free bodies).
5. **Mobile aperture**: a circle ⌀d, conservative coverage (host, bounding
   box) + an exact r² test by the fresh pose (device); the static case through
   a full anchor.
6. **Tests**: a different-type body; a one-layer payload in a two-layer world;
   the regulator with an energy-closure gate (the precedent of the thermostat's NVT gate);
   phase θ0; generalized decay; a mobile portal (the sum is invariant, the carrier
   does not jump, collapse by decay, determinism ×2).
7. **Last — one-layer worlds** (the owner's decision: strategically
   right, not needed now): the registry is always allocated (lifting the invariant
   "preallocation only in the two-layer case"), the global reject → per-layer
   validation of payloads. (Bodies with an aperture remain two-layer by meaning.)

## 12. ICE scenario notes (consumed by mech, but they do NOT gate mech v2)

- **The crank is a one-layer body** {A: type, B: —}: it cures the defect from §1. The force
  chain: gas (B) → piston/pusher (B) → pin payload B ⇄ AccelExchange ⇄
  pin payload A → the crank recess (A) → torque on the axis. The pin must
  stay two-payload — it is the only inter-layer conductor of force.
- **Scotch yoke: a slot, not a hole.** A tight hole at the end of the pusher drags the
  piston sideways (the pin has a circular trajectory) — this is the kinematics of a
  crank–connecting-rod mechanism, requiring a connecting rod with two hinges.
  v1 variants: a slot across the stroke (or a degenerate slot = the one-sided plate
  from the sketch of 2026-07-10). The connecting-rod alternative is possible even now: the lower
  head = a pin, the upper = an emergent LJ bearing (a round head in a
  round socket of the piston), the cost — +1 part, backlash, spending of the site limit.
- **The principle for vehicles**: world anchors (axis/jig/rail) do not move
  onto a moving chassis — a relative "bearing in the chassis" is a joint
  between bodies, which will be closed by bonds + contact LJ bearings, not mech.
  The design rule: anchors only in the "stand" part of the scene (the jig holds
  the block); the engine's internals — on portable primitives (contact
  bearings, pins). Then the transition to a car = replacing the jig with a mount
  to the chassis, not a redesign.
- **The PoC ladder** (from the sketch of 2026-07-10): gas-piston → a vane on an axis →
  a flash → scotch yoke → assembly. The v2 mapping: the jig is needed at rung 1
  (the cylinder), telemetry+motor — at rung 2 (the vane = the first stand
  of the regulator, the dynamometer and the ledger flow w_mech).
- Part limits: PER_MOLECULE_LIMIT=16 sites (a lever →32 at the cost of
  TYPES_LIMIT 64→32), RADIUS_LIMIT=12.5.

## 13. Open decisions

DECIDED by the owner 2026-07-27 (the plan's Q&A):
- persistence of the drive in mech.json — YES;
- AddAxis/AddPin/AddTunnel — are REMOVED (without sugar; ParticleCraft wrappers on
  AddMechBody); mech.json v2 → v3 without migration (a loud reject);
- the w_mech flow slot in Domain = a save-version bump — agreed;
- О9 (mech is rejected on bond worlds) — beyond the scope of v2; lifting О9 =
  the NEXT package (the engine needs bond links of solids, §4d).

Deferred extensions (additive, do not break the interface):
- an offset aperture — a carrier-"projector" (a spare variant of the frame gate,
  §7);
- a portal stretched between two carriers (the "limiters on both
  sides" variant);
- a rail/drive at an arbitrary angle (a direction vector instead of a mask);
- back-reaction of jumps on the carrier.
(The "rotating aperture" is STRUCK OUT of this list, not carried over: a circle is
θ-invariant, the question is dissolved by the choice of shape, §7.)

ICE scene level (resolved on the PoC ladder):
- scotch yoke vs connecting rod for v1;
- gas exchange: an HCCI charge without scavenging (several cycles on the residual) vs ports
  in the cylinder wall right away;
- a rail for the piston vs an honest guide by the cylinder (the engine supports both).
