# Feed and Sink Zones — plan

*Status: IMPLEMENTED 2026-11-09 (owner approved the Tail placement, Q1). Brief:
`docs/feed_sink_zones_task.md`. **Read §0 first** — it lists what was built
differently from the text below and what is NOT verified. §1–§6 are the plan
as approved, kept for the reasoning.*

## 0. As built — deviations and open ends

**Deviations from the approved plan** (each one flagged, none silent):

1. **Births are born MATURE — no intro-λ** (plan §3.2 / §3.5 and the brief
   said "fade in"). Measured on the stand (leg B, sticky ε = 40 gas configured
   at KE 72): **292** per molecule with the ramp, **68** without. While a
   newborn is a λ-ghost its neighbours drift INTO it and sit on the repulsive
   wall once λ completes — the ramp is the heater, not the shield. The
   clearance rule already leaves nothing to soften (the bonded-batch
   precedent: "born mature, forces are zero at r_e"). Consequences: a newborn
   is an exchange / spark partner at once; adding a feed zone does NOT latch
   `lambda_state::ramp_possible`.
2. **The sink decides in the Tail, not in the hook** (plan §3.3 proposed a
   sibling of `remove_rects_kernel` in the trailing-prep hook). `zones.sink`
   (Zs) marks victims in the Tail — where the bond catalog is slot-consistent
   for every resident, the tunnel-T1 precedent — into a per-layer removal
   list; the trailing-prep hook consumes it with the EXISTING generic
   `mech::ApplyRemovalsLaunch`. No new hook kernel; the "arrivals' catalog at
   hook time" question of §3.3 no longer exists. A molecule that drifted out
   of its domain is skipped (the T2 `is_outside` rule) and caught by the next
   evaluation. List capacity 8192 per layer per update, overflow =
   `SINK_REMOVAL_CAP`.
3. **Kernels take a flat per-layer POD** (`ZonesLayerInput`), not
   `ZonesTickInput`: indexing its per-layer pointer arrays by a runtime layer
   put an 80-byte stack frame into every thread. Now 0 / 0 (40 registers).
4. **One entry struct** `ZoneEntry {moleculeTypeId, density}` for both kinds
   (the brief's `FeedZoneEntry` / `SinkZoneEntry` were layout-identical), and
   one extra export `SimAPI_GetZoneEntries` — the `.sdef` codegen has no
   arrays, so per-entry telemetry cannot ride `ZoneInfo`.
5. **`zones.json` exists only in saves** — no cache copy on every mutation
   (the registry is written from memory at the save barrier; an empty registry
   removes a stale file).
6. **Telemetry mirror**: both queries publish a COMPLETED statistics copy
   first, so a client that drains the device after an update reads that
   update's exact totals (the stand's integer ledger relies on it).

**Owner questions answered by "go ahead" and taken as implementer's choice:**
Q2 — the sink floor is statistical (hash thinning, ±√excess; stand: 169 → 76
at floor 72, 71 after 21 evaluations); Q3 — 64 candidates per zone per
evaluation, no default period (the caller names it).

**Findings for the owner:**

- **Throughput law.** For a directed stream the strict kinematic bracket is
  `n·v·h ≤ R ≤ 2·n·v·h` (a uniformly fed strip is denser at its exit). The
  brief's `n·v·h` is the LOWER bound. Measured: strip (3 wide) **1.52**, deep
  zone (30 wide) **1.33** × n·v·h.
- **Lesson 2.3 is NOT reproduced as stated.** A deep zone feeding a FREE
  stream is not "visibly less" than a strip (1.33 vs 1.52): momentum is
  conserved in the stream. The prototype's degradation needs a dense resident
  cloud / back-pressure, which the stand does not build. The API comment
  states the lesson as the brief has it; treat it as unverified by the stand.

- **The acceptance scene burns stationarily, but NOT at the brief's rate.**
  `demo furnace updates=16000 jet=3.5 ea=45 mind=3.4 ncoal=45 noxy=28`, the
  same binary, three runs (reactions per 1000 updates / exhaust KE in the
  steady part):

  | Run | Reactions / 1000 | KE of exhaust |
  |---|---|---|
  | host prototype (`engine=0`) — the brief's reference | 100–150 | 1100–1700, still rising |
  | engine zones, births with intro-λ (experiment, reverted) | 100–115 | 650–840 |
  | **engine zones as built (mature births)** | **33–45** | **140–170, steady** |

  The reference figure (~130) belongs to a furnace heated by its own births:
  one burn releases ΔE = 100, yet the prototype's exhaust carries KE ~1500.
  Switching the engine births back to intro-λ reproduces that regime, so the
  cause is the λ-ghost effect of deviation 1, not the zones. As built the
  flame is stationary (coal ~125, oxygen ~450–500, exhaust ~240, born ≈
  burned + removed) and colder — hence fewer collisions above Ea = 45. To get
  the old rate honestly the scene needs a lower Ea or a hotter feed
  (`thermalSpeed` / `bufferTemperature`), not hot births. **Owner's call.**

**Not done / not verified:**

- `zones` is NOT in `SMOKE_SET` (a candidate — the owner's call).
- No compute-sanitizer run over the zone kernels; no Nsight timing (no timing
  claim is made anywhere).
- Unity client bindings (out of scope by the brief); the new
  `ZoneStructures.sdef` IS copied to ParticleCraft by the post-build step.
- Multi-layer coverage of the acceptance scene; gravity scenes.

Stand: `SimTests.exe zones` (legs A–M). Acceptance: `SimTests.exe demo furnace`
(default `engine=1`).

---

Guiding criterion (owner): minimally invasive, keep the engine's logic. So the
plan adds ONE Tail record, ONE trailing-prep hook leg, one controller and one
kernel directory — and edits no existing kernel.

---

## 1. Facts the design stands on (read 2026-11-09)

| Fact | Where | Consequence |
|---|---|---|
| The content spawn path is HOST-driven: host validation, host frozen-skin reject, CPU ordinals, a synchronous H2D upload per batch | `domains/content/domain_content_editor.cu:46-357` | Device-side counting/admission cannot feed it without a readback every evaluation |
| Rect removals are pending rects consumed by prep #1, which ALSO runs on a paused refresh; no species / bonded filter; 16 rects per update | `content_removals.h`, `remove_rects_operation.cuh:43-45`, `world_simulation_manager.cu:237-289` | A sink riding this channel would act in pause unless the drive gates it, and needs a new filter anyway |
| The Tail already hosts device births and same-update removals: tunnel T2 appends a molecule at `molecules_count` (serial, capacity → loud code), T3 removals are consumed by the SAME update's trailing prep hook; reaction products are stamped in E2′ | `mech/tunnel_commit_operation.cuh`, `world_simulation_manager.cu:662-699`, `collisions/collision_tail_execute.cuh` | The exact precedent for a device feed/sink: birth in the Tail, removal in the trailing hook |
| The Tail and TrailingSettle exist only in `RING_FINISH`; `RING_VIEW` has no Tail | `world_simulation_manager.cu:951-998` | A Tail record cannot run in pause — structural, not by discipline |
| Hot births are legal when the liq anchor is computed at the deposit: `liq := liq_from_e(liq_bounds, e)` | `collision_tail_execute.cuh:88-116`, `bond_liq_anchor.cuh` | `bufferTemperature` works in bond worlds through the same primitive; the spawn kernel's `birth_e = 0` stays untouched |
| Activity gates are a by-value POD recomputed by the drive at event points; countdowns burn in `update()` after `finish_update` | `update_activity.h`, `simulation_controller.cu:102-212` | Zone gates = two more fields; the period clock ticks next to `bond_zones_on_update` |
| Commands with a synchronous result go through the inbox with a `std::promise<int>` | `command_inbox.h` (`MechCommand`, `BondZoneCommand`) | Add returns the real id / 0 after owner-side validation |

## 2. The one deviation from the brief (needs the owner's ruling — Q1)

The brief (§3 "Where it runs") puts the evaluation BETWEEN updates, births
through the content spawn path, removals through the pending-rect channel.
The same paragraph also demands device-side counting and admission. These two
do not meet: the spawn path needs host-known positions and ordinals.

**Proposed instead: the zones are a Tail record.**

```
Tail:  collisions.tail_executor → molecules.lambda_tick → mech.tunnel → [zones.evaluate]   (NEW, per layer)
TrailingSettle:  molecules.prep2 { hook: tunnel removals, [zones.sink] (NEW) } → …unchanged
```

- positions are final x(t); nothing else writes molecules between the Tail and
  the trailing prep;
- the trailing prep sorts the newborns in, rebuilds bond addressing, and the
  world the update leaves behind (save / paging / dump) is canonical;
- pause runs nothing by construction; no zones ⇒ gates false ⇒ zero launches;
- the content editor, the spawn kernel and the pending-rect channel are not
  touched at all.

Alternative B (the brief's letter): a census kernel + D2H readback each
evaluation, host generates candidates, `spawn_molecules` + pending rects. Costs:
a sync readback per evaluation (or one-evaluation-stale counts), clearance
cannot be checked on the host without reading molecules back (lesson 2.1 is the
whole point), the sink needs a drive-side pause gate and a filtered rect
channel. I consider B strictly worse; it is listed for the ruling only.

## 3. Design

### 3.1 Data

`Sim/physics/zones/zones_state.h` (host+device PODs):

- `ZoneGpu` — kind (feed/sink), enabled, period, phase, local-agnostic world
  rect (double4), velocity (vx, vy), thermal speed, buffer temperature,
  `active_area` (host-computed, §3.4), entry count, `ZoneEntryGpu[8]`
  {type id, target/floor density, e_int quanta for births, LJ type of the
  single site}.
- `ZoneScratch` (device, per layer, zeroed per evaluation by one
  `cudaMemsetAsync`): `count[32][8]` (int), `cand_owner[32][C]`,
  `cand_blocked[32][C]` — `C = FEED_MAX_BIRTHS` candidates per zone per
  evaluation (proposed 64).
- `ZoneStats` (device, persistent): born / removed totals, last deficit per
  entry, last drop reason. Mirrored to the host by a non-blocking readback
  (the mech registry mirror pattern) for `SimAPI_GetZones`.
- `ZonesTickInput` — the stable wiring block (pointers + per-layer counts).

Limits (owner decision 7): 32 zones per layer × 8 entries.

### 3.2 Feed — two launches per layer, only on an evaluation update

Candidates are a pure function: `hash(zone uid, evaluation index, ordinal)` →
position inside the rect, species (entries cycled in proportion to their
current targets), thermal velocity (Box–Muller on hash bits) + the zone vector.
Any block can regenerate any candidate; nothing is uploaded per evaluation.

**Z1 `zones.census`** — one block per domain; prologue converts the layer's
zone rects to the domain frame and exits when none touches the domain or its
clearance margin (the `remove_rects_kernel` prologue pattern). Each thread
walks the domain's OWN molecules:

1. census: molecule inside a zone rect and of a listed species → block-local
   counter → one integer `atomicAdd` per (zone, entry) at the end;
2. clearance: for every candidate near this domain (shared list built in the
   prologue), any site of the molecule closer than `R_EQ·σ_ij` → store
   `cand_blocked = 1` (a constant, idempotent write);
3. ownership: the block whose bounds contain a candidate writes
   `cand_owner = domain_idx + 1` unless the position is frozen skin.

Each domain tests only its own molecules against candidates — no neighbour
reads, no window structures, and a candidate astride a seam is checked by both
sides. Candidates outside the active set get no owner and are never born.

**Z2 `zones.commit`** — ONE block, zones in ascending id, candidates in
ascending ordinal (the T2 "sorted serial commit" shape): `deficit = round(
density · active_area) − count`; a candidate is born iff owned, not blocked,
its entry still has a deficit, it clears every candidate already admitted in
this evaluation (same-zone and cross-zone), and the owner domain has room
(`molecules_count < MOLECULES_LIMIT`, else `FEED_DROP_CAPACITY`). The birth
stamp mirrors the spawn kernel column by column (position, velocity,
orientation 0, type, tracked 0, intro-λ, zero accelerations) plus `e_int`
from the buffer temperature with the computed liq anchor and a birth tag in
bond worlds (`spawn_birth_tag` formula). The block is the only writer of the
receiving pools at that point. Leftover deficit goes to `ZoneStats` — jamming
(lesson 2.2) is visible in telemetry.

Determinism: integer atomics for counts, constant flag writes, serial canonical
commit; no float atomics, no arrival-order compaction.

### 3.3 Sink — one launch in the trailing-prep hook

`zones.sink` is a sibling of `remove_rects_kernel` (same hook slot, same
`leave_flags` + `publish_obituaries` channel), with the filters added: species
list (or "everything"), never frozen skin, never tracked, never bonded
(`bond::molecule_is_bonded`), skip already-leaving. Removed totals → `ZoneStats`.

Floor > 0: Z1 counts the sink's species too; the sink removes each eligible
molecule iff `hash(position bits, zone uid, evaluation) < p`, `p = excess /
count`. Canonical and local, but the floor holds statistically (≈ ±√excess),
not exactly — **Q2**.

To verify first in step 3: that the bond catalog is slot-consistent for
molecules that ARRIVED through the trailing transfer at hook time. If not, the
bonded test moves into Z1 (the T1 precedent) with a per-domain removal list.

### 3.4 Host side

- `orchestration/controllers/zones_controller.{h,cu}` — a new small controller
  (not a growth of ToolsController: different lifetime, persistence, telemetry).
  Per-layer zone vector, device entry array re-uploaded ONLY at events (add /
  retune / enable / remove / active-set rebuild / load). `active_area` = rect ∩
  active domains minus frozen-skin strips, recomputed at the same events.
- Clock: one update counter advanced in `update()` after `finish_update`
  (paused refreshes burn nothing); a zone is due when
  `(counter − phase) % period == 0`. The counter is passed to the kernels by
  value, so there is no per-update upload. `UpdateActivity` gains
  `zones_feed[2]`, `zones_sink[2]` (enabled ∧ due ∧ covers an active domain).
- Add-time validation (owner decision 1): Σ target densities of the zone plus
  every overlapping feed zone of the layer against the per-domain molecule
  limit and the per-window LJ-site limit per area; loud reject. The reject
  matrix of the brief as written, plus: feed types must be single-site;
  `bufferTemperature ≠ 0` needs `energy.enabled`.
- Adding a feed zone latches `lambda_state::ramp_possible` (births use intro-λ).
- Persistence: `zones_persistence.{h,cpp}` → `zones.json` schema 1 (rects,
  kinds, entries, enabled, uid allocator, the clock, totals — totals read back
  synchronously at save, a cold path). Saved mid-run ⇒ bit-exact continuation.
- API: the brief's seven calls, two Add calls over one registry; `.sdef`
  structs `FeedZoneEntry`, `SinkZoneEntry`, `ZoneInfo` (⇒ one full Rebuild).
  The throughput law (lesson 2.3) goes into the `SimAPI_AddFeedZone` comment.

### 3.5 Accepted, documented

- Energy: births and removals are not booked (owner decision 4).
- A newborn is ballistic until the next update's prep gives it sites (as every
  Tail birth), shielded by intro-λ and the clearance rule.
- A molecule that drifted out of its domain during the loop is counted by its
  world position (correct) and is skipped by the sink only if the transfer
  already marked it leaving.

## 4. Touch list

New: `physics/zones/{zones_state.h, zones_census_operation.cuh,
zones_commit_operation.cuh, zones_sink_operation.cuh}`,
`orchestration/controllers/{zones_controller.h,.cu, zones_persistence.h,.cpp}`,
`SharedDefs` zone structs, `core/configs/zones_config.h`,
`SimTests/scenarios/zones_test.cu`.

Edited (additive only): `world_simulation_manager.{h,cu}` (one Tail record +
gate, one hook leg, wiring pointer), `update_activity.h` (4 bools),
`simulation_controller.cu` (activity + clock tick + readback),
`command_inbox.h` / `main_controller.cu` (a `ZoneCommand`), `sim_api.{h,cpp}`,
`Sim.{h,cu}`, save/load call sites next to `mech.json`, gpu-log codes
(`FEED_DROP_CAPACITY`), `Sim.vcxproj` + `.filters`, `SimTests/main.cpp`.

Not touched: the content editor, spawn / remove kernels, every physics kernel,
`RING_VIEW`, the workspaces (no layout change beyond the `.sdef` structs).

## 5. Steps (each ends on a green gate)

1. Registry + API + rejects + persistence skeleton; zones inert. Gate: reject
   matrix, dormancy (zero launches, goldens / determinism bit-identical).
2. Sink, floor 0. Gate: sink filter, bonded body survives, skin, bond world
   without zombie half-records, pause invariance.
3. Census + sink floor.
4. Feed Z1/Z2. Gate: fill without birth heating (ε = 40 species), mixture
   1:1 and 1:3, velocity, capacity overflow, layer leg.
5. Persistence complete + determinism ×2 + save/load mid-run.
6. Stand completed (throughput strip vs deep, steady flow), `zones` proposed
   for `SMOKE_SET`; full smoke.
7. `demo furnace` switched to engine zones (acceptance), docs + CLAUDE.md.

Kernel checks per house rules: shared-memory sizes, spills / stack frames
explained before any timing; ncu only if a timing claim is made.

## 6. Questions to the owner

- **Q1.** Zones as a Tail record + trailing-prep hook (§2) instead of the
  brief's "between updates through the content editor" — approved?
- **Q2.** Sink floor > 0 by hash thinning (statistical floor, ±√excess) — fine,
  or must the floor be exact (costs a global selection pass)?
- **Q3.** `FEED_MAX_BIRTHS` = 64 per zone per evaluation and default
  `period` — any preference, or implementer's choice?
