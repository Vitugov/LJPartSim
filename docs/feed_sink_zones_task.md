# Feed and Sink Zones — task brief (engine feature)

*Hand-off for a separate session; the owner launches it himself. Written
2026-11-10 by the session that built the host-side prototype (the `demo furnace`
and `demo boiler` scenes). Replies to the owner in Russian; code, comments and
docs in English (CLAUDE.md).*

---

## 0. What is asked

A new engine feature: **zones that create and remove matter while the
simulation runs.**

- A **feed zone** keeps a given **concentration** of one or several substances
  inside a rectangle: whenever molecules leave (or burn, or are pumped out),
  the zone gives birth to new ones.
- A **sink zone** removes matter inside a rectangle.

Owner's hard requirements (2026-11-10):

1. **Concentrations are configurable** — per substance.
2. **Initial velocities are configurable — a vector** (the stream leaves the
   zone in a chosen direction).
3. **A mixture of substances can be fed** by one zone (the fuel–air mixture of
   the ICE is the motivating case).

Why it matters: it is the missing class of parts — a *port device*. It replaces
pumps, tanks and the atmosphere by a boundary condition, which is what lets
machines be built without modelling their whole periphery (owner: "it would
free me from building pumps, which is hard, and still allow complex machines").
Two consumers are waiting: the furnace / boiler demo scene and the ICE
(intake = a feed zone switched by the crank angle, exhaust = a sink zone).

## 1. What already exists — read before designing

**The host-side prototype** (working tree, NOT committed at the time of
writing): `SimTests/scenarios/demo_test.cu`, scenes `furnace` and `boiler`;
renderers `tools/demo_furnace_render.py`, `tools/demo_boiler_render.py`.
Every `ctl` (20) updates the recorder dumps the molecules
(`SimAPI_DebugDumpMolecules`), counts each zone's own species inside its rect,
spawns the deficit with `SimAPI_SpawnMolecules` and empties the sink rect with
`SimAPI_RemoveMolecules`. It proved the idea (a stationary flame: feed = burn =
removal) and produced the lessons of §2. It is a prototype: disk I/O per
control step, host RNG, no persistence, not deterministic across save/load.

**Engine pieces to build on** (verify each in the code — names as of
2026-11-10):

| Piece | Where | Why it matters here |
|---|---|---|
| Content edits (spawn / remove) | `Sim/domains/content/domain_content_editor.{h,cu}`, `content_removals.h` | The single writer of domain content; spawn uses deterministic CPU-ordinal slots; host-side frozen-skin rejection; removal = pending rects consumed by the next Settle prep |
| Unified death channel (S3) | `docs/solid_authoring_design.md`, `bond_obituary.cuh` | Every removal must ride it (leave flags + obituaries), or bond worlds get zombie half-records |
| Birth tags (S1) | `bond_birth_tag.cuh` | Every runtime spawn in a bond world gets a fresh `bond_tag` — zone births too |
| Intro-λ lifecycle | `lambda_state.h`, `LambdaTick` | Non-bonded births fade in; immature molecules are skipped by the exchange / spark filters |
| Zone-like host registries | `orchestration/controllers/tools_controller.{h,cu}` (thermo zones, BondZones with a host countdown) | The pattern for a per-layer zone list + device entry arrays + tick input POD |
| A recent package of the same shape | `docs/spark_plug_plan.md`, `physics/mech/spark_operation.cuh`, `SimTests/scenarios/spark_test.cu` | Runtime property, gate = "any on", one block per domain with early exit, persisted, smoke stand with reject matrix / determinism / save-load / pause legs |
| The update ring | CLAUDE.md §Simulation Pipeline, `world_simulation_manager.cu` (`RING_*` tables) | A new writer must have an explicit place; a paused refresh (`RING_VIEW`) must run NO zone work |
| Persistence | `mech_persistence.{h,cpp}` (`mech.json`) | The model for a `zones.json` in saves |

## 2. Lessons of the prototype — these are requirements, not trivia

1. **A birth too close to a neighbour heats the world.** Born 0.9 σ from an
   ε = 40 neighbour, a molecule sits ~265 energy units up the LJ wall; the first
   furnace heated itself to KE ≈ 4000 per molecule *by spawning alone*, before
   any chemistry. Intro-λ does not save it (in a dense cloud the pair cannot
   move apart while λ ramps). **A birth position must clear every existing
   site by at least the pair's equilibrium distance** (`R_EQ·σ_ij`, R_EQ =
   2^(1/6)); the prototype used a flat 3.4–3.6 Å for σ = 3.0–3.4.
2. **So the reachable concentration is capped.** Random admission with that
   clearance jams near half of the close-packed density. A zone asked for more
   simply never gets there — this must be visible in telemetry, not silent.
3. **Throughput law.** A stream leaving the zone carries `n · v · h`
   (density × directed speed × zone height) only if the zone is a **strip
   thinner than a mean free path**. Born deep inside a dense cloud, a molecule
   loses its directed speed in one free path and the zone degrades to a
   pressure source (`n · v_thermal · h / π`, measured ~8–15 per 1000 updates
   against ~50–70 for the strip). Not an engine matter, but the API comment
   must say it, and the test stand must measure it.
4. **A feed zone is a pressure regulator.** It stops feeding when the chamber
   is as dense as the zone. That is the intended behaviour, not a stall.
5. **A sink needs a species filter.** A loose solid (the boiler's lid) that
   drifts into a sink rect must not be eaten; the prototype had to skip the
   rect whenever a solid was inside. In the engine: a sink removes only the
   species it lists (or "everything", explicitly).
6. **Buffers are born empty.** In an energy world a spawned molecule has
   `e_int = 0` while its kinetics are warm: the buffers then drain the kinetic
   energy (the bondbody "born cold" artefact). A feed entry needs an optional
   buffer temperature.
7. **Under gravity a cold heavy gas is a puddle** (scale height `kT/(m·g)`
   below one unit for m 12–16 at g ≥ 0.1). Scene authoring, not engine — but
   the stand should not be designed around gravity.

## 3. Proposed design (a starting point — challenge it)

One registry of zones per layer; each zone is an axis-aligned world rect with a
kind and a list of entries.

```
// Sim/SharedDefs — interop structs (.sdef; a layout change = full Rebuild)
STRUCT(FeedZoneEntry,
    FIELD(int  , moleculeTypeId)      // catalog id
    FIELD(float, density)             // target number density, molecules per world unit^2
)
STRUCT(SinkZoneEntry,
    FIELD(int  , moleculeTypeId)
    FIELD(float, density)             // floor: remove only the excess above it (0 = remove all)
)

// Velocity and temperature are per ZONE (owner decision 2): one directed vector, one
// thermal rms speed, one buffer temperature for every species the zone feeds.
int SimAPI_AddFeedZone(double x1, double y1, double x2, double y2, int layer,
                       const FeedZoneEntry* entries, int entryCount,
                       float velocityX, float velocityY, float thermalSpeed, float bufferTemperature,
                       int period);                                                   // -> zone id > 0, 0 on reject
int SimAPI_AddSinkZone(double x1, double y1, double x2, double y2, int layer,
                       const SinkZoneEntry* entries, int entryCount, int period);   // entryCount 0 = every species
int SimAPI_SetZoneEntries(int zoneId, const void* entries, int entryCount);          // retune a live zone
int SimAPI_SetZoneEnabled(int zoneId, int enabled);                                  // the valve
int SimAPI_RemoveZone(int zoneId);
int SimAPI_ClearZones();
int SimAPI_GetZones(ZoneInfo* out, int capacity);   // id, kind, layer, rect, enabled, born / removed totals, last deficit per entry
```

Semantics to settle and then implement:

- **Feed.** Every `period` updates, for each entry: `deficit = round(density ·
  area) − count(species in rect)`. Up to `deficit` molecules are born at
  admissible positions (§2.1) with the zone's velocity `(vx, vy)` + an isotropic
  thermal part, `e_int` from the zone's `bufferTemperature`. **Density is
  validated at Add / SetEntries against the engine's per-area caps** (owner
  decision 1): the sum of the zone's target densities, plus what else may share
  the area, must stay within the per-domain molecule limit AND the per-window
  LJ-site limit (`molecules_config`, the WinH1 `LJ_LIMIT`) — a request that
  could overflow them is a loud reject, not a runtime drop. A **mixture** is several entries in
  one zone; each species is topped up independently, so the ratio holds by
  itself. Foreign species inside the rect are not counted and not touched.
- **Sink.** Every `period` updates each listed species is removed down to its
  floor (floor 0 = all of it). With a non-zero floor the molecules to remove
  are chosen by a canonical rule (hash of position bits — never arrival
  order). Never removed: frozen skin, mech payloads, and **any bonded
  molecule** (owner decision 5: a sink is for gases and liquids — meet a bond,
  skip the molecule; a loose solid drifting through a sink survives by rule,
  not by filter).
- **Enable / disable** is the cheap runtime control (the ICE switches the
  intake by the crank angle from the host, the way `SetMechSpark` is used).
- **Loud rejects** (sticky error, return 0): bad layer, unknown type, empty or
  inverted rect, `period < 1`, negative density / non-finite numbers, too many
  zones / entries, a multi-site type (v1 cap — see below), `bufferTemperature`
  ≠ 0 in a world without buffers.
- **v1 caps (ctor caps, the E1-promotion pattern):** single-site molecule
  types only; a fixed maximum of zones per layer and entries per zone; a
  maximum of births per zone per evaluation (bounds the shock and the spawn
  buffer). Overflow of a domain's molecule capacity = births dropped with a
  logged code (a `FEED_DROP_CAPACITY` warning, the `REACTION_DROP_CAPACITY`
  precedent), never a crash.
- **Where it runs.** Zones are an automatic client of the content editor: the
  evaluation happens on the settled world between updates (where API content
  commands are drained), births go through the content spawn path, removals
  through the pending-removal channel consumed by the same update's Settle
  prep. A **paused refresh runs nothing** (no births in pause; `pauseinv` must
  stay green). No zones ⇒ **zero launches**, bit-exact with a zone-free build
  (the dormancy rule of every gated feature).
- **Counting and admission are device work** (the host must not read molecules
  back every update). Candidate positions come from a deterministic hash of
  (zone id, evaluation index, candidate ordinal); admission is decided in
  canonical candidate order. One block per domain, early exit when no zone
  touches the domain; the host's zone-vs-domain test is a conservative launch
  gate only.
- **Persistence.** `zones.json` in saves (schema 1): rects, kinds, entries,
  enabled flags, counters. A world saved mid-run continues bit-exactly.
- **Bond worlds.** Births get birth tags (S1) and are born unbonded; removals
  publish obituaries (S3). Nothing new should be needed if the existing paths
  are reused — prove it with a leg.

Explicitly **out of scope for v1**: linked sink→feed pairs (a pipe / pump with
conservation); feeding bonded clusters or multi-site molecules; non-rect
shapes; liquid-level control; Unity client bindings and editor UI (the client
gets them in its own task — but keep the .sdef structs client-friendly).

## 4. Rules of the house that bind this work

- **Determinism (D1/D2, CLAUDE.md §Testing):** no float atomics into state, no
  arrival-order compactions on layout paths, candidate / removal order by
  canonical rank or scan. The feature voids nothing while dormant; when active
  it must be reproducible for the same binary, GPU and command schedule (legs:
  in-process ×2 and save/load continuation).
- **Kernels:** early exit when there is nothing to do; verify shared memory
  and block alignment; spills and stack frames are defects to be explained or
  removed before any timing; kernel performance is judged by Nsight Compute
  only (≥ 4 runs).
- **Build:** VS2022 MSBuild only, build the `.sln`; any `.cuh` / header edit
  ⇒ touch the instantiating `.cu` before the build; `.sdef` changes ⇒ full
  Rebuild; MSBuild runs alone. New files go into `Sim.vcxproj` + `.filters`
  (and `SimTests.vcxproj` + `.filters`).
- **Tests:** `harness.h` (CHECK / SECTION / summary), artifacts under
  `test_out/`, one scenario file, a row in the command table of
  `SimTests/main.cpp`. No fitting of tests to the code: a gate failing on scene
  noise is fixed by a calmer scene, not by a looser bar.
- **Working style:** design first, as the final message before long work;
  questions to the owner as plain text (no popups), and a question means stop
  and wait; state plainly when something violates an invariant; do not
  silently restructure an owner decision.

## 5. Deliverables and order

1. **Facts pass** (read-only): the exact spawn / removal / pause / persistence
   mechanics the design leans on, with file references.
2. **`docs/feed_sink_zones_plan.md`** — the design as settled + the
   implementation steps + the open questions of §6 answered or put to the
   owner. **Stop here for the owner's approval.**
3. **Implementation**, in gated steps (suggested: registry + API + rejects →
   sink → feed counting / admission → persistence → stand).
4. **Stand `SimTests.exe zones`**, a candidate for `SMOKE_SET`:
   - reject matrix;
   - *fill*: an empty box reaches the target density within tolerance, and the
     newborn gas is NOT heated by birth — mean kinetic energy stays at the
     configured level (run it with a sticky species, ε = 40, at the densest
     admissible setting: this is the tripwire for lesson 2.1);
   - *mixture*: two species at 1:1 and 1:3 hold their ratio;
   - *velocity*: the mean velocity of the newborns equals the vector;
   - *throughput*: a thin strip delivers `n·v·h` within a stated tolerance, a
     deep zone visibly less (lesson 2.3 as a measured fact);
   - *steady flow*: feed + sink ⇒ stationary counts, born = removed;
   - *sink filter*: a bonded body crossing a sink rect survives when its
     species is not listed; with a floor > 0 the sink leaves the floor;
   - frozen skin, layer and capacity-overflow legs;
   - bond world: births carry tags, removals leave no zombie half-records;
   - pause invariance, determinism ×2, save/load mid-run continuation;
   - dormancy: no zones ⇒ zero launches and bit-identical dumps.
5. **Acceptance scene:** the `demo furnace` scene of `demo_test.cu` switched
   from the host-side control loop to the engine zones and still burning
   stationarily (the prototype's reference: `updates=16000 jet=3.5 ea=45
   mind=3.4 ncoal=45 noxy=28` ⇒ about 130 reactions per 1000 updates).
6. **Docs:** the plan updated to "implemented" with deviations; CLAUDE.md
   sections (pipeline, public API, testing) amended; a short report to the
   owner with what was NOT done or not verified.

## 6. Owner decisions (2026-11-10) — settled, do not reopen

1. **Units of concentration:** molecules per world unit². The engine checks
   the request against its total per-area limits — molecules per area and
   LJ sites ("potentials") per area — and rejects what cannot fit.
2. **Velocity:** one vector per zone is enough (and so one thermal speed and
   one buffer temperature per zone).
3. **One call or two:** the implementer's choice — whatever is more
   convenient. Recommendation of the brief: two calls, one registry.
4. **Energy accounting:** the broken NVE closure is accepted for v1 — births
   and removals ARE a broken energy balance by nature; document it, do not
   book it.
5. **Sink and bonded matter:** a sink never removes a bonded molecule. Sinks
   are for gases and liquids only.
6. **Evaluation cadence:** the implementer's choice (keep `period` as a knob).
7. **Limits:** 32 zones per layer × 8 entries per zone are fine.

Remaining judgement calls belong to the implementer; a genuinely new question
for the owner is asked in text, and asking means stopping.
