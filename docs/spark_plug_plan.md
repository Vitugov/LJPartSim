# Spark plug — design + implementation plan (2026-11-06)

Owner decisions are recorded as-is; everything else is the implementation
sketch the owner approved. Status: IMPLEMENTED 2026-11-06 (steps 1–4 below;
`SimTests.exe spark` = 93/93 green, in `SMOKE_SET`). Deviations from the
plan as approved: none in behaviour; the kernel's prologue collects the
electrodes of the whole 3x3 (not only the block's own domain) because the
BasePairLists are per DOMAIN-PARTITION site (`dom_spatial`, the 6x6 inner
chunks of the H1 window) — a boundary-straddling multi-site electrode's
sites in a neighbour partition have their lists in that neighbour's
workspace, and only that block can walk them (gate D2); the spark kernel
reports 31 registers / 0 spills.

## 0. What a spark is

A **runtime property of a mech body** (like the drive): the body's payload
molecule is the material electrode; while the spark is ON, every update tops
up the energy buffer `e_int` of the molecules around the electrode to a fixed
**energy level** `E` — `e_int = max(e_int, E)`. The library knows no "special
substance": for the client the spark is a special molecule it places (a mech
body + an electrode substance + spark parameters); the catalog is untouched.

Agreed semantics (owner, rounds 1–7):

- **Level, not event.** The spark burns while on: a top-up to `E` every update
  (nothing accumulates beyond `E`; an already-hot molecule is left alone).
- **Energy, not temperature.** `E ≥ Ea/2` guarantees ignition independent of
  substances; the housing is safe while `E < c_steel · T_lo`. The kernel reads
  no catalog.
- **Radius = the pair-list reach**, `2.5·σ_ij + GUARD` (≈ 9.4 Å electrode σ 3.9
  vs gas σ 2.556; ≈ 11 Å vs steel) — the electrode's OWN BasePairList is walked
  whole; no radius parameter exists.
- **Layer**: the spark heats in every layer where the body has a payload.
- **Partner filters** = the exchange's three: frozen skin, tracked (mech
  payloads are buffer-inert — a deposit there would be frozen forever and sit
  in the K2 gate), immature λ. Bonded molecules are NOT skipped; housing
  heating is a stand question (geometry: an electrode > 11 Å from a wall never
  heats it directly).
- **Pulse length** is an explicit parameter: `updates` = simulated updates
  until auto-off (0 = until Clear). BondZone precedent (30 updates); a pause
  burns nothing. Set during the drain before update N → the spark burns in
  N … N+updates−1.
- **Meter column**: the deposit is booked into the existing `w_thermostat`
  flow (shared column for now; a `w_spark` column only if thermo zones and
  sparks must be separated in one scene).
- **Persisted** in `mech.json` (a loaded world keeps sparking, mid-pulse
  continuation bit-exact — the `saveloadeq` invariant).
- **Defaults the owner accepted**: a multi-site electrode walks ALL its sites'
  lists; any anchor mask (a mobile electrode works, the list is its own);
  loud reject of Set in a world without buffers / on a body without payload /
  energy ≤ 0 or above the sanity bound; a DORMANT or DYING body does not
  spark; telemetry (`MechObjectInfo`) is NOT extended (the client knows what
  it switched on; the field would be an .sdef change).
- Requires buffers ON (`energy.enabled`); reactions optional.

Known consequences (stated, accepted): guaranteed HEATING, not a guaranteed
reaction event (the contact must happen; charged molecules stay charged after
the pulse, so the pulse length is the real lever); the spark also feeds
thermal decomposition rules with thresholds below `E`.

Rejected on the way: thermo brush, hot-molecule spawn, ForceHand, activation
through reactions/K2, "hot molecule + standard exchange" (no guaranteed
activation), aperture-style cell scan with a radius parameter, temperature
level, a fixed energy quantum split among partners.

## 1. State

- `physics/mech/mech_state.h`: `struct MechSpark { uint32_t energy_q; int remaining; }`
  on `MechBodyHost` (`remaining` = updates until auto-off, 0 = until Clear).
  `MechBodyGpu`: `pad[2]` → `uint32_t spark_energy_q; uint32_t pad;`
  (0 = off; the struct size is unchanged).
- `physics/update_activity.h`: `bool spark` — at least one live body with a
  spark on. One bit, not per layer: the kernel exits per domain.
- `core/configs/mech_config.h`: `SPARK_ENERGY_LIMIT = energy::DELTA_E_LIMIT`
  (sanity bound of the API energy).

## 2. Kernel `physics/mech/spark_operation.cuh` (`mech::SparkLaunch`)

Grid = the layer's domains, block 256. Three steps:

1. **Prologue, early exit.** Threads < `MAX_BODIES` scan the registry: body
   ALIVE, `spark_energy_q > 0`, payload in this layer, tracked entry fresh
   (`epoch == anchor`), `entry.domain_idx == blockIdx.x` → shared list of
   (slot, E). Empty list → the block returns. In parallel the exchange
   prologue: neighbour domain pointers + skin masks.
2. **Walk the domain's LJ sites** (`dom_spatial`, as the P-pass / K1): site →
   `to_molecule` → own slot; cheap pre-filter `tracked_id != 0`, then match
   against the shared list → E. `to_win_spatial` → `walk_pairlist` over the
   site's own BasePairList.
3. **visit(partner):** `win_spatial.molecule_ref` → (dir, slot) → neighbour
   domain. Filters in the exchange's order: skin (neighbour's mask),
   `tracked_id != 0`, `lambda.is_active()`. Then
   `old = atomicMax(&e_int[slot], E)`; if `old < E` and `flow_on` →
   `meter_book_flow_quanta(&nd->meter_w_thermostat, (E − old) << 17)` into
   the domain where the molecule lives.

Determinism: `atomicMax` is idempotent; the booking chain
`(E₁−old) + (E₂−E₁) + …` sums to `max − old` in any order — the column is
exact and order-free, no float. A multi-site partner or two electrodes next
to each other keep the same properties. The electrode's own λ is ignored (the
list is built from positions).

## 3. Ring

New group `REC_SPARK { "mech.spark", PerLayer, gate_spark, rec_spark }` in
`STAGE_GROUPS` **after `REC_BASE_PAIRLIST`, before `REC_ENERGYMETER`**: the
M-pass of the same record sees the deposited stock; the exchange and K2 of the
same update see it live. Gate `c.mech_on && c.activity.spark`. NOT in
`VIEW_GROUPS` — the pause cannot spark by construction. (The flow slot is
cumulative — zeroed only at `SetEnergyMeter` — so the position relative to
the measurement group does not affect the ledger closure.)

## 4. Controller and API

- `MechController::set_spark(id, energy, updates)` / `clear_spark(id)`:
  rejects — unknown/condemned body, body without payload, world without
  buffers (flag at construction, the reactions `energy_enabled` precedent),
  `energy` non-finite or `energy_q = round(energy·128)` outside
  `[1, SPARK_ENERGY_LIMIT·128]`, `updates < 0`. Success: host field, point
  upload of `spark_energy_q` (the `upload_drive` pattern), `persist()`.
- `sparks_on_update()` next to `bond_zones_on_update()` in
  `SimulationController::update()`: `remaining > 0 && --remaining == 0` →
  off, upload, persist. Counts simulated updates.
- `refresh_activity()`: `m_activity.spark = m_mech->spark_active()`.
- `MechCommand::Op::SetSpark / ClearSpark` through the inbox →
  `SimAPI_SetMechSpark(int objectId, float energy, int updates)` /
  `SimAPI_ClearMechSpark(int objectId)`. `energy` is in catalog energy units
  (the units of `Ea`, `chemical_energy`).

## 5. Persistence

`mech.json`: optional key `"spark": {"energy_q", "remaining"}` next to
`"drive"`. The schema version stays 4 — the format already lives on optional
keys (`drive`, `aperture_d`) and the reader accepts exactly one version, so a
bump would break old saves for no gain. Price: an older DLL reads a new file
and silently drops the spark.

## 6. Stand `SimTests.exe spark` (in `SMOKE_SET`)

Instrument first, load second:

- **A. Rejects and dormancy:** the reject matrix; a body with an electrode
  but no Set — content byte-identical to a run without the body's spark
  (`DebugDumpContent`).
- **B. Deposit in an inert gas** (no reactions): after one update every
  non-tracked, mature, non-skin molecule within the list reach has
  `e_int ≥ E`; outside the reach nothing changed.
- **C. Ledger:** meter on; Δ of the `w_thermostat` column == Σ deposited
  quanta `<< 17` exactly; stock/flow close.
- **D. Seam:** an electrode within 11 Å of a domain boundary — partners
  across the seam are heated (the cross-domain write).
- **D2. Two-site electrode astride the seam** (owner 2026-11-06): the sites
  sit in different domain partitions, so their lists live in different
  workspaces; each site must heat molecules only IT reaches (the 3x3
  prologue proof). Result: 28 heated, 5 exclusive per site, ledger exact.
- **E. Pulse:** `updates = 3` → exactly three updates of top-up, then the
  gate is false (launch count).
- **F. Ignition:** a premix with an `Ea` rule; with the spark events happen,
  without it (same seed) none.
- **G. Determinism ×2** with the spark on. **H. Save/load** mid-pulse —
  bit-exact continuation. **I. Pause:** K paused refreshes with the spark on
  leave the content untouched.

## 6a. Client (ParticleCraft editor), 2026-11-06

Owner decisions: a spark is NEVER on at launch — the blueprint stores the
parameters of an installed plug (`MechBody.Spark { Energy, Updates }`, JSON
key `"spark"` next to `"drive"`), the launch plan carries no spark call;
control until the mechanical trigger exists is programmatic, like the steam
engine's cam. A spark may sit on ANY body with a payload (any anchor mask —
a mobile electrode walks its own lists), so it is a block in the mech
inspector (energy / updates, Set / Clear), not a palette kind.

Pieces: `PC.Blueprint` (`MechSpark`, invariants = the engine's rejects, JSON,
tests: invariants, round-trip, the plan golden unchanged);
`SimPlugin.SimAPI_SetMechSpark/ClearMechSpark`; `BlueprintLauncher` — the
gate «a spark needs `world.energy`» before anything spawns + the
`EngineIds`/`LaunchedBlueprint` view for runtime controllers;
`BlueprintRenderer` — a spark electrode ghosts "hot" (no overlay primitive
exists for a glyph); `SparkButtonController` — self-booting, draws a Spark
button above the steam cam box while a launched blueprint with plugs runs:
fires every plug with its own numbers, a toggle for `updates = 0` plugs.

## 7. Docs and memory

This file (the design + decisions), `CLAUDE.md` (Stage line, API list,
SMOKE_SET), a cross-reference in `mech_v2_design.md`, the project memory.

## 8. Order and build

Four steps, each builds green: (1) state + controller + API + persistence
with the reject matrix, (2) kernel + ring + gate, (3) stand + smoke, (4)
docs. Edits of `mech_state.h` / `update_activity.h` → touch
`world_simulation_manager.cu`, `mech_controller.cu`, `simulation_controller.cu`,
`SimTests/kernel.cu`; new files go into `Sim.vcxproj` + `.filters`
(`physics\mech`) and `SimTests.vcxproj`.
