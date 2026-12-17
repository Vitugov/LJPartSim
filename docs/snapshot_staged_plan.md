# Snapshot on Staged + the Viewable pause — plan

Status: **DRAFT for owner review** (2026-10-22). Nothing implemented.
Context: bond rendering + layer display modes (the render-buffer step that
follows this plan). Owner decisions this plan rests on (2026-10-22):

- The production snapshot moves from **Prepared** to **Staged** — right before
  the narrow loop, where everything a visual may want is already built (fresh
  `BondPairList`, baked liq, field grids, K2 verdicts).
- The pause runs the Stage **minus every writer of persistent state**; pure
  builders (preps, pair lists, dictionaries) stay ON — extra pause work is fine.
- The pause Stage is a **separate transition table** (not flags inside the live
  Stage): a writer cannot be enlisted into the pause by construction.
- No "latest completed snapshot" guard: the triple buffer is accepted as enough.
- Render buffers (bond segments, layer modes) are NOT touched here — next step.

History note: the snapshot already lived inside the Stage window before
constitution v2.3 (4A); it moved to Prepared because the 4A bracket defined the
pause as "begin_update only" and the snapshot had to sit on the cut. Not a bug
fix — a consequence of the bracket shape. This plan keeps the pause invariant
structural by giving the pause its own table, so the reason for v2.3 is
preserved, not reverted.

---

## 1. Target shape

### 1.1 Live update (bracket in three parts)

```
begin_update(domains_count)      // RING_BEGIN  : Settle, Prepare          -> Prepared
stage_update(activity)           // RING_STAGE  : Stage                    -> Staged
[drive: snapshot gather]         // legal on Staged
finish_update()                  // RING_FINISH : Loop, Tail, TrailingSettle -> Settled
                                 //   + gpu-log flush + iteration_count++
```

`complete_update(activity)` is split into `stage_update(activity)` and
`finish_update()`. The `UpdateContext` built by `make_context(activity)` (which
ADVANCES the mech/reactions update counters) is created once in
`stage_update` and held as a WSM member until `finish_update` consumes it — the
counters advance exactly once per real update, as today. Launch sequence of a
real update is byte-for-byte the same as today; only the host call is split.

### 1.2 Pause refresh

```
view_update(domains_count)       // RING_BEGIN + RING_VIEW : Settle, Prepare, StageView -> Viewable
[drive: snapshot gather]         // legal on Viewable
```

- New `WorldState::Viewable` — "Prepared + every pure Stage builder ran; no
  writer of persistent state ran". Not Staged: the loop must never start from
  it (Loop requires Staged; the assert catches a misuse).
- `view_update` takes NO `UpdateActivity` (the pause invariant's signature
  rule stays literal). Its context comes from `make_view_context()`:
  - counters STAMPED, never advanced (the `make_begin_context` precedent —
    mech `update_index`, and now reactions `update_index` too);
  - gates from WIRING presence only (fields wired+active, reactions wired with
    rules, exchange wired with β > 0 for the K0/K1 pairing), never from the
    drive-owned activity POD.
- The bond records run on a VIEW data set: a copy of `m_data_set[L]` with
  `bond_cut = 0`, `bond_formation = 0`, `bond_zone_count = 0` — built in ONE
  place (`make_view_data_set`), with an assert at the head of the view bond
  record. This is the one spot where the guarantee is a value, not structure
  (the fused resolve is a single kernel); the precedent is
  `debug_resolve_bonds`, whose "no Domain byte changes" property the dump path
  already relies on.

### 1.3 RING_VIEW = StageView (Prepared → Viewable)

Same group order as STAGE_GROUPS, writers struck out:

| Stage group | Live record | In StageView | Why |
|---|---|---|---|
| SystemsPrep | tools.thermostat | **out** | writes velocities |
| SystemsPrep | fields.prep | in | rebuilds field grids (intra-update) |
| BasePairList | lj.base_pairlist | in | workspace |
| Energymeter | measure.* | **out** | observer, but a ledger PRODUCER — a pause emits no records |
| WallList | bond.wall_list | in | workspace |
| SystemsPairList | collisions.systems_pairlist (K0/K1) | in | workspace notes |
| Exchange | energy.exchange (X1/X2) | **out** | writes velocities + e_buf |
| BondPrep | bond.prepare | in as **bond.prepare_view** | dictionary + notes + fused resolve with cut/formation = 0; the MUTUAL PRUNE is skipped by the existing `bond_cut == 0` branch |
| LiqBake | bond.liq_bake | in as **bond.liq_distribute** + WCA | the bake writes liq + books e_int; the distributor is the read-only copy into the window plane (on pause e_int is frozen, so the plane equals what the bake would give) |
| MeasureBond | measure.bond | **out** | ledger producer |
| Decision | collisions.decision (K2) | in | reads bit A (written only by `mech::RegistryRefresh` in Settle), writes verdicts + `collision_has_events` into the workspace — consumed only by a Tail that never runs on pause; the next real K2 resets them |

Checked in code: bit A writer = `registry_refresh_operation.cuh:129` only; the
fused resolve's only catalog mutations are the cut and formation (both
value-gated); the prune is skipped by `bond_cut == 0`
(`bond_preparation_phase.cuh:47`).

To verify during implementation (not yet read): fields prep keeps no
cross-update state; K2 hash draws read no counter that the view context could
desync; `activity.reactions` vs the wiring-presence gate agree on what
"reactions present" means.

### 1.4 Snapshot point and its assert

`SnapshotPublisher::build_and_publish` is called by `SimulationController`:
- `update()`: between `stage_update` and `finish_update`;
- `refresh()`: after `view_update`.

WSM exposes `world_state()`; the controller asserts the state is Staged or
Viewable before the gather (the constitution's "snapshot only on a legal
state", made executable). Gather code itself is unchanged in this plan.

What the snapshot sees after the move (declared, accepted):
- positions: unchanged vs today (Stage moves nothing; the loop does not rewrite
  window positions);
- velocities: post-thermostat / post-exchange in a live update, frozen on pause
  (speed coloring only; visually nil);
- latency: the gather waits for the Stage on the GPU (accepted — triple buffer).

---

## 2. Pause invariance test — `pauseinv` (lands FIRST, against today's pause)

Search result: no existing test checks that a pause leaves data unchanged.
`playpause` only checks counts / no CUDA error / no hang; `determinism`,
`saveloadeq` compare LMOL dumps across runs, not across a pause. The test is
new.

### 2.1 What "state" means

The owner's constitutional line: whatever survives an update boundary lives
ONLY in the persistent domain sections. So the state is the igw CONTENT block
`[Domain | BondCatalog?]` of every active domain — including the boundary
acceleration accumulators (state since the loop rotation), flow slots, the
measurement sections, bond rows, tags and liq. LMOL + bond dumps cover only a
subset (no accumulators, no flow slots), so the test gets a raw dump:

- **`SimAPI_DebugDumpContent(path, layer)`** (new debug export) — for every
  active domain, sorted by grid offset: offset + the raw bytes of its content
  block. Byte compare = the strictest possible check.
- **`SimAPI_DebugRefresh(count)`** (new debug export) — runs
  `SimulationController::refresh()` `count` times SYNCHRONOUSLY on the owner
  thread (the existing DebugCommand pattern). Today a refresh only happens on
  `visual_dirty` (camera/edit events) — not countable from a test. Requires a
  publisher → the test registers render in snapshot-only mode (null interop
  buffers; the `playpause` precedent).

Host-side state checked alongside: collision counters
(`SimAPI_DebugGetCollisionCounters`), mech objects (`SimAPI_GetMechObjects`),
energymeter file size (no records during pause), bond-zone remaining
lifetimes, the update counter. The tracked-table prep epoch DOES advance per
prep today (bookkeeping, not content) — recorded, not compared.

### 2.2 Legs

**Leg A — invariance (all scenes).** N real updates → `DumpContent` A →
`DebugRefresh(K = 20)` → `DumpContent` B → A == B byte-for-byte + host-side
state equal. Needs no cross-run determinism (no physics runs between A and B),
so it is valid for every scene, including gated features.

**Leg B — continuation (deterministic scenes only).** Process 1: N updates →
K refreshes → M updates → dump C. Process 2 (in-process re-init, the
determinism ×2 pattern): N updates → M updates → dump D. C == D. Catches what
leg A cannot: a pause that leaves scratch the next real update reads stale, or
that consumes a counter (mech/reactions update index, tunnel salt).

### 2.3 Scenes (maximize writers the pause must skip)

1. **plain** — the determinism scene (5-site star). Legs A + B.
2. **bond** — bond lattice filler, formation ON, a live BondZone, a thermostat
   zone, exchange β > 0, energymeter stride 1, reaction rules (bondreact-style
   catalog). Legs A + B (bond worlds are in the determinism scope:
   bondstorage/bondinherit run ×2).
3. **twolayer** — two layers, a mech body with a drive, gravity + Coulomb
   fields. Leg A only (fields voids the bit guarantee; mech audit pending).

### 2.4 Raw-dump caveat

If leg A fails on bytes OUTSIDE the live prefixes (molecule tails beyond
`molecules_count`, etc.) while the prefixes agree, that is a finding to
investigate (a prep that rewrites tails through scratch), not a reason to
narrow the dump silently — stop and report.

### 2.5 Placement

`SimTests/scenarios/pauseinv_test.{cu,h}`, command `pauseinv`, harness
SECTION per scene/leg. Into `SMOKE_SET` once green on both the old and the new
pause (owner call).

---

## 3. Steps

Each step = one commit; gates listed per step.

0. **`pauseinv` + the two debug exports**, against TODAY's pause
   (begin_update only). Expected green — it is the baseline proof of the
   current invariant. If it is red, stop: today's pause already mutates state.
1. **Bracket split** — `complete_update` → `stage_update` + `finish_update`
   (context held across the split); controller calls updated; the gather
   stays where it is (on Prepared) in this step. Pure host restructuring.
   Gates: smoke 24/24, `golden check` all, `determinism` ×2, launch counts per
   update unchanged (d0_star 68 / mech_tunnel 86 / react_energy 39),
   `pauseinv`.
   **Done 2026-10-22:** smoke 25/25 (pauseinv included), goldens BIT-EXACT,
   launch counts 68 / 85 / 39 on BOTH the split and a HEAD-baseline build
   (mech_tunnel's recorded 86 was stale — it was 85 before the split).
2. **Snapshot on Staged** — move the `build_and_publish` call between
   `stage_update` and `finish_update`; `world_state()` + the controller assert.
   Gates: as step 1 + `playpause`.
   **Done 2026-10-22:** smoke 25/25 (playpause, pauseinv — its scenes register
   the snapshot-only render, so their real updates gather on Staged), goldens
   BIT-EXACT. The assert follows the ring's idiom (`assert`, Debug-only): Staged
   in `update()`, Prepared in `refresh()` until step 3.
3. **Viewable + RING_VIEW** — `WorldState::Viewable`, `view_update`,
   `make_view_context`, `make_view_data_set`, the view records
   (`bond.prepare_view`, `bond.liq_distribute`); `refresh()` switches to
   `view_update` + gather. Gates: `pauseinv` (now exercising the NEW pause —
   the real test of this plan), smoke, `playpause`, `bondstorage`.
   **Done 2026-10-22:** pauseinv 36/0 on the new pause, smoke 25/25, goldens
   BIT-EXACT. The view table was confirmed to actually run (temporary launch
   print, removed): per refresh plain 6 / mech 7 / bond 8 (Verlet, WallList,
   K0/K1, resolve-view, liq-distribute, K2) / twolayer 9 (fields ×2) —
   Settle+Prepare included. **Deviation from the letter of §1.2/§3a:** the
   pause's mech stamp stays in `begin_update(BeginKind::Refresh)` (called by
   `view_update`) instead of moving into `make_view_context` — the Settle
   builds its own context; `make_view_context` serves only StageView. Same
   effect. Also: `view_update` resets the launch counter, so pause launches
   no longer leak into the next real update's audit.
4. **Docs** — `docs/phase_contracts.md` → v2.5: Viewable in the automaton
   table (part A), the snapshot row (Staged | Viewable), the pause invariant
   restated ("a paused refresh IS begin + StageView — a table containing no
   writer of persistent state — + gather; the signature takes no activity"),
   §4 ring listing; `.claude/CLAUDE.md` pipeline section (bracket + pause);
   `snapshot_publisher.h` / `simulation_controller.cu` comments.
   **Done 2026-10-22:** constitution v2.5 (header, §0a, part A table +
   transitions, §2 snapshot row, §4 re-synced to the code tables incl. the
   loop rotation (ж) / bond block / energymeter that the v2.4 listing had
   missed, the salt paragraph); code comments updated in steps 1–3;
   `.claude/CLAUDE.md` updated locally (untracked by git). Known stale,
   left out of scope: §1a «bit A is CONSTANT TRUE for twins» (the code
   alternates a parity), §3 accelerator-bus order (pre-rotation).

Then the separate render-buffer step (bonds + layer modes + CPU fill doc).

---

## 3a. Step 0 result (2026-10-22) — today's pause is NOT byte-invariant

`pauseinv` against the current pause (begin_update only):

| scene | leg A (bytes) | leg B (continuation) |
|---|---|---|
| plain | BIT-EXACT (both layers) | BIT-EXACT |
| bond (formation, BondZone, thermostat, exchange, reactions 4 committed, meter) | BIT-EXACT; meter 50 = 50 records | BIT-EXACT |
| mech (axis + drive + pin, no fields) | **2 bytes / layer differ** | BIT-EXACT |
| twolayer (mech + gravity + Coulomb) | **2 bytes / layer differ** | n/a (fields) |

The differing bytes are exactly bit A (REACTION_BLOCKED, bit 15 of the
`molecule_type_id` word — the high byte at Domain +73728 + 2·slot + 1) of the
four mech twins: front twins 1 → 0, back twins 0 → 1. Mechanism:
`make_context` POST-increments `m_mech_update_index`, so the trailing
RegistryRefresh of update N writes parity(N); a paused Settle stamps the
unadvanced counter = N + 1 and writes parity(N + 1) — the value the NEXT real
Settle would write anyway (idempotent across K refreshes; leg B confirms the
continuation is bit-identical). Bit A rides the canonical sort rank (`.raw()`),
so it is layout-visible in principle; in practice leg B shows no divergence.

**Fixed (owner decision 2026-10-22, step 0.5):** `begin_update` takes a
`BeginKind` — `Update` stamps the counter (unchanged), `Refresh` (the paused
refresh) re-stamps `m_mech_last_stamp`, the index the last completion used
(recorded in `make_context`). The pause now re-materializes exactly the bit A
the trailing refresh wrote. `pauseinv`: all four scenes, both legs BIT-EXACT
(36 passed / 0 failed). In step 3 the Refresh stamp moves into
`make_view_context`.

## 4. Risks / open points

- **K2 on pause** is the one "pure" record with real logic (hash draws). If
  the view context cannot reproduce its inputs cleanly, drop it from
  StageView — no visual depends on it today. Owner call if it comes up.
- **Fields prep cross-update state**: if any exists, fields.prep leaves the
  view table (same rule as above).
- **New debug exports** are API surface (`sim_api.h`); debug-only, same
  family as `SimAPI_DebugDumpMolecules`.
- Headless runs (no publisher) are unaffected: `update()` = begin + stage +
  finish = today's launch sequence.
