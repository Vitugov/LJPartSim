# Ф′ package: DEAD-END REGISTRY (fade ledger rejected; all Ф′ semantics is dead — Б′)

*Status (Ф7, 2026-07-27): HISTORICAL DEAD-END REGISTRY, not a guide.
The subject of the package — the fade channel of variant Г, the wallet directive, the Д10 clamps,
the stands S1–S3 — died entirely together with scheme Б′ (`docs/bond_blend_latch_plan.md`;
the stands were physically deleted at Ф6, the band passport replaced them). Two lessons
remain alive: §0.1 "close the 0→1→0 cycle in E_phys, not in E_total" (the checklist
of energy channels) and the ksweep ladder of the substrate pump (an open
task, plan Б′ §7 item 6). Below is the text of the second edition as it was.*

*Status (obsolete): OWNER'S DECISION 2026-07-22, second edition. The first
edition of this file (a full fade ledger: booking both directions from
e_int into an accounting column) was REJECTED before execution — the owner's question "what
limits the transfer now?" exposed a rectified pump (see §0.1).
The file keeps its name as a dead-end registry.*

---

## 0. Verdicts and their grounds

**0.1. The fade ledger — REJECTED (dead end, into the registry).** The fade flow is
PHYSICAL: the buffer really pays for raising the potential when the
attraction is switched off. Moving the booking into a column the dynamics cannot read opens the loop of
compensation, and the adsorption cycle becomes a pump: the attraction is switched on
AT A DISTANCE (|U| ≈ 0, almost free), switched off AT CONTACT (|U| ≈ max) → rectification of ~½ε̃ per revolution on any surface
with a temperature near the window. E_total with the column would close, but the
physical subsystem (KE + e_int + U) is being pumped — a perpetual motion machine,
neatly bookkept. Class E0–E5, forbidden. LESSON (into the checklist of
energy channels): **close the 0→1→0 cycle in E_phys, not in E_total** —
run the sign arithmetic of the cycle BEFORE building the machinery.

**0.2. Self-heating at liq 0→1 — PHYSICS, not a defect.** This is the heat of
condensation of the LJ leg (switching on cohesion releases binding energy);
independently confirmed by the dynamics — the cohesive heating В5(б)
(E_eq ≈ 3110·tF², worklog P1). Its CONSPICUOUSNESS is an artifact of narrow windows:
the snap exists at |St| = |fade|/(c·ΔT) > 1; on a directive-normal
catalog (|St| < 1) the same heat is smeared over the window transit as a thin
layer.

**0.3. The residual Д10 injection (the freezing underpayment on lean
wallets) — CANNOT BE ELIMINATED within the owner's constraints.** The dead-end registry:
do not let liq fall below what was paid → cold sticky dust
(a violation of the law of non-stickiness); a wallet validator → a floor on c (rejected
twice); payment from neighbours → heavy machinery for a corner case; a
ledger → §0.1. The injection is bounded (≤ |fade| per molecule per window
pass) and class-localized (quench/thermocycling with poor
buffers). The cure is CATALOG DISCIPLINE (§1 Ф′2), the measurement is by the
meter (§1 Ф′1).

**0.4. The dominance of Д10 in the bondthermal baseline (6.3k/cycle) is a product of
EXTREME stand settings, not a property of the scheme.** Inline catalog:
ε_M 40 / c 8 / window {8, 9} (ΔT = 1!) → |fade| ≈ 120 > c·t_hi = 72
(the clamp is structural on every freezing), |St| = 15 (an explosive snap),
the only freezing mode is quench-into-dust. The catalog is an instrument
for the K/P0 curve, not a substance.

## 1. Deltas

| # | Object | Was | Becomes |
|---|---|---|---|
| Ф′1 | meter | Д10 marker BOND_FADE_FLOOR_CLAMP with a payload sum; NVE expectation "drift = sum of markers" | column **u_fade_shortfall** in the W record of bond worlds (the sum of underpayments; decoder in `SimTests/common/meter_file.h`); the underpayment is a SOURCE (injection, sign +, on the de_sources side next to w_thermostat; e_total() remains a raw sink — a wording refinement at execution, owner 2026-07-22) → **the NVE closure Δ(E_total) − Δ(sources) includes it** and closes identically (the exact integer path 2⁻⁷ → 2⁻²⁴), the drift expectations go away |
| Ф′2 | spec authoring reference | no directive | WALLET DIRECTIVE (returned, now with inequalities): **c·t_hi ≳ \|fade\| ≈ 3–4.5·ε̄_M** — no clamps; **\|St\| = \|fade\|/(c·ΔT) < 1** — the fade is smooth (no snap). Soft (NOT a validator — the catalog's freedom). A worked counterexample in the text: {8,9}/c=8/ε_M=40 → 120 > 72, \|St\|=15 (§0.4) |
| Ф′3 | incidental small items (approved by the tail review) | — | a static_assert of the number of Stage groups against the WSM transition table (ring bug P3); a guard of the lazy rule for the birth of liq₈: a loud marker "birth with e_int > 0" + a line in the spec "removal of О9/О10/В7 or spawn-with-temperature MUST revisit the lazy rule" |
| Ф′4 | physics | — | **DOES NOT CHANGE AT ALL**: the booking of fade into e_int, the Д10 clamp (= the honest floor of the physical payment), anchor/deadband, the Schmitt properties — all P3 as is; the goldens are not touched (a discrepancy = a regression) |

## 2. `bondheat` stands (owner's requirement) — on TWO classes of catalogs

Classes: **(а) extreme** (bondthermal class, §0.4 — the worst-case
passport) and **(б) directive-normal** (ladder class per 4-К + the directive
Ф′2: a wide window, c·t_hi > |fade| — a demonstration of "clamps ≈ 0").
The difference (а)−(б) = a direct measurement of the share of the "problem" that sat in
the settings.

1. **Standing lattice** (both classes): a cemented crystal, NVE,
   ≥ 1 min wall-clock (the stress-duration rule) → drift per cycle =
   an isolated acceleration-QUANTIZATION PUMP on eternal oscillators
   (no fronts — the fade channel is silent) → a passport quantity + a BAND into the
   NVE bars of the meter (feeds flag 1 of the review round).
2. **Reheat cycles** (window 0→1→0 ×N, both classes): the full energy balance
   of the cycle by meter columns; on (б) — no accumulation beyond the
   pump; on (а) — the accumulation = the u_fade_shortfall column, countable.
3. **Quench-into-dust** (both classes): the injection = the column, zero on (б).

Data delivery: npz of the raw series always + the full table and a chart
to the owner (the rule for delivering experimental data).

## 3. Ladder (2 commits)

- **Ф′-1** — the meter column (Ф′1) + the directive into the spec (Ф′2) + the small items
  (Ф′3) + re-delivery of the NVE expectations of bondthermal (a closed E_total instead of
  "drift = sum of markers") + worklog. Physics bit-for-bit (the meter is
  an observer; its dormant mode is bit-exact by constitution).
- **Ф′-2** — `bondheat` on two catalog classes + the passport of the quantization
  pump (magnitude, band) + npz/table/chart + worklog.

## 4. Expectations

- Goldens ×3 — BIT-EXACT (the physics is untouched); any discrepancy =
  a regression, full stop.
- Expectation for class (б): clamps ≈ 0, the reheat balance = a pure quantization
  pump; if it is NOT confirmed — stop and investigate (it means the Д10 model
  has an uncomprehended component).
- The lesson §0.1 ("the cycle in E_phys, not in E_total") — as a line in the spec next to
  the discipline "the books follow the applied force".
