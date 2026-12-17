# Bond Dynamics + Lists — Implementation Plan [AGREED 2026-07-17, ready to execute]

*Scope: the WallList/WCAList/liq list machinery + catalog DYNAMICS (rupture,
formation) — **WITHOUT touching the narrow loop**: no force kernel reads
anything new, no force code changes; every product (WallList, WCAList,
sorted BondList packs, the liq byte) stays DORMANT for forces until the
separate forces package. All new kernels are Stage records, all bond-gated
(`m_bond_off`, type-1: plain worlds = ZERO launches, bit-exact).
Companions: docs/bond_links_design.md §3/§4/§4b (the design, liq terms),
docs/bond_preparation_plan.md (the landed resolve package),
docs/bond_links_worklog.md (KD records + session logs). This file is the
CONTEXT ANCHOR for the package: every agreed detail lives here.*

Status: PLAN AGREED WITH OWNER 2026-07-17 (design sessions #3–#4; every
rule below is his or explicitly confirmed by him). Execution starts on his
go, stage by stage.

---

## 0. The agreed rules (owner, final form — supersedes §4b's δr/r_e gate)

**Formation (1×/update, head of the bond block):**
```
σ_AB² ≤ r² ≤ 2·σ_AB²                      — distance window [1.0σ, √2·σ], squared algebra
∧  liq_i < 1  ∧  liq_j < 1                — nobody fully melted
∧  max(liq_i, liq_j) > 0                  — someone already in the transition window
∧  count_i < BOND_PER_SITE_LIMIT
   ∧ count_j < BOND_PER_SITE_LIMIT        — capacity BOTH sides (per-SITE rows;
                                            peer partner_count[row] read directly —
                                            the published window byte is NOT needed)
∧  λ_i = 1  ∧  λ_j = 1                    — both mature (intro-λ)
∧  not already bonded                     — dedup by tag scan of the own row
→  mutual-argmin by MIN r² (the nearest candidate);
   ties → smaller partner bond_tag → smaller position bits (tag collision);
   one bond per molecule per round
```

**Rupture (inside the fused resolve, 1×/update — LOAD-BEARING cadence):**
```
r² > 4·σ_AB²                              — the 2.0σ forced cut; liq does NOT participate
dictionary miss = SLEEP, never rupture    — "the subscriber is unavailable — call back later"
```

**Explicit decisions recorded with the rules:**
- **NO skin exclusion** (owner 2026-07-17, my objection withdrawn): skin
  pins MOTION only — buffers are live (e_int persists through paging, the
  tracked gate proves it), so skin can be gas or solid and its liq is
  honest; a bond record written to a skin molecule's row is legal (rows
  migrate in consolidation anyway); a bond crossing the skin boundary that
  pages out is exactly the §5 SLEEPING SEAM by design. The stale-notes
  concern is solved by the sentinel init, independent of skin.
- **NO energy debit/credit in THIS package**: bonds are forceless here —
  booking energy for a force that is not applied would itself be the leak.
  The rupture debit (1−liq_pair)·|U_Bond(r_cut)|/2 and the formation
  credit land as one line each in the fused kernel WITH the forces package.
- **Coverage**: `WALL_COVERAGE_RADIUS(σ_AB) = 1.122·σ_AB + 0.6·σ_min`
  (0.5 → 0.6, owner) so the formation window's top √2·σ_AB always fits:
  `static_assert((SQRT2 − 2^(1/6))·SIGMA_MAX ≤ 0.6·SIGMA_MIN)` — the
  factor is 0.2918; fires if anyone ever widens the σ bounds
  (current margin: holds up to σ_max ≈ 5.25 Å at σ_min = 2.556).
- Formation is 1×/UPDATE (the owner dropped the 1×/K stride): no
  FORMATION_STRIDE_K, no r_e, no δr — those constants are DEAD. The
  notes pass runs every update; re-striding is a recorded option if ncu
  ever shows it (it should not: one WallList walk).

## 1. The final Stage chain (context; design doc §4 is authoritative)

```
Verlet → [meter, untouched lists] → WallList (r-half; bonds INCLUDED, liq-blind)
→ K0/K1 → X1/X2 (existing; their MIGRATION to WallList = forces package)
→ liq bake (THE single snapshot, frozen to end of update)
→ bond block: dictionary (+notes sentinel-init rider) → notes (formation candidates)
              → FUSED (stage row → resolve → prune → confirm/append → sort → emit packs
                        → dirty row write-back) → WCAList (merge filter)
  [order fixed at execution Q&A В1: the init rider must PRECEDE the notes pass
   (it kills the PREVIOUS round's notes); the notes kernel needs no dictionary
   (candidates from WallList, tags/counts by peer read); the notes→fused launch
   boundary is the barrier for cross-domain note reads]
→ K2 LAST (future bond-debt gate sees the post-mutation catalog)
[LJPairList in-place filter — forces package ONLY: unweighted forces must not lose pairs]
```

BAKE invariant (simplified, single window): catalog WRITE = the Stage bond
block + preps (consolidation) + tail (reaction kills); READ+PRUNE = the
fused phase, the only reader. liq: born once after X1/X2, frozen to the end
of the update; every consumer sits after the bake point.

---

## Stage A — «LISTS» (no catalog mutation; physics bit-exact EVERYWHERE)

**A1. ~~LjTypeLambda 2 → 4 bytes~~ → the liq PLANE (SUPERSEDED at execution,
owner 2026-07-17 — the ncu gate falsified the "~0" expectation).** The
widening was implemented and measured honestly: full smoke/determinism
bit-exact, shmem OK (LJI 29 784 B, 3 blocks/SM held), registers identical
(38/0 spills) — but LJInteraction paid **+4.3% on the dense layer**
(143.70 → 150.02 µs/launch median, attribution clean vs HEAD and vs
HEAD+resolve; pure staging traffic of the doubled per-site payload; ncu
tables in the worklog, reports in D:\Docs\Nsight\LjPartSim). Owner
verdict: that tax must not be paid by bond-free worlds (nor by anything
for a dormant byte) → **LjTypeLambda stays 2 B (static_assert), liq =
`uint8_t liq[WinH1::LJ_LIMIT]` plane in BondWorkspace** (+3 KB/slot,
allocated only when bonds are enabled; sizeof cannot be runtime-switched —
the plane + the m_bond_off gate IS the "conditional width"). No prep
neutral fill (bond-off worlds have no plane); the bake rewrites the whole
plane every update, phantom slots = 0. FORCES-package note: the force
kernels join as bond-gated variants staging 2+1 B/site — cheaper than the
widened struct's 4, and plain worlds never pay.

**A2. Stage reorder to the final chain**: `REC_BOND_PREP` moves from
"after BasePairList" to "after REC_EXCHANGE, before REC_DECISION" (the
resolve products have no consumers yet — the move is free). New records:
`bond.wall_list` (after the meter group), `bond.liq_bake` (after
exchange). The meter group does not move.

**A3. liq bake kernel** (new, bond-gated): one pass over H1 win sites —
`molecule_ref → home e_int (peer read) → quantize` via a per-type
`E_low/E_high` lookup; patch ONLY the liq byte of win_spatial
.lj_type_lambda. The lookup is built by the initializer from
`TAU_LO/TAU_HI · ε_M(type) · c_type` (new bondwca constants; ε_M = the
substance's LJ ε, c from substances) — **no substances schema change,
everything derived**. Bond-off worlds: bake gated off, byte stays 255.

**A4. WallList builder** (new kernel + workspace array):
`WallList = BasicPairList<WALL_PARTNERS_LIMIT=18, dom LJ_LIMIT>` — the 5th
pairlist-family client, in BondWorkspace (~43 KB/slot). Per own dom site:
walk the base_pairlist segment (walk_pairlist), keep
r² < WALL_COVERAGE_RADIUS²(σ_AB) (σ_AB from the type pair; positions +
type_lambda staged to shared à la BasePairList build), **bonds INCLUDED,
liq-blind**. Emission inherits the Verlet segment's ascending delta order
→ the list is SORTED by construction. Bond-gated for now (widens to
chem||bond when chemistry migrates — forces package).

**A5. Sorted pack emission**: insertion sort of the resolved deltas
(≤12, unique keys) in the registers of the CURRENT packs kernel before the
PairListWriter pushes. bondstorage G already sorts both sides — passes
unchanged. (Moves into the fused kernel in B.)

**A6. WCA filter** (new kernel): per own dom site, two-cursor MERGE of the
WallList segment × the sorted bond packs (+ the ascending-order debug
tripwire — the named Verlet-traversal invariant is load-bearing here);
drop bonded pairs and liq_pair = 1 pairs (both fully liquid — wall weight
zero) → `WCAList = BasicPairList<18, dom LJ_LIMIT>` (~43 KB/slot).
Dormant product (no force consumer yet).

**A7. Dumps + gates**: LBNP v2 (+ WallList/WCAList sections); bondstorage
extends with CPU cross-checks of BOTH lists rebuilt from LMOL alone
(r-filter from positions; WCA = Wall − bonded − liq_pair=1, liq recomputed
on CPU from LMOL's e_int through the same boundary table); LBNP v2
byte-identity ×2. Full smoke bit-exact (all new kernels bond-gated).

## Stage B — «RUPTURE» (first catalog mutation)

**B1. `BondSettings += rupture`** (additive .sdef field → FULL Rebuild by
the .sdef doctrine; settings.json subtree; default 0 = off).

**B2. The FUSED kernel** replaces the packs kernel (dictionary stays
separate before it). LJI skeleton: per own dom site →
`to_win_spatial[dom_idx]` + `to_molecule[dom_idx]` → `sh_domains[dir]` →
the HOME catalog row (the bug-1 addressing; **peer row writes are
sanctioned by the LJI precedent** — line 340 already atomicAdd's into
neighbor Domains; ours are stronger: unique writer per row by
area-ownership, plain stores, no atomics). Flow: stage the row into
registers (≤12×5 B — the consolidation staging idiom) → resolve each
record (dictionary → slot → to_win_spatial → win) → **prune:
r² > 4·σ_AB² → drop, computed in the CANONICAL FRAME** (execution Q&A В2,
owner pick (б): the window-position "pair-symmetric bits" claim is FALSE
for cross-domain pairs — pos + 75.0f rounds BEFORE quantization, so the
two frames' deltas can differ by a quant and the threshold verdict can
desync into a dangling half. Instead r² comes from the HOME bits of both
molecules (position + orientation + rel-pos, Δdom = vec(dir_j) −
vec(dir_i) — frame-invariant), evaluated by ONE shared __device__ helper
with a fixed operand order → bit-identical inputs on both sides →
bit-identical verdicts, halves die synchronously without communication;
cost = peer reads instead of the staged window on a 1×/update pass. The
B4 mirror gate needs NO threshold margin, and the CPU expectation
replicates the same formula from LMOL home bits exactly — В9 dissolves)
→ sort survivors by delta → emit packs → write
back ONLY dirty rows in the **ORIGINAL stable order** (the sort NEVER
enters the catalog: delta-sorted rows would be dirty every update — the
dirty-skip optimization and canonical bytes both die; KD-3's hash-order
canonicalization hook stays dormant as recorded). No energy debit (§0).

**B3. `BOND_DELTA_OVERFLOW` goes LOUD** (the recorded requirement): after
the prune the surviving reach is ≤ 2σ + drift → an unencodable 10-bit
delta is impossible by construction → replace the silent skip with a
gpu_log marker. The dictionary miss stays a silent legal MISS (paging).

**B4. Tests**: the conservation scene keeps rupture=off (exact multiset
conservation as today); NEW rupture scene: a drifting lattice loses
EXACTLY the pairs that exceeded 2σ — CPU computes the exact expected
survivor set from LMOL positions; mirror check (both halves died the same
update); determinism ×2 byte-identical.

**B5. ncu**: the fused kernel vs the (would-be) separate prune+packs —
confirm the single-resolve economy; registers/spills gate (LJI-class
staging: watch for pressure).

## Stage C — «FORMATION»

**C1. `BondSettings += formation`** (additive, full Rebuild). No new
physics constants beyond §0 (window = pure σ_AB algebra; TAU_* landed
in A3).

**C2. Notes plane**: `u32[SITE_ROWS]` in BondWorkspace (~7 KB/slot);
sentinel init RIDES the dictionary launch (different arrays, no conflict;
the launch boundary is the barrier) — kills stale notes of the previous
round (skin rows included).

**C3. Notes kernel** (1×/update, part of the bond block): per own dom
site walk the WallList segment; the §0 gate cascade in cheap-first order
(r² window → liq window → capacity (peer partner_count[row]) → λ →
dedup by own-row tag scan) → **argmin r²** with the §0 tie-breaks →
`note{score, partner ref}` written to the row's HOME plane (the
area-holder writes, possibly cross-domain — the LJI precedent; unique
writer per row).

**C4. Confirm + append** — a formation branch inside the FUSED kernel:
read the own note + the partner's note (peer read via (dir, mol, ord) →
row), mutual? → EXACT capacity re-check on the register-staged row (the
cheap gate used a byte that may be one round stale — the two-level check;
a phantom-count refusal for one round is accepted by design) → append the
OWN half to the row tail (canonical: confirm order is deterministic) +
insert into the sorted emission → the new bond is in the packs the SAME
update. No energy credit (§0).

**C5. Formation test scene**: a bond-capable gas + an F5 thermostat
cooling zone → condensation → bonds FORM. CPU checks from the dumps:
every new pair satisfies the necessary gate conditions (window with a
drift tolerance vs the Stage moment, maturity, capacity, non-skin not
required), mirror symmetry, determinism ×2 bit-exact. Combined B+C cycle
scene: freeze → stretch (pull the lattice) → rupture. Smoke-set
membership of the new scenes = owner's call at landing.

> **⚠ Г-OBLIGATION (P0 of the patch plan, item 7 of the 2026-07-22 review): after P3
> (forces package) the reheat section of `bondformation` MUST enable the
> thermal channel and re-take the gates** — with forces, the geometry on heating a bond
> will not kill it (bonds hold the pair at r_e), reheat ruptures will be carried ONLY by the
> thermal channel; the current E-gate (set difference on the geometric
> reaper) will honestly die after P3 without the thermal channel.

**C6. Tail**: ncu tables (all new kernels + the notes-pass cost),
worklog records, design-doc fold-back, the BAKE constitution row
(phase_contracts) when the package lands. Commit cadence = owner's
command per stage.

---

## Execution Q&A decisions (2026-07-17, owner-confirmed — bind this package)

- **В1 bond-block order**: dictionary(+notes-init rider) → notes → fused
  (§1 arrow fixed above).
- **В2 rupture symmetry = canonical frame** (owner pick (б)): prune r² from
  HOME bits via one shared helper (folded into B2 above). Formation needs NO
  canonicalization (notes are one set of bytes for both sides — half-records
  impossible; an argmin desync = one lost round, benign).
- **В3 note encoding**: `{partner home active-slot u16 | partner row u16}` —
  honest u32, NO 12+11 packing (survives active-set growth without silent
  wrap); sentinel 0xFFFFFFFF (row 0xFFFF impossible). No score in the plane
  (argmin finishes inside the notes kernel). Formation cadence reading:
  one bond per SITE/row per round (per-molecule wording = the single-site
  case; per-site IS the useful multi-site semantics).
- **В4 window constants**: `BOND_TAU_HI = 0.36f`, `BOND_TAU_LO = 0.32f` —
  named, commented "temporary until the anchor scan" (0.9×lit 0.40; τ_lo =
  R=3/St=5/c=10 substitution).
- **В5 boundary table**: global `EnergySettings.heatCapacity` as c
  (per-substance c = future v2 column); bake gated by BOND only — energy
  OFF ⇒ e_int≡0 ⇒ liq=0 = the stage-1 static-bond semantics (desired);
  guard: span ≤ 0 → liq = 0 (degrade to SOLID, never liquid).
- **В6 ε_M(type) for multi-site**: MEAN ε over the molecule's sites (owner
  lean: material energy scale = average cohesion).
- **В7 bonds × reactions**: OUT OF SCOPE; loud init-reject on
  bond.enabled && reactions configured (removed when the §4c mechanics land).
  The E3 reaction compaction permutes molecules PAST the bond consolidation
  (old_to_new is chunk-sort-only) — silent catalog desync otherwise.
- **В8 rupture gate**: init-time (settings.json "bonds" subtree), not
  runtime; rupture OFF ⇒ fused runs in stage-A mode (no prune, silent
  misses); BOND_DELTA_OVERFLOW is loud ONLY with rupture ON.
- **В10 dumps**: debug_resolve_bonds extends to the canonical half-Stage
  (…lj prep → base pairlist → wall_list → liq bake → resolve/fused → WCA);
  LBNP v2 adds a baked-liq-bytes section (direct bake cross-check).
- **В11 WallList overflow**: drop + loud CAP_OVERFLOW_WALL_LIST, tested as
  `n_kept > WALL_PARTNERS_LIMIT` — NOT writer.blocks() (exact-fill trap:
  18 = 3 full packs ⇒ finish emits a 4th empty terminator ⇒ blocks()=4 —
  false positive).
- **В14 C4 exact capacity re-check**: DEAD BRANCH under current rules
  (counts only shrink between notes and confirm — prune; append in-degree
  ≤ 1/row — mutuality; consolidation preserves counts). Implemented per
  plan letter as insurance for future mutation classes (reaction kills,
  multi-bond rounds) with a "dead branch under current rules" comment.
  The old "one round stale" scenario died with the published byte (replaced
  by same-update direct peer partner_count reads).

## Deferred to the FORCES package (recorded, do not lose)

- **Narrow loop = ONE launch, THREE walk loops** (LJ + WCA + Bond
  segments in one kernel, shared staging once, ONE encode_accel — else
  the D2 quantization triples and the window is staged 3×10 times; the
  pre-stage one-launch decision generalized). The §4 "three monomorphic
  kernels" wording means three LOOPS, not three launches.
- **LJPairList in-place filter** — forbidden until weighted forces exist
  (an unweighted kernel would silently LOSE pairs).
- Chemistry K0/K1 + X1/X2 migration to WallList (+ the exchange-range
  physics shift 2.5σ → contact: betascan-class re-check of τ_exch).
- Meter adaptation u_wall + liq·u_attr + u_bond — **gates the static-bond
  stage 1 of forces** (liq≡0 makes today's u_lj wrong immediately).
- Rupture debit / formation credit (one line each in the fused kernel).
- The per-molecule bond-debt byte for the K2/tunnel pre-check (bake in
  the liq pass when needed).
- liq consumption by any force kernel.

## Restoration notes (facts a future session needs)

- LjTypeLambda widening approved by the owner (option (б)); lambda_t is
  1 byte (`ExpIndexCounter` data u8) — the struct is honestly 2 B today.
- The WallList-builder must-ask marker is CLOSED (owner 2026-07-17: "I told
  everything, no new ideas") — design freely within this plan.
- The fused kernel's peer row write and the notes cross-write are both
  covered by the LJI line-340 precedent (area-holder writes into neighbor
  Domain state via int atomics today; ours are plain unique-writer stores).
- WallList/WCAList capacities share WALL_PARTNERS_LIMIT = 18; WCAList ⊆
  WallList needs no own limit.
- Workspace budget delta: Wall 43 + WCA 43 + notes 7 ≈ +93 KB/slot on
  bond-enabled worlds (within the recorded ~215 KB envelope).
- Existing determinism/observer gates stay green throughout: every stage
  ends with the full smoke + bondstorage + LBNP determinism; plain worlds
  bit-exact at every step (type-1 gating).
