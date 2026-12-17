# Bond Preparation (resolve) — Mini-Plan [EXECUTED 2026-07-17 — awaiting commit command]

*Scope: pure DATA PREPARATION of bond records for future kernel consumers —
the per-window tag dictionary + the (mol, ord) -> H1-site mapping + per-site
partner packs. Strictly separate from the persistence pipeline (renamed to
CONSOLIDATION): that one keeps the catalog alive through sort/transfer/
paging; this one converts it, once per update, into transient window-space
lists. Companions: docs/bond_links_design.md §3–4, docs/bond_links_worklog.md
(KD-1..3, storage step 7), docs/bond_storage_plan.md (the landed package).*

Status: EXECUTED end-to-end 2026-07-17 (autonomous overnight session; all
§7 steps 1–7 done, every gate green: bondstorage 49/49 incl. the new G
resolve cross-check + LBNP determinism, full smoke 18/18, ncu A/B tables in
the worklog). NOT COMMITTED — commit on the owner's command. Execution
records + deviations: docs/bond_links_worklog.md (2026-07-17 entries).
This file remains the CONTEXT ANCHOR for the agreed design detail.

---

## 0. Naming + deliverables

- **Step 1 rename**: existing `BondPreparationPhase` (persistence,
  physics/bond/) → **`BondConsolidationPhase`** (file →
  `bond_consolidation_phase.cuh`, NVTX → `"bond_consolidation"`, WSM call
  sites, vcxproj/filters). The NEW resolve phase takes the freed name
  **`BondPreparationPhase`**.
- Deliverables: H2-window build moved; `to_win_spatial` restored (full,
  untrimmed form); tag dictionary; partner packs; ring wiring (Stage);
  debug dump + CPU cross-check in `bondstorage`; ncu tables; worklog record.

## 1. Step 2 — the H2 window build moves home

`BuildMolWindowRefs` (currently the FIRST kernel of LJ prep) → the TAIL of
`molecules::PreparationPhase` (it is a molecules-level product, many
consumers; owner: "it is built in the LJ prep out of foolishness"). Readiness only moves
EARLIER — safe; inputs (sorted molecules + IW) are molecules-prep products.
- Grep all consumers of `win_molecular.mol_refs` / the H2 window; list in
  the worklog.
- Flagged consequence: molecules prep runs 2×/update (Settle+TrailingSettle)
  → the build runs twice (was 1×) — freshness after the trailing sort is the
  point; the cost delta lands in the ncu table.

## 2. The (mol, ord) → H1-site mapping: RESTORE `to_win_spatial` (full form)

**History**: `LjDataH1ByMolH2Full.to_win_spatial[LJ_LIMIT]` ("Mapping
molecular → win_spatial") + its scatter fill were deleted as dead in
`d648ce2` (2026-06-24, the two-pass LJ cleanup). We rebuild that system —
NOT in the old trimmed form but FULL (owner decision): for every H2
molecule, ALL its potentials IN LJ-RANK ORDER; in-window sites carry their
H1 (win_spatial) index, out-of-window sites carry the sentinel.

Concrete deltas (consumer check DONE: `win_molecular.layout.chunks/.total_
elements` have ZERO readers today; coulomb reads only `part_count` (count of
window molecules — unchanged) and `mol_refs` (untouched)):

1. **Molecular histogram counts the FULL `lj_count`** of each H2 molecule
   (from the counts lookup, no per-site window checks — the kernel gets
   simpler). The SPATIAL histogram keeps its placed-site semantics.
   → `chunks[h2] = {start, full site count}`; the slot inside a span IS the
   honest lj rank, dense by construction.
2. **Element space capacity: H2, not H1** — the prefix cap and the array
   size switch to `WinH2::LJ_LIMIT` (exists in MakeSpatialGrid, u16-safe).
   `uint16_t to_win_spatial[WinH2::LJ_LIMIT]` (~10 KB/slot) — placement:
   back into `LjDataH1ByMolH2` (LJWorkspace; it is LJ infrastructure).
3. **Sentinel** `0xFFFF` = "site not in the H1 window" (or dropped by
   overflow). The array is re-initialized to the sentinel each update
   (strided pass; ride an existing prep launch).
4. **Scatter fill, D1-adapted** (the old fill predates D1 Part B and wrote
   provisional positions): STAGE 1 records each placed site's molecular
   slot = `chunks[h2].start + lj_rank` (`v_ljidx` is the rank) into the
   restored `sh_molecular_to_spatial` u16 shared buffer (+6 KB: 19.8 →
   25.8 KB, under the 48 KB gate; occupancy delta → ncu); STAGE 2, when a
   site moves to its canonical final position `seg_start + rank`, writes
   `to_win_spatial[slot] = final`. Writes hit unique slots with canonical
   values — D1 clean. Existing scatter outputs (molecule_ref, chunk_idx)
   stay byte-identical; `compacted`/BuildMolecularCompaction are NOT
   restored (they belonged to the dead two-pass kernel).

## 3. The tag dictionary (design doc §3a — "a simple GPU hashmap")

BondWorkspace additions (transient, bond-enabled worlds only):
```
BOND_DICT_BUCKETS = 2048 (named, bondwca config, power of two)
uint16_t bucket_start[BOND_DICT_BUCKETS]
uint32_t entry_tag[WinH2::MOLECULES_LIMIT]   // bucket-segmented
uint16_t entry_mol[WinH2::MOLECULES_LIMIT]   // payload = H2 window mol index
```
Build (per-domain block over H2 window molecules): gather each molecule's
tag — own catalog for residents, PEER catalog via `mol_refs[h2]` =
(direction, source mol idx) for halo (established peer-read pattern) →
bucket histogram (`tag & (B−1)`) → prefix → scatter with `segment_rank`
(canonical bucket layout; the counting-sort idiom, key = tag). No atomicCAS.
Batch hashmap: perfect layout, collisions become a read-side segment scan.

Lookup (per catalog record): bucket scan (avg 2–3 tag compares).
**Collision rule** (birthday-real at ~3K molecules/window: ~1e-3 per window
per update): disambiguate by substance type + partner_ord validity; full
duplicate → canonical minimum by (tag, position bits) — never first-found.

## 4. The resolve chain + partner packs

```
record (partner_tag, partner_ord)
  → dictionary: tag → h2                          (bucket scan)
  → slot = win_molecular.layout.chunks[h2].start + partner_ord
  → win  = to_win_spatial[slot]                   (0xFFFF → MISS)
  → delta = win − own_site_win_idx                (own side: dom-site walk
                                                   via dom_spatial.to_win_
                                                   spatial / to_molecule)
  → PairListWriter emit (10-bit delta, 6/word)
```

Output: `BondPairList = BasicPairList<BOND_PER_SITE_LIMIT, DomOps LJ_LIMIT>`
— the FOURTH client of the pairlist family (walker `walk_pairlist` + writer
reuse; ChargePairList precedent). Owners = OWN dom sites (the family
convention), partner refs = 10-bit deltas in win_spatial index space —
valid because the future 2.0σ forced cut keeps bonded reach (~9 Å) BELOW
the LJ reach (12.5 Å) whose 10-bit deltas already work (density ceiling
~0.33 documented, inherited, not new). 2 words per site.

**MISS = silent skip** — three kinds, all one class ("the subscriber is unavailable —
call back later", owner): partner out of window / dictionary miss /
delta outside 10 bits. Legal forever for paging; routine until rupture
exists. ⚠ RECORDED REQUIREMENT: when the rupture package lands, an
out-of-10-bit delta becomes impossible by construction — replace the silent
skip with a LOUD gpu_log marker (reserve `BOND_DELTA_OVERFLOW`).

Phase `bond_preparation_phase.cuh` (the freed name): dictionary → packs;
NVTX `"bond_preparation"`; type-1 gate (`m_bond_off != 0`, zero launches
disabled). **Ring placement: Stage, right after BasePairListBuildPhase**,
per layer — matches the design's final order (verlet → [formation 1×/K,
future] → resolve), so formation slots in later WITHOUT re-placing resolve.
Paused refresh (begin_update) does not run Stage — resolve products stay
unbuilt; they have no paused-state consumers.

Out of scope, recorded: liq₈ per pair (owner: later; the chain
site→molecule→buffer→liq wants precomputation — possibly straight into
shared if the consumer is single. 2026-07-17: the weight renamed s → liq
with inversion, liq = 1−s; the bake point and the FINAL Stage order are
fixed in the design doc §4); the splitter/Wall/LJ lists (phase-2 — and the
WallList-builder scheme MUST be asked from the owner first, standing
marker).

## 5. Verification (extend `bondstorage`; stays in SMOKE_SET)

- Debug dump `SimAPI_DebugDumpBondPrep` ("LBNP" v1), per domain: each own
  site's window index + its 2 pack words + the win-site → (direction, mol,
  rank) ref table — everything the CPU needs to decode identities.
- CPU cross-check from the existing LMOL+LBND dumps + domain offsets:
  for every bond record compute the expectation — partner in this domain's
  H1 window AND delta fits 10 bits → the pack MUST hold the correct window
  site; otherwise the pair MUST be absent. Pair-by-pair, both directions
  independently.
- Determinism: two identical runs → pack dumps byte-identical.
- Full smoke green; plain worlds bit-exact (gated phase, zero launches;
  the to_win_spatial restoration is NOT gated — it is LJ infrastructure —
  its determinism is covered by the existing determinism gates).

## 6. ncu (Duration, ≥4 runs, tables → worklog)

- New kernels (dictionary, packs) on the bondstorage scene.
- Bench scene: `molecular_preparation` phase before/after the H2 move
  (build now rides both preps) + BuildLJScatter before/after the fill
  (+6 KB shared, occupancy) + BuildLJHistograms (simpler molecular count).

## 7. Execution order

1. Rename (consolidation) — mechanical; smoke green.
2. H2 window move + consumer grep list + bench delta.
3. to_win_spatial restoration (full form, §2) — smoke + determinism green
   (all worlds affected — this is the risky step, gate it hard).
4. Dictionary structures + build kernel.
5. Packs kernel + phase + ring wiring.
6. LBNP dump + bondstorage extension; all gates green.
7. ncu tables + worklog + design doc §3 fold-back. Commit on command.
