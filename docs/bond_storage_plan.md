# Bond Storage — Implementation Plan

*Scope: the COMPLETE bond record storage lifecycle WITHOUT formation/rupture
(no add/remove of live bonds). Companion: `docs/bond_links_design.md` (design),
`docs/bond_links_worklog.md` (KD-1..KD-3 + the agreed scatter design).
Owner directives baked in: per-ROW scatter pass; dedicated fill scenario for
tests; ncu before/after; namespace/folder/filter = `bond` inside physics.*

Status: PLAN — awaiting owner's go. 2026-07-16.

---

## 0. Deliverables

1. ncu "before" table: all molecules-prep kernels (Duration, ≥4 runs).
2. Bond storage: tags + catalog maintained through sort / transfer / paging /
   save-load, in a separate `BondPreparationPhase` (ring-integrated, gated).
3. Worldgen fill strategy stamping molecules + tags + static bonds.
4. Test scenario proving the lifecycle (data-level invariants, no proximity
   assumptions — static bonds DRIFT APART by design and that is legal here).
5. ncu "after" table: molecules prep + the bond phase kernels; disabled-world
   delta ≈ 0.

## 1. Structures

**BondCatalog** (content section; +8 KB → ~130 KB worst):
- `+ uint32_t bond_tag[molecules::PER_DOMAIN_LIMIT]` — the D2 identity, HERE
  and not in Molecules: the molecule machinery never touches it; the bond
  phase moves it (scatter: permute by old_to_new; transfer: rides the bond
  package).

**DomainWorkspace.molecules_data** (owner directive: artifacts the molecules
pipeline leaves behind live in ITS workspace section, not in the bond one —
the molecules kernels never reach into the bond section):
- `uint16_t old_to_new[molecules::PER_DOMAIN_LIMIT]` — artifact #1 (from the
  molecule scatter).
- `uint16_t buffer_pos[molecules::PER_DOMAIN_TRANSFER_LIMIT]` — artifact #2:
  leave-slot → position in the molecular per-direction transfer group (stage 3
  draws it atomically and today FORGETS it; bond packages must align).
- `int arrival_start[igw::directions::COUNT]` — artifact #3: receiver-side
  base index of arrivals per direction (TransferMolecules draws it atomically
  and forgets it).

**BondWorkspace** (aux section — exists only when bonds enabled):
- Bond transfer OUT-buffer: per-direction groups of per-molecule packages
  `{tag, sites, rows[sites] (count + 12×{tag,ord})}` + a per-molecule row-
  offset table (u16 × TRANSFER_LIMIT, in-buffer header; prefix over sites in
  buffer_pos order — deterministic). Capacity = NAMED
  `bondwca::BOND_TRANSFER_ROWS_LIMIT` (sized from
  molecules::PER_DOMAIN_TRANSFER_LIMIT × a small sites factor; static_assert
  budget + CAP_OVERFLOW_BOND_TRANSFER gpu-log marker — the "limits are cheap
  to raise" doctrine; overflow loses bond data loudly, never corrupts).
- NO import staging: the receiver builds only an arrival MANIFEST
  {sender, package offset} per arrival; the row scatter reads rows directly
  from the peer's out-buffer (the TransferMolecules peer-read precedent) —
  rows are copied ONCE.

## 2. Molecules prep: three one-store traces (gated by `m_bond_off != 0`)

| kernel | trace | cost |
|---|---|---|
| ScatterMoleculesByChunks (Phase 2b) | `old_to_new[old] = new_pos` | 1 predicated u16 store |
| PrepareTransfer (stage 3) | `buffer_pos[slot] = target_pos` | 1 predicated u16 store |
| TransferMolecules | `arrival_start[dir] = target_start` | 1 predicated int store |

No structural changes; disabled worlds take the (predicated-off) branch —
bench must show delta ≈ 0. BuildChunkHistogram is NOT touched: the site-base
prefix runs as the bond scatter prologue instead (one 2048-element scan in
shared, ~8 KB; the fused-histogram variant stays a recorded fallback if ncu
ever flags the prologue).

## 3. Bond phase (new: `Sim/physics/bond/`, ns `particle_craft::physics_engine::bond`, filter `physics\bond`)

```
bond_preparation_phase.cuh              — phase entry (molecules-prep pattern)
prep/0_bond_transfer_export_operation.cuh   — per-domain block: walk the leave
    manifest (leave_ids/directions/buffer_pos), pack leaving molecules' rows +
    tags from the OLD catalog layout into the out-buffer (shared prefix over
    sites → per-molecule offsets); runs BEFORE the row scatter by pipeline order
prep/1_bond_transfer_import_operation.cuh   — thread = receiver×direction
    (TransferMolecules mirror): read peer leave_count/offset table, write the
    arrival manifest {sender, package offset} for slots
    [arrival_start[dir] .. +count)
prep/2_bond_row_scatter_operation.cuh       — the agreed kernel (worklog,
    design session): per-ROW pass (~4 rows/thread × 61 B register staging),
    prologue scan → new mol_to_sites in shared; residents via OLD site_to_mol
    + leave_flags, arrivals via manifest + old_to_new (peer out-buffer reads);
    tag plane + mol_to_sites + site_to_mol rebuilt; empty rows skipped via
    counts (old counts in shared → untouched-zero rows not even written);
    tail zeroed; NO atomics; KD-3 canonicalization hook point (dormant)
```

Ring integration: inside Settle AND TrailingSettle, immediately after
`molecules::PreparationPhase` (WSM transition bodies). Gate = type-1 presence
(bond enabled at init — the wiring carries the flag/offsets); disabled ⇒ ZERO
launches (bit-exact dormancy; the plain smoke + determinism gates are the
proof). Bootstrap: a zeroed catalog self-heals — first scatter finds zero
counts, moves nothing, builds fresh mappings from the sorted content.

Out of scope (recorded): molecule-death paths other than domain exit
(reaction kills §4c, mech decay, remove API) may orphan partner halves —
that is FUTURE machinery (resolve drops by tag-miss); the storage tests do
not enable those features. Verify during implementation that brush-remove
rides the leave/compaction discipline; if not — note, don't fix here.

## 4. Tags + fill strategy

**The hash problem (owner catch): template-stamped domains are IDENTICAL** —
`hash(local position bits, layer)` would mint the SAME tag set in every
domain. Fix: tags are stamped in the `generate_domains` hook (it receives the
domains' WORLD positions; runs once per first-created domain; pure function of
(position, seed) — the regeneration contract holds):

```
tag = hash64→32(domain uni-pos, local position bits, layer);  tag==0 → 1
```

(hash from gcore/hashes; the tag≠0 insurance from bond_record.h.)

**New worldgen strategy** (`Sim/domains/worldgen/`, StrategyFactory JSON name
`bondLatticeFill`): lattice molecules (uniform-fill pattern) + `prepare_template`
for the molecule part, `generate_domains` for tags AND static bonds:
pair/chain topology among lattice neighbors WITHIN the domain (both halves
local at birth; cross-domain bonds then ARISE in tests via drift/transfer —
exactly what we need to exercise). A few rows filled to ROW_SLOTS for the
capacity path. The strategy needs the mode: StrategyFactory gains the bond
enabled flag + content layout (from settings at init); a bond-stamping
strategy in a bond-disabled world = loud init reject ("the fill scenario must
know the mode").

## 5. Tests (scenario `bondstorage` in SimTests/scenarios/)

Dump-based CPU checks (extend the domain dump with the bond section when
enabled — versioned; the PLAIN determinism dump bytes stay untouched).
Static bonds drift apart over time (no rupture exists) — so NO proximity
assertions anywhere; all invariants are data-level and global:

- **A. Birth invariants**: mappings are mutual inverses; rows beyond count
  are zero; tags nonzero; every record's partner half exists (global pairing
  by (tag_i, tag_j, ord_i, ord_j)); expected record totals for the lattice.
- **B. Drift run** (N updates, closed world, const-active full coverage):
  record total CONSERVED (no formation/rupture machinery exists), pair
  symmetry holds globally, invariants re-checked every K updates.
- **C. Migration**: camera-pan pattern (tracked/memcheck style) forcing
  transfers; bonds of migrated molecules survive; totals conserved.
- **D. Paging**: pan far + return (const-active zone keeps the scene) —
  bond bytes survive the page round-trip.
- **E. Save/load**: roundtrip mid-drift; re-dump compare of the bond section.
- **F. Determinism WITH bonds**: in-process ×2 runs, bond section included in
  the compare — bonds enter the D1 scope from day one (kept OUT of the plain
  smoke gate; a separate check inside `bondstorage`).
- Propose adding `bondstorage` to SMOKE_SET (fast profile) — owner decides.

## 6. Benchmarks (the owner's rule: ncu Duration, ≥4 runs)

- **Before** (this lands FIRST, before any code): all molecules-prep kernels
  — PrepareTransfer, TransferMolecules, BuildChunkHistogram,
  ScatterMoleculesByChunks (+ BuildMoleculesIW for the full prep picture) on
  the dense bench scene (existing bench/ncu infra; ncu.exe directly).
- **After**: the same set on (a) bonds DISABLED — delta ≈ 0 expected (the
  predicated stores), (b) bonds ENABLED + the three bond kernels on the
  bondstorage scene.
- Both tables land in the worklog with the scene/commit stamps.

## 7. Execution order

1. ncu "before" → worklog table.
2. Structures: bond_tag plane, BondWorkspace (artifacts + out-buffer),
   BOND_TRANSFER_ROWS_LIMIT (+ static_asserts, budgets), gpu-log marker ids.
3. The three gated traces in molecules prep.
4. Bond kernels + phase + WSM ring wiring (+ vcxproj/filters: new folder
   `physics\bond`).
5. Worldgen strategy + factory mode plumbing + hash.
6. Dump extension + `bondstorage` scenario.
7. Full smoke green (plain world untouched, bit-exact) + bondstorage green.
8. ncu "after" → worklog tables + step record; fold KD-1..KD-4 deltas into
   the design doc §2 (the promised fold-back).

## 8. Risks / fallbacks

- **Row-scatter register pressure** (staging 4×61 B + bookkeeping @512
  threads): fallback = two staged rounds (tags, then ords+counts), same dst.
  `-warn-spills` is the tripwire; ncu the judge.
- **Transfer-buffer cap**: named constant + loud marker + cap test (the
  doctrine); storage-stage tests keep traffic modest by construction.
- **Peer-buffer lifetime** (scatter reads sender out-buffers): all three bond
  kernels run inside one prep sequence, separate launches = global barriers —
  same guarantee TransferMolecules already relies on.
- **Unknowns to verify in code** (flagged, not blocking): brush-remove path
  discipline; exact leave_flags semantics for open-boundary vanish (rows must
  die with the molecule — they do: flags are set).
