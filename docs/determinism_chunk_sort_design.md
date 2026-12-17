# D1 — Canonical In-Chunk Ordering: Kernel Design

Status: **APPROVED** (owner, 2026-07-07). Normative for Phase D1 of
`docs/qa_determinism_plan.md`. §6 resolutions: budget formulas as written;
P1 placement — implementer benchmarks standalone vs histogram-folded;
degenerate-segment threshold 512.

Owner-set performance budget: the affected pipeline stages may cost at most
**+50%** of the current kernel durations:
- molecules side: `Duration(new rank op) + Duration(modified scatter)`
  ≤ 1.5 × `Duration(current ScatterMoleculesByChunks)`; any additions to the
  histogram op count toward the same budget;
- LJ side: `Duration(modified BuildLJScatter)` ≤ 1.5 × `Duration(current
  BuildLJScatter)`.
All measured per the NCU methodology (median `gpu__time_duration.sum`, ≥4 runs,
standard `ncu 5` scenario + one high-density scene).

Scope note: sorting is ONLY within chunks. Chunk totals, chunk starts,
histograms, transfer logic, window composition are untouched.

---

## 1. Requirements (from the approved determinism plan)

R1. Within every domain chunk, surviving molecules are laid out in an order
    that is a pure function of the multiset of molecule states (no dependence
    on thread scheduling or arrival order).
R2. Within every LJ window chunk, sites are laid out in an order that is a
    pure function of the (already canonical) molecule slots.
R3. Ties (bit-identical states) may be broken arbitrarily — identical states
    are interchangeable, any relative order yields a bit-identical world.
R4. Capacity-drop behavior becomes canonical (highest canonical positions are
    the ones dropped).
R5. The existing "Task B" property is preserved: a molecule's sites within one
    LJ chunk stay CONTIGUOUS (the fused force kernel's labeled_partition
    relies on it).

---

## 2. Molecules: rank-then-scatter

Current shape (`1_scatter_molecules_by_chunks_operation.cuh`): block per
domain, 512 threads; survivors staged into registers; slot drawn by
`atomicAdd(&working_offsets[chunk_id])`; payload written back in place
(~40–56 B per molecule each way). The payload movement is the expensive part —
the design leaves it untouched and replaces only the slot assignment.

### 2.1 Sort key

Primary 64-bit key, deterministic function of state:

```
k0 = pos.raw_bits(32) << 32 | vel.x.top_bits(16) << 16 | vel.y.top_bits(16)
```

Comparator: ascending `k0`; on equality — full lexicographic state compare
(vel.x full, vel.y full, orientation, angular_velocity, type, lambda) read
from the domain arrays; on full equality — old index (R3: harmless).
Equal `k0` requires identical quantized position AND identical velocity top
halves — the fallback path is correctness insurance, not a hot path.

### 2.2 New op: `RankMoleculesInChunks` (between histogram and scatter)

Two phases, one kernel launch (block per domain), workspace scratch arrays
(`DomainWorkspace.molecules_data`, sized `MOLECULES_LIMIT`):

- **P1 — keys + member compaction.** Per survivor (leavers excluded by
  `leave_flags`, same as histogram/scatter): compute `chunk_id` and `k0`,
  write `k0_scratch[old_idx]`; append `old_idx` into the chunk's segment of
  `member_scratch` via a per-chunk shared cursor initialized from
  `chunks[i].start` (atomic draw — the WITHIN-SEGMENT order here is racy and
  that is fine: it is sorted away in P2).
  Option (implementer may benchmark): fold P1 into the existing histogram op —
  it already computes `chunk_id` per survivor; the histogram's own
  `atomicAdd` return value cannot be reused directly (starts are not known at
  count time), so a separate P1 pass over `pos`+`vel` (~17 B/molecule read) is
  the baseline.
- **P2 — per-segment sort.** Segments are contiguous
  (`[start_c, start_c + count_c)`). Loop chunks over the block's warps; each
  warp bitonic-sorts its segment's `(k0, old_idx)` pairs (shared or registers;
  avg occupancy ≈ 47 molecules/chunk at density cap, 36 chunks/domain).
  Tie fallback per §2.1. Result written as
  `dest_scratch[old_idx] = start_c + sorted_rank`.
  Degenerate segments (`count_c > 512`, e.g. total clustering into one chunk):
  block-cooperative sort fallback for that segment (correctness path; not
  perf-relevant).

### 2.3 Scatter modification

In `ScatterMoleculesByChunksOperation`: delete `working_offsets` + the
`atomicAdd`; `new_position = dest_scratch[particle_idx]`. Everything else —
register staging, count publish, capacity guard — unchanged. The guard now
fires deterministically (R4 satisfied automatically: ranks beyond the limit
are always the top-of-order ones).

### 2.4 Cost accounting (estimate; NCU decides)

Extra global traffic ≈ `k0` write+read (16 B) + member idx write+read (8 B) +
`dest` write+read (8 B) ≈ **32 B/molecule** against the scatter's existing
~100+ B/molecule payload movement plus histogram reads → expected ≈ +25–30%
on the molecules side, inside the +50% budget. P2's sort is shared-memory
compute over ~47-element segments — negligible against the traffic.
Removed: one global atomic per molecule (scatter) — small win back.

---

## 3. LJ sites: in-kernel post-sort of shared segments

Current shape (`3_build_lj_scatter_operation.cuh`): the full window layout is
assembled in SHARED memory (`sh_mol_refs` + `sh_chunk_idx`, up to window
`LJ_LIMIT` entries) and only then copied to global (STAGE 2). This makes the
fix local and cheap: **sort the shared segments in place between STAGE 1 and
STAGE 2. Zero extra global traffic, zero new kernels, no third evaluation of
site geometry.**

### 3.0 What the kernel already guarantees (and what it does not)

The existing "Task B" mechanism is GROUPING, not sorting: each thread reserves
one contiguous block per (its molecule × chunk) with a single `atomicAdd`, and
writes that molecule's sites into the block in ascending `lj_idx` order. So
WITHIN a block the order is already deterministic; the race is exclusively in
the ORDER OF BLOCKS within a chunk (which thread's reservation lands first).
There is no ordering machinery to "modify" — the reservation cannot be made
ordered cheaply (that would require a per-chunk molecule-ordered scan across
the block, the rejected heavy design). Stage 1.5 therefore only has to fix
the block order; the grouping is what makes both variants below cheap.

### 3.1 New stage 1.5 — per-chunk segment sort in shared

- Segment boundaries: reload `chunks[i].start` from
  `lj_data.win_spatial.layout` (the shared copy was consumed as cursors);
  segment length = next start − start (chunk-major contiguity) or the layout's
  stored count.
- Sort each segment of (`sh_mol_refs[i]`, `sh_chunk_idx[i]` — constant within
  a segment, moves along as payload) by comparator over the ref's extracted
  fields, lexicographic:

```
(domain_dir, mol_idx, lj_id)      // all from data_set::mol_scatter_ref
```

- `mol_idx` is canonical after §2 (it is the slot in the source domain);
  `domain_dir` is fixed topology; `lj_id` is the site's rank within the
  molecule. Hence the sorted segment order is a pure function of canonical
  state (R2). Note this makes the final layout independent of the window
  mol-ref list order as a bonus — the sort key does not reference
  `mol_win_idx`.
- R5 holds by construction: (dir, mol_idx, lj_id) ordering keeps one
  molecule's sites adjacent and in fixed internal order — strictly stronger
  than today's Task B contiguity.
- Warp-per-segment bitonic, chunks looped over warps (window H1 = 8×8 = 64
  chunks; average segment ≈ tens of sites). Degenerate-segment fallback as in
  §2.2.
- The capacity-drop path (`win_spatial_offset >= LJ_LIMIT`, slot dropped):
  dropped slots never enter shared, so the sort operates on what was placed;
  with the molecules side canonical, the reservation order is still racy —
  under OVERFLOW ONLY, which molecules lost their slots stays
  nondeterministic. This matches the plan's declared scope (determinism
  guaranteed for non-overflowing runs); no code needed.

### 3.2 Cost accounting (estimate; NCU decides)

Pure shared-memory compute appended to an existing kernel: Σ n·log²n over
segments ≈ (window LJ total ~3000) × ~30 ≈ 10⁵ compare-swaps per block,
spread over 256 threads ≈ a few hundred extra shared-ALU rounds. The kernel
currently does global pose fetches + geometry per molecule — the addition is
expected well inside +50%.

Fallbacks if NCU disagrees, in order:
1. **Block-descriptor sort** (exploits the Task-B grouping of §3.0): recover
   block runs from `sh_mol_refs` (boundaries where `(dir, mol_idx)` changes),
   sort only the descriptors per segment (2–6× fewer elements than sites),
   and apply the permutation DURING the existing STAGE 2 copy-out (global
   writes stay coalesced; shared is read through the indirection). Costs
   shared space for descriptors and more code — hence not the primary.
2. Ordered per-chunk scan replacing the reservation (heavy redesign; last
   resort, not elaborated unless 1. also fails).

---

## 4. Shared utility (Phase-F readiness)

The warp/block segment-bitonic (key type + comparator as template parameters,
tie-fallback hook) is implemented ONCE as a reusable helper:

```
Sim/physics/helpers/segment_sort.cuh
```

Both §2.2/P2 and §3.1 instantiate it. Phase F reuses it for the Coulomb
charge-window compaction and any future canonical compaction (this is the
"mechanisms ready for fields/coulomb/reactions" requirement).

---

## 5. Validation sequence (unchanged from the plan, restated)

1. `determinism layout` — bit-exact PASS (the D1 headline gate).
2. Self-variance (PrepareLJ + RunLJAndDump ×2 + cmp) — bit-exact PASS.
3. `smoke` green.
4. NCU budget check per the two formulas at the top of this doc.
5. `determinism full` — still DIVERGED (expected until D2), divergence
   confined to accel-dependent state.

## 6. Open points for the owner

1. Confirm the budget interpretation (per-side formulas at the top).
2. §2.2 P1 as standalone pass vs folded into the histogram op — implementer
   benchmarks both, or owner picks one to save the iteration?
3. Degenerate-segment fallback threshold (proposed: segment > 512 → block
   cooperative path).
