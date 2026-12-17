# Bond multiplicity in the render gather — the performance problem

Status: CLOSED ON v5 (owner 2026-10-23, §10): the split EMIT is a clean win
(water / Atoms back at the strain-only cost); on dimers FOUR further
structures (§10.1–§10.4) all landed at or above v5's 190 µs — the cost is
the relational work per bond itself, not the data source. The only recorded
way below it is the OFFSET contract (§10.5, deferred). A self-contained
brief: everything needed to work on the problem without the session that
produced it. Related records:
`docs/bond_render_plan.md` §9–§10 (the feature, its decisions, the first
measurements), `docs/render_buffers.md` (the buffer contract).

## 1. Context

LJPartSim is a CUDA molecular-dynamics library (Lennard-Jones sites grouped
into rigid molecules, bonds between sites, 75×75 domains, a 2D world) used by
a Unity client. Rendering is an OBSERVER: once per published snapshot the
library gathers what to draw into a snapshot buffer (`Sim/visual/snapshot/`),
the Unity side copies it into GraphicsBuffers (`Sim/visual/unity/`).

Bonds are drawn as line segments. The bond gather runs at the snapshot point
(world state "Staged", or "Viewable" on a pause — all of this update's
workspace is built and valid), per layer, as three launches
(`Sim/visual/snapshot/snapshot_publisher.cu`):

1. `bond_count_kernel` — one block (256 threads) per active domain; counts the
   segments of the domain's own sites;
2. a prefix sum over the viewed slots;
3. `bond_emit_kernel` — the same walk, writes `BondVisualSegment`s
   (`{vis_pos_t a; half2 d; uint32 packed}`, 12 B) at `prefix + block-scan rank`.

Both kernels: `Sim/visual/snapshot/bond_gather_operation.cuh`.

**Only `bond_emit_kernel` is the problem.** COUNT is unchanged (~45 µs on the
big scene).

## 2. The feature that made EMIT expensive

`packed` (32 bits) of every segment now carries
(`visual::bond_packing` in `Sim/visual/snapshot/snapshot.h`):

| bits | field |
|---|---|
| 0–3 | multiplicity − 1 (Molecules mode only; m clamped to 16) |
| 4–7 | index i of this line in its group (0..m−1) |
| 8–14 | reserved |
| 15 | layer (OR-ed later by the Unity fill) |
| 16–31 | strain u = clamp((r/σ_AB − 0.3)/2.2, 0, 1), unorm16 |

- **Strain** — from the bonded SITES' distance (window positions) and σ_AB =
  sum of the two sites' σ halves. Cheap (§6).
- **Multiplicity (the expensive part).** Display mode "Molecules" draws one
  disk per molecule (at its COM) and a bond as a COM→COM line. Two molecules
  joined by m bonds (m distinct site pairs — e.g. two stacked two-site
  "dimers" bonded 0–0 and 1–1) must be drawn as m parallel lines, so every
  one of the m segments needs (m, i):
  - **m** = number of bonds between the two molecules;
  - **i** = this bond's rank in a GEOMETRIC order: the signed offset of the
    bond's site midpoint from the COM axis, along the shader's normal
    `(−t.y, t.x)` of `t = b − a` (owner decision: otherwise a strain colour
    can land on the wrong side of the group). Ties by (own site rank,
    partner site ordinal). Every sibling must evaluate the same expression
    so all m lines agree.
  - Atoms mode: no multiplicity (segments are site-to-site), class bits = 0.
- Owner rules for the client: m = 2..3 separate lines; m ≥ 4 one band.

## 3. Data available at the gather point

Per domain workspace (`Sim/data_set/structures/lj_workspace.h`,
`bond_workspace.h`), all built THIS update:

- `lj_data.dom_spatial` — the domain's own LJ sites (≤ 1792 per domain,
  `lj::PER_DOMAIN_LIMIT`), spatially sorted:
  - `to_win_spatial[r]` — own site → H1 window site index;
  - `to_molecule[r]` — `mol_scatter_ref` = {mol_ref (3×3 direction +
    molecule slot in that domain), lj rank, **molecule type** (1 byte)}.
- `lj_data.win_spatial` — the H1 window sites (the domain + a halo):
  `position[w]` (quantized, owner-domain frame), `lj_type_lambda[w]`,
  `molecule_ref[w]` (`mol_lj_ref`: {mol_ref, lj rank, extra byte = **the
  molecule type**, written by the LJ scatter prep — the same value as
  `mol_scatter_ref`'s}).
- `lj_data.win_molecular` (H2 molecule window) — `layout.chunks[h2]`
  (start, length) + `to_win_spatial[chunks[h2].start + rank]` (molecular slot
  → H1 site or NONE). **There is NO reverse map H1 site → h2 / molecular
  slot** (the prep has it only in a temporary shared array), so from a site
  one cannot reach the OTHER sites of its molecule in the window without
  knowing h2. h2 is reachable from a molecule's bond tag through the
  per-window bond dictionary (`BondWorkspace::dict`: tag → h2, CSR buckets,
  a short segment scan).
- `BondWorkspace::pairlist` — the bond packs: per OWN site up to 12 partners
  (10-bit window deltas, 6 per 64-bit word, 2 words). Only resolved partners;
  sorted by delta. A site's pack lists only ITS OWN bonds.
- `BondWorkspace::has_packs` — per-domain producer flag (any pack this update).
- Per domain content (`Domain`): `molecules.position[]` (COM, float2),
  `molecules.orientation[]` (AngleU32; `cos_sin()` = `__sincosf`),
  `molecules.molecule_type_id[]`.
- `BondCatalog` (in the content block of the molecule's HOME domain,
  `Sim/data_set/structures/bond_catalog.h`), the persistent bond storage:
  - `bond_tag[mol]` (u32 identity of the molecule);
  - `mol_to_sites[mol]` = {start row, sites} — a molecule's rows are
    contiguous, row = start + site rank;
  - per row: `partner_count` (u8), `partner_tag[12]` (u32), `partner_ord[12]`
    (u8 = the partner site's rank). A bond = one record in each end's row.
  - **For the gather this data is COLD** (not touched by anything else in the
    snapshot path) — it comes from DRAM.
- Lookup tables (`LookupTables`, device spans): molecule site counts
  (64 types), site relative positions (64 types × 16 sites, `rel_pos_t`
  int16 pair), LJ σ halves (128 types).

Who emits a bond: both halves are resolved; the half with the SMALLER key
(home-domain grid x, y, molecule slot, site rank) emits. Molecules compare
before ranks ⇒ **all bonds of one molecule pair are emitted from the same
molecule A** — but A's sites may be own sites of DIFFERENT domains (a
molecule straddling a domain border), i.e. different blocks.

## 4. Current EMIT structure (the best version so far)

```
bond_emit_kernel: block per domain, 256 threads
  setup_block: 3×3 grids, domain pointers, catalog pointers -> shared
  shared tables: σ halves (128 floats), molecule site counts (64 bytes)
  block_exclusive_prefix_scan over own sites r (thread t handles r = t, t+256, ...):
    value pass:  walk_site(r) -> count of emitted bonds
    write pass:  walk_site(r, emit):
      for each pack partner w of site r whose key is larger (this half emits):
        a, b   = COMs (Molecules) | window positions (Atoms)
        packed = strain_of(...)                               // cheap
               | (molecules_mode ? multiplicity_of(...) : 0)  // the cost
```

`multiplicity_of` (per emitted bond, inline):

```cpp
const int type_a = e.own_ref.get_additional_data();   // free (rides the ref)
const int type_b = e.p_ref.get_additional_data();     // free
const int n_b = sh_site_count[type_b];
if (n_b == 1 && sh_site_count[type_a] == 1) return 0; // single-site pair: m = 1

cat_a = catalogs[A.dir]; cat_b = catalogs[B.dir];
tag_b = cat_b->bond_tag[mol_b];                        // cold load
rows  = cat_a->mol_to_sites[mol_a];                    // cold load
// pass 1 — m: every record of every row of A with partner_tag == tag_b
for k in rows: for s < partner_count[row]: m += (tag == tag_b && ord < n_b)
if (m <= 1) return 0;
// pass 2 — i: geometric rank among siblings
cs_a = orientation[mol_a].cos_sin(); cs_b = orientation[mol_b].cos_sin();
side(rank, ord) = dot(nrm, R_a·rel(type_a, rank) + R_b·rel(type_b, ord))
for every sibling record: i += side(sibling) < side(self) (ties by (rank, ord))
return class_bits(m, i);
```

So EVERY bond of an m-fold pair repeats the full scan of A's rows and the
geometry of all siblings — O(m²) per pair, all on cold data.

## 5. Constraints

- **Observer**: the gather writes only snapshot arrays (writing an
  intra-update workspace scratch field is acceptable; nothing may persist
  across updates). Physics/prep kernels should not grow for rendering (the
  owner accepted +1 % on the fused resolve for `has_packs`, measured).
- **Determinism**: the packed words must repeat bit-exactly for the same
  state (a test checks two paused refreshes). No float atomics; no
  arrival-order dependence.
- **VRAM**: workspace is allocated for ALL active slots (up to 8192 × 2
  layers on a 12 GB laptop GPU — a past lesson: 13.7 GB requested); a
  per-row byte plane would be 1792 × 12 = 21 KB per domain (+86 MB at 4096
  slots, +350 MB at 8192 × 2). The snapshot buffer is sized to the VIEWED
  slots only.
- **Shared memory**: keep the per-block total under ~20 KB (owner: more will
  likely cost occupancy).
- **Measurement discipline**: kernel performance only by Nsight Compute
  `gpu__time_duration`, ≥ 4 runs per point, runs strictly sequential (never
  overlap builds/measurements).
- Build: VS2022 MSBuild (`C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe LJPartSim.sln /p:Configuration=Release /p:Platform=x64`);
  after editing a `.cuh` touch `Sim/visual/snapshot/snapshot_publisher.cu`
  (MSBuild does not track header dependencies).

## 6. Bench scenes and how to measure

From `x64/Release`:

```
ncu --profile-from-start off -k regex:bond_emit_kernel --metrics gpu__time_duration.sum --csv SimTests.exe ncubond <sites> 5 <mode> <bonds>
```

(`ncu.exe` directly: `C:\Program Files\NVIDIA Corporation\Nsight Compute 2025.4.1\target\windows-desktop-win7-x64\ncu.exe`;
the `.bat` wrapper mangles `|` in regexes.) 4 runs × 5 updates = 20 samples.

- **water**: `ncubond 500000 5 <mode> 1` — bond lattice of single-site water,
  471 040 molecules, 1 326 080 bonds (~2.8 per molecule). Multiplicity is
  impossible (single-site pairs) — the early exit.
- **dimers**: `ncubond 480000 5 <mode> 2` — 12 cold blocks of 100 × 200
  two-site dimers (240 000 molecules, 715 200 bonds); dimer (i, j) is
  double-bonded to (i, j+1) (0–0 and 1–1) and single-bonded to (i+1, j)
  (site 1 – site 0): 2/3 of the bonds sit in m = 2 pairs.
- `<mode>`: 0 = Molecules, 1 = Atoms. One layer.

Both scenes are an EXTREME zoom-out (~1900 viewed domains, ~2300 × 2300
world units); the cost is proportional to the visible bonds. At a working
zoom (~300 × 300 units, ~64 viewed slots) it is ~15× smaller.

Correctness gate: `SimTests.exe bondvis` (62 checks; must stay 62/0) — m per
pair, indices exactly 0..m−1, line i carries the strain of the i-th bond
along the normal (cross-checked against Atoms-mode segments), Atoms class 0,
packed words repeat bit-exactly on a paused refresh, a double-bond ladder
across a domain seam, 2/3/4-bond pairs of the shipped "Dimer". Also
`SimTests.exe smoke` and `golden check d0_star|mech_tunnel|react_energy`.

## 7. Measurements

### 7.1 Every version (medians, µs, `bond_emit_kernel`, 20 samples each)

| version | water M | water A | dimers M | dimers A |
|---|---|---|---|---|
| original (packed = 0) | 97.9 | 88.3 | 54.7 | 51.0 |
| v1: strain via global σ lookup + eager geometry | 152.6 | 125.4 | 228.7 | 94.7 |
| v2: shared σ table + geometry only when m > 1 | 138.9 | 117.7 | 208.6 | 75.9 |
| v3: m once per SITE (shared slice) + `__noinline__` class function | 189.2 | 125.2 | 246.1 | 94.7 |
| **v4: v2 + both molecule types from the site refs, site counts in shared (CURRENT)** | **130.2** | **119.4** | **202.2** | **76.2** |
| v4 + `__launch_bounds__(256, 6)` | 211.8 | 199.8 | 232.6 | 108.3 |
| v4 + `__launch_bounds__(256, 5)` | 166.7 | 157.2 | 203.5 | 87.9 |

(M = Molecules mode, A = Atoms mode.)

### 7.2 Cost decomposition (temporary variants of v2, Molecules mode)

| variant | dimers M | water M |
|---|---|---|
| 0: no packed (setup incl. new shared tables) | 53.8 | 91.6 |
| 1: + strain | 68.1 (+14) | 99.5 (+8) |
| 2: + m (types, partner tag, A's rows scan) | 157.1 (+89) | — |
| 3: + geometric i (= v2) | 208.9 (+52) | 140.0 (+41: the old early exit's two cold type loads) |

### 7.3 Nsight Compute full report, dimers M, original vs v2

| metric | original | v2 |
|---|---|---|
| duration | 54.8 µs | 214.9 µs |
| registers / thread | 32 | 64 |
| block limit by registers | 8 | 4 |
| achieved occupancy | 92.7 % | 63 % |
| active threads per warp | 27.8 | 18.2 |
| executed instructions | 9.44 M | 29.9 M |
| global load requests | 344 K | 2.00 M |
| global load sectors | 1.84 M | 11.3 M |
| L2 read sectors | 0.42 M | 1.88 M |
| DRAM read | 11.9 MB | 40.9 MB |
| local (spill) sectors ld / st | 0 / 0 | 194 K / 194 K |
| L1 hit / L2 hit | 78 % / 65 % | 80 % / 56 % |

Warp-stall sampling (all samples): original 5.2 K, v2 21.5 K:
- `long_scoreboard` (waiting on global/local loads) 1.9 K → 9.6 K (45 % of v2);
- `barrier` 1.4 K → 5.9 K (28 % of v2) — the block scan's `__syncthreads`:
  threads whose site has multi-site bonds do far more work, the block waits
  for the slowest (load imbalance; also 18 of 32 lanes active);
- `wait` 0.7 K → 2.9 K.
Hottest SASS (v2): the scan barrier store (20.6 % of samples, `stall_barrier`),
then the catalog tag/ord compare loop (`stall_long_sb`). The heaviest
loads by sectors are scattered u16/u8 loads (types, chunk fields) and the
catalog rows — practically uncoalesced (one site per thread, random rows).
(No `-lineinfo` in Release: the SASS↔source mapping is by hand.)

After v4 the type loads are gone; the remaining water-M excess over
"strain only" (130.2 vs 99.5) is the REGISTER footprint of the inlined
multiplicity code (64 registers, occupancy 63 %) — even though no water
bond executes it.

## 8. What was tried and why it failed

1. **Shared σ table** (v1 → v2): −14 µs (water M). Kept.
2. **Geometry only when m > 1** (v1 → v2): −20 µs (dimers M). Kept.
3. **m once per site** (v3): before walking a site, scan A's rows once for
   the site's own row slots, m per slot into a 3 KB shared slice; a bond then
   finds its slot by the partner tag. Worse everywhere: every site (even
   water's) reads its catalog row (cold) — no cheaper than the per-bond
   early exit it replaced; the out-of-line `__noinline__` class function
   raised the kernel to 80 registers (call ABI) and hurt the Atoms path too.
   Reverted.
4. **Types from the refs** (v4): the molecule types of BOTH ends ride the
   site refs the walk already holds (`mol_scatter_ref` / window
   `molecule_ref` extra byte); site counts in a 64-byte shared table ⇒ a
   single-site pair exits with no global load. −9 µs water M, −6 µs dimers
   M. Kept (current).
5. **Register cap** (`__launch_bounds__` min blocks 6 / 5): spills of
   104–144 B on the MAIN path — everything slower (water A 119 → 157–200).
   Reverted.

Not tried / ruled out so far:
- **Sibling positions from the window** instead of rotating the site
  layouts (owner's suggestion: the window was made for this). Blocked by the
  missing site → h2 map (§3); via the bond dictionary it costs two bucket
  scans per bond (A's tag and B's tag) — not obviously cheaper than the
  current two orientation loads + L1-resident layout table. A persistent
  site → molecular-slot plane in the LJ prep would solve it but grows a
  physics prep kernel and its memory for a render need.
- **Ordering by catalog instead of geometry**: −52 µs on dimers M, but
  rejected (the strain colour would land on arbitrary lines).

## 9. Open directions (ideas, unmeasured)

1. **Separate multiplicity kernel + per-domain flag.** EMIT stays light
   (strain only: ~v2 variant 1 ≈ 99.5 water M / 68 dimers M) and votes a
   per-domain flag "some emitted bond has a multi-site end" (both types are
   free in EMIT). A second kernel runs the same walk ONLY for flagged
   domains and patches the class bits of the already-written segments
   (same block-scan offsets). Water / Atoms recover fully (~5 µs early exit);
   dimers pay a second walk (~40 µs) + the multiplicity work — likely no
   win for them.
2. **Once per molecule PAIR**, not per bond: e.g. only the sibling with the
   smallest (rank, ord) computes m and the full order and publishes (m, i)
   for all siblings — needs a place to publish keyed by the sibling bond
   (a sibling's segment index is known only to the block emitting it;
   siblings may be in other blocks). A per-viewed-slot scratch in the
   snapshot buffer, keyed by (home row, slot), with a second pass reading
   it, would work; memory and the extra pass are the cost.
3. **Precompute per molecule** in a small kernel over the viewed domains'
   multi-site bonded molecules (catalog rows read once, coalesced per
   molecule), writing (m, i) per (row, slot) into a viewed-slot scratch;
   EMIT then reads one byte per bond (it still needs the bond's slot: the
   record whose (partner_tag, partner_ord) matches — one partner-tag load).
4. **Zoom gating**: skip multiplicity when the viewport is so large that the
   lines are sub-pixel (host-side, free; the gather time then depends on the
   zoom).
5. **Reduce load imbalance / divergence**: e.g. a warp-cooperative walk (a
   warp per site group) instead of one thread per site, so multi-site pairs
   do not stall the whole block at the scan barriers.

The owner's current preference (2026-10-23): look for a better structural
solution before accepting v4.

## 10. v5 — the split EMIT + warm pack siblings (2026-10-23, measured)

What was built (`bond_gather_operation.cuh`, `snapshot_publisher.cu`,
`snapshot.h`/`snapshot_buffer.*`):

1. **The vote.** COUNT (types free in the walk) votes a per-viewed-slot flag
   `SnapshotBondLayer::multi[slot]` (block `__syncthreads_or`, Molecules mode
   only; pre-zeroed per publish): "some emitted bond has a multi-site end".
2. **The split.** `bond_emit_kernel<FULL>` — TWO launches, a slot served by
   exactly one, routed in `setup_block` before any pointer load (a
   routed-away block costs one int read): `<false>` = LIGHT (strain only,
   40 registers, no spill) on the unvoted slots (all slots in Atoms mode —
   launched alone there); `<true>` = FULL (strain + multiplicity, 64
   registers, 20 B spill) on the voted slots only. The multiplicity code's
   register footprint never taxes a water-like or Atoms slot.
3. **Warm siblings.** FULL builds a per-block shared map `sh_site_of_row[home
   row] = own site r` (3.5 KB, rows of LOCAL molecules, no atomics — a rank is
   unique in its molecule; row = `mol_to_sites.start + rank`). For an
   emitting molecule A that is local and COMPLETE in the block (all `n_a`
   rows mapped), the siblings of (A, B) are the pack partners of A's sites
   whose window `molecule_ref` is B — ONE pass computes m and i (geometry
   set up first). m counts RESOLVED bonds (= the lines drawn); the window
   partner is real, no tag-collision phantoms. A straddling or foreign A
   takes the catalog fallback (the old v4 code) — the split is per PAIR, so
   the two sources never disagree inside one pair.

Measurements (medians, µs, 20 samples: 4 runs × 5 updates, `ncu`
`gpu__time_duration`), the same scenes as §6:

| scene | COUNT | emit light | emit full | **EMIT Σ** | v4 | Δ |
|---|---|---|---|---|---|---|
| water M | 45.4 | 99.5 | 7.3 (empty) | **106.8** | 130.2 | **−23** |
| water A | 42.0 | 90.6 | — | **90.6** | 119.4 | **−29** |
| dimers M | 39.4 | 9.2 (empty) | 190.6 | **199.8** | 202.2 | −2 |
| dimers A | 35.7 | 60.8 | — | **60.8** | 76.2 | **−15** |

Intermediate (v5a: two sibling passes, the route checked after the pointer
setup): dimers M full 210.1 + light 12.9; water M full-empty 12.4 — the
single pass is −20 on dimers, the early route −5 on an empty launch.

Reading: the split is the structural win — every slot without multiplicity
work pays the §7.2 "strain only" price again. The warm pack path did NOT beat
the catalog (190.6 vs ~190 of v4's single kernel): the "cold DRAM" hypothesis
of §7.3 was wrong at the pair level — a molecule's rows are L1-resident for
its sibling bonds too — and the real per-bond cost is the dependent-load
chain (pack → window ref → compare, or row → tag → compare) plus the
divergence, identical for both sources. That chain is the target of the
next move (§9.5, a warp-cooperative walk). Gates: `bondvis` 62/0, `smoke`
25/25, `golden check d0_star|mech_tunnel|react_energy` BIT-EXACT.

**The 20 B spill — removed (2026-10-23, after the owner's correction that
spills and stack frames are never "small").** First measured: local memory
= 48.9 K LDL + 48.9 K STL requests against 1.68 M global loads (~3 % of
LSU requests, L1-resident). Then located in SASS (`cuobjdump -sass -fun`,
no -lineinfo needed: the `STL`/`LDL` contexts are telling) — none of it
in the per-bond code: (1) the block scan's `inclusive` kept live across
the whole write_out body (STEP 4 → STEP 7); (2) the pack walker's
one-ahead `next_pack` prefetch kept across the visit body; (3) the sign-
extension word of the signed site index `r` for 64-bit addressing of
`partners[p][r]`. Fixes: (1) `block_prefix_scan.cuh` parks the next running
total in a second shared word right at STEP 4 (same value, same syncs —
all users benefit, the physics scans were already spill-free); (2) the
gather walks its two bond packs without the prefetch (`walk_bond_packs` —
an observer needs no latency hiding of the next word); (3) unsigned
indexing. Result: 0 B spill, 0 B stack, 64 registers, local requests 0 / 0;
`bondvis` 62/0; duration 188–192 µs — unchanged, as the 3 % share
predicted, but the kernel is now clean and the method is recorded.

Spill / stack inventory of the whole build (ptxas, Release, 2026-10-23),
measured where it matters (`ncu` local vs global LSU requests, `ncubond`
scenes, NOT fixed — physics kernels, owner's call):
- `BondResolveFusedOperation`: 160 B stack, 90 regs — the row-staging
  arrays (`st_tag/st_ord/keep_tag/keep_ord/sorted_deltas[12]`, dynamic
  indices) were LOCAL memory: local requests = **28 %** of LSU on dimers
  (465 K vs 1.15 M global), **39 %** on water (1.53 M vs 2.35 M global;
  6.0 M local sectors) in a 400 µs kernel. **FIXED (owner's go, 2026-10-23):
  the row stage moved to SHARED, slot-major (`[slot][lane]`, lane-consecutive
  words), the kept row compacting IN PLACE over the staged one (the keep
  index never exceeds the slot being read — stable compaction), 3 planes ×
  12 × 256 = 21 KB dynamic shared.** Result: 0 B stack, 0 B spill, 90 → 80
  registers (register occupancy limit 2 → 3 blocks/SM; shared limit 4),
  local requests 0 / 0; resolve **dimers 201.9 → 178.0 µs (−12 %), water
  399.6 → 373.6 µs (−6.5 %)** (medians of 20); `bondvis` 62/0, `smoke`
  25/25, `golden check d0_star|mech_tunnel|react_energy` BIT-EXACT (the
  catalog bytes are unchanged by construction — same values, same order).
- `BondInteractionOperation` (the bond FORCE kernel, narrow loop): 8 B
  stack + **16/12 B spill**, 40 regs — local = 17 % of LSU on dimers,
  10 % on water (a large SHARE only because the kernel's global traffic is
  small — everything is staged in shared). **FIXED (2026-10-23):** SASS
  showed the spilled values were the two outer-loop invariants
  `dom_lj_count` / `dom_idx_end` — under the 40-register cap
  (`MIN_BLOCKS_PER_SM = 3`) ptxas evicts the cheapest long-lived scalars
  and reloads them every iteration; folding them into one invariant only
  moved the eviction. They now live in a 2-int shared slot re-read through
  a `volatile` view each iteration (an LDS, no register, no hoist). Result:
  0 B stack / 0 B spill at the same 40 registers (occupancy kept), local
  requests 0 / 0; duration **dimers 218.5 → 215.2 µs (−1.5 %), water
  310.6 → 303.6 µs (−2.3 %)** (medians of 40 narrow-loop launches);
  `bondvis` 62/0, `smoke` 25/25, `golden` ×3 BIT-EXACT.
- Untouched, smaller: `meter_finalize_kernel` 224 B (one block per layer —
  irrelevant), `collision_tail_book_kernel` 72 B, `BondFormationNotes` 64 B,
  `BondMutualApply` 64 B, `BuildLJScatter` 48 B (`v_chunk/v_ljidx/v_placed`),
  `mech_body_resolve` 32 B, `BuildWcaList` 24 B, `mech_registry_refresh` 16 B.
- Clean: `bond_count_kernel`, `bond_emit_kernel<0>`, the scan users
  (`BuildLJOffsets`, `BondDictionaryBuild`, `prefix_sum_kernel`).

### 10.1–10.4 The four structures tried after v5 (2026-10-23, all reverted)

All on `dimers M` (the only scene where multiplicity work exists), the
FULL kernel only (COUNT / light unchanged in every variant), `ncu`
`gpu__time_duration` medians; the resolve where it was touched. v5 FULL =
**190.6 µs** for reference; the light walk alone on the same bonds (dimers A)
= 61 µs.

| # | structure | FULL µs | DRAM | notes |
|---|---|---|---|---|
| 10.1 | a WARP per local molecule: lanes decode the molecule's pack entries in parallel, group by partner (shared), rank; plane (j, r) in shared (21 KB) read by the walk | **839** (max 1724) | — | 27 KB smem, 76 regs. Underloaded warps = 32× FEWER chains in flight (24 molecules/SM vs 768 bonds/SM); the latency is no longer hidden |
| 10.2 | the RESOLVE'S SORT RECEIPT (`pack_slot[r]`, 4 bits per pack position = the catalog slot, 8 B/site in `BondWorkspace`) + a thread per home molecule over its CONTIGUOUS catalog block → plane (row, s) in shared; the walk addresses it (r, j) → (row, s) | 578 naive; **466** with the records staged in registers and one pass per pair | 54–61 MB | resolve **+2.3 %** dimers / **+6.8 %** water (1.3 M sites × 8 B). Without the fallback: 355 µs — the plane path itself is slow: the "molecule-major = streaming" premise is FALSE at the sector level — per-thread scalar row reads 96 B apart across lanes are a gather with low MLP, not a stream; and the per-pair partner lookup (tag → dictionary → h2 → pose, 6–7 dependent gathers) is the longer chain |
| 10.3 | 10.2 + a block-cooperative COALESCED stage of the catalog span into shared (chunks of 256 rows, 15.6 KB; `__syncthreads_count` finds the chunk's molecule count) | **871** | 61 MB | 38 KB smem (2 blocks/SM). The stage made the catalog read a true stream, but two barriers per chunk make the block wait for the longest dictionary/pose chain of the chunk at 128 active threads. The per-pair partner lookup, not the catalog, is the wall |
| 10.4 | a SIBLING TABLE by SEGMENT INDEX on the walk itself: every emitted bond of a complete home molecule leaves {partner raw, side} in shared at its scan address (the side from the two window positions the strain already loads); completeness once per molecule (phase 0.5, thread per molecule: h2 → span → `to_win_spatial` → `own_of_win`); phase 3 a thread per complete molecule ranks its sites' entries (ranges via per-site bases) and ORs the class into the segments | **247** (first form, per-site completeness twice: 280) | **23 MB** | 29 KB smem, 80 regs. 24.1 M warp-instructions vs light's 9.6 M at half the occupancy; stall ratios per instruction IDENTICAL to light's (barrier ≈ 9–11, long scoreboard ≈ 9–12 — the block scan's barriers dominate both). Without the fallback: **179 µs** (18.9 M instr) — the table itself is PARITY with v5; the catalog fallback on straddlers (~1 in 4 bonds of 3.5-unit dimers on a 75-unit grid) adds ~70 |

The `own_of_win` arithmetic used by 10.1/10.4 is verified and worth keeping
in mind: the inner window chunks ARE the domain chunks with the same rank
(`4_build_domain_spatial_indices` writes `w = win_start[wc] + rank`,
`r = dom_start[dc] + rank`; the domain histogram is the window histogram
filtered by `!is_outer_chunk`, `1_build_lj_histograms` STAGE 2.5), so
`r = dom_start[dc] + (w − win_start[wc])` with `dc` from `chunk_idx[w]` —
one byte read plus two 400 B shared tables, no stored inverse map needed.

Measurement note: `ncu --kernel-name-base demangled` is required for a
`-k regex:` over `generic_kernel<…Operation>` names (the default base is the
bare function name, `generic_kernel`); the demangled template argument prints
as `bond_emit_kernel<(bool)1>`. PowerShell's `>` writes the CSV as UTF-16.

### 10.5 Reading, and the one door left

Three independent data sources (packs, catalog, a scan-indexed table) and
four execution shapes (per bond, per warp-molecule, per thread-molecule,
per site + per molecule) converge: on this scene (m, i) costs ~100–130 µs
over the light walk however it is organised, because for m = 2 the
relational work per bond is already as small as the fixed per-bond / per-
molecule bookkeeping that finds it. v5's wins (water −23, Atoms −15…−29)
stand; dimers stay at ~190 for the full kernel at the extreme zoom (~13 at
a working zoom).

The one door below that is a CONTRACT change (owner: deferred): replace
(m, i) by the bond's own perpendicular OFFSET from the COM axis in `packed`
bits 0–14 (signed, 1/64 unit): computed from the two window positions the
strain already loads (`cross(t, mid − a) / |t|`, zero extra loads), no
sibling search at all — the expected FULL cost is the light kernel's; the
client draws each line at `a + normal · offset` (lines sit where the bonds
are; the m ≥ 4 band rule becomes a client-side density choice; coincident
offsets overlap). `bondvis`'s multiplicity gates would become one exact
host-mirror gate on the offset.

## 11. Files

- `Sim/visual/snapshot/bond_gather_operation.cuh` — COUNT (+ the vote),
  the split EMIT, strain, multiplicity (the accepted v5 code).
- `Sim/visual/snapshot/snapshot.h` — `bond_packing` (bit layout, strain/class
  encoders), `BondVisualSegment`, `SnapshotBondLayer`.
- `Sim/visual/snapshot/snapshot_publisher.cu` — the launches.
- `Sim/core/common/block_prefix_scan.cuh` — the block scan used by both kernels.
- `Sim/physics/lj/pairlist/pairlist_walk.cuh` — the pack walker.
- `Sim/data_set/structures/{lj_workspace.h, bond_workspace.h, bond_catalog.h}`.
- `Sim/physics/lj/prep/3_build_lj_scatter_operation.cuh` — where the window
  refs (with the molecule type) are written.
- `SimTests/scenarios/bondvis_test.cu` — the correctness gate;
  `SimTests/bench/throughput_bench.cu` — `ncubond` (the dimer scene:
  `RunNcuBondDimerScenario`).
