# Bond Links — Implementation Worklog

*Companion to `docs/bond_links_design.md` (the design; general direction, not
carved in stone) and the owner's physics doc (`Bond_связи_2.md`). This file
records what was actually DONE and the key decisions made along the way.
Work mode: collaborative, step-by-step; steps are defined by the OWNER (they
are not listed in the design docs), each step starts only on owner's go.*

Started: 2026-07-16. Design branch `claude/musing-saha-bdc6ff` merged into
master at start (`4d52aa0`); all work happens in master.

---

## Key decisions

*(engine/design decisions made during implementation — deltas against the
design doc land here AND get folded back into the design doc when structural)*

- **KD-1 (2026-07-16, owner): BondCatalog = STATIC per-SITE rows, not
  per-molecule CSR.** `[LJ_PER_DOMAIN_LIMIT][BOND_PER_SITE_LIMIT]` SoA planes
  (partner_tag u32 + partner_ord u8 = 5 B/record) + `partner_count[site]` u8.
  The capacity contract is per SITE — that is the level where the layout is
  static. own_ord dissolves (row's site ordinal by construction); the
  materialized {start,length} link array dissolves (molecule -> first-row =
  prefix over lj_counts[type] in canonical order — pure function of sorted
  content, transient). Row edits are local (canonical prefix + zero tail,
  count authoritative); migration package = sites(type) × LIMIT rows (size
  fixed by type); rescatter moves rows by the SAME permutation as molecules.
  ~107 KB/domain worst (was 137 CSR). DELTA vs design doc §2 ("CSR blocks,
  offsets = prefix sums over capacities") — fold back into the doc when the
  storage step lands.
- **KD-2 (2026-07-16, owner): the mol <-> row mappings are ROOT data in
  BondCatalog, not workspace transients.** Owner's formulation: "we paged
  the domain out — lost all bonds (Domain = ROM, DomainWorkspace = RAM)" — without
  the mappings the record planes are unreadable garbage, so the addressing
  lives with the data. `Chunk mol_to_sites[molecules::PER_DOMAIN_LIMIT]`
  (start = first row, length = site count) + `Chunk site_to_mol
  [lj::PER_DOMAIN_LIMIT]` (Chunk reused as a generic u16|u16 pair: molecule
  index + site rank). Supporting cases: spawn/remove edit content OUTSIDE the
  update ring, worldgen stage-1 static bonds stamp on the load thread (no
  prep has run), saves become self-contained. Maintenance contract: the same
  passes that reorder/edit content maintain the mappings (prep rescatter
  rebuilds wholesale — the rebuild cost exists under ANY placement).
  +15 KB/domain -> worst persistent ~122 KB.
- **KD-3 (2026-07-16, owner): row mutation frame — atomics allowed, canonical
  bytes deferred to the boundary.** (1) add = atomic on the row count + write;
  remove = shift the ≤11-element tail — contention on a row is near zero, an
  atomic is the right tool there, no aggregation machinery. (2) Determinism
  note: the atomic itself is harmless — bytes become history-dependent only
  with MULTIPLE writers per row per phase (formation via one-sided
  half-records is naturally single-writer). (3) The reconciliation, when
  multi-writer mutations appear: a DEFERRED canonicalization hook in the bond
  row scatter — rows are register-resident there anyway, an insertion sort of
  ≤12 elements by (tag, ord) costs nothing, and prep runs in BOTH ring
  transitions (Settle + TrailingSettle), so every OBSERVABLE state (save,
  dump, determinism cmp, paging) sees canonical bytes: "dirty inside the
  update, canonical at the boundary". Not built until needed. (4) The judge:
  the determinism dump/cmp gate extends over the bond section as soon as it
  carries live bytes — bonds aim to be in the D1 bit-exactness scope from day
  one (unlike the other gated features, Phase F class).

## Standing markers (from the design doc, watched here)

- **WallList builder** — CLOSED 2026-07-17 (session #4): owner — "I seem to have
  already said everything I knew, no new ideas"; design freely within
  docs/bond_dynamics_plan.md (one pass over Verlet, r-only, bonds included).
- **Formation placement** — RESOLVED 2026-07-17 (session #3): both
  formation and rupture live in the Stage bond block (design doc §4).
- **Rupture methodology** — RESOLVED 2026-07-17 (session #4, owner):
  FUSED kernel (prune + formation-confirm + sort + pack emission in one,
  the LJI dom-site skeleton); details in docs/bond_dynamics_plan.md.

---

## Log

### 2026-07-16 — session start

- Design branch `claude/musing-saha-bdc6ff` (4 commits: three-list scheme
  final, constants + capacity contract, sparse-Domain / packed-workspace,
  consistency sweep) merged into master (`4d52aa0`).
- This worklog created.

### 2026-07-16 — step 1: bond/WCA config

- `Sim/core/configs/bond_wca_config.h` created (namespace
  `particle_craft::core::config::bondwca`, registered in vcxproj + filters
  under `core\configs`): the two key named constants of the §2 capacity
  contract — `WALL_PARTNERS_LIMIT = 18`, `BOND_PER_SITE_LIMIT = 12`.

### 2026-07-16 — step 2: BondSettings master switch

- Rationale (owner): bond data volumes are LARGE — a bond-free world must not
  pay for them. Later, when enabled at init, bond structures attach to
  DomainAccessor / DomainWorkspaceAccessor the way CoulombWorkspace already
  does (address computed per feature; Coulomb and Bond may be on
  simultaneously). This step lands only the switch itself.
- `SimSettingsStructures.sdef`: `STRUCT(BondSettings, FIELD(int, enabled))`,
  appended LAST in `SimPhysicsSettings` (the additive-layout convention;
  Unity regenerates C# structs from the post-build-copied .sdef via
  SharedStructGenerator, default 0 = disabled).
- `settings_catalog.cpp`: independent `"bonds"` subtree (write + load);
  absence in pre-bond settings.json = disabled — old saves load unchanged.
- Compatibility verified: tests build settings as `SimPhysicsSettings phys{}`
  + named fields (trailing zero-init field is invisible to them). Full
  Rebuild (the .sdef doctrine) + the ENTIRE smoke set PASS (17/17, incl.
  saveload round-trip through settings.json and both determinism gates).

### 2026-07-16 — step 3: bond memory reservation + accessor wiring

Init with `bond.enabled=1` now reserves the bond sections in the igw blocks
and both accessors compute their addresses; disabled worlds are byte-identical
to pre-bond (block sizes unchanged, offsets 0).

- `bond_catalog.h` — `BondCatalog` (empty placeholder): the Domain-side
  PERSISTENT section. Invariant recorded: all-zero bytes MUST read as
  "no bonds" (new domains stamp from a zeroed template; worldgen providers
  never touch the section).
- `bond_workspace.h` — `BondWorkspace` (empty placeholder): the per-slot
  TRANSIENT section, CoulombWorkspace's aux-block sibling.
- `content_layout.h` (NEW, the workspace_layout.h twin for the persistent
  side): `[Domain | BondCatalog?]`, bond section 256-aligned; DISABLED path
  returns exactly `sizeof(Domain)` (save/golden byte-compat). Cross-mode
  loads rejected by the existing PageIO `domain_block_size` guard — no
  content_version bump needed.
- `workspace_layout.h`: aux block is `[DomainWorkspace | Gravity? | Coulomb?
  | Bond?]` — bond LAST so the field offsets never depend on it
  (FieldsController untouched).
- `DomainAccessor` (domain_accessor.cuh): the bare `igw::Accessor<Domain>`
  alias promoted back to a Sim-side struct (same member/method names,
  drop-in) + `m_bond_off` + `bond_catalog(i)`; the library stays generic.
  `DomainWorkspaceAccessor`: + `m_bond_off` + `bond(i)`.
- Plumbing: initializer computes both layouts once (members), overrides
  `WorldDesc.content_block_size`/`aux_block_size`, hands bond offsets to the
  wiring bridge and to `SimulationController` (ctor values — a future
  BondController takes them over, the FieldsController pattern).
- Fallout fixed: the old alias transitively included igw's `accessor.cuh` →
  `domain_offset.h`; eight files used `igw::DomainOffsets` on that free ride —
  each got an honest direct include.
- Full Rebuild + entire smoke set PASS (17/17). NOTE: the ENABLED path has no
  test yet (nothing turns bonds on) — a cap/size/accessor sanity scenario is
  a natural next step.

### 2026-07-16 — step 4: BondCatalog record storage

- **Decision (owner): SoA record storage** — `partner_tag u32[]` +
  `BondOrdPair {u8,u8}[]` = the honest 6 B/record (an AoS {u32,u8,u8} pads to
  8 B; a pack(1) 6-byte record would misalign the u32 tag loads). Same reads,
  less memory. `BondRecord` stays as the VALUE type for whole-record helpers
  (never stored). New `bond_record.h` next to bond_catalog.h.
- **Decision (owner): record capacity is budgeted per LJ SITE, not per
  molecule** — `RECORDS_CAPACITY = lj::PER_DOMAIN_LIMIT × BOND_PER_SITE_LIMIT`
  (numerically the same as the molecule budget today, but guaranteed
  sufficient for multi-site worlds: sites ≤ LJ_LIMIT however molecules
  compose them).
- BondCatalog filled: `Chunk bond_catalog_link[molecules::PER_DOMAIN_LIMIT]`
  (the existing 4-byte {u16 start, u16 length} primitive — reused, no new
  wrapper) + the two SoA record arrays; load-bearing
  `static_assert(RECORDS_CAPACITY <= 65536)` (u16 start reach). Zero Chunk =
  empty block — the all-zero invariant holds by construction.
- Worst-case persistent section now real: ~136 KB/domain (tags 84 + ords 42 +
  links 8 at 1792×12 = 21504 records) — allocated only when bonds enabled.
- Incremental build (touch initializer/controller .cu) + smoke PASS.

### 2026-07-16 — step 5: per-SITE static rows (KD-1, supersedes step 4 layout)

- Owner-driven redesign session: the "deep/2D array" idea lands one level
  below the molecule — at the SITE, where BOND_PER_SITE_LIMIT already lives.
  BondCatalog rewritten: `partner_count[1792]` u8 +
  `partner_tag[1792][12]` u32 + `partner_ord[1792][12]` u8 (~107 KB worst).
  `bond_catalog_link` (Chunk CSR) and `BondOrdPair`/own_ord are GONE;
  `BondRecord` value type = {partner_tag, partner_ord}.
- Row discipline recorded in bond_record.h: live prefix in canonical order,
  count authoritative, freed slots re-zeroed (canonical section bytes →
  bit-exact dumps; the all-zero invariant stays literal); tag != 0 kept only
  as eyeball-debug insurance, not load-bearing.
- partner_count triple duty: resolve reads live prefixes only; formation cap
  gate = one byte compare; future source of the §4b published bond-count.
- Incremental build + smoke PASS (17/17).

### 2026-07-16 — step 6: mol <-> row addressing lands in the catalog (KD-2)

- Discussion arc: transient-mapping proposal (reuse the LJ prep dom-site
  enumeration) REJECTED by the owner — persistent rows must not be keyed by
  another pipeline's intermediate traversal order; then workspace placement
  REJECTED too (KD-2: paging wipes aux — root addressing lives with the
  data).
- `bond_catalog.h`: + `Chunk mol_to_sites[molecules::PER_DOMAIN_LIMIT]`,
  + `Chunk site_to_mol[lj::PER_DOMAIN_LIMIT]` with the maintenance contract
  in the header comment. No new types (BondRowRef dropped — owner chose the
  existing Chunk as the generic u16|u16 pair).
- NOT rebuilt (owner's explicit instruction) — the header compiles with the
  next commanded build.

### 2026-07-16 — bond storage: ncu BEFORE table (plan §6, step 0)

Scene: `SimTests.exe bench water 0.5` (uniform fill, T×5, 44² domains, seed
fixed), SM clock locked 1800 MHz, ncu 2025.4.1 `--nvtx-include
"molecular_preparation/"`, metric `gpu__time_duration.sum`, 4 runs, median
[min..max] µs. Slots: 0–4 Settle/front, 5–9 Settle/back, 10–14
TrailingSettle/front, 15–19 TrailingSettle/back. Reports:
`D:\Docs\Nsight\LjPartSim\water_d0.50__phase-molecular_preparation__prebond__run{1..4}`.

| kernel | Settle/f | Settle/b | Trail/f | Trail/b |
|---|---|---|---|---|
| PrepareTransfer | 22.03 [20.96..22.30] | 18.00 | 18.80 | 15.89 |
| TransferMolecules | 4.06 | 4.06 | 4.06 | 4.13 |
| BuildChunkHistogram | 16.70 | 9.50 | 16.72 | 9.50 |
| ScatterMoleculesByChunks | 118.40 [118.34..118.46] | 53.25 | 118.35 | 53.23 |
| BuildMoleculesIW | 9.22 | 9.14 | 9.20 | 9.20 |

Run-to-run variance < 1% everywhere — the clock lock + fixed seed hold.

### 2026-07-16 — step 7: BOND STORAGE IMPLEMENTED (plan executed end-to-end)

Everything of docs/bond_storage_plan.md landed; all gates green.

**Code:**
- Artifacts (gated by `m_bond_off != 0`, zero cost disabled):
  `old_to_new[]` + `pretransfer_count` (MoleculesWorkspace), `buffer_pos[]`
  (TransferHelper), `arrival_start[]` (MoleculesTransfer) — four one-store
  traces in ScatterMoleculesByChunks / PrepareTransfer / TransferMolecules.
- `physics/bond/` (ns `physics_engine::bond`): `BondTransferExportOperation`
  (leavers' rows+tags -> out-buffer at the molecular buffer positions;
  deterministic position-ordered prefix; per-molecule cap clamp +
  CAP_OVERFLOW_BOND_TRANSFER), `BondRowScatterOperation` (register-staged
  in-place permutation, no atomics; arrivals pulled straight from peer
  out-buffers via the linear correspondence — no import staging; mappings
  rebuilt wholesale; dirty-row-only zeroing per the owner's skip rule),
  `BondPreparationPhase` in BOTH ring transitions after molecules prep.
- `BondCatalog` += `bond_tag[]`; `BondWorkspace` = `BondTransfer` out-buffer;
  `BOND_TRANSFER_ROWS_LIMIT = 256` (named, cheap to raise).
- Worldgen `bondLatticeFill` (factory key `BondLatticeFillStrategyParameters`):
  uniform lattice via the REUSED UniformDomainParticleFiller + tags/bonds/
  mappings in generate_domains — **the hash folds the domain WORLD position**
  (owner catch: template-identical domains must not share a tag set);
  grid-graph static bonds degree <= 4, canonical row order at birth; requires
  bond.enabled (loud init reject via the factory's bond_catalog_off).
- `SimAPI_DebugDumpBonds` ("LBND" v1) through the full API chain.

**Tests (`bondstorage`, 40/40 PASS; also 6/6 under ncu injection):** birth
invariants (mapping inverses, zero tails, global tag uniqueness, mirror
pairing) → 300-update drift with EXACT pair-multiset conservation →
cross-domain migration evidence → paging round-trip → save/load round-trip
(settings.json carries bonds enabled) → determinism ×2 byte-identical LMOL
AND LBND — bonds are in the D1 scope from day one. Plain smoke 17/17
throughout.

**Test lesson (F13-R9 rediscovered):** the settle poll must NOT tick — a
timing-dependent number of make_steps breaks the fixed command schedule and
the determinism section legitimately fails (caught only under ncu's timing
perturbation). Poll = camera post + dump read; the paused owner loop applies
rebuilds by itself.

**ncu AFTER (same rules as BEFORE):**
- Bench scene (water 0.5), bonds DISABLED — deltas vs prebond: all kernels
  within ±3.5% mixed-sign noise; ScatterMoleculesByChunks the only systematic
  one: +0.7..2.7% (~+1 µs on 118) — the predicated old_to_new branch; accepted
  (revisit if the owner objects).
- bondstorage scene (4200 mols, bonds ON): BondTransferExport ~2.4 µs;
  BondRowScatter v1 (full-plane zeroing) was 34 µs → after the dirty-row-only
  zeroing **14.0 µs** (molecular scatter on the same scene: 5.4 µs; remaining
  cost = the serial 2048-element prologue scan + site_to_mol tail — parallel
  scan is the recorded optimization candidate).
- Reports in `D:\Docs\Nsight\LjPartSim\` (prebond / postbond-off /
  bondstorage__phase-bond_preparation__opt, 4 runs each).

**Open tails:** bondstorage in SMOKE_SET — owner's call; multi-site scene
(dumbbells) not exercised; brush-remove path discipline unverified (out of
storage scope, noted in plan §3); KD-1/KD-2 fold-back into design doc §2 —
amendment added this session.

### 2026-07-17 — design session: bond PREPARATION (resolve) — agreed plan

Full agreed detail: **docs/bond_preparation_plan.md** (the context anchor).
Key decisions of the session (all owner's or owner-confirmed):

- **KD-4 naming**: the persistence phase renames to `BondConsolidationPhase`;
  the RESOLVE phase takes the name `BondPreparationPhase`. Consistency vs
  preparation — two separate pipelines, never mixed.
- **KD-5 translation tag→index**: NO global registry (D1 stands) — a
  per-window TAG DICTIONARY (design §3a), the batch GPU hashmap: counting
  sort over the H2 molecule window (histogram→prefix→segment_rank scatter),
  payload = H2 index; collisions are ROUTINE (birthday at 3K/window) —
  disambiguation rule mandatory. Input = the H2 window (owner: use it, it
  has everything; its build MOVES from LJ prep head to molecules prep tail).
- **KD-6 (mol, ord) → H1 site**: RESTORE the deleted `to_win_spatial`
  element array of LjDataH1ByMolH2 (killed as dead in d648ce2 with the
  two-pass kernel) — in the FULL form (owner): molecular histogram counts
  FULL lj_count (spans = dense lj-rank slots), capacity switches WinH1 →
  WinH2::LJ_LIMIT, out-of-window sites carry sentinel 0xFFFF, the scatter
  fill is D1-adapted (slot recorded in stage 1, final index written in
  stage 2). Lookup becomes DIRECT addressing — no scans, no edge cases.
  Consumer check: chunks/total_elements of win_molecular have zero readers
  today; coulomb's part_count/mol_refs untouched.
- **KD-7 packs**: BondPairList = BasicPairList<12, dom LJ_LIMIT> — the 4th
  client of the pairlist family (walker+writer reuse); 10-bit deltas are
  VALID by the owner's argument: the future 2.0σ cut keeps bond reach
  (~9 Å) under the LJ reach (12.5 Å) that already lives with 10-bit deltas;
  same 0.33 density ceiling, nothing new. Until rupture exists an
  unencodable delta = routine MISS (silent skip, one class with
  out-of-window and paging: "the subscriber is unavailable — call back later");
  WITH rupture it becomes impossible → deferred requirement: loud
  BOND_DELTA_OVERFLOW gpu_log marker replaces the skip.
- liq₈ per pair (called s₈ at the time of this record; renamed+inverted
  2026-07-17, liq = 1−s): later (precompute; maybe straight into shared if the
  consumer is single). Splitter/Wall/LJ lists: phase-2, the WallList
  builder question goes to the owner FIRST (standing marker).

### 2026-07-16 — design session: the bond row scatter (agreed, not built)

Mechanism = a SIBLING of `ScatterMoleculesByChunksOperation` (one block per
domain, register-staged in-place permutation, 1x read + 1x write — the
memory-bound optimum; the molecule kernel's tracked-table side effect is the
precedent for "the sort maintains dependent structures"):

1. The molecule scatter additionally publishes `old_to_new[mol]` u16 to the
   workspace (one extra store in its Phase 2b — free on a memory-bound
   kernel).
2. New `mol_to_sites` = exclusive scan over `lj_counts[type]` in the NEW
   molecule order. Can be fused into BuildChunkHistogram (a second per-chunk
   sites histogram + fused offsets) — but the LAST MILE (per-molecule bases
   inside a chunk) exists only after Phase 2a ranking, so the finalization
   sits after the molecule scatter either way (36 segment mini-scans or one
   2048-element scan in the bond kernel prologue, held in shared ~8 KB;
   choice is a measurement detail).
3. Row pass is PER-ROW (not per-molecule): ~4 rows/thread x 61 B — uniform
   staging regardless of molecule composition. src owner from OLD
   `site_to_mol[r]` (old `mol_to_sites` is not needed at all);
   `leave_flags[owner]` -> the row dies with its molecule; dst =
   new_base[old_to_new[owner]] + rank.
4. Write-back: rows from registers + `site_to_mol[dst] = {new mol, rank}`
   inline; epilogue commits `mol_to_sites` from shared and zeroes the tail
   [total_sites_new, SITE_ROWS).
5. Row CONTENT is sort-invariant (tags/ords are stable identities) — no
   intra-row re-sort during the move (the KD-3 canonicalization hook, if ever
   enabled, rides this staging for free).
6. Empty rows (count == 0, ~90% typical): skip the read/staging entirely;
   dst must still END zero — with the old `partner_count[]` staged in shared
   (1.75 KB), zero-writes are skipped too when the dst bytes are already
   zero (sparse worlds touch almost nothing).
7. NO atomics anywhere (dst is fully determined) — cleaner than the molecule
   kernel; bijection -> race-free; D1-canonical by construction. Gated by
   bond.enabled: disabled worlds launch nothing (bit-exact dormancy).

### 2026-07-17 — preparation package, steps 1–2 EXECUTED (rename + H2 move)

**Step 1 (rename)**: `BondPreparationPhase` → `BondConsolidationPhase`
(file `bond_preparation_phase.cuh` → `bond_consolidation_phase.cuh`, NVTX
`"bond_preparation"` → `"bond_consolidation"`, both WSM call sites A2/E2,
vcxproj + filters). WSM was the only code consumer. Full smoke PASS.

**Step 2 (H2 window build moves home)**: `BuildMolWindowRefsOperation`
moved from the LJ prep head into molecules prep as a 4th pipeline —
`physics/molecules/prep/4_molecules_window_refs_pipeline.cuh`
(`WindowRefsPipeline`, mirrors the one-op IWBuildPipeline shape) + op file
`build_mol_window_refs_operation.cuh` (namespace
`molecules::preparation::mol_refs`; kernel body byte-identical, only the
header comment updated). Wired into BOTH `PreparationPhase::execute`
overloads after IWBuildPipeline → runs 2×/update now (Settle +
TrailingSettle; was 1× in Prepare). Freshness after the trailing sort is
the point (bond consolidation E2 and future consumers see current refs).
LJ prep pipeline shrinks to 6 kernels.

**Consumer grep for `win_molecular` (full list, 2026-07-17):**
- `mol_refs[]` READERS: `3_build_lj_scatter_operation.cuh:83` (LJ prep,
  Prepare — after Settle, fresh), `coulomb_charge_sites.cuh:103,168`
  (fields Stage — after Settle, fresh). Comment there updated to name the
  molecules-prep tail as the producer.
- `layout.part_count` READER: `coulomb_charge_sites.cuh:96` (count of
  window molecules — still written by BuildLJHistograms, unchanged).
- `layout.chunks[]` / `layout.total_elements`: writers only (histograms/
  offsets), ZERO readers — free for the §2 full-form re-purpose.
- Timing safety: nothing between molecules prep and the old build site
  mutates the molecule layout (MechRefresh only reads); paused refresh =
  begin_update runs Settle → refs fresh on the pause path too. The
  TrailingSettle overwrite is safe: all readers live in Prepare/Stage.

Both steps: full smoke PASS (18/18) including determinism ×3 + bondstorage.

### 2026-07-17 — preparation package, step 3 EXECUTED (to_win_spatial, full form)

Exactly per plan §2 (all four deltas):
1. `BuildLJHistograms`: molecular histogram now writes the FULL clamped site
   count `n_sites` (the placed-count accumulator deleted — the kernel got
   simpler); phantom → 0 unchanged; spatial histogram keeps placed semantics.
2. `BuildLJOffsets`: molecular prefix cap `WinH1::LJ_LIMIT` →
   `WinH2::LJ_LIMIT`; the same launch now also strided-fills
   `to_win_spatial[]` with the sentinel (separate launch = the global
   barrier before the scatter touches it).
3. `LjDataH1ByMolH2` (lj_workspace.h) regained
   `uint16_t to_win_spatial[WinH2::LJ_LIMIT]` + named
   `TO_WIN_SPATIAL_NONE = 0xFFFF` + static_assert (LJ_LIMIT < 0xFFFF keeps
   the sentinel outside the valid range). Workspace grows ~9.6 KB/slot.
4. `BuildLJScatter`, D1-adapted fill: new shared
   `sh_molecular_to_spatial` u16[WinH1::LJ_LIMIT] (+6144 B: 19784 → 25928 B
   measured by the shmem gate, prediction exact), sentinel-initialized in
   STAGE 0 (overflow-dropped reservations leave gaps — an unwritten backref
   must never index a global write); STAGE 1 records
   `slot = win_molecular.chunks[h2].start + lj_rank` per placed site with a
   `slot < WinH2::LJ_LIMIT` guard (the prefix cap leaves truncated spans
   with honest UNCAPPED starts — checked base_prefix_sum.cuh); STAGE 2
   writes `to_win_spatial[slot] = seg_start + rank` (canonical final index,
   one writer per slot, D1-clean); the corrupt-overflow identity path maps
   its slot to the identity index.

Build: FULL Rebuild (workspace struct size changed — the coulomb-near
lesson). Gates: full smoke PASS 18/18, determinism in-process ×2 + layout +
cross-process cmp all BIT-EXACT, energymeter observer-invisibility green
(trajectories untouched — the fill only writes the new array).

### 2026-07-17 — preparation package, steps 4–6 EXECUTED (dictionary, packs, gates)

**Step 4 (tag dictionary, plan §3):**
- `BOND_DICT_BUCKETS = 2048` (bondwca, power-of-two static_assert — the mask
  IS the hash).
- `BondWorkspace` += `BondDictionary` (CSR: `bucket_start[2049]` u16 with the
  total as the sentinel entry, `entry_tag[4864]` u32, `entry_mol[4864]` u16 —
  payload = H2 window molecule index; ~33 KB/slot).
- `physics/bond/resolve/0_bond_dictionary_build_operation.cuh`
  (`bond::resolve`): one block/domain over H2 window molecules; tag gather =
  own/peer catalog `bond_tag` via `mol_refs[h2]` (the established peer-read);
  TAG 0 SKIPPED (bond-free molecules would pile into bucket 0); histogram →
  `block_exclusive_prefix_scan` → provisional atomicAdd scatter → CANONICAL
  copy-out by `segment_rank` under (tag, h2 idx) — the LJ-scatter STAGE-2
  idiom, D1-clean bytes. Second gather instead of a shared tag stage (a
  19.5 KB shared save keeps the layout at 37.4 KB < the 48 KB gate).
  38 regs / 0 spills.

**Step 5 (packs + phase + ring):**
- `BondPairList = BasicPairList<BOND_PER_SITE_LIMIT=12, lj PER_DOMAIN_LIMIT>`
  in BondWorkspace — the 4th pairlist-family client, 2 packs/site (~28.7 KB).
- `resolve/1_bond_packs_build_operation.cuh`: one thread/own-dom-site, the
  §4 chain verbatim (dict bucket scan → slot = chunks[h2].start + ord →
  to_win_spatial → delta → PairListWriter). MISS = silent skip (3 kinds, one
  class). Collision runs disambiguated by ord-validity vs the candidate's
  lj_count, first valid in CANONICAL run order (= min h2 idx; h2 order is a
  pure function of position bits through the canonical chunk sort — the
  agreed canonical-minimum rule, implemented via the run order instead of a
  raw position-bit compare). **Fix caught mid-step: the own site's records
  live in its molecule's HOME catalog — a dom site of a multi-site HALO
  molecule (border-crossing site) peer-reads the neighbor's catalog; the
  first draft read the own-domain catalog unconditionally.** Phantom own-ref
  → canonical empty pack. 40 regs / 0 spills, no shared.
- `bond_preparation_phase.cuh` (the freed name): dictionary → packs, NVTX
  `"bond_preparation"`; separate launches = the dict-write/pack-read barrier.
- Ring: `REC_BOND_PREP` ("bond.prepare", PerLayer, `gate_bond` = m_bond_off
  wiring presence) in STAGE_GROUPS right after REC_BASE_PAIRLIST (verlet →
  [formation, future] → resolve); Stage group count 6 → 7. Paused refresh
  never runs Stage — resolve products have no paused-state consumers.

**Step 6 (LBNP + gates):**
- `SimAPI_DebugDumpBondPrep` ("LBNP" v1) through the full chain (inbox
  `DumpBondPrep` → controllers → `WSM::debug_resolve_bonds`). Format: per
  domain — offset, mol count, n_dom, `to_win_spatial[]`, `to_molecule[]`
  (raw u32), pack words 0/1 (u64), n_win, `win_spatial.molecule_ref[]` (raw
  u32) — everything the CPU needs to decode pack identities.
- **Staleness lesson (caught by the new gate):** the dump initially re-ran
  only LJ prep + resolve; after the PAGING ROUND-TRIP with a no-tick settle
  the workspace H2 window is STALE (page-in has not been through a Settle) —
  ghost molecule indices, 4 edge domains failed the cross-check. Fix:
  `debug_resolve_bonds` runs the FULL canonical chain (molecules prep →
  consolidation → LJ prep → resolve) — on canonical content the D1 sort is
  the identity permutation, Domain bytes unchanged (the F gate's
  byte-identical LMOL proves it), and a stale window can never leak.
- `bondstorage` += section G: CPU resolve cross-check from LBNP+LBND alone —
  per own site, expectation rebuilt pair-by-pair ((tag, ord) → win table →
  encodable delta), pack contents must EQUAL the expectation; both bond
  directions covered. Scene: 4200 sites, 15484 resolved partners, 16 honest
  misses (out-of-window). Section F += LBNP byte-identity ×2 (dict + packs
  in the D1 scope). 49/49 PASS; full smoke 18/18 PASS.

### 2026-07-17 — preparation package, step 7: ncu A/B tables

Honest A/B: BEFORE = a clean worktree build of HEAD 3031b87 (the storage
package), AFTER = the working tree. Scene `SimTests.exe bench water 0.5`
(fixed seed, 2 layers, ~1M sites at d=1.0 scale), ncu 2025.4.1
`--profile-from-start off --nvtx-include "molecular_preparation/"
--nvtx-include "lj_preparation/"`, metric `gpu__time_duration.sum`, 4 runs,
median per launch slot, µs. Reports:
`D:\Docs\Nsight\LjPartSim\water_d0.50__preps__{pre,post}bondprep__run{1..4}`.

| kernel (slots f/b) | BEFORE | AFTER | delta |
|---|---|---|---|
| BuildMolWindowRefs | 10.91/3.94 (1×, LJ prep head) | 10.86/4.00 + 10.94/3.90 (2×, molecules prep tail) | **+14.9 µs/upd structural** (the H2-move price: Settle AND TrailingSettle; per-launch unchanged) |
| BuildLJHistograms | 99.71/36.74 | 99.42/36.42 | ~0 (full-count write is free; the site loop still feeds the spatial hist) |
| BuildLJOffsets | 33.63/15.70 | 55.10/38.26 | **+21.5/+22.6 µs** — the to_win_spatial sentinel fill riding this launch (~19 MB of u16 across 2025 domains) |
| BuildLJScatter | 72.51/14.93 | 95.46/21.34 | **+23.0/+6.4 µs** — backref traffic + the +6 KB shared occupancy step (25.9 KB: 5 → 3 blocks/SM at 102400 B) |
| all other molecular-prep kernels | — | — | within ±1.5% noise (ScatterMoleculesByChunks 116.6 → 116.7) |

Bond kernels (bondstorage scene: 4200 molecules / 25 domains, bonds ON,
1 layer; `--nvtx-include "bond_preparation/" --nvtx-include
"bond_consolidation/" -c 16`, 4 runs, median):

| kernel | per launch | cadence |
|---|---|---|
| BondDictionaryBuild | 9.7 µs | 1×/update (Stage) |
| BondPacksBuild | 9.4 µs | 1×/update (Stage) |
| BondRowScatter (consolidation, reference) | 13.5 µs | 2×/update |
| BondTransferExport (reference) | 2.3 µs | 2×/update |

Notes:
- The offsets/scatter deltas are UNGATED (to_win_spatial is LJ
  infrastructure by the plan §2 decision — plain worlds pay it).
  Optimization candidates recorded: (a) sentinel fill as u32 stores (2
  sentinels/store) or fused into the histograms launch; (b) scatter shared
  diet — sh_chunk_idx (u8) and the backref (u16) could pack; occupancy is
  the bigger term. Owner's call whether ~45 µs/upd on the heavy layer at
  bench scale warrants it.
- Resolve cost at bondstorage scale: ~19 µs/update/layer for the full
  dictionary+packs pair — well under one consolidation pass.
- Clock note: SM pinned at 1800 MHz throughout (bench clock gate green);
  run-to-run variance < 1.5%.

Cleanup: the before-worktree is removed; the ParticleCraft Sim.dll restored
to the AFTER build (the worktree post-build had overwritten it).

**Package status: steps 1–7 of docs/bond_preparation_plan.md §7 all
EXECUTED; every gate green (bondstorage 49/49, full smoke 18/18,
determinism in-process ×2 + layout + cross-process, LBNP byte-identity).
NOT committed — commit on the owner's command (the plan's step 7 rule).**

### 2026-07-17 — design session #3: formation/rupture placement FINAL + the liq rename

**RENAME (owner, cross-doc): the phase weight `s` (solidity) → `liq`
(liquidity), INVERTED — `liq = 1 − s`, `liq_pair = (liq_i+liq_j)/2 =
1 − s_pair`.** liq = 0 fully solid, liq = 1 fully liquid; the scale now
rises WITH buffer energy. All living docs rewritten in liq terms (design
doc formulas inverted in place: LJ weight = liq_pair, bond/wall weight =
1−liq_pair, gate «liq_i<1 ∧ liq_j<1 ∧ max>0», liq(T) = clamp((T−T_low)/
(T_high−T_low))); commit messages and per-session history keep whatever
term was current then.

**PLACEMENT DECISIONS (the three-variant frame: 1 = mutate between
consolidation and resolve, 2 = mutate anywhere + patch catalog AND packs,
3 = catalog-only, +1 update): variant 1 for BOTH cycles.**
- Rupture: all inputs exist at the start of bond preparation (the resolve
  chain itself computes r) → prune inside the phase, packs built on the
  thinned catalog; a Stage check sees the same position bits as a tail
  check would (nothing moves between updates) minus one extra pass.
  Methodology (fused into packs vs a row-walk pre-pass; the peer-write
  nuance for halo sites) — deferred to a separate session. Rupture cadence
  EVERY update — load-bearing (10-bit delta encodability + zombie kill).
- Formation: variant 2 rejected — packs are a build-once streamed format
  (patch = canonical re-emission; every derived structure would need its
  own patch discipline); the single-producer property keeps D1 one-line.
  Tail formation rejected by the owner: lists built at Stage are
  INCOMPLETE by the tail (new molecules fly into the neighborhood during
  the loop) — freshness of MEMBERSHIP, not just positions.
- The circularity (splitter needs liq → liq wants the exchange → exchange
  needs K1 → K1 wants WallList = splitter product) is broken by the
  owner's move: **CUT THE SPLITTER IN TWO** — the r-half (WallList,
  liq-blind, bonds INCLUDED — the chemistry list) right after Verlet; the
  liq-half (LJPairList in-place filter + WCAList) after X1/X2, so liq is
  fresh THIS update including the exchange.

**THE FINAL STAGE CHAIN (recorded in design doc §4, supersedes the
2026-07-16 "formation → resolve → splitter" order AND the in-kernel
sorted-merge bonded test):**
Verlet → [meter on untouched lists] → WallList (r-only) → K0/K1 → X1/X2 →
liq bake (H1 per-site byte array → force-kernel shared; THE single
snapshot, frozen to end of update) → LJPairList (in-place, drop
liq_pair = 0) → bond block: formation (1×/K, candidates from the fresh
WallList) → dictionary → rupture prune (+ buffer debit) → packs →
WCAList = WallList − (liq_pair = 1) − bonded → K2 LAST (the future
bond-debt gate must see the post-mutation catalog).
Notes fixed with it: δr ≤ 0.5σ_min is load-bearing (WallList coverage of
the formation window, static_assert); in-place LJPairList = point of no
return for raw-Verlet consumers (chemistry/E2 must already sit on
WallList; consumer inventory = step 0); the BAKE invariant simplifies to
ONE catalog window (Stage bond block + preps + tail reaction kills);
same-update form-then-rupture impossible by the 0.5σ drift budget
(recorded as a checkable consequence); solid-body economy confirmed —
the LJ list drops the solid interior as a class (liq_pair = 0 pairs).

### 2026-07-17 — design session #4: dynamics rules FINAL + the A/B/C plan fixed

**Owner's simplified rules (final; supersede the δr/r_e gate everywhere):**
formation window = pure squared-σ algebra `σ_AB² ≤ r² ≤ 2·σ_AB²`, liq
gates unchanged, capacity = direct peer `partner_count[row]` reads, λ
maturity, dedup, **mutual-argmin by MIN r²** (ties → smaller partner
bond_tag → position bits), one bond/molecule/round, **1×/UPDATE** (the
1×/K stride dropped — δr, r_e, FORMATION_STRIDE_K are dead constants).
Rupture: `r² > 4·σ_AB²`, liq does not participate; dictionary miss =
sleep. **NO skin exclusion** (my objection withdrawn after checking: skin
pins motion only, buffers/liq live — the tracked gate proves e_int rides
paging; a skin-crossing bond is the §5 sleeping seam by design; the
stale-notes concern is solved by the sentinel init independently).
Coverage fix: `WALL_COVERAGE_RADIUS = 1.122σ_AB + 0.6·σ_min` (0.5 → 0.6)
+ the load-bearing `static_assert((√2 − 2^(1/6))·SIGMA_MAX ≤
0.6·SIGMA_MIN)` — the formation top √2σ_AB fits for every catalog pair
(margin to σ_max ≈ 5.25 Å).

**Fusion decision (owner)**: prune + formation-confirm + sort + pack
emission = ONE kernel over dom sites (the LJI skeleton: dom→win
conversion, sh_domains, home-catalog rows; peer row writes sanctioned by
the LJI line-340 precedent — area-holder already writes neighbor Domains;
ours are unique-writer plain stores). Register row staging = the
consolidation-scatter idiom, simpler here (all ops row-local). Sort lives
ONLY in the emission copy — the catalog keeps the stable identity order
(delta-sorted rows would defeat dirty-skip and make canonical bytes
breathe). Formation stays two-phase (mutual-argmin needs a barrier):
notes pass + confirm branch in the fused kernel. WCA filter = two-cursor
merge over (sorted WallList × sorted packs) — the owner's preference; the
Verlet-ascending named invariant stays load-bearing (tripwire assert).

**Audit findings folded into the plan**: narrow loop must be ONE launch /
three loops (deferred with the forces package — triple encode_accel and
triple staging otherwise); liq byte placement = widened LjTypeLambda
{type, λ, liq, spare} (owner approved; lambda_t verified 1 B — the struct
is honestly 2 B today, the widening re-budgets every stager, bit-exact
gate + LJI ncu delta); LJPairList in-place filter FORBIDDEN until
weighted forces; meter u_wall+liq·u_attr+u_bond GATES the static-bond
forces stage; exchange migration to WallList shifts its range 2.5σ →
contact (betascan re-check recorded); the published bond-count byte is
unnecessary for formation (peer partner_count is directly addressable) —
survives only as the future K2/tunnel pre-check.

**THE PLAN: docs/bond_dynamics_plan.md** — stages A «lists» (LjTypeLambda
4 B + liq bake + Stage reorder + WallList builder + sorted emission + WCA
filter + LBNP v2; zero catalog mutation, bit-exact everywhere), B
«rupture» (BondSettings.rupture, the fused kernel, BOND_DELTA_OVERFLOW
goes loud, exact-survivor-set CPU gate), C «formation» (notes plane +
kernel, confirm/append branch, F5-cooling condensation scene). No energy
debits/credits in this package (forceless bonds — booking would BE the
leak); they land as one line each with the forces package.

### 2026-07-17 — execution Q&A (В1–В14) closed; execution starts

Pre-execution question round per the package's working mode; every answer
owner-confirmed, decisions recorded in the plan's "Execution Q&A decisions"
section (the context anchor). Highlights:
- **В2 caught a real design error**: the "pair-symmetric bits" claim for the
  rupture prune is FALSE for cross-domain pairs (pos + 75.0f rounds before
  lj_pos_t quantization → per-frame deltas can differ by a quant → threshold
  verdicts can desync into a dangling half). Fix (owner pick (б)): the prune
  r² is computed in a CANONICAL FRAME from the HOME bits of both molecules
  via one shared __device__ helper with fixed operand order — bit-identical
  verdicts, B4 mirror gate needs no threshold margin, the CPU expectation
  replicates the exact formula (В9 dissolved).
- §1 bond-block order fixed: dictionary(+notes-init) → notes → fused (В1).
- Note = {partner home active-slot u16 | row u16}, sentinel 0xFFFFFFFF; one
  bond per SITE per round (В3). TAU 0.36/0.32 temporary (В4). Global c +
  span≤0→liq=0 guard; bake gated by bond only (В5). ε_M = mean over sites
  (В6). bonds×reactions: loud init-reject, mechanics out of scope (В7).
  Rupture init-time; overflow marker only with rupture ON (В8).
  CAP_OVERFLOW_WALL_LIST tested as n_kept > LIMIT, not blocks() — the
  exact-fill terminator trap (В11). C4 exact re-check = dead branch under
  current rules, kept as insurance with a comment (В14).

### 2026-07-17 — stage A execution: A1 landed, gates run, ncu FLAG raised

**A1 (LjTypeLambda 2 -> 4 B)**: struct widened {lj_type, lambda, liq, spare}
+ LIQ_NEUTRAL=255 + sizeof static_assert; BuildLJTypeLambda writes
{type, λ, 255, 0}. Full Rebuild; gates: shmem ALL OK (LJI 29 784 B — the
plan's 29.6 KB prediction exact, 3 blocks/SM hold), full smoke 18/18 PASS
(both determinism gates green — bit-exactness holds).

**A1 ncu gate — the "~0 expected" did NOT hold; owner flag raised.**
Honest A/B, bench water 0.5 (fixed seed, 2 layers, SM clock 1800 MHz
band-validated by the bench gate), metric gpu__time_duration.sum, 4 runs
x 20 launches (10 narrow iters x 2 layers), medians per layer, µs.
Reports: D:\Docs\Nsight\LjPartSim\water_d0.50__ljinteraction__{preA1,
headplusA1,postA1}__run{1..4}; raw per-launch CSVs in the session
scratchpad (lji_{preA1,headplusA1,postA1}_durations.csv).

| build | front (dense) | back (sparse) |
|---|---|---|
| HEAD 3031b87 (pre-resolve, pre-A1) | 143.696 [142.46..146.59] | 30.496 |
| HEAD + A1 ONLY (attribution) | 150.016 [149.41..152.32] | 30.624 |
| working tree (resolve + A1) | 149.936 [149.41..152.16] | 30.496 |

Attribution is clean: the resolve package costs ~0 on LJI (149.94 vs
150.02); the ENTIRE front delta is A1 — **+6.3 µs/launch = +4.3% on the
hottest kernel** (x10 narrow iters/update on the dense layer). Registers
identical (38, 0 spills), occupancy unchanged (3 blocks/SM both sides) —
the cost is pure staging traffic: the per-iteration global read of
lj_type_lambda doubles (2 -> 4 B/site; ~6 MB extra per dense launch,
half-absorbed by L2). Back layer unmoved (tiny window) — also the
clock-consistency control (identical medians across builds).

**Execution paused for the owner's call** (deviation from the plan's
"expected ~0"); A2 (Stage reorder) and A3 (liq bake + bounds lookup) are
CODED in the tree but not yet built/gated; A4/A5 are liq-placement-
independent, A3's write target and A6's read side depend on the choice.

**OWNER VERDICT (same day): conditional (а) = the liq PLANE.** The tax may
only exist when the bond subsystem is enabled at init. Literal
runtime-conditional sizeof is impossible (compile-time types) — the
sanctioned carrier is `uint8_t liq[WinH1::LJ_LIMIT]` in BondWorkspace
(+3 KB/slot, bond-enabled worlds only) + the m_bond_off gate everywhere.
Executed: LjTypeLambda REVERTED to 2 B with a guarding static_assert +
decision comment; the bake targets the plane (phantom slots bake 0 —
deterministic bytes, never consumed); no neutral fill anywhere (bond-off
worlds have no plane). Narrow loop unchanged even in bond worlds TODAY;
the 2+1 B/site staging arrives only with the forces package as bond-gated
force-kernel variants (cheaper than the widened 4 B — the spare byte never
travels). Plan §A1 rewritten in place.

### 2026-07-17 — STAGE A EXECUTED END-TO-END (A1..A7; all gates green)

**Code landed (working tree, commit on owner's command):**
- A1(plane): LjTypeLambda kept 2 B (static_assert guard);
  `BondWorkspace.liq[WinH1::LJ_LIMIT]` plane (+3 KB/slot, bond worlds only).
- A2: Stage reorder — REC_BOND_PREP after REC_EXCHANGE / before
  REC_DECISION; STAGE_GROUPS 7 → 9 with the two new records below.
- A3: `bond.liq_bake` record (gate_bond) + LiqBakeOperation
  (physics/bond/lists/1_) + MoleculeLiqBoundsLookup + builder (mean-ε(type)
  × global heatCapacity × BOND_TAU_HI/LO 0.36/0.32 «temporary until the
  anchor scan»; span≤0 → {0,0} → liq=0; e_int-quanta baked at build);
  initializer passes heatCapacity into the lookup block; LBS_LIQ_BAKE.
- A4: `bond.wall_list` record (gate_bond, after the meter group, before
  K0/K1) + BuildWallListOperation (lists/0_; walk_pairlist over the fresh
  base_pairlist, r² < (2^(1/6)·σ_AB + 0.6·σ_min)², positions+sigma_half
  staged; ascending by construction) + `WallPairList = BasicPairList<18,
  dom LJ_LIMIT>` wall_list/wca_list in BondWorkspace (+86 KB/slot);
  WALL_COVERAGE_MARGIN + the load-bearing static_assert
  ((√2−2^(1/6))·SIGMA_MAX ≤ 0.6·SIGMA_MIN) in bondwca config;
  CAP_OVERFLOW_WALL_LIST (=102) logged by n_kept > LIMIT (В11);
  LBS_WALL_LIST_SITES.
- A5: sorted pack emission — insertion sort of resolved deltas in registers
  inside BondPacksBuild before the writer; catalog order untouched.
- A6: BuildWcaListOperation (lists/2_, third launch of
  BondPreparationPhase): two-cursor merge WallList × sorted packs, drop
  bonded + (liq_i=liq_j=255); ascending tripwire assert (the named
  Verlet-order invariant); liq plane staged to shared; LBS_WCA_LIST_SITES.
- A7: debug_resolve_bonds extended to the canonical HALF-STAGE (…lj prep →
  BasePairList build → wall_list → liq bake → resolve/dict→packs→wca);
  LBNP v2 (wall packs 0..2, wca packs 0..2, liq plane; reader updated);
  bondstorage += G2/W/X/L cross-checks (wall membership from LMOL positions
  with a 0.02 quantization band + sortedness; wca == wall − bonded −
  liq255 exact; liq ≡ 0 under c=0 — the В5 guard; the nonzero-liq value
  check rides the stage-C formation scene). В7 init reject:
  SimAPI_Initialize throws on bond.enabled && non-empty reactions.

**Gates:** full smoke 18/18 PASS after EVERY build step (A1-plane/A2/A3,
A4–A6, A7); bondstorage 53/53 (G: 15484 resolved partners, 16 honest
misses; G2: 5922 wall pairs, 3084 wca pairs, 78 in the tolerance band);
LBNP v2 byte-identity ×2 (determinism section F); shmem ALL OK; LJI
restored to baseline (143.376 vs 143.696 pre-package — within noise).

**ncu (bondstorage scene, 25 domains, 1 layer, clock 1800; avg over 8
invocations, 4 runs, µs; reports
D:\Docs\Nsight\LjPartSim\bondstorage__bondlists__stageA__run{1..4}):**

| kernel | per launch | cadence | note |
|---|---|---|---|
| BuildWallList | 5.4 | 1×/update | 46 reg / 0 spills |
| LiqBake | 4.3 | 1×/update | 32 reg / 0 spills |
| BuildWcaList | 3.9 | 1×/update | 34 reg / 0 spills, 24 B stack |
| BondDictionaryBuild | 9.7 | 1×/update | unchanged vs pre-A |
| BondPacksBuild | **10.4** | 1×/update | was 9.4 — **+1.0 µs = the §A5 sort** (register buffer spills to 24 B local; flagged, accepted: 1×/update µs-class) |

Stage-A budget delta on this scene: +13.6 µs/update/layer of new kernels
+1.0 on packs — µs class, as planned. COMMITTED 0ab3aee (owner command;
one combined commit with the resolve package — shared files made a clean
split impossible).

### 2026-07-17 — STAGE B EXECUTED END-TO-END (B1..B5; all gates green)

**Code landed:**
- B1: `BondSettings += rupture` (.sdef additive, "bonds" subtree in
  settings.json, absent = off); plumbed as `KernelDataSet.bond_rupture`
  via SystemsWiring (the open_boundary pattern); loud init rejects:
  rupture without enabled, and (В7, landed with A7) bonds × reactions.
- B2: **the FUSED kernel** (`resolve/1_bond_resolve_fused_operation.cuh`,
  replaces the packs builder): stage row into registers → dictionary
  resolve → PRUNE r² > 4σ_AB² in the **CANONICAL FRAME** → stable survivor
  compaction → §A5 sorted emission → dirty-row write-back (original
  order; peer plain stores, unique writer per row). Dictionary miss =
  sleep, never rupture. The canonical frame lives in
  `bond_canonical_frame.cuh` — __host__ __device__, endpoint order by
  (tag, ord, dom), site positions from HOME bits (the lj_site_geometry
  float order), 75·Δdom shift into the lower endpoint's frame; the B4
  CPU gate replays the EXACT formula. σ_AB through the device-exact
  quantized sigma_half (int8 ScalarFP round-trip). The debug dump chain
  forces bond_rupture = 0 (a dump must never mutate the catalog).
- B3: `BOND_DELTA_OVERFLOW` (=103) — LOUD only under rupture (impossible
  by construction after the prune); rupture off keeps the silent miss.
- B4: `bondrupture` scenario (NOT in SMOKE_SET — owner's call at landing):
  lattice + rupture ON; the exact-timing trick (positions are
  Stage-constant → the LMOL dump after update N carries bit-exactly the
  bytes update N+1's prune reads) → **EXACT survivor-multiset gate with
  ZERO tolerance** + mirror symmetry + determinism ×2.

**Gates:** bondrupture 25/25 PASS — three measured rounds 66/32/34 cuts,
survivor multiset EXACT each time (the В2(б) symmetry proven end-to-end:
no threshold margin needed), mirror clean, byte-identical ×2;
bondstorage 53/53 (conservation intact under the fused kernel, rupture
off); full smoke 18/18; device-exact cut 6.32474 (nominal 6.332 — the
σ-quantization replica matches).

**ncu (25-domain scenes, 4 runs, avg-of-8-invocations, µs; reports
D:\Docs\Nsight\LjPartSim\{bondstorage__fused_rupoff,
bondrupture__fused_rupon}__run{1..4}):**

| kernel / mode | per launch | note |
|---|---|---|
| BondResolveFused, rupture OFF | 12.8 | was 10.4 as the stage-A packs builder: **+2.4 µs** = the always-on row register staging + keep-array framework (69 reg / 0 spills / 160 B stack); flagged, accepted — 1×/update µs class |
| BondResolveFused, rupture ON | 14.2 | prune adds ~1.4 µs (2 pose peer reads + canonical r² per record) |

The single-resolve economy: a separate prune pass would re-run the
dictionary resolve (~10 µs-class) — fusion pays +1.4 µs instead.
COMMITTED a508885 (owner command).

### 2026-07-17 — STAGE C EXECUTED END-TO-END (C1..C5; all gates green)

**Code landed:**
- C1: `BondSettings += formation` (.sdef additive; init rejects formation
  without enabled) → `KernelDataSet.bond_formation`.
- C2: `BondWorkspace.notes[SITE_ROWS]` u32 plane (+7 KB/slot; the В3
  encoding `{partner home active-slot u16 | row u16}`, sentinel
  0xFFFFFFFF); the sentinel init RIDES the dictionary launch's STAGE 0
  (the В1 order: dictionary(+init) → notes → fused).
- C3: `BondFormationNotesOperation` (resolve/1_; the fused renumbered to
  2_): per own dom site over the WallList segment, the §0 cascade
  cheap-first (r² window on staged win positions → liq window → maturity →
  peer tag/capacity/dedup) → strict-lexicographic argmin (r², tag,
  position bits, note) → cross-domain note write to the row's home plane.
  EXECUTION DETAIL (flagged): both bond_tags != 0 required — tagless
  (content-spawned) molecules cannot bond; the spawn-path tag assignment
  is a future package.
- C4: the confirm/append branch in the fused kernel — mutual check on the
  SHARED note bytes (half-record impossible by construction), exact
  capacity re-check («dead branch under current rules» — В14 comment in
  place), append to the row tail + same-update emission via the dictionary
  (disambiguated by the note's pinned home identity).
- Worldgen: `BondLatticeFillStrategyParameters += latticeBonds` (.sdef
  additive, absent = 1): 0 = TAGS + mappings only — the «bond-capable
  gas» §C5 needed (a fill without tags can never form; existing tests set
  latticeBonds = 1 explicitly against the zero-init trap).
- **BUG CAUGHT BY THE SCENE (first run, E-phase mirror 33 odd groups):**
  the fused write-back was gated on `n_keep != cnt` — a prune drop and a
  formation append in the SAME row cancel in the count and the write-back
  was SKIPPED (append lost, corpse kept → mirror break). Fixed to an
  EXPLICIT row_dirty flag; the second run's mirror is clean everywhere.
- `bondformation` scenario (NOT in SMOKE_SET — owner call): the τ ladder
  calibrated empirically (equilibrium E_buf(raw) ≈ 3110·tF² → the window
  sits at tF ≈ 2.9–3.1; the first cut started BELOW the window and
  formation honestly fired only on the reheat crossing — scene inverted,
  mechanism correct). Final: hot gas tF 4.0 → cool THROUGH the window to
  2.0 → formation; reheat to 4.5 → the cycle. The E gate is SET
  DIFFERENCE (≥ half the reheat-start pairs ruptured), not net count — at
  FILL_DENS 0.45 the box (~2.7 Å spacing) never disperses, and formation
  churns on during the upward liq transit.

**Gates:** bondformation 18/18 PASS — gas starts bondless; 210
half-records under cooling; 17 fresh pairs across measured single-update
rounds, ALL inside [σ−ε, √2σ+ε] on the exact-timing pre-update bytes;
row discipline (no dup partners, no over-cap); the DEFERRED nonzero-liq
VALUE gate (7597 window sites, liq plane == the boundary-table float
replica EXACTLY, 11 nonzero mid-transit); the reheat cycle ruptures 66 of
122 start pairs; mirror symmetry green in every phase. NO byte-determinism
leg in this scene (thermostat + exchange enabled = outside the D1 plain
scope; the bonds-only determinism gates live in bondstorage/bondrupture).
Full regression after: bondrupture 25/25, bondstorage 53/53, smoke 18/18.

**ncu (bondformation scene, 25 domains, 4 runs, avg-of-8, µs; reports
D:\Docs\Nsight\LjPartSim\bondformation__notes_fused__run{1..4}):**

| kernel | per launch | note |
|---|---|---|
| BondFormationNotes | 6.8 | 48 reg / 0 spills — «one WallList walk», the plan's no-restride bet holds |
| BondDictionaryBuild | 10.6 | +init rider ~0.9 over the A-stage 9.7 (the 7 KB notes fill) |
| BondResolveFused | 4.4 | gas scene (few records); 72 reg / 0 spills (+3 for the confirm branch) |
| BuildWcaList | 4.3 | unchanged |

NOT committed — commit on command.

**A1(plane)+A2+A3 CLOSED (same day):** full Rebuild green; shmem gate ALL
OK (LJI back to 23 640 B); full smoke 18/18 PASS (bondstorage green under
the A2 reorder — resolve after exchange; both determinism gates green);
ncu confirmation: LJI front median **143.376** [142.30..155.58] (baseline
143.696 — restored within noise), back 30.528. Reports
water_d0.50__ljinteraction__liqplane__run{1..4}; raw CSV
lji_liqplane_durations.csv (session scratchpad). Landed in this build:
LjTypeLambda 2 B + static_assert guard; BondWorkspace.liq plane; the A2
Stage reorder (REC_BOND_PREP after REC_EXCHANGE, before REC_DECISION);
REC_LIQ_BAKE ("bond.liq_bake", gate_bond) + LiqBakeOperation
(physics/bond/lists/) + MoleculeLiqBoundsLookup/Builder (mean-ε ×
global c × TAU 0.36/0.32, span≤0 → {0,0}); LBS_LIQ_BAKE. The bake's
VALUE-level cross-check (CPU liq from LMOL e_int vs the dumped plane)
lands with A7's LBNP v2 as planned.

### 2026-07-20 — CATALOG v3 PACKAGE: plan agreed + step V0 executed (spec in master)

The next work splits into 2 packages (owner): **part 1 = catalog v3 +
per-molecule c migration** (this package), **part 2 = the forces package**
(the three passes per the physics spec). Plan doc created and agreed:
**docs/bond_catalog_v3_plan.md** — the context anchor (schema v3, the П3
per-site scalar bake, the FULL heatCapacity→c consumer migration with the
uniform-c BIT-COMPAT theorem as the migration gate, the П1 two-branch В5,
the У3 betascan c-stand {0.5, 3, 6} + mixed 0.5×6 → E ratio 1/12; ladder
V0..V4).

Owner decisions of the session (recorded in the plan §0/§9): Р1 hard
version reject (the existing check flips 2→3), saves expendable; Р2 ALL
c-consumers migrate (exchange X2, reactions tail ×2, liq builder); У2 =
honest .sdef removal of EnergySettings.heatCapacity (stale settings key =
ERROR); c bounds [0.01, 100], stored fp16 (HalfPolicy), validated before
quantization; the advisory layer ABOLISHED (validator = hard reject only;
Stefan/τ dropped, unused bond{} legal+silent). Owner's spec patch П1/П2/П3
(degenerate-liq deletion / δ-booking formation gate replacing the ln2 low
edge + cut invariance / no pair tables — per-site factorization).

Architect review PASSED with 4 fixes (all folded into the plan): the
load-bearing one — the exchange seam needs `c_sum = c_my + c_n` as an
ISOLATED commutative intermediate before `1.0f + c_sum` (the
`(1+c_A)+c_B` grouping breaks seam bit-identity — the В2 class); stale
key = ERROR (§5 aligned); no advisory at all; the bondstorage catalog
gains an INERT bondable:false sort for the В5 branch (а).

**V0 EXECUTED**: `docs/bond_physics_spec.md` landed in master (from the
hopeful-sanderson worktree) with the 2026-07-20 patch folded in: §2.2
replaced by the per-site-scalar table (П3), §6.1/§7.2 rewritten around
the δ-gate (П2; r_lo/ln2 DELETED, the cut invariant + the new
forces-package gate «bond force ≡ 0 at r ≥ 2σ»), §4.2 gains the П1
paragraph (no degenerate branch; saturating-bounds liq ≡ 255), §1.2/§1.3
c bounds + fp16 + the low-c product-kick row, §3.2 deleted entirely.
Editorial alignments to the 2026-07-17 dynamics-session finals, flagged
at landing: §6.1 mutual-argmin |r−r_e| → MIN r² (+ tie-break chain),
capacity via direct peer partner_count (the published byte dropped).
Docs only — no code touched; V1 starts on the owner's go.

### 2026-07-20 — V1 EXECUTED (schema v3 + validators + atomic catalog migration)

**Code:**
- `substance_validator.cpp`: version check 2 → 3 (the existing
  UNSUPPORTED_VERSION mechanism, new error text); FieldKind += Boolean;
  atom `bond{eps_B, alpha_bar}` parse (BOND_EPS_B_RANGE eps_B ∈
  (0, EPSILON_MAX], BOND_ALPHA_RANGE finite > 0); molecule
  `bondable`(bool, required) + `c`(required, HEAT_CAPACITY_RANGE
  [0.01, 100]) + `melt_window{T_lo, T_hi}` (MELT_WINDOW_MISSING /
  _FORBIDDEN / _RANGE: finite 0 ≤ T_lo < T_hi); the §1.2 cross-rule
  BOND_BLOCK_MISSING (bondable molecule's site atom without bond{},
  names molecule + site); the §3.1 pair loop over atoms used by
  bondable molecules — П3 law (σ_AB half-sum, ε geometric means,
  ᾱ_eff = (ᾱ_A/(2σ_A)+ᾱ_B/(2σ_B))·σ_AB): PAIR_EPS_B_NOT_ABOVE_EPS,
  PAIR_ALPHA_BELOW_MIN (5.0), PAIR_STIFFNESS_BUDGET
  ((57+2ᾱ²)·ε_B·dt²/(μσ²) ≤ 0.04, μ from ATOM masses — conservative,
  comment in place). NO advisory layer (finding №3: unused bond{} =
  legal and silent).
- Types: `AtomBondDef`/`MeltWindowDef` + optional fields
  (substance_types.h); `LJType += {has_bond, eps_B, alpha_bar}`,
  `MoleculeType += {bondable, heatCapacity, meltTLo, meltTHi}`
  (substance_shared_types.h, defaulted — aggregate inits keep working);
  build_flat_arrays fills them (substance_catalog.cpp).
- Configs: HEAT_CAPACITY_MIN/MAX (validation_config), ALPHA_BAR_MIN +
  STIFFNESS_BUDGET (bondwca). BOND_TAU_* still alive (die at V2 with
  the builder rewrite). sim_api.h/substance_catalog.h comments → v3.
- NOTHING reads the new fields yet — V1 is inert by design; the engine
  still derives liq bounds from TAU × mean-ε × global c.

**Catalogs (atomic with the parser flip):**
- `Sim/substances.json` → v3 (auto-copied to OutDir + Unity
  StreamingAssets by the existing post-build steps): Water bondable
  {bond 195/6.0, window 20.8/23.4 = EXACTLY the old raw liq window
  [26 624, 29 952] at c = 10}, everything else bondable:false, c = 10
  everywhere (the bondformation working point; uniform + half-exact →
  the V3 bit-compat theorem applies); + the INERT bondable:false sort
  (type 7, on the Water atom — the shareability demo; finding №4's В5
  branch (а) subject). F10-acceptance shape ids 7/8/9 → 8/9/10.
- 18 inline catalogs across 12 scenario files → v3 + bondable:false +
  c (half-exact per scene: energymeter FLOW 0.5; fissioncal + golden
  react_energy 10; betascan 10; the rest 1).
- `substances_test.cpp`: full matrix v3-ified + the new `run_v3_matrix`
  (v2-reject case, 12 negative policy/pair cases, BONDABLE_OK positive,
  unused-bond{} SILENCE check — zero violations of any severity).

**Gates (all green):** substances 162/162 PASS; full smoke 20/20 PASS
(bondstorage 53/53, bondrupture, bondformation, both determinism legs);
goldens d0_star / mech_tunnel / react_energy all BIT-EXACT (V1 inertness
proven at the byte level). Full Rebuild (catalog struct sizes changed —
the coulomb-near lesson). COMMITTED 90ff832 (owner command; V0 docs in
the same commit).

### 2026-07-20 — V2 EXECUTED (dormant bakes + liq from the file + П1 branches)

**Code:**
- NEW `data_set/structures/lj_bond_scalars_lookup.h` — `LJBondScalars`
  {sqrt_eps_B, sqrt_w, alpha_abs_half} per LJ type (П3; DORMANT until the
  forces package; deliberately NOT inside the hot 5-byte LJPotential — the
  A1 lesson) + `orchestration/init/lj_bond_scalars_builder.h` (w = eps_B
  if bond{} else eps — the §2.1 mixed-pair wall continuity; ᾱ/(2σ)
  re-derived on every load).
- NEW `data_set/structures/molecule_heat_capacity_lookup.h` — per-molecule
  c stored **fp16** (HalfPolicy; float validated BEFORE quantization) +
  `molecule_heat_capacity_builder.h` (PerTypeBuilder traits). DORMANT
  until the V3 consumer migration.
- `molecule_liq_bounds_builder.h` REWRITTEN: absolute file window —
  `E_bound = meltT * heatCapacity * E_INT_INV_QUANTUM` per molecule type;
  `bondable:false` → the SATURATING encoding `{-1, 255}` (liq ≡ 255 from
  the same clamp arithmetic — zero hot-path branches, П1); the degenerate
  span≤0 branch DELETED (a tripwire throw remains — impossible past the
  §3 validators). `LiqBoundsBuildInput` dies;
  `initialize_lookup_tables(substances)` loses the heat_capacity arg (the
  global knob no longer feeds ANY lookup). BOND_TAU_HI/LO deleted from
  bond_wca_config (necrology comment in place).
- `bond_lattice_fill_strategy.cu` ctor: loud reject of a non-bondable
  fill type (П1 corollary — static bonds on a never-freezing substance is
  a contradictory scene).
- LookupTables += 2 slots (KernelDataSet size changed → full Rebuild);
  vcxproj + filters carry the 4 new headers.

**Tests:**
- bondstorage: the L-check comment/message re-grounded (liq ≡ 0 is now
  the П1 «forever solid» branch — window above the scene's e_int ≡ 0, not
  a degenerate span) + NEW section H: fresh world, 8 Inert (type 7,
  bondable:false) singles spawned off-grid into the lattice, one flush
  update, LBNP+LMOL dump → the TWO-BRANCH check: per window slot the liq
  byte must equal (type == Inert ? 255 : 0). Run: 12 inert window
  replicas at 255, zero mismatches — both В5 branches proven, and the
  first content-spawn into a bond world exercised (mappings rebuilt
  wholesale by consolidation, as designed).
- bondformation: the D-gate replica rewritten to mirror the new builder
  verbatim (CATALOG_T_LO/HI 20.8/23.4 × CATALOG_C 10 — the absolute
  type-3 card); the τ ladder untouched (the window is numerically the
  old raw [26 624, 29 952] by construction). Header comment updated.

**Gates (all green):** full smoke 20/20 PASS (bondstorage incl. the new
H section, bondformation D-replica exact against the file-driven plane,
both determinism legs); goldens d0_star / mech_tunnel / react_energy
BIT-EXACT (the builder swap moved no physics byte). One build fix on the
way: the initializer needed the two new builder includes. COMMITTED
8001a71 (owner command).

### 2026-07-20 — V3 EXECUTED (the per-molecule c migration; global heatCapacity dies)

**Engine:**
- Exchange X2 (`exchange_phase.cuh`): per-pair c from the fp16 lookup by
  `my_word.index()`/`n_word.index()` (the inverse-mass idiom); the №1
  discipline VERBATIM — `c_sum = c_my + c_n` as an ISOLATED commutative
  intermediate, `denom = 1.0f + c_sum` (a NEVER-inline comment guards the
  (1+c_A)+c_B trap); per-side targets `e_tgt_my/n = s_total·(c_my/n /
  denom)` — swap-symmetric, both sides compute both.
- Reaction tail (`collision_tail_execute.cuh`, both product sites):
  `k_target = pool/(1 + c_sum)` over the PRODUCTS' c; deposits split
  ∝ c₁:c₂ (uniform c reproduces the old half/half bit-exactly) via
  **__fdiv_rn** — the fast-math trap documented in place: `--use_fast_math`
  makes `/` an rcp approximation, so c/(c+c) is not guaranteed the exact
  0.5f the old literal wrote.
- Plumbing DEAD: `ExchangeTickInput.heat_capacity`,
  `ReactionsTickInput.heat_capacity`, `Wiring.exchange_heat_capacity`,
  the WSM ctx fill, the initializer wiring fill, the reactions_controller
  validation (c bounds are the catalog validator's job; β stays).
- `.sdef` variant Б: `EnergySettings` = {enabled, exchangeBeta} — the
  heatCapacity FIELD removed (breaking layout, Unity regenerates);
  settings_catalog drops the key on write and THROWS on a stale key at
  load (Q&A-5: silent ignore would apply a different c than the author
  intended).

**Tests:** all `EnergySettings{...}` positional inits shrank (loud compile
break = the removal audit); betascan catalog c fixed 10 → 3 (= the old
C_BUF; the V1 value was wrong); energyledger B/C c-grids re-catalog per
point via `ledger_substances(c)` (string-substituted "c" column; uniform
c keeps 1+c_i+c_j ≡ 1+2c bit-exactly); bondformation/energymeter drop the
settings knob (c rides their catalogs).

**THE react_energy DIG (architect-ordered, steps 0–2 executed; my first
«fast-math reshuffle» explanation was WRONG in its general form and is
corrected here):** the golden — the intended bit-compat gate — failed
with a mid-run divergence. The architect refuted the loose theory (the
__fdiv_rn null result itself proved edits CAN be bit-neutral) and
ordered the dig; the regen was rolled back pending proof.
- **Step 0 (desk):** the single-product fusion path NEVER carried c
  (`the WHOLE pool banks into the product regardless of c`) — the
  suspected 1+2c → 1+c semantic swap does not exist; the RE catalog is
  uniform half-exact c = 10.
- **Step 1 (SASS):** opcode histograms of both binaries — every count
  delta attributes exactly to the source edits (denom FFMA → 2×FADD by
  the №1 discipline, +2 FMUL = the second e_tgt, +4 RCP/+16 FFMA = the
  four __fdiv_rn); exchange_apply SASS is byte-identical. NO foreign
  contraction changes — the «any edit reshuffles neighbors» theory is
  dead.
- **Step 2 (bisection, the decisive one):** per-update LMOL series from
  BOTH binaries (`golden series`, the new test-side instrument):
  **updates 1..151 BYTE-IDENTICAL** — millions of exchange transactions
  and ~900 fusion deposits bit-equal across binaries. First divergence
  at update 152: ONE exchange pair C(6422)×A(5278) in domain (1,0) —
  deposits (−218, +354) vs (−218, **+353**): a single e_int quantum,
  from a ≤1-ulp float landing on the truncation boundary
  (353.9999… vs 354.0000…).
- **The proven mechanism:** the old code's shared `e_tgt` was a
  TWO-USE subexpression — materialized with its own rounding. The
  per-side split makes each `e_tgt_*` SINGLE-USE, which legally lets
  nvcc CONTRACT the final multiply into the delta's FMA (one rounding
  where the old chain had two). SASS confirms the restructured rounding
  chain at that spot. The difference is deterministic, attributable to
  the source-shape change, bounded (≤1 quantum per transaction), and
  manifests ONLY at truncation boundaries — hence 151 clean updates and
  the rare-late-flip signature. The per-side form is REQUIRED by
  per-molecule c; the shared-e_tgt form died with the global knob.
- **Verdict:** not a semantic error — a named, bounded rounding-chain
  change in the edited kernel. Physics proven by the value gates: FULL
  energyledger 35/35 (seam mirrors HELD both directions — the c_sum
  discipline is bit-exact in-process; the B thermometer on the ideal
  c/(2+c) across the catalog-driven grid; relaxation nominal),
  fissioncal 10/10. **react_energy REGENERATED with this explanation**
  (the doctrine's requirement); the new baseline re-checks BIT-EXACT;
  d0_star/mech_tunnel untouched-kernel goldens stayed BIT-EXACT
  throughout. The `golden series <outdir> [every]` bisection instrument
  is kept (documented in golden_test.h).
- **Lesson recorded (memory + here):** cross-binary byte gates on
  fast-math kernels prove equivalence only while the ROUNDING CHAIN
  SHAPE is preserved; changing a subexpression's use-count changes the
  legal contraction set. Equivalence proofs for edited fast-math
  kernels = value gates + bisection, not byte faith.

**Gates:** full smoke 20/20 (energyledger seam tripwires green under the
new kernel); full energyledger 35/35; fissioncal 10/10; goldens ×3 green
(react_energy on the explained new baseline). Full Rebuild (.sdef
doctrine) + touch-Builds for the .cuh edits. COMMITTED d1173ff (owner
command; the golden-regen explanation lives in the commit message).

### 2026-07-20 — V4 EXECUTED (the У3 per-species c stand) — THE CATALOG PACKAGE IS COMPLETE

**`betascan c` (RunCScan, betascan_test.cu; NOT in smoke):** own inline
catalog — three sorts on ONE atom (σ=3/ε=40/mass 10) differing ONLY in c
(0.5 / 3 / 6, the single-variable experiment).
- **f(c) singles** (UniformFill per sort, thermostat OFF, exchange ON
  β=0.5, 1500 equil + 800-update window, inner-bbox measurement):
  share E/(T+E) = 0.2380 / 0.5879 / 0.7088 vs ideal c/(2+c) =
  0.2000 / 0.6000 / 0.7500 — diffs +0.038/−0.012/−0.041 (the same
  finite-time bias class as energyledger leg B), strictly monotone;
  gate ±0.08.
- **The MIXED scene c = 0.5 × 6** (24×24 checkerboard spawn, 6 Å
  spacing, golden-angle speed-2.0 velocities, 2500 equil + 1500-update
  window): **(а) T_low = 17.04 vs T_high = 16.98 — gap 0.38%**
  (thermal mixing is complete); **(б) ⟨e⟩_low/⟨e⟩_high = 0.09141 vs
  the ideal 1/12 = 0.08333** (+9.7%; the OLD global-c convention would
  give 1.0 — the gate separates the conventions by an order of
  magnitude). 11/11 PASS.
- Raw series → test_out/cscan_{singles,mixed}.csv + cscan_data.npz +
  cscan_plot.png (f(c) curve vs ideal; per-species T convergence; the
  buffer-ratio series flat on the 1/12 line). Copies in the session
  scratchpad. Closes the recorded «f(c) curve on 2–3 values of c»
  checkpoint of the speed-normalization doctrine in the honest
  per-species form.
- Control smoke after: 20/20 PASS.

**THE LOW-c BUFFER-FLOOR SKEW — a named first-class artifact (architect
hypothesis 2026-07-20, CONFIRMED by both ordered checks; the CIC-self-term
class: not a bug, an understood property of the scheme):**
- The sign pattern demanded a name: c=3/c=6 sat BELOW ideal (finite-time
  undercharge — slower fills for bigger c), but c=0.5 — the FASTEST
  relaxer — sat +0.038 ABOVE. Finite time cannot do that.
- **Check 1 (histogram, the existing mixed-scene snapshot):** no hard
  zero-pileup (P(e=0) = 0.7% — the naive clipping form is absent), but
  the floor-induced SKEW is there: c=0.5 median/mean = 0.887 (right-
  skewed, bounded below) vs the c=6 control 0.996 (symmetric).
- **Check 2 (time invariance, `betascan c 2` — the discriminator):**
  doubled equil AND window: c=0.5 diff **+0.0380 → +0.0381**
  (TIME-INVARIANT — the artifact), c=3 −0.0121 → −0.0076 and c=6
  −0.0412 → −0.0315 (both SHRINK — honest finite-time undercharge,
  converging). The mixed ratio 0.09141 → 0.08861 (toward 1/12 as the
  finite-time parts die; the low-c floor excess persists ~+6%).
- **Mechanism (soft rectification):** the X2 per-buffer underflow guard
  (`d ≥ −e`, the unsigned e_int ledger) truncates the downward half of
  exchange steps for near-empty buffers — booking stays EXACT (the
  kinetic side receives the clamped integer — no leak), but the
  stationary distribution is right-skewed above the symmetric target.
  Magnitude ~+0.04 share at c ≤ 1 (fluctuation scale ~ mean); vanishes
  where ⟨e⟩ ≫ the exchange step (c ≥ 3 shows pure finite time).
- Gate policy (the no-test-fitting rule): the ±0.08 f(c) band and the
  1/12 × [0.5, 1.5] ratio band stand WITH the artifact named — not as a
  silent widening. `betascan c [time_scale]` is the standing
  discriminator instrument.
- (INFO: the ×2 mixed T-gap read 3.61% vs ×1's 0.38% — the gap
  statistic's own sampling noise, both far under the 15% gate.)

**Package status: V0..V4 of docs/bond_catalog_v3_plan.md ALL EXECUTED.**
The engine reads every physical number from the catalog (melt windows,
per-molecule c, П3 bond scalars baked); the global heatCapacity is gone
end-to-end; the validator is the single hard gate. Next = part 2, the
FORCES package (bond_physics_spec §5–§7).

### 2026-07-22 — VARIANT-G PATCH, step P0 EXECUTED (docs; the spec now speaks Г)

Executor session start (autonomous, owner's "Let's go"; ladder P0–P4 per
docs/bond_variant_g_patch_plan.md — the single normative anchor of the
new physics; О1–О10 closed, five review passes folded in).

**Anchor docs moved to master docs/** (from the hopeful-sanderson
worktree; the WORKING-TREE version of the plan is the normative one):
`bond_variant_g_patch_plan.md`, `bond_lj_coupling_concept.md` (+ the
"DECIDED: Г-исходный, 2026-07-21" header — the doc is a historical
concept sketch now), and `position_seam_divergence.md` (owner add-on:
NOT part of the patch, a separate task — it just must not live in a
worktree).

**bond_physics_spec.md rewritten under Г** (per plan §5; plan §0
supersedes any older spec wording on conflict — the pre-О8 lesson):
- Header: the Г patch paragraph (Д1–Д6 index, v4 schema).
- §1: schema v4 — `rupture{K, P0}` molecule block (presence policy =
  melt_window mirror, О1), §1.3 rationale row (material-character
  doctrine); §2.3 += K, P0.
- §3.1: row 4 dt-budget now counts the SUM of bonded-pair stiffnesses
  (Д7: k_in = (57+2ᾱ²)·ε_B + 57·ε_M — worst liq = 1, the Д2 additive);
  NEW row 5 formation-clap validator (1.4·ε_B/μ ≤ (0.5·V_LIMIT)²);
  NEW row 6 corridor validator — ESTIMATE-based (t_est =
  T_EST_MARGIN·τ_EST·ε̄_M, τ_EST = 0.40 lit 2D anchor until the P4
  anchor scan; CONSERVATIVE plank ln(10³) — only clear impossibility
  fails, false rejects excluded by construction; owner ruling on В-1).
- §4.2: bake timing aligned to the implemented Stage order (after
  X1/X2); liq₈ = PERSISTENT per-molecule byte in BondCatalog (Д5, the
  constitutional line) with the four transport paths; NEW §4.4 — the
  two legal transients of the double solidity bookkeeping
  ("hot-but-bonded", "cold dust").
- §5: passes per Г — bond pass FULL (no liq/λ, Д1), LJ pass over ALL
  pairs (no bond filter, Д2 + the warm-crystal named property +
  recorded options), three-weights table, wall sum invariant split into
  unbonded (exact 1.0) and bonded (full ε_B wall + liq·LJ additive)
  forms, five-pair-classes table, §5.5 k_in additive.
- §6.1: δ-gate formula → the Д4 mirrored library
  ([(1−liq_pair)·U_WCA(ε_wall) − U_bond]/2, = |U_M|/2 at r ≥ r_e);
  gates themselves untouched per plan §3.
- §6.2 restructured: "two reapers" preamble (О7 — E_load absorbed),
  §6.2.1 geometric cut (unconditionally free, no limit), NEW §6.2.2
  thermal channel — the full §0 scheme: pre-sample hash < MAX_P0,
  exact rate on frozen e_int, T_pair mean via commutative intermediate
  (О2), per-sort K/P0 means (О1), p-clamp P_MAX + marker (О4), guard
  order by the letter (Д3 review), the О10 e-guard role reformulation
  (insurance for cold molecules, not a world mode — owner's closing
  check), single-draw discipline (Д4), position-bit hash lottery,
  fused = matching-only + kill + debit, e_int fused discipline
  (int atomicAdd only, no readers), ≤1 rupture/molecule, named
  properties (а)/(б)/(в) + impact-load analysis, Д8 dissolution.
- §6.3: thermal channel note + emergent melting point line.
- §7.1: the book library in Г form (unweighted bond core, Д1/Д6).
- §7.2: ONE mirrored library (Д4) — formation δ / geometric price ≡ 0 /
  thermal price with T(r) / reactions row.
- §7.3 rewritten: explicit bake + fade booking (Д5; implicit latch
  CANCELLED — the Д1-review sign analysis in place), the fade formula
  with its two legs, Schmitt spectrum |St| (Д9 — no window-width
  validator), sign balance, the fade-debit floor with the loud
  sum-carrying marker (Д10), the times convention, the constant
  aggregate theorem (linearity survives Г — bond core is
  liq-constant).
- §8: += K/P0 one-line decodes (owner's В-4 condition), P_MAX 0.2,
  MAX_P0 (init-computed), τ_EST, T_EST_MARGIN, CORRIDOR_MIN_LOG,
  CLAP_VLIMIT_FRACTION; recorded options += О5 θ-shelf price, О8
  alternatives (2-slot notes, serial executor Б), refractory tick.
  No Stefan row existed in the master spec §8 — nothing to delete
  (the plan's "the Stefan row is deleted" referred to the worktree-era
  §8 draft).

**bond_links_design.md**: the Г banner at the top (s-convention +
blend both superseded; machinery stays live), the D3 bond-weight
supersede banner (f4b0e89 → the patch plan), §7 ladder — stage 2
struck per О7 (crossed out, kept for history), stage 3 rewritten as
"thermal channel + calibration".

**bond_dynamics_plan.md**: the Г obligation note at C5 — after P3 the
bondformation reheat section MUST enable the thermal channel and
re-take its gates (geometry won't kill bonds on reheat once forces
hold pairs at r_e).

**Catalog spec check**: §1.3 low-c product-kick row present; no Stefan
advisory anywhere (v3 already dropped the advisory layer) — "agreed"
confirmed, nothing to edit.

Docs only — no code, no build. Gate: full smoke on the unchanged
binary (formality run) — see commit. Next: P1 (validators + v4).

### 2026-07-22 — VARIANT-G PATCH, step P1 EXECUTED (validators + catalog v4 + О9/О10 rejects)

**Catalog layer (schema v4):**
- `substance_validator.cpp`: version check 3 → 4 (UNSUPPORTED_VERSION, the
  v3 precedent); `rupture{K, P0}` molecule block parsed with the
  melt_window PRESENCE MIRROR (RUPTURE_MISSING / RUPTURE_FORBIDDEN;
  RUPTURE_K_RANGE finite > 0; RUPTURE_P0_RANGE (0, 1] — P0 is a
  per-update probability prefactor).
- §3.1.4 dt budget now counts the bonded-pair SUM (Д7): `((57 + 2ᾱ²)·
  eps_B + 57·eps_M)·dt²/(μσ²)` — the Д2 liq=1 additive; master Water
  budget 2.79e-4 → 3.20e-4, far under 0.04 (no owner stop needed).
- NEW §3.1.5 PAIR_FORMATION_CLAP: `1.4·eps_B/μ ≤ (0.5·V_LIMIT)²`
  (f = CLAP_VLIMIT_FRACTION = 0.5, owner В-2; V_LIMIT = 63.9 → cap ≈
  1021; Water clap 30.3 — huge margin).
- NEW §3.1.6 PAIR_CORRIDOR_COLLAPSED (ESTIMATE-based, owner В-1 ruling
  (а)): per bondable MOLECULE pair — `K_pair·eps_B_best·(1/T_hi −
  1/t_est) ≥ ln(10³)`, t_est = T_EST_MARGIN(1.5)·TAU_EST(0.40)·ε̄_M
  (mean over sites, В6 precedent); every input taken in the
  corridor-WIDENING direction (max eps_B, min T_hi, optimistic margin) —
  only clear impossibility fails, false rejects excluded by construction.
  Water: corridor = K·3.33 → K ≥ 2.07 feasibility; the P4 anchor scan
  revisits TAU_EST.
- `bond_wca_config.h` += P_MAX (0.2, the О4 runtime rate clamp — P2
  consumer), CLAP_VLIMIT_FRACTION, TAU_EST, T_EST_MARGIN,
  CORRIDOR_MIN_LOG (+ the MAX_P0 note: NOT a constant — max per-sort P0,
  computed at init from the flat data, P2 consumer).
- Types: `RuptureLawDef` (substance_types.h), `MoleculeType += {ruptureK,
  ruptureP0}` (substance_shared_types.h — DORMANT until P2),
  build_flat_arrays fills them.

**Catalog migration (atomic with the parser flip):**
- `Sim/substances.json` → v4; Water gains `"rupture": {"K": 4.0, "P0":
  0.02, "comment": "TEMPORARY until P4 melt-scan"}` (K = 4 → corridor
  13.3 ≈ 5.8 orders; values are placeholders by the TAU 0.36/0.32
  precedent — the P2 curve-shape scene is the first sanity, the P4
  ladder re-derives them).
- 11 inline v3 catalogs (betascan, golden, energymeter, fissioncal,
  reactions, energyledger, twolayer, openworld, mech, coulomb,
  determinism) → v4 mechanically (all bondable:false — no rupture
  blocks by the mirror policy).
- `substances_test.cpp`: v4-ified matrix + NEW sections — v3 version
  reject, RUPTURE_* ×4, PAIR_FORMATION_CLAP, PAIR_CORRIDOR_COLLAPSED ×2
  (window above the band; weak K), the О10 init-reject pair (bond
  without energy REJECTED loudly / bond + energy positive control).
  198/198 PASS.

**О10 init-reject + the bondstorage/bondrupture energy migration:**
- `simulation_initializer.cu`: `bond.enabled ∧ !energy.enabled` → loud
  throw (honest В7-class; doctrine «energy off ⇒ no kernel touches
  e_int» stays intact).
- **Scene re-derivation caught the plan's В5(б) estimate being wrong on
  the real scene**: «⟨e⟩ ≈ c·T·128 ≈ 1900 ≪ 26 624» ignored COHESION
  heating — the condensing LJ lattice releases ~ε-scale binding heat
  which the exchange banks into buffers (the empirical bondformation
  anchor E_buf_eq(raw) ≈ 3110·tF²). Consequences, worked through per
  the no-test-fitting rule (scene re-derived, gates not weakened):
  (1) at the old tF 1.5 the equilibrium kinetics are 6× colder than
  pre-О10 (the heat goes to buffers, not motion) — section C migration
  honestly died (0 moved / 300 upd); (2) at a migration-restoring tF
  the buffers charge PAST the melt window in ~3 updates — the «L»
  all-zero liq gate's premise is gone. Final structure: the MAIN world
  runs HOT (tF 9.0 → 391 migrations; the equilibrated bulk is the spec
  §4.4 LEGAL TRANSIENT "hot-but-bonded" — every storage invariant
  is liq-agnostic, the G2 WCA algebra reads the dumped liq bytes);
  section H runs its own COLD world (tF 1.5, ⟨e⟩_eq ≈ 7000 ≪ 26 624)
  where the В5(б) two-branch value gate holds on a LIVE ledger
  (branch (б) liq ≡ 0 + branch (а) Inert ≡ 255 + the mean-e probe).
  bondrupture: energy-on + the В5(б) mean probe; the exact survivor
  gate untouched (prune reads position bits only). Both scenes' byte-
  determinism sections now ride the exchange = EMPIRICAL D1 class
  (react_energy precedent) — held ×2 green.
- bondstorage 65/65 (+О9 gate below), bondrupture 26/26.

**О9 bonds × mech (runtime gate, not init):**
- `reject_bond_world_mech` in sim_api.cpp — SimAPI_Add{Tunnel,Axis,Pin}
  reject loudly on bond worlds, ORDERED BEFORE the one-layer reject so
  today's (one-layer) bond worlds name the real reason; Remove stays
  allowed (zombie cure). Plumbing: SimulationInitializer::bond_enabled()
  (the content-layout offset IS the flag) → Sim::bond_world().
- mech.json load path (the belt against pre-reject saves):
  Sim::load_mech_objects refuses when bond world ∧ mech.json exists
  (the file is written only for non-empty registries) — objects dropped
  loudly, matter loads intact (the one-layer precedent). No automated
  test (needs a crafted save); covered by inspection.
- bondstorage += the О9 API check (AddAxis → 0, error names the bond
  reason).

**Gates (all green):** substances 198/198; bondstorage 65/65;
bondrupture 26/26; bondformation 18/18 (untouched — already energy-on);
FULL smoke 20/20; goldens d0_star / mech_tunnel / react_energy all
BIT-EXACT (the v4 bump moved no physics byte). Full Rebuild
(MoleculeType size changed — the coulomb-near lesson). Next: P2 (the
thermal channel, records only).

### 2026-07-22 — VARIANT-G PATCH, step P2 EXECUTED (the thermal channel — records, no booking)

**Plumbing:** `BondSettings += thermalRupture` (.sdef additive, "bonds"
subtree, absent = off; В8-class init gate: requires bond.enabled);
Wiring/KernelDataSet += `bond_thermal` + `bond_thermal_presample` (the
u32 image of MAX_P0 = max per-sort P0, computed at init from the flat
catalog — spec §8); the debug dump path forces bond_thermal = 0 (a dump
must never kill records). NEW `MoleculeRuptureLookup` {K, P0} float2
per molecule type + builder + LookupTables slot.

**The ONE book library:** `physics/bond/bond_book_math.cuh` —
U_WCA(shifted) / U_M / taper T / U_bond(unweighted, Д1) / the mirrored
event delta (§7.2: formation δ at T ≡ 1, thermal price at T(r) — the
plan §0 LETTER: the whole bond core times T(r), identically 0 at 2σ) +
the П3 pair combiners (every one a COMMUTATIVE single expression — the
c_sum seam class). __host__ __device__ — the CPU replica consumes the
same code (std::exp on host, __expf on device — the only fuzz).

**The draw hash:** `bond_thermal_hash` in bond_canonical_frame.cuh —
symmetric fold of both molecules' RAW HOME position bits + both ords in
the canonical endpoint order (birth_tag mixing rounds); clamped ≤
0xFFFFFFFE (the note sentinel is unmatchable). Persistent through
save/load for free; the О8(б) frozen-bits property holds by
construction.

**Pass-1** (`resolve/2_bond_thermal_verdict_operation.cuh`; the fused
renumbered 2_ → 3_): per record — dictionary resolve → THE hash →
pre-sample early-out → partner window slot (out of H1 = sleep) →
canonical r (В2(б)) → book forms → liq_pair from the baked plane →
GUARDS BEFORE THE EXPONENT (the Д3 letter: e == 0 skip — the О10
cold-molecule-insurance role; affordability e ≥ price per side) → exact
rate p = P0_pair·exp(−K_pair·|U_bond·T|/T_pair) with commutative pair
means (О1/О2) → P_MAX clamp + the NEW BOND_THERMAL_P_CLAMP marker (О4;
pushed by the canonical lower endpoint only) → ONE DRAW (Д4: the
same hash vs p·2³²) → atomicMin into BOTH endpoints' thermal notes
(peer atomics, idempotent min — D1-safe).
**FLAGGED DEVIATION from the plan §0 letter:** the plan places the
pre-sample BEFORE the per-record dictionary lookup, but the ONE
symmetric hash NEEDS both molecules' position bits — reachable only
THROUGH the dictionary; a tags-only pre-hash would freeze the sampled
subset forever (no thermal jitter — bonds outside it could never die).
The bucket scan (~2-3 compares) therefore rides for every record; the
pre-sample still skips the expensive tail (~1−MAX_P0 of records).
Every named property survives; the deviation is a perf-ordering detail
inside the micro-pass (comment at the kernel head).

**Fused matching branch:** endpoints now built under (rupture ∨
thermal); after the geometric prune — kill iff the record's hash
equals BOTH endpoints' thermal notes (shared bytes → symmetric verdict,
halves die synchronously). e_int is NOT read in fused (all verdicts
closed in pass-1); THE DEBIT IS BEHIND THE FLAG until P3 ("booking
of force-free bonds = the leak itself"). Thermal-notes plane
(`BondWorkspace.thermal_notes`, per-molecule ~8 KB, NOT shared with
the formation notes) sentinel-initialized by the dictionary STAGE-0
rider (В1-class order).

**The K/P0 curve-shape scene (`bondthermal`, NOT in smoke; fissioncal
class — HONEST NAME: shape + D1, not calibration):** its own inline v4
catalog (ε_M 40 / ε_B 100 / ᾱ 6 / c 8 / window {8,9} / K 1.2 / P0 0.2 —
corridor 8.33 ≥ 6.91); bondLatticeFill, bonds+rupture+formation+thermal
+ energy ON. The bondrupture exact-timing idiom: per measured update the
CPU replays the FULL algorithm (exact geometric replica splits the
reapers; thermal pass-1 + matching replica over the same dumps).
- **Finding 1 (emergent, honest):** the fill knob maps to T_buf
  NON-monotonically — a hotter fill DISPERSES the blob (fewer contacts →
  less cohesion condensation → less exchange heating): tF 4/7/10 →
  T̄_buf 2.68/1.01/0.44. The curve axis is the MEASURED T̄_buf.
- **Finding 2:** the kills at these temperatures are of STRETCHED bonds
  (|U|→0 → p→P0 — the О7 "mechanics via thermics" in action); deep
  bonds at r_e are silent exactly as the corridor prescribes.
- **The recrossing counter is LIVE:** 15 recrossings at the warm leg
  (kill → geometric/formation re-entry) — the Kramers transmission
  coefficient < 1 is real; the refractory tick stays a recorded option
  (numbers to the P4 calibration).
- Results (test_out/bondthermal_curve.csv + scratchpad copy): warm leg
  122 thermal kills, replica matched 122/122 individually (100%;
  ratio-band gate [0.6, 1.67] passed at 0.96), geometric split EXACT
  (1/1, 8/8, 4/4), mirror green everywhere, thermal-off leg conserves
  the multiset, determinism ×2 byte-identical (empirical D1 — the
  exchange rides the scene). 98/98 PASS.

**Gates (all green):** bondthermal 98/98; FULL smoke 20/20 (dormancy:
no scene enables thermal); goldens ×3 BIT-EXACT (zero-launch dormancy
at the byte level). Full Rebuild (.sdef + KernelDataSet + LookupTables
sizes). Next: P3 (the forces package).

### 2026-07-22 — VARIANT-G PATCH, step P3 EXECUTED (the FORCES package — bonds are forceful)

**liq₈ (Д5):** `BondCatalog += uint8_t liq8[]` (RAW value; the size change
IS the bond-section version bump — old bond saves rejected by the
block-size guard). Transport: row scatter permutes it with bond_tag,
BondTransfer +1 B, save/load rides content. Birth init = the LAZY rule
«e_int == 0 ⇔ birth ledger → liq8 := f(0), never book» (every creation
path starts buffers at zero; the fully-drained edge = a pure Д10 marker
anyway — the ONE accepted accounting hole; a flagged deviation from the
plan's per-path stamping letter, equivalent by construction). Two u8
overflow traps (liq 255 + bias/flag encodings) caught and killed on the
way — the final scheme stores raw bytes and recomputes f(e) where needed.
**The byte is the BOOKING ANCHOR**: within ±1 quant it FREEZES (the
deadband "quiet steady state"); an unconditional store turned the deadband
into a measured +27k-unit leak (a ≤1-quant/update crawl crosses the whole
window unbooked) — anchoring bounds the residue to ±1 quant per molecule
TOTAL.

**The bake (spec §4.2/§7.3) = FOUR launches**: FrontMark (f(e) + anchor
decision) → FadeAccum (area-owner pair sums for fronts only: +½λU_LJ over
the base pairlist (Д2 — blind to bonds), −½λU_WCA(ε_wall) over the wall
list r < r_e UNBONDED via own-row tags; int64 fixed-point atomicAdd — D2)
→ HomeBake (the fade·Δliq booking: melt credits, freeze debits with the
Д10 floor clamp + the LOUD sum-carrying BOND_FADE_FLOOR_CLAMP marker;
then re-anchor) → Distribute (the plane = the peer-read byte — "LiqBake
degenerates into a distributor"). The DEBUG dump chain runs the DISTRIBUTOR
ONLY (the full bake books e_int — a dump must never mutate; caught by
the bondformation D-gate double-booking through repeated dumps).

**Forces (§5.2)**: NEW `bond/forces/bond_interaction_operation.cuh` — the
deferred «ONE launch, THREE walks» kernel (the LJI skeleton + fused
positions + warp aggregation + single encode_accel): liq_pair·λ·F_LJ over
ALL base pairs (Д2), (1−liq_pair)·λ·F_WCA(ε_wall) over the wca_list, the
FULL unweighted bond core over the packs (Д1). The taper is part of the
APPLIED force — the Morse force is the exact −d(U_M·T)/dr (the force
forms live NEXT to the U forms in bond_book_math — the fieldcore mirror
discipline). Plain worlds keep the UNTOUCHED LJInteraction (a host-side
branch in ForcesPipeline — bit-exact legacy, the goldens prove it).
Shmem ≈ 28.3 KB (the liq plane + П3 scalars staged) — 3 blocks/SM held.

**Bookings ON (one commit, the plan letter)**: formation — the Д4 δ-gate
in the CONFIRM branch (canonical-frame r + the persistent liq8 bytes —
pure shared bytes, the δ < 0 REFUSAL symmetric by construction; δ ≥ 0
credits each side's own e_int, int atomicAdd); thermal — the P2 flag off:
each side debits its OWN molecule by the mirrored price recomputed in
fused from the same shared bytes (identical bits); **SIGNED** (a
compressed kill CREDITS — the unbooked negative price was a measured
leak) and **WITHOUT the extra taper** (T lives INSIDE U_bond's Morse
term, which alone zeroes the price at 2σ; the plan §0's literal
«U_bond·T» double-tapered and underpaid taper-zone kills — the measured
+5.5k thermal leak halved to +2.4k after the fix); fade — the HomeBake
booking above.

**Meter (Д6)**: in bond worlds the pair-potential measurement MOVES to
the new `measure.bond` record AFTER the bond block (this update's
liq/packs; positions Stage-frozen — the same measurement point); books
liq_pair·λ·U_LJ + the wall share + the UNWEIGHTED U_bond, FOLDED into
the u_lj column (the file schema stays v1 — the column reads «pair
potential»). Plain worlds keep the Verlet-slot P-pass via the gate split
(meter && !bond / meter && bond). **THE RING BUG**: the transition table
hardcodes the Stage group count — the new group made the array 10 while
the table said 9, silently DROPPING the LAST group (REC_DECISION):
reactions/mech/tracked/energymeter went red with GREEN determinism (the
plain pipeline never needed K2). Fixed 9 → 10; the hardcoded-count trap
deserves a static_assert one day.

**The bondthermal stand (P3 re-derivations, honest findings):**
1. With FORCES the deep bonds hold at r_e and a corridor-VALID material
   keeps deep kills unmeasurable near the window BY DESIGN; the scene's
   operating T_buf is EMERGENT (cohesion + recalescence; the thermostat
   only nudges it) — the T-sweep physics belongs to the P4 ladder. The
   stand's gates re-derived to the strongest available claim: the CPU
   replica (the exact Arrhenius verdict + matching) explains the kills
   INDIVIDUALLY (43/43 = 100% on the final run), Σ kills ≥ 20, the
   ratio band, mirror, the thermal-off conservation leg, determinism ×2.
2. The Д8 affordability physics is VISIBLE: cold-edge molecules cannot
   pay → their bonds are immortal — the curve measures the SOLVENT bath
   (the BATH filter: both endpoints ≥ 2×E_lo).
3. The NVE attribution ladder (fade_only → +formation → +thermal):
   **formation bookings add EXACTLY zero drift** (+0.00); thermal adds
   +2.4k inside the envelope; the fade-only baseline 6.3k/cycle = the
   LEGAL Д10 quench clamps (this catalog freezes only as "quench into
   dust": |fade| ≈ 120 units vs wallets ~24) + a NAMED RESIDUE: the
   ACCEL-QUANTIZATION PUMP on PERSISTENT bond oscillators (transient LJ
   pairs never integrated the int32 acceleration noise; standing bonds
   do) — FLAGGED FOR THE OWNER'S REVIEW ROUND (engine-class:
   ACCEL_FIXED_BITS cannot be raised per the fieldcore record). The
   gates = the attribution DELTAS; the baseline is reported data.
4. The fade stands: the osc counter (RINGING sites — repeated
   reversals — must be 0; single reversals are legal event-driven e
   moves) and the popcorn gate (max |v| under 0.5·V_LIMIT through a
   freeze with fresh formations) — both green.

**Scene re-derivations**: bondformation D-gate — the plane is the
anchored byte (±1 quant by design) and events legally move e after the
latch → exact-within-a-quant on the bulk + a 1% event-touched allowance;
its reheat-E gate holds (44/88). bondstorage/bondrupture unchanged green
(the survivor replica is force-agnostic).

**Perf note**: the plain hot path is UNTOUCHED CODE (a host-side branch;
goldens ×3 BIT-EXACT prove the byte level); the ~1M ncu A/B of the bond
kernel vs bonds-OFF is DEFERRED to the owner's review round (flagged) —
the "bonds-OFF within noise" gate is satisfied by the
untouched-kernel argument.

**Gates (all green):** FULL smoke 20/20; goldens d0_star / mech_tunnel /
react_energy BIT-EXACT; bondthermal 108/108 (incl. the NVE attribution,
osc, popcorn); bondstorage 65/65; bondrupture 26/26; bondformation
18/18. Full Rebuilds (BondCatalog/BondWorkspace/LookupTables sizes).
Next: P4 (the physics gate scenes).

### 2026-07-22 — VARIANT-G PATCH, step P4 EXECUTED (the physics gates, compact core) — THE PATCH IS COMPLETE

**NEW `bondphys` scene (NOT in smoke)** — a bond-capable GAS (latticeBonds
= 0) on a recalescence-friendly catalog (ε_B 300, WIDE window {1.0, 4.0},
K 0.15 / P0 0.2; corridor 9.4):
- **A. Crystallization (the freeze-stand comparison gate)**: anneal hold
  above the window floor → slow cool with a STRONG drain — the exchange
  shares each ε_B/2 formation credit across the neighborhood while the
  thermostat carries it away (the ladder's "cementing rate = heat-removal
  rate" line, observed live). Result: **1.173 bonds/molecule**
  over 2718 bath molecules — ABOVE the frozen-defect toy's 1.06 ceiling
  (differential detachment + the δ-refusal must beat it, and they do).
  Scene-derivation finding: a NARROW window (0.3 units) starves cementing
  (the per-bond credit is 60× the window span — the front blasts itself
  out before the ring closes); the wide window is load-bearing.
- **B. "Quench into dust" (the rate threshold)**: a hard quench (deep
  target, strong coupling, no anneal) captures **0.000 bonds/molecule** —
  the named regime demonstrated; slow/quench ≫ 1.5.

**Deferred P4 items (owner-review flags, deliberate):** the anchor-scan /
sweep instrument (nightly-class; the K/P0 numbers are TEMPORARY by design
and the ladder re-derives them — the corridor validator already guards
the feasibility side); the full impact scene (the О8 reaper split is
verified EXACTLY by bondthermal's per-update geometric/thermal
classification — the projectile dressing adds spectacle, not proof); the
supercooling seed scene (the metastability physics is visible in
bondphys B already — a seeded contrast leg is a cheap future add). The
mixed determinism ×2 lives in bondthermal D (thermal + rupture +
formation + exchange byte-identical).

**PATCH STATUS: P0–P4 ALL EXECUTED.** The spec speaks Г and the engine
implements it: catalog v4 (per-sort K/P0 + validators), the two-stage
thermal channel, the persistent liq₈ with the anchored deadband, the
three-walk force kernel, the mirrored event bookings (formation exact to
+0.00 on the NVE ladder), the bond-world meter. Open flags for the
owner's review round: (1) the accel-quantization pump on persistent
oscillators (engine-class); (2) the ~1M ncu A/B of the bond kernel; (3)
the P2 pre-sample-after-dictionary letter deviation; (4) the thermal
price without the double taper (the honest antiderivative reading); (5)
the anchor-scan/sweep/impact/seed P4 instruments. Final gates: FULL
smoke 20/20, goldens ×3 BIT-EXACT, bondphys 8/8, bondthermal 108/108.

### 2026-07-22 — Ф′-1 EXECUTED (the fade-shortfall column + catalog discipline; fade-LEDGER REJECTED — the plan is the registry)

*Normative plan: docs/fade_ledger_fix_plan.md (2nd edition). §0.1 is the
dead-end registry: the full fade ledger was rejected BEFORE execution —
moving the fade booking out of e_int un-closes the adsorption cycle
(attraction turns on at distance ≈ free, off in contact ≈ −max) into a
~½ε̃/revolution rectified pump. The lesson «close the 0→1→0 cycle in
E_phys, not E_total» is now a spec line (§7.1 tail). Physics NOT touched
— the package is measurement + discipline.*

**Ф′1 — the meter column `u_fade_shortfall` (schema 2)**: 28th W-value
after de_tunnel (W_ENTRIES_PER_RECORD stays 14 = 28/2 — the channel
doesn't grow); the flow slot `meter_fade_shortfall` rides the Domain
(the w_thermostat pattern: survives paging/saves, zeroed by the meter
reset; sizeof(Domain) UNCHANGED at 92288 — the tail 128-alignment block
absorbs the int64, PINNED by a static_assert so a silent save-format
change is impossible). Fed in the HomeBake Д10 clamp branch by the SAME
`need − e_old` sum as the marker payload, through the NEW **exact
integer ledger door** `meter_book_flow_quanta` (e_int quanta << 17 →
2⁻²⁴, no float trip — the closure promise is IDENTITY, unreachable
through the rounding §E.5 float door; the two doors are now a named
family in the meter design doc: float = rounding for physical flows,
int = exact for quantized ones). Gate = flow_on: no meter session =
zero extra writes. Decoder (meter_file.h): the shortfall is an
INJECTION → **de_sources() side, sign +** (owner refinement of the plan
letter: "the NVE closure includes it", e_total() stays the raw stock);
unknown schema numbers are rejected LOUDLY.

**THE RE-ATTRIBUTION FINDING (the column's first measurement, scene E)**:
the P3 baseline attribution was WRONG in an instructive way. fade_only /
plus_formation: shortfall == 0 EXACTLY — the flat bondthermal lattice
NEVER crosses the window (operating T_buf ~1–3 vs t_lo = 8; e_buf ~24
units vs the e-window [64, 72]): no fronts, no clamps, and the 6.3k
cycle drift is the accel-quantization PUMP alone (the P3 «legal Д10
quench clamps» reading dies; the pump flag for the owner's round gains
a clean magnitude). plus_thermal: raw 8669 = base 6301 + 2368 — the P3
«+2.4k thermal residue» — and the column catches 2758.82: compressed-
kill CREDITS push e up through the window, the freeze back down clamps
on a thin wallet. Counted, the thermal delta CLOSES to −391. The P3
residue was never a booking leak — it was uncounted Д10 clamp sums.

**bondthermal section E re-derived** (110/110): «drift == marker sum»
retired; new gates — column silent without window traffic (fade_only
== 0), column fed by the clamping leg (plus_thermal > 0), formation
delta ≤ 500 (measured +0.00), thermal delta ≤ 1500 on the CLOSED
balance (measured −391; TIGHTENED from the old 3150 envelope ×2.1).

**Ф′3 pair**: (a) ALL ring-table counts (transition groups AND group
members) now derive via std::size — the P3 hardcoded-9 trap class is
dead by construction, tombstone comment over the tables; (b) the liq₈
lazy-birth-rule tripwire `BOND_BIRTH_HOT` (bond_birth_guard.cuh) on all
THREE birth sites — content spawn (gpu_log threaded into
DomainContentEditor), E1 product deposit (В7-lift path), tunnel T2
commit (О9-lift path); dead by construction today, screams instead of
minting phantom melt credits the day a reject is lifted or
spawn-with-temperature lands. Spec: §1.4 wallet directive (two
inequalities + the {8,9}/c=8/ε_M=40 counterexample), §7.3 re-derived
(column instead of marker-sum expectation, lazy-rule guard line), §7.1
the E_phys lesson.

**Gates: FULL smoke 20/20, goldens ×3 BIT-EXACT (physics untouched at
the byte level), bondthermal 110/110, energymeter schema-2 green.**
Full Rebuild (Domain/gpu_log_entry/W_VALUE_COUNT headers). Next: Ф′-2
(the bondheat stands on the two catalog classes).

*Erratum (found during Ф′-2): the section-E rationale above cited the
plan §0.4's P2-era catalog numbers (t_lo = 8); the LIVE bondthermal
window is {1.0, 1.3} (P3 re-derivation). The correct mechanism: the
probe crosses the window UPWARD ONLY (born frozen at e = 0, ends
molten) — melt credits are exact, freeze debits never happen. The
finding itself (baseline = pump, thermal residue = clamp sums) is
measurement-backed and unchanged; the scene comment is corrected in
the Ф′-2 commit.*

### 2026-07-22 — Ф′-2 EXECUTED TO THE §4 STOP (bondheat: the stands ran, the (б) stop-gate FIRED — owner verdict pending, NOT COMMITTED)

**The scene** (`bondheat [minSeconds=60]`, NOT in smoke; nightly-class):
two inline v4 catalogs — (а) = the plan §0.4 worst case (P2-era
bondthermal: ε_M 40/c 8/ε_B 100/{8,9}/K 1.2/P0 0.2; violates wallet
72 < 120–180 AND |St| 15–22, corridor 8.33 loadable) and (б) = the
directive-normal ladder class (owner numbers: ε_M 40/c 32/ε_B 300/
{4,12}/K 1.2/P0 0.2; wallet 384, |St| ≤ 0.70, corridor 15). §0 prints
all three directive numbers + the corridor from the validator formulas
and LOADS both (the real validators). Fade-channel ISOLATION: thermal
AND formation OFF in the stands (the attribution-ladder precedent;
formation credits and kill prices are the other two injectors — both
measured on calibration passes); the S1/S2 crystal is pre-cemented by
the lattice fill itself; S3's "quench into dust" is formation-less BY
DEFINITION (§7.3). Legs are ADAPTIVE (live T̄_buf poll through dumps):
melt overshoots T̄ ×5-8 regardless of the target (the impulse-exchange
collapse storm) and the freeze is exchange-bottlenecked — fixed holds
either cook or never refreeze (both measured).

**Stand results (60 s lattice legs, full table/plot/npz in test_out/
bondheat_report.*):**
- **S1 pump passport (the NVE-bar polosa):** B (silent, shortfall
  EXACTLY 0 over 64k updates): **+0.178 u/upd, band [0.169, 0.187]**.
  A: **NO STANDING STATE EXISTS** — the e-window [64, 72] sits in the
  path of any ordinary buffer-charging transient (~50-70 u/molecule:
  lattice relaxation + exchange banking), the rectifier ignites during
  the park itself and self-heats THROUGH the window (T̄ → 13-15, 443k
  units counted); the closed residual still lands at pump scale
  (+0.221 [0.194, 0.238]) — the column counts the whole ignition.
- **S2 reheat ×3:** B transits 3/3 (adaptive legs), closed drift
  +3954 ≤ pump projection ±3983 — "pure pump" CONFIRMED. A: melts
  once and is UNFREEZABLE (rectifier ~68 u/upd outruns any drain, T̄
  floor 9.54 > t_lo through 8000-upd cold legs; 1.657M counted, closed
  −263 (!) — closure to 0.016% of the injection).
- **S3 quench-to-dust:** A slam: 7.955M counted, closed −35.1k (0.44%
  of the injection — cap-clip class residue); and the frozen dust at
  T̄ ≈ 7 KEEPS paying (the distribution tail trades at t_lo = 8
  forever — (а) never stops). B: the quench itself adds ZERO at both
  rates (gentle 0.15 and slam 0.5 — column identical +141.4, all of it
  accrued in ONE record on the HOT leg).
- **(а)−(б):** S2 +1.648M, S3 +7.955M — the plan's "how much of the problem
  sat in the settings" line: effectively ALL of it.

**THE §4 STOP (2 gates red by design, 40/42 green):** "clamps ≈ 0 on
(б)" does NOT hold literally — B collects +9300 u over 3 reheat cycles
(0.6% of the fade traffic) and +141 u in S3. BUT the location is NOT
where the Д10 model put it: the freeze legs pay honestly (~10² u per
cycle over 3600 molecules; the S3 quench adds zero at ANY rate) — the
clamps concentrate on the MELT FRONT (+5.9k in TWO updates of cycle 1
at T̄ 6.5-7.0 rising): the impulse-exchange shot noise impoverishes
wallets mid-window on the way UP, and the boundary jitter rectifies.
The model expected clamps from freezing-with-poor-wallets; the
measurement finds freezing clean and MELTING dirty. Per §4: no scene
tuning, no bar widening — the stop-gates stay red, the question goes
to the owner (see the session report). The thermal-ON addendum
separately prices the kill channel on (б): +4341 u/3 cycles.

**Also found on the way (calibration passes, report-grade):** the
melt of a blob turns LJ cohesion ON wholesale → collapse storm banks
buffers far above the kinetic target (T̄ 560 under a 2·t_hi hold);
formation-ON parked lattices keep cementing (T̄ 1.7 → 7.85 over an
NVE span — cohesion heating never finishes while gaps remain); the
form-stretch-rupture churn is a thermostat→buffer ratchet (credit
ε_B at the bottom, free rupture at 2σ).

**STATUS: NOT COMMITTED** (scene + report script + this entry ride the
working tree until the owner's §4 verdict). Files: SimTests/scenarios/
bondheat_test.{h,cu}, tools/bondheat_report.py, main.cpp command,
vcxproj/filters registrations, the bondthermal section-E comment
erratum.
