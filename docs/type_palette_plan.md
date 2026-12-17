# Type palette — lifting the substance / atom-type limits

Status: EXECUTED (steps 1–7 landed 2026-10-23, commits b08208c / cfe6bbd /
21221f6 / 30ac852; the ncu verdict in §9). Owner
decisions 2026-10-23: Q1 MOL_SLOTS 255 (kept), Q2 ascending-id order (a
frequency order only if measured faster — not needed: the shared prefix
holds every real scene), Q3 SITE_SLOTS = WinH1 LJ_LIMIT with the skip
policy (no sites, ballistic drift, WARNING log), Q4 caps 32 768 / 32 768 +
the reactions-world u8 reject (256).
Companion: the limit registry in this plan's §1 was extracted from the code
on 2026-10-23 (`SimTests.exe shmem` numbers from the 2026-10-23 build).

## 0. Goal and the owner's constraints

- Thousands of molecule types (substances) and atom types (LJ types) per
  world. Sites per molecule type stays an init-time constant
  (`lj::PER_MOLECULE_LIMIT`, 16 today) — NOT part of this package.
- **Shared memory must not grow.** The two tables that dominate today —
  `MoleculeLJPositionsLookup` (64 × 16 × 4 B) and `MoleculeLJTypesLookup`
  (64 × 4 × 4 B), 5.1 KB together — should SHRINK (target ≈ ½).
- Overflow of a window limit must be deterministic, local, logged — never a
  crash, a NaN or a silent physics change. Reactions (`fusion[T×T]`,
  `rule_id` u8) and charges per molecule (`CHARGES_PER_MOLECULE_LIMIT`) are
  explicitly OUT of this package — revisited later.
- Determinism D1/D2, the pause invariant (`pauseinv`), goldens: all stay
  green. The palette is INVISIBLE to the physics by construction (§5.4).

## 1. Where the limits live today (registry)

Persistent / interop (NOT touched by this plan — they already allow 32 768):

| Field | Width | Note |
|---|---|---|
| `MolType` (`Domain.molecules.molecule_type_id`) | 15-bit index + bit A | LMOL v3, world saves, transfer packages, spawn buffer u16, worldgen fillers u16 |
| snapshot `packed` word / Unity `RenderPacking.TypeMask` | 15 bits | both display modes |
| `reaction_hashes` `type_index` | u16 | |

Compile-time table dims (the ACTUAL ceilings — this plan removes them):

| Constant | Value | Consumers |
|---|---|---|
| `molecules::TYPES_LIMIT` | 64 | every `TypeIndexedLookup<…, TYPES_LIMIT>`; shared staging in 8 kernels; `fusion[T×T]`; coulomb `[T×16]`; bond-render `sh_site_count[T]` |
| `lj::TYPES_LIMIT` | 128 | `LJPotentialsLookup`, `LJBondScalarsLookup`; `lj_type_t` = u8 while ≤ 256; bond-render `sh_sigma_half[L]` |
| `lj::PER_MOLECULE_LIMIT` | 16 | `[T × S]` tables; `Pack4` rows; scatter local arrays; `lj_id` u8 (≤ 256); `partner_ord` u8; charges |

Narrow per-site bytes (the REAL hard edges, kept, re-interpreted as PALETTE
indices by this plan):

| Field | Width | Where |
|---|---|---|
| `mol_scatter_ref` extra byte (`mol_type_t` = u8) | 8 | `dom_spatial.to_molecule[]`, `win_spatial.molecule_ref[]`; 4 dir + 12 idx + 8 lj_id + 8 type = 32 bits, **no spare bits** |
| `LjTypeLambda.lj_type` (`lj_type_t` = u8) | 8 | `win_spatial.lj_type_lambda[]`; struct pinned at 2 B (owner 2026-07-17, +4.3 % measured when widened) |
| `Pack4` element (LJ type of a site) | 8 | global `MoleculeLJTypesLookup` only |

Shared bytes today (`shmem`, WinH1 LJ_LIMIT = 3072):

| Kernel | Total | Type-table share |
|---|---|---|
| LJInteraction | 23 640 | 5 136 (potentials 516 + positions 4 100 + 1/m 260 + 1/I 260) |
| BondInteraction | ≈ 42 K | 6 676 (+ bond scalars 1 540) |
| BuildLJHistograms | 34 780 | 5 192 (positions + types 1 028 + counts 68) |
| BuildLJScatter | 25 928 | 4 168 |
| UpdateLJPositions | 16 464 | 4 100 |
| BuildLJTypeLambda | 7 240 | 1 096 |
| BasePairList / WallList / FormationNotes / meter | — | 516 (potentials only) |
| MoleculesIntegration | — | 260 (`max_lj_radius[T]`) |

Where the hot kernel reads the tables (`lj_interaction_operation.cuh`):
positions at line 152 (per window site, staging) and 279 (per own site,
torque arm); 1/m, 1/I at 338 (per molecule, group leader); ONLY the
potentials table (235) is read inside the partner walk (per pair). The
same holds for every prep kernel. **Everything but the potentials table is
O(sites), not O(pairs)** — that is what makes the design below cheap.

## 2. The design in one paragraph

The persistent per-molecule type stays the GLOBAL catalog id (`MolType`,
nothing changes in Domain / saves / transfer / spawn / reactions / mech /
snapshot Molecules mode). Each domain builds, once per update inside the
molecules prep, a **palette**: the ordered list of molecule types present
in its H2 window and of the LJ types those molecules use. Every per-site
byte in the domain's WORKSPACE (`mol_scatter_ref` extra byte,
`LjTypeLambda.lj_type`) becomes an index into that palette. Per-type tables
are materialized per domain in global memory in palette order, as a **CSR
of sites** (`site_base[p]` + packed `{rel_pos, lj_type}` rows) instead of
a dense `[P × S]` grid; kernels stage a PREFIX of the CSR into shared and
read the tail from the workspace (two-tier, identical values ⇒ bit-exact).
Migration needs no remap (the palette is rebuilt every update from the
window), reactions need no special case (products carry global ids, the
next prep picks them up), paging/saves never see a palette index.

## 3. Data structures

### 3.1 Global catalog tables (runtime-sized, replace the `TYPES_LIMIT` templates)

`data_set/structures/lookup_tables.h` keeps its role; the type-indexed
members become runtime-sized device spans allocated at init from the
catalog count (no `TypeIndexedLookup<T, TYPES_LIMIT>` for these):

```
struct CatalogSites {                 // the GLOBAL CSR of sites
    const uint32_t* site_base;        // [types + 1]   prefix over lj_count
    const rel_pos_t* site_rel_pos;    // [Σ sites]
    const uint16_t*  site_lj_type;    // [Σ sites]  global LJ id (u16 — Pack4 retired here)
};
per molecule type (global id): inv_mass, inv_moi, max_lj_radius, chemical_energy,
                               heat_capacity, liq_bounds   (existing, now runtime-sized)
per LJ type (global id):       LJPotential (4 B), LJBondScalars (12 B)
```

`MoleculeLJCountsLookup` disappears (`count = base[t+1] − base[t]`).
Cold kernels that index these by the GLOBAL type from `Domain` (thermostat,
exchange X2, liq bake, K2, reaction tail, meter chemistry, coulomb, the
integrator's `max_lj_radius`) keep doing exactly that, just through the
runtime-sized spans.

### 3.2 Per-domain palette (workspace, rebuilt every update)

New member of `LJWorkspace` (it is an LJ-prep product consumed by the LJ /
bond / visual kernels):

```
struct TypePalette {
    static constexpr int MOL_SLOTS  = 256;   // the ref byte      (§6 Q1)
    static constexpr int LJ_SLOTS   = 256;   // the lj_type byte  (owner: keep 256)
    static constexpr int SITE_SLOTS = WinH1Ops::Cfg::LJ_LIMIT;   // 3072 — derived from the density limit

    uint16_t mol_count, lj_count, site_count;
    uint16_t mol_global[MOL_SLOTS];          // palette -> global molecule type
    uint16_t lj_global [LJ_SLOTS];           // palette -> global LJ type
    uint16_t site_base [MOL_SLOTS + 1];      // CSR row starts (palette order)
    rel_pos_t site_rel_pos[SITE_SLOTS];      // 4 B
    uint8_t   site_lj_pal [SITE_SLOTS];      // LJ PALETTE index, 1 B
    float     inv_mass[MOL_SLOTS], inv_moi[MOL_SLOTS];
    LJPotential     potential[LJ_SLOTS];     // 4 B
    LJBondScalars   bond_scalars[LJ_SLOTS];  // 12 B (bond worlds)
};
uint8_t win_mol_pal[WinH2Ops::Cfg::MOLECULES_LIMIT];   // palette type per WINDOW molecule,
                                                       // parallel to win_molecular.mol_refs
```

≈ 22 KB per domain in global memory. `win_mol_pal` is what LJ prep reads
instead of `molecule_type_id[].index()` for window molecules — no
reverse map of catalog size is needed anywhere.

Admission (ONE rule, §4 step 4): a molecule type is admitted to the window
iff its sites fit in `SITE_SLOTS`, its LJ types fit in `LJ_SLOTS` and its
palette slot < `MOL_SLOTS`. `win_mol_pal` of a non-admitted molecule =
`PAL_NONE` (0xFF); the LJ scatter skips its sites (no sites ⇒ no forces,
no partners, ballistic drift for one update — owner decision 2026-10-23);
the event is a gpu_log WARNING `PALETTE_OVERFLOW{domain, kind, n_types,
n_molecules}`.

### 3.3 Shared staging — `PaletteShared` (one helper, every kernel)

`physics/helpers/palette_shared.cuh`:

```
struct PaletteSharedLayout {           // the Slot list a kernel appends to its SharedLayout
    SHARED_SITE_SLOTS = 512;           // 512 × 5 B = 2.5 KB   (the owner's halved budget)
    SHARED_MOL_SLOTS  = 128;           // 1/m + 1/I prefix: 1 KB
    site_base[MOL_SLOTS + 1]           // 514 B — always whole (read per site)
    site_rel_pos[SHARED_SITE_SLOTS], site_lj_pal[SHARED_SITE_SLOTS]
    inv_mass[SHARED_MOL_SLOTS], inv_moi[SHARED_MOL_SLOTS]
    potential[LJ_SLOTS]                // 1 KB — always whole (read PER PAIR, no tiering)
    [bond_scalars[LJ_SLOTS]]           // bond kernels only, 3 KB
};
```

Accessors (all `__device__ __forceinline__`, the ONLY way kernels touch
type data from now on):

```
palette::site_index(sh, pal, rank)        -> sh.site_base[pal] + rank
palette::site_rel_pos(sh, ws, idx)        -> idx < SHARED_SITE_SLOTS ? sh : ws   (two-tier)
palette::site_lj_pal (sh, ws, idx)        -> same
palette::inv_mass    (sh, ws, pal)        -> pal < SHARED_MOL_SLOTS ? sh : ws
palette::inv_moi     (sh, ws, pal)
palette::potential   (sh, lj_pal)         -> shared only
palette::bond_scalars(sh, lj_pal)         -> shared only
palette::global_mol_type(ws, pal)         -> ws.mol_global[pal]   (snapshot Atoms mode, coulomb, logs)
palette::global_lj_type (ws, lj_pal)      -> ws.lj_global[lj_pal]
palette::load_prefix(sh, ws, thread, block)   (block-cooperative; caller owns the __syncthreads)
```

The branch in the two-tier accessors is per SITE (staging / torque arm)
or per MOLECULE (1/m, 1/I) — never per pair. Both tiers hold identical
bytes ⇒ the choice of `SHARED_*` knobs can never change a result; they are
pure ncu knobs.

Byte budget of the type share in LJInteraction after the change:
514 + 2 560 + 1 024 + 1 024 = 5 122 B → with `SHARED_MOL_SLOTS = 64`
(512 B) it is 4 610 B vs 5 136 today; `SHARED_SITE_SLOTS = 256` brings it
to 3 330 B. The knobs are set by ncu in step 7, the plan only guarantees
"not more than today".

## 4. The palette build (molecules prep, after `BuildMolWindowRefs`)

New op `physics/molecules/prep/build_type_palette_operation.cuh`, one
block per domain, runs on BOTH ring preps (Settle and TrailingSettle —
it is a product of the window layout exactly like the mol refs; the
TrailingSettle instance is what the NEXT update's Prepare consumes, and
the pause `view_update` sees a fresh one for free — §5.3). Stages:

1. **Presence + histogram.** Walk `win_molecular.mol_refs` (≤ 4864),
   `atomicAdd(sh_count[global_type])`… a 32 768-entry u16 histogram is 64
   KB — too big for shared. Instead: a 32 768-bit presence bitset (4 KB,
   `atomicOr`) + the count histogram in the domain WORKSPACE (global,
   `atomicAdd` int, zeroed by the same kernel first; 64 KB per domain is
   acceptable, or u16 per type = 64 KB — both fine; chosen in step 1).
2. **Rank.** Prefix-popcount over the 1 024 bitset words gives every
   present type a canonical rank by ascending global id; the present ids
   are compacted into `mol_global[]` (first `MOL_SLOTS` by that rank; the
   rest overflow, step 4).
   Ordering choice (§6 Q2): **frequency order** (descending molecule count,
   tie by global id). Counts are integer atomics ⇒ order-free ⇒ the sort
   is deterministic. A ≤ 256-element bitonic sort in shared is trivial.
   Frequency order puts mass types in the shared prefix and makes the
   overflow victims the RAREST types.
3. **Sites CSR + LJ palette.** For admitted molecule types in palette
   order: `site_base` = exclusive scan of `lj_count(global)`; gather
   `site_rel_pos` from the global CSR; the LJ palette is built the same way
   (presence bitset over the global LJ ids of the gathered sites → rank →
   `lj_global[]`), then `site_lj_pal` is the rank of each site's global LJ
   id (a second pass over the gathered rows; the global→palette LJ map is a
   256-entry search in shared or a 32 768-byte workspace map — step 1).
4. **Admission.** Cut the palette where `site_base` would exceed
   `SITE_SLOTS` or the LJ palette would exceed `LJ_SLOTS` (a type whose LJ
   ids do not all fit is NOT admitted — one rule, no half-admitted
   molecules); types past `MOL_SLOTS` are not admitted. Log once per
   domain per update (`PALETTE_OVERFLOW`, WARNING).
5. **Scalars.** Gather `inv_mass/inv_moi` (molecule palette),
   `potential/bond_scalars` (LJ palette).
6. **`win_mol_pal`.** For every window molecule: its global type → palette
   slot (the bitset rank is already in shared) or `PAL_NONE`.

Cost: ≤ 4864 molecules + 1 024 words + ≤ 3072 rows per domain per prep,
block-cooperative, one launch. Expected well under the mol refs kernel it
follows (which already walks the same refs).

## 5. Consumers — the per-kernel checklist

The exact reader list (grep 2026-10-23, `to_molecule[]`, `get_lj_id()`,
`get_additional_data()`, `molecule_type_id[].index()`):

### 5.1 Producers of palette indices (LJ prep)
- `1_build_lj_histograms` — pose.mol_type ← `win_mol_pal[w]`; sites via CSR;
  skip `PAL_NONE`. Shared: drop positions/types/counts tables, add
  `PaletteSharedLayout` (34 780 → ≈ 33.5 KB).
- `3_build_lj_scatter` — same; the ref extra byte := palette slot.
- `4_build_lj_type_lambda` — `lj_type := site_lj_pal[site_index(pal, rank)]`.
- `4_update_lj_positions`, `lj_site_geometry.cuh` (`fetch_molecule_pose`,
  `window_slot_position*`) — `pose.mol_type` becomes the palette slot taken
  from the window ref (NOT from `Domain`): the helper gains a palette
  argument; the plain-world path stays bit-identical (same rel_pos bits).
- `4_build_domain_spatial_indices` — copies refs, no change.

### 5.2 Readers of the ref byte / lj_type byte (palette-indexed from now on)
- `lj_interaction_operation.cuh` (152, 218/235, 279, 338/343): positions
  → `palette::site_rel_pos`, potentials → `palette::potential`, scalars →
  two-tier. Shared slots 0/3/4/5 replaced by `PaletteSharedLayout`.
- `bond_interaction_operation.cuh` (295, 321, + slot 8): same + bond scalars.
- `build_base_pairlist_operation.cuh` (potentials by lj_type),
  `0_build_wall_list_operation.cuh`, `1_bond_formation_notes_operation.cuh`
  (potentials), `energymeter_phase.cuh` P-pass, `energymeter_bond_pass.cuh`:
  potentials/bond scalars by lj_type → palette versions (shared 516 → 1 024 B,
  the one place the budget grows by 0.5 KB; acceptable, flag in ncu).
- `3_bond_resolve_fused_operation.cuh` (236–238, 378–402): `own_type` from
  the ref = PALETTE → `palette::site_rel_pos / site_lj_pal / potential /
  bond_scalars`; the PARTNER's `p_type2` comes from `Domain` = GLOBAL →
  the global CSR / global tables. Both sources are valid; the plan's rule is
  "ref ⇒ palette, Domain ⇒ global", never mixed within one lookup.
- `bond_gather_operation.cuh` (`sh_sigma_half[LJ_TYPES]`,
  `sh_site_count[MOL_TYPES]`, `SideGeometry.rel`, 373/374, 455/456, 515):
  palette-sized shared tables (`sigma_half` by LJ palette, site count =
  `site_base[p+1] − site_base[p]`), rel positions via the two-tier accessor.
- `snapshot_gather_operation.cuh` `AtomsSource::type_id` → `global_lj_type(ws, lj_pal)` (one workspace read per site; Molecules mode reads `Domain` = global, unchanged).
- `2_bond_mutual_prune`, `1_liq_bake` (232), `collision_pairing` — read
  `get_lj_id()` / `get_mol_ref()` only: unchanged.

### 5.3 Readers of GLOBAL types (unchanged semantics, runtime-sized spans)
`thermostat_apply`, `temperature_field`, `exchange_phase`,
`1_liq_bake` (liq bounds), `collision_decide` (K2 tables — out of scope,
stays `[T×T]` with T = catalog count), `collision_tail_execute` (787:
global CSR + global tables by global type), `energymeter_fields`,
`energymeter_phase` chemistry, `coulomb_*` (charge tables by global type;
`inv_mass/inv_moi` by global type), `molecules_integration_operation`
(`max_lj_radius[T]` shared slot → one global read per molecule; the slot
goes away), spawn / worldgen / mech / `DomainContentEditor`.
The pause: the palette build sits in the molecules prep (Settle), which
`view_update` executes; it writes workspace only ⇒ the `pauseinv` witness
(raw content blocks) is untouched by construction.

### 5.4 Why the physics cannot change
Every value a kernel reads through the palette (rel_pos bits, LJPotential
bytes, 1/m, 1/I, bond scalars) is a byte copy of the global catalog entry;
the window slot order is produced by the same canonical scatter (chunk ×
rank); the accumulation order is unchanged. Hence `golden check` on every
golden and `determinism` are the acceptance gate: a bit difference = a
bug in the port, never "expected drift".

## 6. Open questions for the owner

- **Q1 — `MOL_SLOTS = 256` per window.** Bound by the ref byte (4+12+8+8
  bits, none spare). With `PER_MOLECULE_LIMIT ≤ 32` the `lj_id` field needs
  5 bits; re-cutting the ref as 4+12+5+11 would give 2 048 palette slots.
  Recommendation: keep 256 for this package (the admission rule covers
  overflow), record the 5/11 re-cut as the upgrade path. `lj_pairlist_info`
  shares the template but not the field split — untouched.
- **Q2 — palette order:** frequency (recommended, §4 step 2) vs ascending
  global id. Both deterministic.
- **Q3 — `SITE_SLOTS = WinH1 LJ_LIMIT`.** The owner's "derived from the
  density limit": Σ sites over distinct admitted types ≤ Σ sites of window
  molecules, which the H1 density limit bounds for sites INSIDE H1; types
  present only in the H2 ring inflate the count slightly. Accepting 3072 as
  the capacity with the overflow path as the safety net (the "black hole"
  gameplay response to a true density overflow is a separate feature).
- **Q4 — catalog caps after the change:** validator `ATOM_TYPES_LIMIT` /
  `MOLECULE_TYPES_LIMIT` → 32 768 (the interop word). Reactions keep their
  own loud reject when `T×T` exceeds a budget (proposal: 16 MB ⇒ T ≤ 4 096
  in a reactions world) until the reactions package revisits the matrix.

## 7. Steps (each builds, smoke-green, one commit)

1. **Global catalog CSR + runtime-sized spans** (`CatalogSites`, spans for
   the per-type scalars; builders in `orchestration/init/`; `Pack4` retired
   from the global table; `MoleculeLJCountsLookup` retired). Shared staging
   of the 8 kernels is NOT touched yet: they stage from the new spans into
   the OLD dense shared slots through a temporary adapter (`load_from`
   gathers `[T×S]` from the CSR). Validator limits unchanged. Gate: smoke +
   goldens bit-exact.
2. **Palette infrastructure, producers only.** `TypePalette` +
   `win_mol_pal` in `LJWorkspace`; `build_type_palette_operation` wired into
   `molecules_preparation_phase` after the mol refs on both preps;
   `palette_shared.cuh` helpers; gpu_log `PALETTE_OVERFLOW`. Nothing
   consumes it. New smoke scenario `palette`: palette == sorted distinct
   types of the window (host mirror over `SimAPI_DebugDumpContent`), CSR
   rows byte-equal to the catalog, `win_mol_pal` consistent, determinism ×2.
3. **The switch (one commit, mechanical through the §3.3 accessors):** §5.1
   producers + §5.2 readers together — a palette byte and a global byte can
   never coexist in one ref array, so this is atomic by nature. Dense
   `TypeIndexedLookup` shared slots removed from all 8 + 3 kernels;
   `molecules_integration` drops its slot. `shmem` rows re-stated. Gate:
   smoke (all 24), goldens, `determinism dump ×2 + cmp`, `pauseinv`,
   `bondstorage/bondrupture/bondformation` (bond readers), `energymeter`,
   `reactions`, `bondreact/bondinherit` (the tail reads the global CSR),
   render (`SimAPI_GetBondCount` + a snapshot dump in Atoms mode).
4. **Lift the catalog caps**: validator 64/128 → 32 768 / 32 768 (Q4),
   `molecules::TYPES_LIMIT` / `lj::TYPES_LIMIT` retired or reduced to the
   reaction-world reject; `substances_test` expectations; `lj_type_t` alias
   retired (palette byte everywhere). New scenario `palette many`: a
   generated catalog with 2 000 substances / 3 000 atom types, 1 000 updates,
   NVE closed (energymeter), determinism ×2.
5. **Overflow scenario** (`palette overflow`): 600 substances × 1–16 sites
   spawned into one window → the log reports the expected non-admitted
   count, no NaN, skipped molecules drift ballistically, determinism ×2 on
   the overflowed scene.
6. **Docs**: CLAUDE.md pipeline notes (prep sub-pipeline list + the
   "limits" paragraph), `docs/render_buffers.md` (Atoms-mode type decode),
   this plan → report.
7. **ncu**: LJInteraction / BondInteraction / BuildLJHistograms /
   BuildLJScatter Duration ≥ 4 runs each on Water+Benzene and on a bond
   solid scene, before vs after; set `SHARED_SITE_SLOTS` /
   `SHARED_MOL_SLOTS` from the data (owner rule: perf by ncu only; spills /
   stack frames explained before any number is quoted — the scatter's
   `v_*[MAX_SITES]` local arrays are pre-existing and must not grow).

## 8. What this package does NOT do (recorded)

- Sites per molecule type stays 16 (`lj_id` u8, scatter local arrays,
  charges tie-in, `RADIUS_LIMIT` geometry) — init-time validation.
- Reactions: `fusion[T×T]` u8, `rule_id` u8 (255 rules), `ReactionRuleGpu`
  product ids u8 → need u16 before a reactions world can use > 256 types;
  the reactions package owns it (a loud init reject guards it meanwhile).
- Charges per molecule (16, `[T×16]` tables by global type).
- Hot-add of catalog types at runtime (made cheap by the palette — kernels
  never see the catalog size — but a separate API/feature).
- The 5/11 ref re-cut (Q1) and `LJ_SLOTS` 256 → 1 024 via the two spare
  `lambda` bits (owner: keep 256).

## 9. Execution report (2026-10-23)

- Step 1 (b08208c): `CatalogTables` + `ArrayLookupJob`; the cold readers
  switched; goldens bit-exact.
- Step 2 (cfe6bbd): `TypePalette` in `LJWorkspace`, `BuildTypePaletteOperation`
  (12.1 KB shared), `SimAPI_DebugDumpPalette` ("LPAL" v1), the `palette`
  scenario in SMOKE_SET.
- Step 3 (21221f6): the switch. One bug on the way: the build counted the
  window by `win_molecular.layout` (the LJ prep's site layout, zero on the
  first prep) — empty palettes, zero forces; fixed to
  `molecules_data.window.layout`, the scenario now asserts SELF refs ==
  molecule count. Shared after the switch (bytes, `shmem`): LJInteraction
  23 640 → 23 112, BuildLJHistograms 34 780 → 32 656, BuildLJScatter
  25 928 → 24 832, UpdateLJPositions 16 464 → 15 432, BuildLJTypeLambda
  7 240 → 9 216, BuildBasePairList 25 348 → 25 856.
- Steps 4–5: caps 32 768 / 32 768 (`substances_test` 32 769), the reactions
  tables sized by the catalog (`ReactionsTickInput::types`) with the u8 reject
  at 256 types; `palette` legs `many` (1200 substances / 1500 atoms),
  `overflow` (OVERFLOW_MOL), `overlj` (OVERFLOW_LJ), each with determinism ×2.
- Step 7 (`tools/palette_ncu.ps1` + `tools/palette_ncu_agg.py`, 4 runs per
  scene, Benzene + Water ~1 M sites, full table in
  `ncu_reports/palette_ncu_report.md`). Round 1 (pal3, two palette builds
  per update): Benzene +37 us / Water +111 us per update — all of it the new
  BuildTypePalette launch (70 / 111 us each, twice). Round 2 (pal4, 30ac852:
  one build per update on the Settle prep, the dump rebuilds it; types
  cached in shared; 512 threads): per update Benzene **-48 us**, Water
  **+2.5 us** — the gate (<= +100 us) holds. Per kernel: BuildTypePalette
  +74 / +116 us (the only real cost), LJInteraction +1.4 % on Benzene inside
  its 76 us spread and flat on Water (528 B less shared), BuildLJHistograms
  -10 / -13 us (2 -> 3 blocks/SM), BuildLJScatter +4 / +12 us. Noise floor:
  BuildBasePairList spread 1.1 ms (Benzene), LeapfrogIntegration 0.3 ms
  (Water). Follow-up recorded: the palette build is one latency-bound block
  per domain (caching the gathers did not move it) — parallelize over the
  window or fuse the presence pass into BuildMolWindowRefs.
