# WebGPU portability audit (2026-10-22)

Read-only audit of `Sim/`, `InfiniteGpuWorld/`, `GCore/` against the WebGPU/WGSL
execution model. Context: the owner decided (2026-10-22) to retire both CUDA and
the Unity client and to ship ONE library that runs in the browser on every
device class (Android, iOS, macOS, Linux, Windows; Intel/AMD/NVIDIA/Apple/
Adreno/Mali GPUs). Multiplayer, if it ever comes, is server-authoritative, so
cross-vendor bit-identity is NOT a requirement; same-device determinism (D1/D2)
is.

Code size at audit time: ~27.1k lines of `.cu/.cuh`, ~18.7k lines of `.h/.cpp`.

WGSL/WebGPU constraints the audit measures against:

| Constraint | Guaranteed default | Typical real adapters |
|---|---|---|
| `maxComputeWorkgroupStorageSize` | 16 KiB | 32 KiB (desktop, Apple, most mobile) — to be confirmed by pilot telemetry |
| `maxComputeInvocationsPerWorkgroup` | 256 | 256..1024 |
| `maxStorageBuffersPerShaderStage` | 8 | 8..unbounded |
| `maxStorageBufferBindingSize` | 128 MiB | 2–4 GiB desktop, less on mobile |
| `maxBufferSize` | 256 MiB | same as above |
| 64-bit integers | none (no type, no atomics) | — |
| Atomics | i32/u32 only, storage + workgroup | — |
| Float atomics | none | — |
| Subgroups | optional feature, size 4..128 by vendor | — |
| f16 | optional feature (`shader-f16`) | `unpack2x16float` is core |
| Pointers into buffers | none (bindings + indices) | — |
| Readback | async only (`mapAsync`) | — |

## Summary verdict

Portable, with **no architectural blocker**. Several doctrines already in place
line up with WebGPU almost exactly:
- int32 fixed-point accumulation (D2);
- canonical rank instead of arrival order (D1);
- host-sized grids (no indirect dispatch needed anywhere);
- the decoupled owner thread, inbox and optimistic statuses;
- the aux workspace is already a stride arena.

The real work lies in seven areas, ranked by cost:

1. **Domain memory model.** Content lives in per-page `cudaMalloc` regions behind
   `void**` tables, and `Domain*` is cached in shared memory. It needs a single
   content pool with u32 slot bases. This is a redesign of the IGW storage layer.
2. **Narrow storage types.** int16/int8/u16/u8/fp16 SoA fields and the u64-packed
   pair lists all need manual u32 packing. This touches the `Domain` layout,
   `.sdef`, saves and paging.
3. **Per-molecule warp aggregation.** `tiled_partition<32>` +
   `labeled_partition` + `shfl_down` sit in the four hottest kernels and need
   replacing. Doing so changes the float summation order, so goldens change.
4. **64-bit integers and doubles.** Three 64-bit atomic sites (one of them is
   physics state: `s_q`), persistent 64-bit flow slots in `Domain`, and
   double-precision meter arithmetic.
5. **Warp ballot/scan code** hardcoded to 32 lanes (8 files).
6. **Shared memory.** 12 kernels exceed 16 KiB; 4 kernels (plus the field
   convolution at K=32) exceed 32 KiB.
7. **Host↔device synchronisation points.** The blocking spawn-with-bonds
   preflight, the throttle `cudaEventSynchronize`, and paging D2H.

## 1. Shared (workgroup) memory

All numbers are computed from current headers. `LJInteraction` 23640,
`BuildLJHistograms` 34780 and `BuildBasePairList` 25348 match the shmem test
logs exactly; static sizes match `ptxas -v` logs.

Window limits: H1 `LJ_LIMIT` 3072, H2 `MOLECULES_LIMIT` 4864, domain `LJ_LIMIT`
1792, domain `MOLECULES_LIMIT` 2048, `CHARGE_WIN_LIMIT` 3712.

### Over 32 KiB

| Kernel | Bytes | Block | Dominant data | Fix |
|---|---|---|---|---|
| `BondInteraction` | 43620 | 512 | float2 pos ×3072 (24.6K, required since the 2026-08-01 drift fix) + type/λ + liq ×3072 + lookups | Move type/λ, liq and lookups out of shared → ~25K (fits 32K). For 16K: read positions from storage (cache) or split the window in halves |
| `build_charge_window_kernel` | 38160 | 256 | mol_lj_ref + ChargeLambda ×3712 | Two-pass (count/scan, then scatter to global) → <32K; per-chunk tiling → <16K |
| `BondDictionaryBuild` | 37412 | 256 | tag u32 + mol u16 ×4864 + buckets int[2048] | Keep only the buckets in shared and stage to global scratch → ~8K |
| `BuildLJHistograms` | 34780 | 256 | int hist ×4864 + mol_ref ×4864 + lookups | Hist values ≤ `PER_MOLECULE_LIMIT`=16 → u8 hist (−14.6K); lookups to uniform → ~16K |
| `convolve_field_kernel` (K=32) | 37264 | 512 | 3K×3K source tile | K≤24 on 32K devices (21K), K=16 or row bands on 16K devices |

### 16–32 KiB

`meter_coulomb_ppass` 31744, `build_charge_pairlist` 29952,
`coulomb_interaction` 29768, `MeterBondPpass` 28680, `BuildLJScatter` 25928,
`BuildBasePairList` 25348, `LJInteraction` 23640, `MeterPpass` 21000,
`convolve` (K=24) 21040, `ScatterMoleculesByChunks` 20624 (u64 sort keys),
`BondFormationNotes` 18948, `UpdateLJPositions` 16464.

The common core is H1 window positions, 3072 × 4 B = 12 KiB. The kernels cross
16 KiB because of side arrays and the 4.1 KiB `MoleculeLJPositionsLookup`. The
cheap fixes are:
- lookups move to a uniform buffer;
- side arrays are read from storage;
- `BuildBasePairList` writes `pairlist_info` straight to global;
- Scatter packs its key into 32 bits if the canonical rank bits allow — not verified.

### Workgroup size

The default maximum is 256 invocations. The following run 512 threads today:
`LJInteraction`, `BondInteraction`, `BuildBasePairList`, `coulomb_interaction`,
`ScatterMoleculesByChunks`, `BondRowScatter`, and convolve at K=32.
`prefix_sum_kernel` runs 1024.

### Policy question

Is 32 KiB / 256 threads a hard requirement for the library? This is plausible:
every adapter class we target is believed to expose 32 KiB, but the pilot must
measure it. The alternative is to also carry 16 KiB variants.

## 2. 64-bit integers and doubles

### Physics state (exact semantics must be kept)

- `bond_workspace.h:149` `long long s_q[]` — latch S_i accumulator, written with a
  64-bit `atomicAdd` (`1_liq_bake_operation.cuh:323-326`).
- `domain.h:60,68,74` — persistent i64 flow slots (`meter_w_thermostat`,
  `meter_fade_shortfall`, `meter_w_mech`). They live in `Domain`, so they are
  paged and saved. They are written by 64-bit `atomicAdd`
  (`measurement_workspace.h:59,76`) from `thermostat_apply.cuh:113` and
  `body_resolve_operation.cuh:281`.
- The u64-packed pair lists (`pairlist_partners_6.h`, `pairlist_writer.cuh`,
  `basic_pairlist.h:30`): 6×10-bit deltas + 4-bit count. These become
  `vec2<u32>` (3+3 layout).
- e_int (u32) headroom arithmetic in exchange / K2 / tail / liq bake (u64 sums,
  `llrintf` to i64, saturation).
- `AngleU32` conversion through `__float2ll_rn` + wrap (`angleU16.h:45,96`) — this
  is integrator state.

### Identity and tie-break keys

- u64 sort key from the pos.x/pos.y bits in Scatter (in shared memory).
- `best_pos_key` in formation notes.
- `(grid.x, grid.y, slot)` key in `bond_dict_lookup.cuh`.

All of these become lexicographic `(u32, u32)` comparisons.

### Measurement only

- `MeasurementWorkspace` holds 8 i64 fields. There are no atomics: each domain
  writes one block via a shared i64 reduction, then `MeterFinalize`
  block-reduces across domains.
- The meter computes ½mv², u_lj, u_grav and u_coulomb in **double**, then
  `__double2ll_rn`.

### Technique (no 64-bit atomics needed)

A 64-bit add can be emulated with two u32 atomics and a carry:
- `old = atomicAdd(lo, v_lo)`;
- on wrap (`old + v_lo < old`), `atomicAdd(hi, 1)`;
- plus a sign-extension term on `hi`.

The final total is exact and order-free (commutative), which is all the
accumulators need; intermediate reads are never consumed. Reductions use
explicit (lo, hi) carries.

The meter's doubles need an f32 path with per-contribution quantisation. The
exact integer cross-checks of the meter tests must be re-derived; their
per-term rounding changes.

## 3. Warp-level code (all hardcoded to 32; `warpSize` is never used)

- **Per-molecule force aggregation** (float sum inside a labeled group, then one
  i32 atomic per molecule): `lj_interaction_operation.cuh:182,293-325`,
  `bond_interaction_operation.cuh:152,293`, `coulomb_pair.cuh:199,281`,
  `collision_pairing.cuh:153,230`.
  - **WGSL replacement A (recommended for the pilot):** encode per site and do one
    i32 `atomicAdd` per site. This is fully order-free and independent of
    subgroup size; the cost is more atomics, to be measured.
  - **Replacement B:** a segmented reduction in workgroup memory (sites of one
    molecule are contiguous in the window).
  - **Replacement C:** subgroups as an optional fast path.

  Every option changes rounding versus today, so goldens are regenerated.
- `warp_inclusive_scan.cuh`, `block_prefix_scan.cuh` (`__shfl_up_sync`,
  `NUM_WARPS = BLOCK_SIZE/32`) → a workgroup scan in shared memory.
- `1_build_lj_histograms_operation.cuh:18-28` — `__activemask` + 8× `__ballot_sync`
  emulating match_any inside a divergent loop → shared atomics.
- `coulomb_charge_sites.cuh:241-256` — single-warp ballot compaction →
  workgroup scan.
- `gpu_log_desc.cuh:74-77` (`push_warp0`) and
  `kernel_launcher_concepts.h:59` (`BlockSize % 32`) — trivial.

## 4. Atomics

- **int32/uint32:** ~45 sites (accumulators, histograms, slot claims, overflow
  queues, flags, min/max) — all map directly. The WGSL caveat: an atomic field
  must have type `atomic<i32>`, so buffers that are both atomically and plainly
  accessed need either a separate atomic pool (acceleration accumulators,
  `molecules_count`, `e_int` in bond resolve) or an all-`atomic<u32>` view with
  `atomicLoad`/`atomicStore`.
- **64-bit:** 3 sites — see §2.
- **float:** 4 sites (this contradicts the earlier assumption of zero; all sit
  in gated features that are already outside the D1/D2 scope):
  - thermostat brush accumulator (`thermostat_apply.cuh:234-238`);
  - gravity mass splat (`field_splat.cuh:72`);
  - Coulomb charge splat (`coulomb_grid.cuh:60`);
  - shared-memory COM (`gravity_domain_com.cuh:80-82`).

  All four become i32 fixed-point. That is a determinism gain: these features
  join the guarantee.

## 5. Other CUDA specifics

- **fp16 storage** (`mass_t`, `eps_24_sqrt_t`, charge, `half2`) is read-only →
  core `unpack2x16float`. The `shader-f16` feature is not needed. Check the
  `pack2x16float` rounding on the host-side writers.
- **Narrow ints in storage** (no u8/u16/i16 in WGSL storage): `lj_pos_t`,
  `vis_pos_t`, `rel_pos_t` (i16), `sigma_half_t` (i8), `liq_t`, `tracked_id_t`
  (u16), `mol_type_t`, `lj_type_t` (u8), `prune_mask` (u16), `front` (u8). All need
  manual packing. None is atomic.
- **Intrinsics:**
  - `__float_as_uint` → `bitcast`.
  - `__float2int_rn/rd/rz` and `__fmaf_rn` → explicit `round`/`floor` + conversion.
    WGSL `fma` may not be fused.
  - `__sinf/__cosf/__expf/__frcp_rn/rsqrtf` → WGSL builtins with
    implementation-defined precision. This is fine under the same-device
    guarantee, but each vendor gets its own goldens.
- **`__ldg`** (2 sites) → trivial.
- **`cooperative_groups`** (4 files) → see §3.
- **Raw pointers inside device structs:** `void** domains`, `DomainNeighbors*`,
  `DomainOffsets**`, `tracked_entries*`, `bond_zone_entries*`, and dozens inside
  `fields_state.h`, `mech_state.h`, `reactions_state.h`, `energymeter_state.h`.
  All become (binding, u32 offset).
- **Not found:** function pointers, virtuals, recursion, managed memory,
  `__constant__`, textures, cub/thrust, grid sync, device printf.

## 6. Data model and bindings

### Content block `[Domain | BondCatalog?]` (persistent; pages and saves)

- **`Domain`:** 92,288 B. SoA `Molecules<2048>`, 45 B/molecule, plus counters and
  three i64 flow slots.
- **`BondCatalog`:** 136,960 B. `partner_tag[1792][12]` u32 alone is 86 KiB.
- Total with bonds: 224 KiB per domain per layer.

### Aux block per active slot

| Component | Size |
|---|---|
| `DomainWorkspace` base | 447 KiB |
| — `BasePairList` = 22 × 1792 × u64 (`TailStash` aliases it) | 308 KiB (70% of the base) |
| Gravity | +16 KiB |
| Coulomb (ChargePairList 180 KiB) | +251 KiB |
| Bond (wall/wca lists, dictionary, `s_q`) | +204 KiB |
| All features | ~918 KiB per slot per layer |

The aux block is already an arena (`base + i*stride + section_off`, no pointers).
It is allocated for `activeDomainsMaxCount` slots, so on WebGPU that setting
becomes a per-device-profile value.

### Content paging

An IGW `SpatialPage` is one `cudaMalloc` of 16×16 = 256 full slots:
- ≈47 MiB without bonds and ≈117 MiB with bonds (2 layers);
- the size is the same regardless of how many slots are used.

The active set holds `void*` tables into those pages.

### Distinct regions per kernel

With lookups merged and the content in one pool, the maximum is 8: the
`E2 execute` tail and mech `BodyResolve`. Every kernel fits the guaranteed 8
storage bindings, given the arena below.

### Proposed WebGPU arena

| # | Buffer | Contents |
|---|---|---|
| 1 | ContentPool | Fixed-stride slots, both layers; IGW pages become slot ranges (a sub-allocator), not allocations |
| 2 | AccumPool | `atomic<i32>` acceleration x/y/ang, plus other atomically-shared fields if split out of `Domain` |
| 3 | AuxPool | As today, sized to the active slots |
| 4 | PairListPool | BasePairList, Charge, Bond/Wall/WCA as `vec2<u32>` |
| 5 | SlotMeta | Neighbours + slot bases + `DomainOffsets` |
| 6 | Lookups (uniform, <64 KiB) | Substance lookups, reaction tables, field kernel tables, constants |
| 7 | Misc | tracked, mech, tools, zones, spawn, counters, gpu_log |
| 8 | FieldGrids | Field grids |

### Binding-size limits (128 MiB guaranteed)

- AuxPool without pair lists, base: ≈940 slots.
- PairListPool: ≈425 domains.
- ContentPool: ≈1456 slots without bonds, ≈585 with bonds.

That is enough for ~100–250 active domains on mobile. Desktop adapters raise
the limit by an order of magnitude.

### Host memory (wasm)

Without memory64, the host page cache lives in a 4 GiB wasm32 heap. With pages
of 47–117 MiB, the page size, page cache size and OPFS spill must be designed,
not inherited. A smaller `REGION_SIZE` on web is probably needed.

## 7. GPU commands per update

`NARROW_PHASE_ITERATIONS = 10`. No launch needs an indirect dispatch: all grids
are host-sized, one workgroup per active domain plus stride loops.

| Transition | Plain, 1 layer | Plain, 2 layers | All features, 2 layers |
|---|---|---|---|
| Settle | 6 | 12 | 26 |
| Prepare | 6 | 12 | 12 |
| Stage | 1 (+4 with energy exchange) | 2 (+8) | 68 / 90 with meter |
| Loop ×10 | 30 | 60 | 110 (130 with hand) |
| Tail | 0 | 0 | 14 |
| TrailingSettle | 6 | 12 | 30 |
| Snapshot + readbacks | ~5 | ~9 | ~12 |
| **Total** | **~54** | **~107** | **~260–315** |

- **Early-exit dispatches** are still paid on WebGPU: 4 tail passes per layer
  (~99% empty), death drop, `ApplyRemovals`, and the mech registry passes.
- **Budget check.** At an assumed 2–10 µs CPU per browser dispatch, the full
  2-layer scene costs 0.5–3 ms CPU per update. The pilot must measure the real
  figure.

### Fusion levers, by size

1. **Batch layers into one dispatch** (layer = grid z). This halves every
   2-layer count.
2. **Fold Zero into Integrate:** −10 per layer per update. Mech's cross-layer mix
   needs ping-pong accumulators if it ever moves into the integrator.
3. **Seed accumulators with gravity in the integrator:** I+Z+gravity apply
   become one pass.
4. **Lower bound of the Loop:** 2 dispatches per iteration for all layers
   (integrate → global barrier → forces), +1 with mech.
5. **One-workgroup-per-domain prep chains** with `workgroupBarrier`: ChunkHist +
   Scatter, the LJ-prep chain. 12 → ~4–6 per layer (estimate; read-sets not
   verified).

## 8. Host↔device synchronisation

| When | Point | Kind | WebGPU mapping |
|---|---|---|---|
| Every update | `simulation_controller.cu:92` (`INFLIGHT_LIMIT=2`) | Blocking `cudaEventSynchronize` throttle | `onSubmittedWorkDone` promise |
| Every update | gpu_log tail ping-pong + `do_flush`; the meter rides it | Async | `mapAsync` ring |
| Every update | Snapshot count D2H, event query | Async | Removed on web: render reads the GPU buffer directly |
| Every update | Mech mirror | Async | `mapAsync` |
| Every update | Tools upload guard | Blocking event sync | — |
| On event | `domain_content_editor.cu:308-309` — spawn-with-bonds preflight | **Blocking D2H + `cudaStreamSynchronize`**; atomicity is decided on the GPU | Needs an async receipt/ticket |
| On event | Paging eviction / export / save (`page_io.cu:338-347, 519-529`) | D2H + stream sync | `mapAsync` + OPFS |
| On event | Active-set rebuild guard | Event sync | — |

## 9. Rendering

The snapshot (triple-buffered `DomainVisualSnapshot`) and the Unity fill pass
become an ordinary WebGPU storage/vertex buffer on the same device. The D3D11
interop, `ID3D11Multithread` and the cross-API mapping disappear entirely.

Snapshot buffers are sized by `viewedDomainsMaxCount` (~48 KiB per viewed
domain per layer). That becomes a device-profile value.
