# LJPartSim — Full Code & Architecture Review (2026-07-02)

Purpose: preparation for a refactoring pass. Produced by an 8-track parallel review
(kernel framework, data layer, LJ pipeline, molecules pipeline, orchestration/API,
domains/paging, lookups/logging/diagnostics, cross-cutting architecture).
All findings below were verified against the working tree (line anchors are to
working-tree state on 2026-07-02, including uncommitted decouple work).

---

## 1. Executive summary

**The architecture is fundamentally sound.** Dependency direction across layers is
clean — no upward violations were found anywhere (core → data → physics/domains/visual →
orchestration is respected by the include graph). The pipeline/operation/launcher
framework, the D3 paging protocol, the triple-buffered snapshot path, and the
lookup manager/assembler design are all keepers. **This is a packaging and
consolidation refactor, not an architectural rewrite.**

The debt concentrates in five clusters:

1. **Real bugs** — 6 confirmed defects worth fixing *before* restructuring (they change
   semantics any refactor must preserve), plus ~10 latent ones (§2).
2. **Error-handling policy** — `CHECK_CUDA_ERROR` calls `exit()` inside a DLL loaded by
   the Unity Editor; failed init leaves a half-alive `g_sim`; exceptions can cross
   `extern "C"`. One decision (propagate + `SimAPI_GetLastError`) unblocks a chain of fixes (§3.2).
3. **Dead code** — ~30 files/subsystems are dead, several of them *non-compiling if
   instantiated*, and two are actively dangerous (a dead prefix-sum copy missing
   already-fixed race barriers; a "golden" A/B harness that compares fused vs fused) (§4).
4. **Mechanical duplication** — 4 prefix-sum copies → 1; 19 lookup/builder headers → ~5;
   3 storage I/O pipelines → 1; 2 fill strategies ~90% identical; LJ site geometry
   copy-pasted ×3 (§5).
5. **Packaging** — structure lives only in `.vcxproj.filters`; `*_import.h` god-headers
   re-export constants and amplify rebuilds; two namespace-style generations; typo'd
   filenames (§6).

Suggested phasing: **P0 bugs → P1 dead-code purge → P2 error policy → P3 physical
restructuring → P4 consolidations → P5 pre-D2 hardening** (§7).

---

## 2. Confirmed and latent bugs

### 2.1 Fix first (P0) — real defects, independent of any refactor

| # | Where | Defect |
|---|-------|--------|
| B1 | `base_prefix_sum.cuh:71` (also `:203`, `aos_partition_prefix_sum.cuh:80`) | **Shared-memory OOB write in the warp scan**: `warp_sums[lane] = scanned_warp` is executed by all 32 lanes of warp 0, but the array has `BLOCK_SIZE/32` (=8) entries. Masked today by shared-memory layout luck; UB, trips compute-sanitizer, and is a landmine for any BLOCK_SIZE/layout change. Fix: guard with `if (lane < NUM_WARPS)`. `mini_prefixsum_kernel.h:74` is safe only because 1024/32 = exactly 32. |
| B2 | `1_build_lj_histograms_operation.cuh:242-248` | **Unclamped `total_mols_in_window` in STAGE 3**: STAGE 2 clamps to `n_win_mols`, STAGE 3 uses the raw value → OOB read of `sh_molecular_hist` and OOB write of `chunks[]`; the unclamped value is stored into `layout.part_count` and later walks `build_chunk_prefix_sum` off the chunk array. Currently shielded only by the upstream IW-build cap — same defect class as the past H2-overflow crash. Fix: reuse `n_win_mols` in both places. |
| B3 | `4_transfer_molecules_operation.cuh:21-23` | **RETRACTED (false positive, verified 2026-07-02):** overshoot threads of `ThreadsPerDomainGrid<9>` are already cut off by the per-thread guard in `generic_kernel.cuh:23` before `process()` runs. Residual (non-bug) risk: the guard makes `__syncthreads()` inside such ops UB — the unenforced framework invariant tracked under §5.10 (concept repair). |
| B4 | `active_domains_index.cu:86-128` | **`apply_deltas` adds before removing** while the capacity check tests only the *final* count. Peak occupancy `count + to_add` can exceed capacity → `add_domain` silently refuses, the swap reports success, domains are just missing. Worst case (full replacement at capacity): every add dropped, empty world. Fix: remove-first ordering or peak-aware check + loud error on drop. |
| B5 | `spatial_page_manager.cu:81-94, 196-214` | **Evict→re-add race loses world content**: region is marked `cached_on_disk` at *collect* time, but the `.spp` write happens later on the save thread. Re-entering the region before the write completes loads a missing/half-written file → load `continue`s → region silently regenerates from the template, discarding simulated content. Fix: resurrect from `m_pending_pages`/`m_saving_pages` in `add_domains`; mark `cached_on_disk` only after a successful write. |
| B6 | `exp_index_counter.h:43` | **Operator-precedence bug in the Q16 policy**: `return data == ((SCALE * int(data)) + 0x8000) >> 16;` returns a *comparison* (0/1), not the value. Latent (nothing calls `start_counter()` yet) but sits directly under the planned λ soft-intro feature. Fix: delete `data ==`. The FMA specialization is correct — add a host-side unit check comparing the two policies. |

### 2.2 High-priority latent / systemic defects

| # | Where | Defect |
|---|-------|--------|
| L1 | `cuda_error_check.h:24` | `CHECK_CUDA_ERROR` → `exit(EXIT_FAILURE)` in a DLL: any transient CUDA error (TDR, alloc failure) kills the Unity Editor. Used pervasively, incl. per-frame render path and destructors. The single most consequential defect in the codebase. See §3.2. |
| L2 | `sim_api.cpp:80-81, 56-62` | Failed `initialize()` leaves `g_sim` non-null; `check_initialization` tests only the pointer → all subsequent API calls run against a partially constructed instance; `SimAPI_IsInitialized` lies. |
| L3 | `sim_api.cpp:65` etc. | `SimAPI_Initialize`/`Update`/`RegisterUnityRender` have no try/catch while init paths can throw → exception across `extern "C"` = UB in Unity. (`Save/Load/LoadSubstances` do catch — inconsistent.) |
| L4 | `Sim.h:24`, `Sim.cu:165-194` | `SubstancesData` stores raw pointers into `g_catalog` vectors; `SimAPI_LoadSubstances` during a live sim rebuilds those vectors → dangling pointers under the running sim. Deep-copy or reject reload while initialized. |
| L5 | `world_gen_settings_utils.h:19-34` | Strategy keys derived from `typeid().name()` (MSVC-format string surgery) are used as factory keys **and persisted into settings JSON**. Breaks the Linux port *and* save compatibility. Replace with explicit `static constexpr const char* NAME`. |
| L6 | `1_molecules_integration_operation.cuh:54-59, 96-99` + transfer path | Frozen skin tests only W/E/S/N; at a concave corner (N and E present, NE absent) a molecule can exit diagonally with no receiver → **silent deletion, no log** (compacted out of sender, never pulled). Minimum: gpu_log event for "leaving with no receiver"; then decide diagonal skin coverage. |
| L7 | `remove_molecules_kernel.cuh:63-95`, `spawn_molecules_kernel.cuh:29-54` | Content-edit kernels can mutate frozen-skin molecules, desynchronizing live state from frozen storage (violates the paging premise; overlap on page-in). Needs a skin-aware clamp or an explicit "edit invalidates storage" decision. |
| L8 | `angleU16.h:89-96` | Angular-velocity quantization dead-band: `ω·dt` rounds to nearest of 65536 steps per call with no residual; any \|ω\| below ~0.5% of the limit rounds to zero **every step** → slow rotation permanently frozen (systematic bias). Fix: fractional-step residual or float-θ integration. |
| L9 | `lj_debug_control.*`, `world_simulation_manager.cu:247-301`, `0_lj_integration_pipeline.cuh:30` | **`g_use_fused_lj` is write-only** — the pipeline launches the fused kernel unconditionally; `debugRunLJAndDump(use_fused=false)` compares fused vs fused, so the golden A/B always passes. The reference kernel no longer exists. Delete the flag + params + stale comments, or restore a reference kernel. |
| L10 | `5_build_verlet_list_operation.cuh:193`, `verlet_partners_6.h:76` | 10-bit relative-index overflow is Release-silent (`assert` compiled out, then `& 0x3FF` wrap) → valid-looking wrong partner index → silent physics corruption. This is the known ~0.33 density ceiling; add a logged range check at insertion (cold path). |
| L11 | `gpu_log_session.cu:116-164` | `do_flush` correctness depends on the sim stream being *blocking* (sync null-stream memcpy drains it). Undocumented; breaks when D2 moves sim off blocking semantics. Same class: debug-API GPU-ordering rationale at `Sim.cu:197-201`. Tag/fix before D2. |
| L12 | `Sim.cu:202-208` | Debug-API gate reads `isPausedRequested()` (requested atomic, not applied owner state) → `SimAPI_Pause` + immediate `SimAPI_DebugPrepareLJ` can mutate domain state on the API thread concurrently with an in-flight owner tick. Route debug ops through the inbox. |
| L13 | `log_session.cpp:7, 33` | Ambient logger is a non-atomic raw static read concurrently while `~LogSession` writes nullptr — data race + use-after-free window at teardown. Minimum: `std::atomic`; better: `shared_ptr` snapshot. |
| L14 | `snapshot_buffer.cu:79-84` | `latestCount()` reads pinned `prev.meta.total[]` assuming the previous publish's D2H landed; with `INFLIGHT_LIMIT=2` it may still be in flight → formal host/DMA race, count stale by up to 3 slots. Guard with a dedicated event + `cudaEventQuery`. |
| L15 | `main_controller.cu:67-100` | Blocking inbox commands (`makeStep`/`save`/`attachVisuals`) post-and-wait with no owner-liveness check and no promise fulfillment on loop exit → deadlock/`broken_promise` the moment shutdown order changes. Add an `m_alive` guard + drain promises at exit. |
| L16 | `d_pointer.h:13` + `debug_focus` machinery | `DebugFocusSession` device memory is never initialized (`clear_all_using_first_block` has zero call sites); `FocusSingle::EMPTY` never established. Latent (no diag op launched), but re-enabling any of them reads garbage and its `atomicCAS(…, EMPTY, …)` never succeeds. |
| L17 | `fixed_point.h:54-65` | Runtime `make()` wraps out-of-range values (constexpr twin saturates) → one molecule past margin silently corrupts a quantized position instead of pinning. Saturate or assert. |
| L18 | `storage_controller.cu:65-81` | World switch protects the *old* world's full rect from eviction and never revisits it → old world's pages leak in VRAM forever (latent, single-world today). Also `find_world(...)->` unchecked null derefs at `:74,79`. |
| L19 | `domains_index.cu:55-62` | `get_position_by_index` throws `std::runtime_error` deep in the rebuild path with no catch → `std::terminate` in the DLL. Convert to logged-skip. |
| L20 | `pinned_buffer_pool.h:98-114` | `shutdown()` frees only `m_available`; in-flight buffers leak; `acquire()` after shutdown blocks forever. |
| L21 | `Sim.cu:1`, `sim_api.cpp:2`, `sim_api.h:4` | `#include "sim.h"` vs file `Sim.h` — works on Windows, breaks the planned Linux build. |
| L22 | `spatial_page.h:75-79`, `spatial_page_manager.h:123-126` | Resolve path: `find_page` can return nullptr (deref'd unconditionally); `resolve_slot` on a missing domain fabricates garbage device pointers from slot −1. Reachable after a B4-style degraded swap. |
| L23 | `unity_buffer_filler.cu:180-240` | `d3dLockEnter/Leave` and map/unmap are not RAII; safe today only because errors `exit()`. The moment L1 is fixed, any error between them deadlocks Unity's Present. Add guards *together with* the L1 fix. |
| L24 | `h_array.h:94` | `std::memset` without `<cstring>` (transitive-include luck) + copy-pasted "cudaMalloc failed" message for `cudaMallocHost`. |

Minor findings (magic numbers, stale comments, `printf` vs gpu_log, missing
`static_assert` ties between bitfield widths and config limits, implicit lossy
conversions, unchecked event calls, `cudaEventCreate` without `DisableTiming`,
`std::format` eagerly evaluated in filtered LOG_DEBUGs, `##__VA_ARGS__` extension,
etc.) are folded into the roadmap items in §7 rather than listed exhaustively here.

---

## 3. Architecture assessment

### 3.1 Global layering — healthy

```
2_Orchestration (sim_api → Sim → SimulationInitializer → MainController →
   │        │            SimulationController → WSM)
   ▼        ▼
6_PhysicsEngine   4_Visualization   3_DomainsManagement
   │               (snapshot/unity)   (active/storage/content)
   └────────┬───────────┴──────────────┘
            ▼
      1_DataSet + 5_LookupTables
            ▼
      0_Core (configs, arrays, log, substances)     7_KernelLauncher (independent)
```

No upward include violations found. The refactor does not need to move
responsibilities between layers — it needs to fix *how* the layers are packaged
and how much boilerplate sits inside each.

Layer-by-layer verdicts:

- **Kernel framework** (launcher/gridmap/traversal/operation): core is healthy and
  heavily exercised. The concept layer is partially fictional (`GridMapConcept`
  requires `domain_index()` that nothing implements and nothing applies;
  `OperationConcept` never constrains `Operation::GridMap`; `ExampleOperation`
  fails its own concept). `SharedMemoryAllocator` is a bump pointer with no
  alignment or bounds handling, and every op hand-duplicates its alloc sequence as
  a summed byte constant. Undocumented hazard: per-thread early exit in
  `generic_kernel.cuh:23` makes `__syncthreads()` UB for ops on
  `PerDomainGrid`/`ThreadsPerDomainGrid` — safe today only by inspection.
- **Data layer**: GPU ownership fragmented across 4 mechanisms (`d_array` RAII with
  only 2 consumers, raw `cuda_utils::alloc*` + manual free in ~9 files,
  `d_pointer`, manual `DeviceBlock.free()`). Naming hazard: `d_pointer` (owning)
  vs `DevicePointer` (non-owning span). The quantization stack
  (Range→FixedPointPolicy→Scalar/Vec2) is the best-designed part. `KernelDataSet`
  is *not* a god object — the include topology under it is the problem.
- **LJ pipeline**: sound staging; debt is fuse-refactor debris
  (`lj_interaction_operation.cuh` no longer contains an operation — only shared
  force math under a misleading name), site-geometry math copy-pasted ×3, and
  half-dead lambda plumbing paying shared-memory and bandwidth in the hottest
  kernel for a hardcoded `lambda = 1.0f`.
- **Molecules pipeline**: clean staged dataflow; frozen skin well-isolated inside
  the integrator but unknown to content editing (L7) and cardinal-only (L6).
  Identify/Compact/CalcDirections are three trivial per-particle kernels fusable
  into one. Integration "op 0 vs 1 split" is fiction — op 0 is dead and
  non-compiling. `VelocityVerletIntegration` alias misnames actual leapfrog
  (matters for save/load and temperature-calibration semantics).
- **Orchestration**: layering verdict — `SimulationController` is NOT redundant
  (owns in-flight ring, tempo, publisher wiring); **`Sim` IS** (null-checked
  forwarders + a stale-pointer cache duplicating initializer getters). Every API
  travels 4–5 forwarding hops with repeated validity checks. CommandInbox/owner
  loop (D1b — already landed in the working tree) is sound; owes the liveness
  guard (L15). Stream/event architecture verified correct incl. the lock-free
  triple buffer; several correctness arguments lean on the sim stream being
  blocking — must be re-examined at D2.
- **Domains/paging**: active side (`ActiveDomainsIndex` + `DomainsIndex` +
  `DomainWorkingSet` + `NeighborsManager`) is a *good* decomposition — not
  over-fragmented; keep. Storage side is where consolidation pays:
  `SpatialPageManager` does 4 jobs (residency, eviction policy, thread/stream
  lifecycle, load sequencing); `SerializeManager`/`CacheManager`/`SaveLoadManager`
  are one I/O pipeline written three divergent ways; `StorageController` absorbed
  load logic. Multi-world plumbing is speculative with latent bugs (L18, spawn
  hardcodes world 0 at `domain_content_editor.cu:56`) — decide: fix or strip.
  The D3 protocol itself is solid and unusually well-commented — preserve it.
- **Lookups/logging**: manager/job/assembler framework is a keeper; the payload
  under it is ~2/3 mechanical duplication (9 lookups + 8 builders → 2 class
  templates + projections; ~5–6 headers survive). GPU log: linear append buffer
  with drop-new — appropriate; disabled cost genuinely zero; but
  `PC_GPU_LOG_ENABLED` defaults ON in Release (16 MB buffers always resident) and
  the flush couples to blocking-stream semantics (L11). Diagnostics/debug-focus
  subsystem is dead-but-compiled and carries uninitialized device memory (L16).

### 3.2 The one policy decision that gates everything: DLL error handling

Today: RAII wrappers throw; everything else `exit()`s (L1); the API returns bare
bools with no error retrieval; some exports catch, some don't (L3). Decide once:

**Recommended**: `CHECK_CUDA_ERROR` → propagate (throw or error-return) + sticky
per-process error state; one guard macro on every `SimAPI_*` entry (mutex + init
check + try/catch → error code); `SimAPI_GetLastError(char*, int)`; failed init
deletes and nulls `g_sim`. Wrapper signatures, RAII consolidation (§5),
D3D lock guards (L23), and the PageIO merge all depend on this decision — do it
before them, and before D2 multiplies the async paths where "exit on error" is
intolerable.

---

## 4. Dead code inventory (delete; all grep-verified)

**Non-compiling if instantiated / actively dangerous:**
- `particle_manager.{h,cu}`, `particle_grid_manager.{h,cu}`, `particle_boundary_validator.{h,cu}` — include nonexistent `domain_structures.h`, use fields that don't exist; not in vcxproj. (6 files)
- `pack_array_with_count.h`, `pack_array_shared_memory_handler.h`, `pack_array_concept.h` — `Pack4` has no `operator[]`; the only pack-array type fails the concept its consumer requires.
- `0_molecules_integration_operation.cuh` (`SimpleIntegrationOperation`) — references nonexistent `->count`; lacks frozen skin; still in vcxproj/filters.
- `aos_partition_prefix_sum.cuh` (whole file) + `build_exclusive_prefix_sum` in `base_prefix_sum.cuh:140-261` — zero callers, and the AOS copy **lacks the ITS race barriers and the length==0 guard** that were painfully backported into the live copies. A trap for whoever revives it.
- `example_operation.cuh` — fails `OperationConcept` (wrong constant name); misleads as the framework's reference. Fix or fold into a comment in `kernel_launcher.cuh`.

**Dead, wasteful or misleading:**
- `visual_core_import.h`, `visual_data_set_import.h` — 0 users (live-render removal leftovers).
- `RuntimeSettings` singleton (`runtime_settings.{h,cpp}`) — `getSettings()` has zero callers; stores a dangling Unity `void*`.
- `debugTimeLJ` + `SimAPI_DebugTimeLJ` chain (`world_simulation_manager.cu:225-274`) — cudaEvent microbench, explicitly banned by project policy; plus the DIAG adjacency `printf` probe in `debugPrepareLJ` (`:188-222`).
- `MoleculeMassLookup`, `MoleculeMomentOfInertiaLookup` + builders + registrations — built and uploaded to GPU every init, read by zero kernels (only inverse variants used).
- `ConstantActiveDomainsRegistry` (no producer — permanently empty), `DomainInitMode`, `WorldGridRect`, `DomainsUpdateSet::changed_significant` + margin logic, `SpatialPage::is_full`, `CacheManager::has_cached`.
- `dirvec16_t.h`; `i_gpu_array.h` (empty polymorphic base adding a vptr to every `d_array`); `d_array` host-copy API (`d_array.h:98-157`).
- `force_half2_t.h` (only a `sizeof` reference survives); `LJVerletList::write_block/write_block_if_full`; `LjDataH1ByMolH2Full` single-member wrapper (flatten); orphaned log enums `LBS_LJ_FORCE_*`, `STALE_LJ_CHUNK_RANGE`, `CAP_OVERFLOW_LJ_MOL_ORDER`; dead `sh_direction_to_domain` under `!NEWTON_LAW_ENABLED`.
- `MoleculesTransfer::count` and `side[]` — write-only (one wasted global store per transferred molecule); cleaning's per-direction counter init (rewritten unconditionally downstream).
- Four never-launched diag/focus operations (`FocusDomain`, `FocusMolecules`, `DiagFullMolRefs`, `DiagVerletPartnerCount`) — delete or wire into an explicitly gated debug pipeline under a dedicated `PC_DEBUG_FOCUS` flag (not `PC_GPU_LOG_ENABLED`, which is ON in Release) and fix L16 first.
- Lambda plumbing (decide per §5): `BuildLJTypeLambda` per-site global read + `LjTypeLambda.lambda` shared bytes in the fused kernel + `LJPotential::get/set_lambda` — all serving a hardcoded `1.0f`.
- `kernel_launcher_concepts.h` `GridMapConcept` (broken *and* unapplied), `SharedMemoryAllocator::realloc_from`, `CompactWriter`/`DomainParticleCountExtractor`/`BoundaryDomainPredicate` prefabs in `mini_prefixsum_kernel.h`.
- Dead `Sim.vcxproj` hygiene: `shared_memory_allocator.cuh` is **missing** from vcxproj+filters (used by 4 kernels); `window_index.cuh` listed as `CudaCompile` though header-only.

---

## 5. Consolidation targets (the heart of the refactor)

1. **One prefix-sum core.** After deleting the two dead copies, extract the single
   warp-shuffle stride scan (mini_prefixsum's functor API proves the shape) into one
   `__device__` template; re-express `build_chunk_prefix_sum` (LIMIT-clamp as policy)
   and `prefixSumKernel` as thin wrappers. ~350 duplicated lines removed; the
   race/stale-total/limit fixes exist in exactly one place. Fix B1 first, then
   consolidate, then sanitizer.
2. **Lookup boilerplate: 19 headers → ~5–6.** `TypeIndexedLookup<T, Limit>` replaces
   6 lookups verbatim (+ lj_potentials); `TypeIndexedArrayLookup<T, Limit, Stride>`
   for positions; one `PerTypeBuilder<Lookup, Projection>` + `PerSiteBuilder`
   replace the 8 builders. Named getters survive as thin aliases → kernel call
   sites unchanged.
3. **Storage I/O: 3 pipelines → 1 `PageIO`.** `SerializeManager` demoted to
   `spp::` free functions; `SaveLoadManager::save` folded onto `CacheManager`'s
   pooled D2H→compress→write pipeline; `load_worlds` directory scan moved out of
   `StorageController`. Then (later) extract `AsyncPageTransfer`
   (threads/streams/events) out of `SpatialPageManager` so residency+policy and
   plumbing are separately testable. Target shape: 5 components + 1 facade,
   from today's ~10.
4. **GPU memory ownership: converge on RAII.** Adopt `d_array`/`d_pointer` (made
   movable) across the ~9 files using raw `cuda_utils::alloc*` + manual free;
   `DeviceBlock` gets a destructor; `cuda_utils` shrinks to stream/event helpers.
   Rename `DevicePointer` → `DeviceSpan`/`d_span` (owning box / owning array /
   view triad). Unify `d_array`/`h_array` via an allocator policy (fixes the
   `h_array` copy-paste bugs as a side effect). Depends on §3.2.
5. **Collapse the `Sim` facade** into `SimulationInitializer` (or invert): one
   composition root, delete the raw-pointer cache, keep spawn validation +
   save-copy logic; route the debug trio through the owner inbox (fixes L12).
   Purify `sim_api.h` to `shared_structures.h` + extern "C" decls only (currently
   pulls the whole internal graph + global-namespace usings into the interop header).
6. **LJ site geometry helper.** Extract fetch→rotate→offset→absolute-position into
   one `.cuh` (copy-pasted in histograms/scatter/update-positions); give the
   phantom-molecule guard a single home with one policy (and park phantoms
   off-window, not at `(0,0)` which is a valid domain-corner position).
7. **Molecules transfer: fuse Identify + Compact + CalcDirections** into one
   per-particle pass (−2 kernel launches ×2 preps per frame, −1 numbering tier).
8. **Fill strategies:** one lattice-fill kernel parameterized by a velocity
   initializer; collapses `uniform_*`/`flow_*` 4 files → 2. Replace RTTI factory
   keys with explicit name constants (L5) in the same pass.
9. **SharedMemoryAllocator → constexpr layout descriptor** (one `(type,count)`
   declaration per op yields aligned offsets + `DYNAMIC_SHARED_MEMORY_BYTES`),
   eliminating hand-summed byte constants in 4+ ops. Minimum fallback: alignof
   rounding + debug bounds assert. Decide `STATIC_SHARED_MEMORY_BYTES`'s fate
   (wire into a static_assert or delete from all 24 ops).
10. **Repair the concept layer:** `domain_index()`→`domain_idx()`, apply
    `GridMapConcept`, constrain `Operation::GridMap`, encode the block-uniformity
    invariant (`static constexpr bool BLOCK_UNIFORM_DOMAIN`) so the
    `__syncthreads`-after-partial-exit hazard is compiler-visible.
11. **Frozen skin → `frozen_skin.cuh` helper** (side-mask build, SKIN constants,
    `is_frozen`), consumed by integrator *and* content editor (fixes L7's
    precondition, kills hardcoded `hn[3/5/1/7]`, enables the L6 diagonal decision).

---

## 6. Packaging: target physical structure

Structure currently exists only in `.vcxproj.filters` (7 levels deep in places),
maintained by hand per the CLAUDE.md ritual. Move to real directories (~2 levels),
namespaces already provide the map:

```
Sim/
  core/            # configs/, common/ (arrays, structures, methods), log/, substances/
  data_set/        # primitives/, structures/ (components, workspaces, domains, lookups)
  kernel_launcher/ # already self-contained
  physics/         # lj/{prep,integration,verlet}, molecules/{prep,integration}, helpers/, diag/
  domains/         # active/, storage/, content/
  visual/          # snapshot/, unity/
  orchestration/   # api/, controllers/, init/
  SharedDefs/
```

Riding along with the move (mechanical, zero-risk when batched per directory):
- **`*_import.h` verdict:** kill include-bundling and the constexpr constant
  re-exports (`physics_engine::TIME_STEP` shadowing `config::base::TIME_STEP`
  destroys grep-ability and multiplies rebuild blast radius). Keep one slim
  `<layer>_aliases.h` (≤15 lines: namespace aliases + genuinely ubiquitous types),
  modeled on `content_import.h` — the one good specimen. Split the `data_set.h`
  umbrella into direct includes.
- **Config verdict:** keep the per-subsystem split; add a derived chunk-geometry
  block (chunk width = `domains::WIDTH_F / COLUMNS`) and re-express
  `SIGMA_MAX` / `RADIUS_LIMIT` through it with `static_assert`s replacing the
  "recompute manually" comments (landmine for planned domain-size experiments);
  merge `data_manager_config.h` into `domains_config.h`; move `FROZEN_SKIN_CHUNKS`
  next to the other paging constants; rename `logger_config.h`/`gpu_log_config.h`
  out of the compile-time-config convention (they're runtime structs).
- **Namespace normalization:** one style (`namespace a::b::c {`, ~52 files still
  old-style); fix `molecules::integration::integration`; settle
  `substances`/`settings`/`profiling` vs `core::`; singular/plural `lookup`.
- **Renames:** `base_types_alliases.h`→`aliases`, `cleaninig`→`cleaning`,
  `pipline`→`pipeline` (×2), `lj_interaction_operation.cuh`→`lj_force_math.cuh`,
  `kernel_data_set.h`→ e.g. `physics_kernel_context.h`, `VelocityVerletIntegration`
  alias → honest `LeapfrogIntegration`, invert `DomainAccessor`/`ActiveDomainAccessor`.
- **Portability:** fix `#include "sim.h"` case (3 sites) for the Linux build.
- One numbering convention: numeric prefixes only for pipeline-ordered ops inside
  a phase directory (they carry real information there), nowhere else.

---

## 7. Phased roadmap

**P0 — Bug fixes (before any restructuring; each its own commit + SimTests, B1/B2 also compute-sanitizer):**
B1 warp_sums guard → B2 STAGE-3 clamp → B3 transfer guard → B4 apply_deltas
ordering → B5 evict/re-add resurrection → B6 Q16 fix. Plus quick wins: L19
(throw→logged-skip), L21 (include case), L24 (`<cstring>`). ~1–2 days total.

**P1 — Dead-code purge (§4; zero behavioral risk, shrinks every later diff):**
~30 files/members incl. the dangerous dead prefix-sum copy and the mendacious A/B
harness (L9: decision — delete or restore reference kernel). Add
`shared_memory_allocator.cuh` to the project. ~1 day.

**P2 — Error policy at the DLL boundary (§3.2; L1–L3, L15, L23):**
propagate + guard macro + `SimAPI_GetLastError` + RAII D3D/map guards + owner-thread
liveness. Do before D2. ~2–3 days, mechanical but broad.

**P3 — Physical restructuring (§6):** directories + vcxproj/filters rewrite +
namespace/style normalization + import-header dismantling + config derivation.
Batched per directory; each batch = clean build (known MSBuild header-tracking
caveat) + SimTests. ~3–5 days.

**P4 — Consolidations (§5), in dependency order:**
prefix-sum core (after B1) → lookup generics → PageIO merge → `Sim` facade collapse
→ RAII convergence (after P2) → shared-memory layout → concept repair → geometry
helper → transfer fuse → fill-strategy merge → frozen-skin helper. Each is an
independent, individually testable PR-sized change. ~2 weeks total, interleavable
with feature work.

**P5 — Pre-D2 hardening (do before starting D2, whichever comes first):**
L11 (gpu_log flush event), L12 (debug gate through inbox — lands with §5.5),
L14 (`latestCount` event guard), tag every comment whose correctness argument
assumes a blocking sim stream (`Sim.cu:197-201`, `snapshot_buffer.cu:79`,
`gpu_log_session.cu:131`).

**Behavioral changes to schedule separately (physics-visible, own commits + sanity runs):**
L6/L7 frozen-skin coverage + content-edit policy; L8 angular dead-band; L10 Verlet
range check; L17 fixed-point saturation (bench the fused kernel after);
multi-world decision (fix L18 + world-0 spawn, or strip the plumbing).

**Explicitly NOT recommended:** unifying the histogram/offset/scatter scaffolds
across LJ and molecules pipelines beyond the shared prefix sum (bespoke
shared-memory layouts make a generic abstraction cost more clarity than the
duplication does); micro-optimizing the fused LJ kernel (measured at its floor);
splitting `KernelDataSet` (not a god object — fix the include topology instead);
fragmenting the active-domains decomposition further (it's already right).

---

## 8. Documentation drift to fix while at it

- CLAUDE.md: LJ Preparation still lists `PopulateVisualData → BuildVerletList`
  (visual data removed; Verlet build is its own once-per-frame phase between prep
  and the narrow loop); "max 64 partners" vs actual `PARTNERS_LIMIT = 132`.
- `lj_interaction_fused_operation.cuh:69-71`: `LJ_LIMIT = 2304` / "~20 KB" / "Ada"
  — now 3072 / sm_80.
- `lj_debug_control.h:10-18`: states production runs the original kernel (false).
- `world_simulation_manager.h:21`: sim stream ownership comment contradicts the
  D1b Q8 decision (owned by `SimulationInitializer`).
- `domain_neighbors.h:12`: describes an 8-dir clockwise layout; actual is 9-dir
  row-major (`idx = 3*sy+sx+4`) — actively misleading next to hardcoded indices.
- Undocumented invariants worth one comment each: SELF registered as its own
  neighbour (IW-build depends on `has_neighbor[4]`, established in
  `neighbors_manager.cu:96-101`); the Verlet `% 6` tic-tac flush invariant;
  gpu_log flush's blocking-stream dependency; `generic_kernel` partial-exit rule.
- `gpu_log_readme.txt` stale; "✅" AI-chat comments in `gpu_log_session.cu`.
