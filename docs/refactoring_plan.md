# LJPartSim — Refactoring Action Plan

**Purpose of this document:** session bootstrap. A new working session starts by reading
this file top to bottom; detailed findings behind every item live in
[code_review_2026-07.md](code_review_2026-07.md) (§2 bugs, §5 consolidations, §7 roadmap).
Long-term memory (behavior rules, build quirks) auto-loads from the project memory — this
file carries only the WORK plan and its state. Update the checkboxes and the status
section as work lands.

**Working process (agreed with the owner, applies to every block):**
1. One step at a time: present the concrete design/conditions → **owner approves** →
   implement → build + smokes → commit (explicit paths, never `git add -A`) → push.
2. Verification harness:
   - Build: `& "C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release /p:Platform=x64 /t:Rebuild /m`
     (NEVER vswhere/VS18 — no CUDA 13.1 props there; Rebuild when headers changed).
   - Smokes (CWD `x64\Release`, needs `substances.json` beside the exe):
     `SimTests.exe shmem` | `playpause` | `constactive` | `saveload` | `genhook` | `rebuildproto` | `memcheck 6 300` — all must PASS, exit 0.
   - Sanitizer (bounded, ~minutes): `& "C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v13.1\compute-sanitizer\compute-sanitizer.exe" --tool memcheck --error-exitcode 1 .\SimTests.exe memcheck 6 500` → `ERROR SUMMARY: 0 errors`. (Note: the exe is in `compute-sanitizer\`, NOT `bin\`.)
   - Log check: `simulation.log` must stay free of `VERLET_READ_OOB / VERLET_ENCODE_OOR / CAP_OVERFLOW / NULL_SRC_DOMAIN / STALE_ / invariant violated / validate[ / PAGE_REGEN_FROM_TEMPLATE` markers.
   - Full self-variance run when LJ kernels are touched: `SimTests.exe` (Water + Benzene, bit-exact expected).
3. Commit messages in English, no AI-attribution trailers, one logical change per commit.
4. `docs/`, `ncu_reports/`, `nsys_reports/`, `cache/` are INTENTIONALLY untracked — never commit them.
5. New `Sim/` files must be registered in `Sim.vcxproj` + `Sim.vcxproj.filters` (see CLAUDE.md).

---

## Status: DONE as of 2026-07-03 (do not redo)

- **Full 8-track review** → `docs/code_review_2026-07.md`. Verdict: layering is clean;
  this is a packaging/consolidation refactor, not a rewrite.
- **P0 — all real bugs fixed, verified** (commits `e74f149..ce65d89`):
  prefix-sum warp_sums OOB guard; LJ-histogram STAGE-3 clamp; `apply_deltas`
  remove-before-add; evict/re-add page resurrection (`take_evicted_page`); Q16 operator
  precedence; no-throw reverse lookup; include-case `Sim.h`; `h_array` fixes.
  B3 (transfer guard) was a false positive — `generic_kernel.cuh:23` already guards.
  Verified twice: clean rebuild, 0 spills ×39 kernels, sanitizer memcheck **0 errors**
  (1500+ updates), self-variance bit-exact, all log markers zero.
- **P1 — dead code purge COMPLETE** (~45 files, ≈2600 lines removed; commits
  `c0df3b0`, `2ca319c`, `cf3848a`, `a6c5dcc`, `c3a1f95`, `1d9f423`, `3de31b0`):
  non-compiling stubs, pack-array subsystem, dead scan copies, A/B harness
  (`g_use_fused_lj` was write-only; **`SimAPI_DebugTimeLJ` removed,
  `SimAPI_DebugRunLJAndDump(path)` signature changed** — owner approved the API break),
  RuntimeSettings, mass/MoI lookups, diag/focus subsystem, empty filter groups,
  `NEWTON_LAW_ENABLED` toggle, dead members sweep. Owner decision: **lambda plumbing
  stays** (future λ soft-intro) — do NOT remove it.
- **Constant-active zones feature** (`b270e40` + smoke `3a5a2bd`):
  `SimAPI_SetDomainsConstantActive / ClearDomainsConstantActive / ClearAllConstantActive /
  GetConstantActiveCount` (world-coord rect; registry filters ACTIVE deltas only; storage
  pin refcounts). `SimTests.exe constactive` covers it.
- **Ход 1 — storage hardening** (`836e456`): `PageState` FSM on `SpatialPage`
  (Loading/Resident/PendingEvict/Saving, single `transition()` with edge table),
  `m_pin_counts` + `pin()/unpin()`, cross-container `validate()` after every mutating
  step (`STORAGE_VALIDATE` config, ON in Release), `resolve_domain_slot` Resident guard.
- **P2 — DLL error boundary** (`0947536`, `667572f`, `6c3301f`):
  `CHECK_CUDA_ERROR` throws `CudaError` (was `exit()` — killed the Unity Editor);
  `CHECK_CUDA_ERROR_NOTHROW` for teardown; `SIM_API_GUARD` on all exports; **new exports
  `SimAPI_GetLastError(buf,size)` / `SimAPI_ClearLastError`** (0 = none, >0 = cudaError_t,
  −1 = other); failed Init/Load destroys `g_sim`; `check_initialization` tests
  `isInitialized()`; ScopeExit RAII on the D3D lock + map/unmap in `render()`; owner-loop
  failure barrier (error → sticky + fail promises + drop to Paused); loop-exit inbox
  drain; liveness guards on blocking posts; load/save thread-root catches.
  **Behavior change:** a CUDA error no longer kills the process — the sim pauses in
  degraded mode; the client polls `SimAPI_GetLastError`.
- **SimTests additions**: `memcheck [type] [updates]` bounded sanitizer scenario
  (cap 2000 updates), `constactive` smoke; default run = self-variance only.
- **Unity side (ParticleCraft) NOT yet updated**: needs 6 new DllImports
  (`GetLastError`, `ClearLastError`, 4× constant-active), the changed
  `SimAPI_DebugRunLJAndDump` signature, and removal of `SimAPI_DebugTimeLJ` usage if any.

---

## Block 1 — Ход 2: storage consolidation (P4/R2+R11, direction pre-approved)

Goal: today's ~6 storage-side classes → clear components with one I/O pipeline, as a
step toward extracting the whole domain system (Block 4). Present the detailed design
before touching code (protocol semantics must not change — the FSM/validator from Ход 1
must stay green).

- [x] **1a. `PageIO`** — DONE (`116a0d1`, 2026-07-03). `page_io.{h,cu}` replaces the
  trio; `spp::` free functions with **temp+atomic-rename** (owner-approved base
  discipline: closes torn-file/M2 half-write class, Windows rename retry bounded);
  eviction `save_pages` **chunked ≤ pool_size** (old code deadlocked on batches > 16
  pages); M2 done (failed-write regions unmark `cached_on_disk` at owner join points,
  `PAGE_REGEN_FROM_TEMPLATE` marker on every load-side restore failure).
  **Async world save (level 1, owner-approved)**: owner blocks only on the D2H
  snapshot; copies+LZ4+writes on an export thread; eviction-vs-copy conflict guard =
  `ensure_cached_copy_done` (eviction waits per-file, not per-save); new export
  `SimAPI_SaveInProgress` (Unity DllImport → 8b); Load/second-Save/Shutdown join
  internally. Revived round-trip test as `SimTests.exe saveload` (was unreachable
  legacy; rewritten for the snapshot-count contract: step-driven settle, static fill).
  NOT done (deferred, by design): hard-link fast-path for the cache-file copy phase
  (layer over №1 when a measurement shows the copy is long); level-2 zero-stall
  GPU-event-ordered snapshot (D2-adjacent, after Block 2).
- [x] **1b. `AsyncPageTransfer`** — DONE (`6b16da6`, 2026-07-03).
  `async_page_transfer.h` (header-only): owns load/save streams, both threads,
  D3 flag+event protocol, thread-root failure barriers; jobs come in as callables
  `void(cudaStream_t)` (templated launch — no std::function, move-only captures OK).
  `SpatialPageManager` keeps residency/pins/batches/FSM/validator and the job
  bodies. Protocol 1:1: event recorded only on job SUCCESS (inside try), flag set
  even on failure, after_event wait enqueued owner-side before the thread starts,
  single-flight warning kept at add_domains (join_load() returns whether it joined).
- [x] **1c. Narrow facade** — DONE (`3e1bc3b`, 2026-07-03), reduced scope agreed in
  design: `launch_eviction_save` → **`on_swap_applied(world, table_upload_event)`**
  (batch knowledge internal; SPM keeps the honest name);
  `get_pages()/get_cached_regions()` → `collect_save_input()` (raw containers no
  longer leak). D3 primitives (`prefetch_done/join_load_thread/load_done_event/
  all_domains_resident`) KEPT deliberately — the rebuild machine needs them, hiding
  them = changing the protocol (revisit in Ход 3 / Block 3 if RebuildProtocol is
  extracted). The full `ensure_resident/release/resolve/flush` shrink from the
  original sketch was NOT done — it presumed hiding the D3 handshake.

**BLOCK 1 (Ход 2) COMPLETE** — `116a0d1` (1a) + `6b16da6` (1b) + `3e1bc3b` (1c).
Storage side is now: `PageIO` (all disk I/O, one pipeline) + `AsyncPageTransfer`
(plumbing) + `SpatialPageManager` (residency/policy/FSM) + `StorageController`
(routing facade). Round-trip covered by `SimTests.exe saveload`.

## Block 2 — P5: pre-D2 hardening — **COMPLETE 2026-07-03** (`e0e3c7d` 2a,
`def70a3` 2c, `f1abfca` 2b+2d)

- [x] **2a. L11 — gpu_log flush**: `set_ordering_stream(sim_stream)` injected by the
  initializer; `do_flush` records an event on it + `streamWaitEvent` on the log
  stream before any counter/entry read (pinned counter snapshot). Teardown: final
  ordered flush, then detach (nullptr → legacy null-stream fallback for the dtor).
- [x] **2b. L12 — debug gate**: `DebugCommand{PrepareLJ|RunLJAndDump}` blocking inbox
  events; owner gates on APPLIED `m_state == Paused`, rejects otherwise (0 + log).
  `debugAllowed`/`isPausedRequested` deleted. Self-variance harness exercises the
  new path — PASS.
- [x] **2c. L14 — `latestCount()`**: per-slot `count_event` recorded after the layer
  total D2Hs; `publish()` cudaEventQuery-s the previous publish's event, updates the
  count only when landed, keeps the older count otherwise (real errors re-thrown).
- [x] **2d.** Comments refreshed: flush ordering, count contract, debug-API docs in
  `sim_api.h`/`Sim.cu`. NOTE: `domain_content_editor` upload comments still assume
  the sync null-stream H2D — that IS still true and is D2's own work item.

## Block 3 — Ход 3 (sans-IO RebuildProtocol) — **DONE 2026-07-03 (`4399bab`), inside the library**

Extracted AFTER Block 4, as the owner decided: `igw::RebuildProtocol`
(`InfiniteGpuWorld/rebuild_protocol.h`) — a pure host class (no CUDA/threads/
storage) holding the deferred-rebuild DECISIONS and their ORDER; the facade
pumps it and executes commands (JoinLoad / ApplySwap / NotifySwapApplied /
ComputeDeltas / StartStorageUpdate). Owner-review points encoded: command
order is a pump-enforced CONTRACT (notify only after an APPLIED swap and
after the iteration's StartStorageUpdate); capacity-reject =
consumed-without-applied (never retried); `const_pending` is an explicit
input (paused-wait gate is protocol-visible); phase B→C chains in one
iteration; tickets monotone with exactly-once outcomes. Unit test
**`SimTests.exe rebuildproto`** (host-only, instant): 9 directed
command-sequence scenarios + 20k-iteration fixed-seed fuzz over the
invariants. Public facade API unchanged.

## Block 4 — Domain system → separate project in the solution — **COMPLETE 2026-07-03**

**Landed as the `InfiniteGpuWorld` static-library project** (name owner-approved;
root namespace `igw`; dirs `core/ active/ storage/` + the facade at the root),
`Sim` links it via ProjectReference. Commits:
- `b30241b` prep (boundary decoupling: update-calculator off the umbrella,
  `grid_rect_for`, `error_sink.h`), `41b5dd4` prep 2 (movers off the umbrellas).
- `8a1f4e8` **skeleton + core infra**: cuda_utils/cuda_error_check (`igw::CudaError`),
  d_array/h_array, math/io utils, int2/UniPos hashes, pinned pool, error sink,
  GridRect, directions, `igw_config.h` (`igw::config`) and the HOST LOGGING CORE
  (`igw::log`, owner variant i). Sim keeps same-named TRANSITIONAL shims.
- `908fd92` **active/ + storage/ move** (typed seam, owner design (а)): the device
  surface is RAW — void* slot tables + per-slot AUX scratch as bytes with runtime
  `aux_block_size` (semantics 1:1: move_domain never shuffled the workspaces);
  Sim types it via `active_domains_bridge.h` → `CurrentDomainsData`. Found+fixed
  a real regression: the broadcast kernel's module lazy-loaded as a separate
  library unit (~150 ms stall inside the FIRST rebuild's load thread; playpause
  caught it) → warmed up at init via `cudaFuncGetAttributes`.
- `3b558f2` **facade + typed layer + D3 machine moves in**:
  `igw::InfiniteGpuWorld(Config{cache_dir, error_sink, compute_stream,
  prefetch_margin})` + `add_world(WorldDesc)`; `request_target(rect)` /
  `poll_and_apply()` with TARGET TICKETS (consumer maps applied swaps to its
  camera stamps); the D3 storage primitives left the public surface; the old
  storage_margin became `Config.prefetch_margin` (internal paging policy —
  the ACTIVE set is exactly the requested rect; halo/renderMargin stay Sim).
  `DomainSetController` → camera adapter; typed layer `igw::Accessor` /
  `ActiveView` / `TypedWorld` (engine stays type-erased, compiled once);
  `domain_accessor.cuh` aliases `igw::Accessor<Domain>` (drop-in).
- `86a505b` **`DomainContentProvider`** (evolved WorldGenerationStrategy):
  `prepare_template` fast path + `generate_domains(slots, positions, count,
  stream)` LOAD-THREAD batch hook, first-created domains only; documented
  determinism contract (pure fn of position+seed); provider now lives for the
  world lifetime. Verified by the new STANDALONE library smoke
  **`SimTests.exe genhook`** (opaque test content, stamp-pattern check,
  fly-away-and-return restore-not-regenerate check; sanitizer-clean).

Owner decisions honored: opaque content, runtime 1/2-layer topology, log core
inside the lib, halo/renderMargin Sim-side + prefetch_margin in Config.

**Follow-up landed 2026-07-03 — GCore** (`64e221f` + `78f3de4` + `c966e0b`,
owner-approved design round): the generic utilities left igw into a third
HEADER-ONLY project **GCore** (`gcore::`, Utility vcxproj, no build output) —
the layering is physical now: `GCore ← InfiniteGpuWorld ← Sim`, and igw's
public surface stays its actual domain contract (GridRect/UniPos/offsets/
neighbors/error_sink/io_utils/config remain igw). Admission rules written in
`GCore/README.md` (used-by-both + zero reverse deps + zero domain semantics;
NOTHING for future use; family exceptions by ENUMERATION only — the
GPU-container family d_array/h_array/d_pointer/pinned_buffer_pool admitted as
a unit). The logging facade became header-only in the same pass, closing the
**8c review tail** (atomic ambient-logger slot + uniqueness check before sink
construction); ApiErrorState stays Sim (DLL semantics), ScopeExit went to a
Sim-side `scope_exit.h` (fails the admission criteria — Sim-only). A shared
`common_build.props` is now the ONE point for C++20/CRT/sm_80/FMT_UNICODE
across the three compiling projects (define drift between TUs of the shared
log facade is impossible by construction). GCore headers are included as
`"gcore/<h>"` — prefixed so MSVC quoted-include chain lookup can never
resolve a library include into a Sim shim.

**Leftovers (deliberate)**:
- Sim still carries the TRANSITIONAL shim headers re-exporting old
  `particle_craft` names (now pointing at gcore/igw) — the full call-site
  sweep folds into Block 6 (namespace normalization / umbrella dismantling).
- Logging for igw publication: the LOG_* definition point lives in GCore, so
  swapping it to a sink/callback later touches no igw call sites.
- Prior-art note kept: no direct equivalent found (Taichi SNodes, GVDB,
  Noita — none match); primary payoff is architectural hygiene.

**Next per the owner: Ход 3 (sans-IO RebuildProtocol) INSIDE the library** —
own design round first (see Block 3; the machine now lives in
`infinite_gpu_world.cu`, so the extraction is library-internal and the public
facade does not change).

## Block 5 — P4 consolidations ⚠️ EVERY ITEM NEEDS EXPLICIT OWNER APPROVAL

The owner does NOT pre-agree with all of these. For each: present the design and the
trade-offs, get an explicit yes/no, only then implement. Items are independent,
PR-sized, any order (suggested order below by value):

- [x] **5a. RTTI strategy keys → explicit names — DONE, SCOPE GREW (owner-approved
  redesign "B1", 2026-07-03; Sim `3cc91d6` + ParticleCraft `dddaf09`)**: strategy
  params are now ONE JSON string end-to-end. `WorldGenerationSettings` =
  `{const char* json}` carrying `{"strategy":"<C# type name>","params":{...}}` —
  the exact settings.json `worldGeneration` subtree (wire = cache = save; catalog
  validates on write AND load, nests/extracts verbatim). Keys = explicit
  `Strategy::NAME` constants (same strings as before → old saves load unchanged;
  typeid surgery gone → Linux-safe). DELETED: `world_gen_settings_utils.h`,
  `strategy_params_codec.h`, `strategy_params_serializer.{h,cpp}`,
  `strategy_parameters_factory.{h,cpp}` → replaced by `strategy_factory.{h,cpp}`
  (nvcc-safe header; all JSON + per-strategy `json::at` parsing + name table in
  the .cpp — new strategy = 1 make-fn + 1 row). Unity: `WorldGenHelper` composes
  `typeof(T).Name` + `JsonUtility.ToJson` (UTF-8, HGlobal); StructParser emits
  `[Serializable]`; `.gen.cs` regenerated; `NewSimulationForm` untouched.
  SimTests: `worldgen_json.h` (owning wrapper, snprintf `%.9g`). Verified: rebuild
  0 spills, all 7 smokes PASS, sanitizer 0 errors, log clean, settings.json format
  byte-identical. NOTE: Unity side awaits an Editor run (JsonUtility on the
  generated structs, incl. uint seed). Rationale: strategies will multiply
  (tiles/saved-state sources, Unity scenario wrappers) — schema-driven forms
  ("B2") deliberately deferred, the JSON interface is its substrate.
- [x] **5b. DONE (`d0c62bd`, 2026-07-03)**: `block_prefix_scan.cuh` =
  `block_exclusive_prefix_scan<BLOCK_SIZE>(value_of, write_out, write_total, n)` —
  the ONE stride+warp-shuffle core; `build_chunk_prefix_sum` (Chunk layout +
  LIMIT policy) and `prefix_sum_kernel` (functor API, mini_prefixsum_kernel.h →
  `.cuh`, snake_case, CHECK'd launch) are thin wrappers. Both `__syncthreads`
  race fixes + the `n<=0` stale-total guard live once; the guard is NEW for the
  snapshot publisher's scan (it only existed in the chunk variant).
- [x] **5c. DONE (`906df49`, 2026-07-03)**: `type_indexed_lookup.h`
  (TypeIndexedLookup<T,Limit> + TypeIndexedArrayLookup<T,Limit,Stride>) +
  `per_type_builder.h` (PerTypeBuilder/PerSiteBuilder + per-builder Traits).
  7 lookups = thin named wrappers (same names/getters/sizeof — kernel call
  sites untouched), 6 builders = Traits + using-alias (registration sites
  untouched). LJTypePotentialsBuilder/PhysicsConstants stay concrete. Dead
  surface dropped: get_pack, per-lookup count-getter aliases, builder
  per-value LOG_DEBUG. −186 lines net.
- [x] **5d. DONE as VARIANT Б (owner's pick, no class merge; `b53cc5b`, 2026-07-03)**:
  Sim keeps NO subsystem pointers — the 4 raw copies (dangling-after-teardown class)
  are gone; every method resolves its controller via the initializer's getters at
  call time (single owner = single source of truth; the register_graphics_buffer
  re-cache dance died with the cache). `sim_api.h` = shared_structures.h +
  extern "C" ONLY (no more Sim.h → whole-graph include); Sim.h itself is
  include-slim (forward decls; simulation_initializer.h moved into Sim.cu).
  Fallout fixed: sim_api.cpp's transitive config includes made explicit; dead
  storage-namespace usings dropped from SimTests.
- [x] **5e. DONE (`61d4932`, 2026-07-03)**: gcore `basic_array<T, MemoryPolicy>`
  (device_memory/pinned_memory) merges d_array/h_array (public names = alias
  templates, includes unchanged; h_array gains policy-gated operator[]);
  DeviceBlock is RAII (dtor + move-only + allocating ctor, LookupManager manual
  frees gone); `DevicePointer` → `DeviceSpan` (device_span.h; field names kept —
  kernel call sites untouched); SpawnBufferStorage → unique_ptr + d_array<char>;
  SnapshotBuffer's pinned slots → h_array<Snapshot> (teardown order preserved).
  NOTE: igw-internal cuda_utils alloc/free sites deliberately left (own careful
  lifecycles; revisit only if igw publication demands it).
- [x] **5f. DONE (`9ce4a7d`, 2026-07-03)**: `shared_memory_layout.cuh` —
  `SharedLayout<Slot<T, COUNT>...>` derives alignof-aligned offsets
  (`Shmem::get<I>`) AND `DYNAMIC_SHARED_MEMORY_BYTES` (`Shmem::BYTES`) from one
  slot list. All 9 dynamic-shared operations migrated; `SharedMemoryAllocator`
  (unaligned bump pointer) deleted. `STATIC_SHARED_MEMORY_BYTES` KEPT everywhere —
  owner decision: it is the IDE-visible static-shared documentation. Verified
  layout-neutral: shmem gate byte-identical for all 8 kernels (no padding was
  needed), 0 spills, fused 40 regs, self-variance bit-exact. nvcc lesson:
  constexpr helpers used from device code need `__host__ __device__`.
- [x] **5g. DONE (`5f05061`, 2026-07-03)**: GridMapConcept APPLIED (and fixed —
  parameterized by the operation''s BLOCK_SIZE; the hardcoded MAKE_GRID<256>
  probe was uncallable for ThreadsPerDomainGrid, which is why it was never
  attachable); grid maps declare BLOCK_UNIFORM_DOMAIN; generic_kernel
  static_asserts non-uniform-map x block-cooperative-op (ops opt out via
  BLOCK_COOPERATIVE=false — TransferMolecules does). Guard contract settled:
  domains_count guard = the framework''s; 14 per-op duplicates removed
  (standalone kernels keep theirs).
- [x] **5h. DONE in two commits**: `70e1879` pure extraction —
  lj_site_geometry.cuh (MoleculePose + lj_site_position + is_phantom_slot),
  the x3 copy in histograms/scatter/update-positions is gone, float op order
  preserved, self-variance bit-exact; `fee27fe` phantom policy —
  phantom_park_position() parks at the lj_pos_t encoding minimum (off-window)
  instead of (0,0); only reachable in the logged desync state, bit-exact.
- [x] **5i. DONE + owner extended (`cbd3840`, 2026-07-03)**: helper →
  `lj_force_math.cuh` AND (owner's call) `lj_interaction_fused_operation.cuh` →
  `lj_interaction_operation.cuh` with struct `LJInteractionFusedOperation` →
  `LJInteractionOperation` (it IS the operation; kernel symbol changed — old ncu
  reports name it `LJInteractionFused`). Stale two-phase/A-B/golden comments
  rewritten (incl. the "2304 / ~20 KB / Ada" note → value-free, sm_80); shmem
  gate row renamed; bench spec + CLAUDE.md updated. Verified: ptxas 40 regs /
  0 spills unchanged, full smokes + sanitizer green.
- [x] **5j. DONE (`9c8299f`, 2026-07-03; final kernel owner-approved)**:
  `CollectLeavingMoleculesOperation` (0_collect_leaving_molecules_operation.cuh)
  fuses Identify + Compact + CalcDirections into one per-particle pass (flag for
  ALL particles → atomic compacted slot → direction from the same position);
  −2 launches ×2 preps per update. leave_ids keep the same nondeterministic
  atomic order; BuildTransferData stays the barrier. Transfer sub-pipeline
  renumbered (3_build_transfer_data→1_, 4_transfer_molecules→2_; 5→3 launches).
  Overflow path carries CAP_OVERFLOW_LEAVE_LIST (5m). Verified with the full
  batch suite incl. bit-exact self-variance.
- [~] **5k. DEFERRED (owner, 2026-07-03)**: strategies are about to multiply
  (tiles / saved-state sources on the new JSON interface) — merging the two
  current fillers now would be churn; revisit inside the strategy rework.
- [x] **5l. DONE (`b8a44fc`)**: frozen_skin.cuh — build_side_mask (named
  DIR_W/E/S/N, row-major layout documented; hn[3/5/1/7] hardcode dead),
  is_frozen, is_frozen_position; the integrator is a consumer, behavior 1:1.
- [x] **5m. DONE (`f8b0109`, 2026-07-03)**: scatter register trick → reads
  `chunks.total_elements` (histogram already publishes it); cleaning zeroing
  DECISION = KEEP, documented in place (it re-establishes accel==0 at update
  start for integrator-bypassing paths — debug LJ dump, fresh content; saved
  pages carry zeroed accels since the integrator zeroes after consuming, so
  load semantics are unaffected either way); compact-overflow printf →
  `CAP_OVERFLOW_LEAVE_LIST` (77), comment now states the real consequence
  (overflowed molecule IS LOST — policy fix = physics track); `% 6` →
  `VerletPartners6::MAX_PARTNERS` + tic-tac flush invariant documented.
- **NOT to do (review verdicts, owner-confirmed)**: no unifying of the
  histogram/offset/scatter scaffolds across LJ/molecules pipelines; no micro-optimizing
  the fused LJ kernel (measured at its floor, ~40 regs / 0 spills — check ptxas output
  after any change touching its includes); no splitting `KernelDataSet`; no further
  fragmenting of the active-domains decomposition; **lambda plumbing stays**.

## Block 6 — P3: packaging — **COMPLETE 2026-07-03** (`3fc59ea..ff6338e`, pushed;
full verification green: Rebuild, 7 smokes, sanitizer 0 errors, self-variance
bit-exact, log markers 0, fused kernel 40 regs / 0 spills)

- [x] **6a. Physical directories** — DONE (`a81c1b4`): 189 files moved into
  `Sim/{core/{configs,common,log,substances}, data_set/{primitives,structures},
  kernel_launcher/, physics/{lj/{prep,verlet,integration}, molecules/{prep,integration},
  helpers/} + kernel_data_set/physics_aliases/WSM at physics/ root,
  domains/{content,worldgen} + set-controller/bridge/topology at domains/ root,
  visual/{snapshot,unity}, orchestration/{api,controllers,init}, SharedDefs/}`;
  `shared_structures.h` stays at the root as the interop bridge. All Sim-internal
  includes are project-root-relative; `$(ProjectDir)` added to include dirs;
  `Sim.vcxproj.filters` REGENERATED to mirror the physical tree. Folded renames:
  `cleaninig`→cleaning, `pipline`→pipeline, `window_index.cuh`→`unfold_chunk_indices.cuh`,
  and prefix drops where a pipeline/op is alone in its directory
  (`lj_preparation_pipeline`, `verlet_build_pipeline`, `build_verlet_list_operation`,
  `lj_integration_pipeline`, `molecules_integration_pipeline/_operation`).
- [x] **6b. `*_import.h` dismantling** — DONE in 5 commits: `8656e75` (10 GCore
  shims deleted, call sites on `gcore::`), `3d0344f` (13 igw shims deleted, call
  sites on `igw::`; `WorldGenerationStrategy` → honest
  `igw::storage::DomainContentProvider`), `27f6d9f` (physics umbrellas → the ONE
  `physics_aliases.h` with DomOps/WinH1Ops/WinH2Ops; ~50 type re-exports + 17
  constexpr shadows qualified at ~250 call sites; kernel_data_set.h includes its
  real deps), `96afab0` (orchestration/dm/lookup umbrellas), `2d5b179`
  (`base_types_alliases.h` → trimmed `data_set_aliases.h` = config namespace
  aliases + Dom/WinH1/WinH2; constant re-exports dead; `VIS_PER_DOMAIN_LIMIT`
  (genuine derivation) moved to snapshot.h; `data_set.h` umbrella deleted).
- [x] **6c. REDUCED per owner (SIGMA_MAX / RADIUS_LIMIT / chunk-width derivation
  explicitly DECLINED — literals stay as-is)** — DONE (`316954e`): bitfield↔config
  static_asserts (mol_ref 12-bit mol_idx ↔ `molecules::PER_DOMAIN_LIMIT`, 4-bit
  domain_dir ↔ `directions::COUNT`; mol_lj_ref_temp 8-bit lj_id ↔
  `lj::PER_MOLECULE_LIMIT` — the plan's "<=16" was wrong, the field is 8 bits;
  SpatialGrid `MOLECULES_LIMIT/LJ_LIMIT <= 65535` ↔ uint16 Chunk packing);
  renames `logger_config.h`→`logger_settings.h` (GCore),
  `gpu_log_config.h`→`gpu_log_settings.h` (runtime structs, not compile-time
  config; `gpu_log_config_flags.h` IS compile-time and keeps its name).
  `data_manager_config.h` merge was OBE — it died as a Block-4 shim in 6b.
- [x] **6d. Namespace normalization** — DONE (`e7c4d44`): 21 files collapsed to
  `namespace a::b::c {` (script; ~52 estimate had shrunk — 6b deleted many);
  `molecules::integration::integration` fixed. DECISION: `substances`/`settings`/
  `profiling` stay top-level particle_craft namespaces (domain vocabularies,
  not core utilities).
- [x] **6e. Renames** — DONE across commits: `3fc59ea` VelocityVerlet alias
  killed (call sites launch `LeapfrogIntegrationOperation`), `5528347`
  ActiveDomainAccessor collapsed into `DomainAccessor`, `3e6d223` camelCase
  methods sweep (~105 names → snake_case, 47 files; SimAPI_* ABI, gcore::
  surface, struct fields and CUDA names excluded), file renames rode 6a/6b.
  **A2 (`kernel_data_set.h` rename) DECLINED by owner — keeps its name.**
- [x] **6f. CLAUDE.md sync** — DONE (`ff6338e` + local CLAUDE.md, intentionally
  untracked): leapfrog wording, Verlet build = own phase, PARTNERS_LIMIT = 132,
  Block-6a project map, mirror-the-directories filter rule, SharedLayout in
  conventions. §8 comment drift: igw::DomainNeighbors row-major layout + SELF
  invariant documented, AI-chat "checkmark" comments removed.
  `gpu_log_readme.txt` refresh left to 8g.

## Block 7 — Behavioral physics fixes (OWNER-CONFIRMED KEEP; separate track)

Each changes observable physics → own commit + smoke set + a physics sanity run
(e.g. `stress`/`corner` scenario ≥1 min where relevant). Never mix with refactoring
commits.

- [x] **7a step 1 — DONE (`a1bf0ab`)**: `MOL_LEAVE_NO_RECEIVER` (code 76) in
  BuildTransferData (a=domain, b=dir, c=count, d=hn-bitmask). MEASURED: 0 hits across
  smokes + 120s diagonal-flow corner stress — **convex** corners are protected by the
  overlapping cardinal skin bands; the hole needs **concave** active-set geometry
  (L-shaped camera+const-active unions, all cardinals present → skin=0, diagonal
  missing).
- [~] **7a step 2 — DEFERRED (owner, 2026-07-03)**: accept-and-log. Full analysis,
  the approved fix shape (diagonal skin bits + 4 corner tests) and reopen triggers
  live in **`docs/deferred_physics_fixes.md`** (banner: do not delete until fixed).
  The `MOL_LEAVE_NO_RECEIVER` telemetry stays in production.
- [x] **7b. DONE (`ea36559`, owner decision: spawn/remove in the skin =
  FORBIDDEN)**: both content kernels consult frozen_skin.cuh — spawn drops
  requests landing in the target domain''s skin (CPU OK-status stays
  optimistic per the documented enqueue+return contract), remove excludes
  skin molecules from marking. sim_api.h documents the rule.
- [~] **7c. Angular-velocity dead-band (L8) — DEFERRED (owner, 2026-07-03)**: dead
  band ≈ |ω| < 0.048 rad/s. Options analyzed (residual byte / float-θ REJECTED —
  inflates the fused-kernel orientation read / stochastic rounding); full tables and
  reopen triggers in **`docs/deferred_physics_fixes.md`**. NOTE: the molecules
  integrator is NOT cold (runs ×NARROW_PHASE_ITERATIONS per update). If a save-format
  break is ever scheduled, implement variant A (residual byte) as the rider.
- [x] **7d. Verlet 10-bit silent wrap (L10)** — DONE (`0168e64`, 2026-07-03, owner
  chose variant A = log+DROP): `VerletPartners6` derives BIAS/mask/range from
  `BITS_PER_PARTNER` (`DELTA_MIN/DELTA_MAX`, constexpr forceinline `delta_in_range`);
  build kernel logs **`VERLET_ENCODE_OOR`** (code 75) and drops the pair instead of
  wrapping. Marker added to the log-check set. Verified: smokes + self-variance
  (Water bit-exact) + 90s max-density stress + sanitizer, 0 spills. Ride-along
  `74d46f1`: Unity post-build copies are WarnAndContinue (Editor lock no longer
  fails the build / blocks the SimTests link).
- [x] **7e. Fixed-point runtime saturation (L17)** — DONE (`fa51e8b`): `make()`
  saturates to [MIN_CODE, MAX_CODE] like `make_cxpr` (2 compares, IMNMX). Fused kernel
  untouched by construction (it only decodes) — confirmed 40 regs / 0 spills; full
  verification incl. 90s stress green.
- [x] **7f. Q16 unit check** — DONE (`0cf9b30`): `SimTests.exe q16` (host, instant) —
  Q16 vs FMA vs exact rational round-half-up over full uint8; prod `<33,1,1>` strict,
  4 spread shapes; measured exact everywhere.
- [x] **7g. DONE as OPTION C — single-world contract FENCED (owner decision
  2026-07-04, `98533a7`)**: `igw::InfiniteGpuWorld::add_world` rejects a second
  call (-1 + LOG_ERROR) and its docs record WHY multi-world is fenced (L18
  VRAM leak on switch, M3 world-0 content edits, single pinned-pool sizing)
  and the fix list if it ever becomes a feature; `DomainSetController::
  set_world_index` + its re-posting state deleted; the world-0 constant in
  spawn cites the contract. The UniPos/world_pages plumbing STAYS (igw
  vocabulary, nil overhead) — option A can be built on it later. Rationale:
  the owner's "world from a saved state" plan is a content-provider concern
  of the ONE world, not a world switch.

## Block 8 — Tails — **COMPLETE 2026-07-04** (`4251a04` + `bdb558c`(ParticleCraft)
+ `a2393d9`..`bbe7dac`; full verification green)

- [x] **8a.** DONE (`4251a04`): `-rdc=true` OFF in Sim + InfiniteGpuWorld
  (SimTests never set it); sweep confirmed no cross-TU `__device__` symbols
  remain. Register pressure identical (fused stays exactly 40 regs), 0 spills,
  self-variance bit-exact, smokes green.
- [x] **8b.** DONE — mostly PRE-EXISTING in ParticleCraft (the review-fix
  sessions had already added GetLastError/ClearLastError/SaveInProgress and
  all 4 constant-active imports; no DebugTimeLJ/DebugRunLJAndDump references
  ever existed C#-side). The real gap — nothing POLLED the error at runtime —
  closed in ParticleCraft `bdb558c`: ParticleSimulation polls ~1/s in its
  frame loop, logs the sticky error once, clears to re-arm, raises
  RuntimeError; HUD flashes "Sim error". Fresh Sim.dll committed same commit.
  Deliberately NOT imported: SimAPI_DebugPrepareLJ/DebugRunLJAndDump (debug
  surface), SimAPI_GetMaxFillDensity (unused by the UI). Awaiting the owner's
  Editor run (together with the 5a WorldGenHelper tail).
- [x] **8c.** DONE (`64e221f`, with the GCore extraction): the ambient-logger slot is a
  C++17 inline-static `std::atomic` (header-only `gcore/log_session.h`), and the
  LogSession uniqueness check runs BEFORE any sink is constructed.
- [x] **8d.** DONE (`a2393d9`): `SimAPI_LoadSubstances` over a live sim is
  REJECTED (0 + sticky error; substances fixed for the instance lifetime —
  Shutdown first). Chosen over deep-copy: no hot-swap scenario exists.
- [x] **8e.** DONE (`84b9f61`): PinnedBufferPool tracks outstanding buffers;
  `acquire()` outside the initialized lifetime throws; `shutdown()` with
  buffers in flight LOG_ERRORs and deliberately leaks them (freeing pinned
  memory under a live transfer is worse).
- [x] **8f.** DONE (`5c929fa`): LOG_CUDA_ERROR duplicate deleted (3 sites →
  LOG_ERROR); global-scope `using LogSession` alias removed from log_macro.h
  (macros qualify `gcore::log::` directly); io_utils passes caller text as
  DATA (`LOG_ERROR("{}", context)`); both eager `std::format` call sites →
  lazy fmt+args. NOTE: `__VA_OPT__` migration attempted and REVERTED —
  MSVC without /Zc:preprocessor and the nvcc host pass both reject it;
  `##__VA_ARGS__` stays, documented in the header.
- [x] **8g.** DONE (`bbe7dac`): checkers inline + parametrized by builder name;
  `LookupManager::build()` one-shot (repeat = throw — the job list is consumed,
  a second build would swap in an EMPTY block under live spans); snapshot
  events DisableTiming + 4 unchecked event calls CHECK-wrapped; UniPosHash
  composes gcore::Int2Hash; `SimAPI_RegisterUnityRender` re-registerable
  (repeat call re-registers buffers on the existing stack — device-reset
  path; capacity/margin changes still need re-init; API docs updated);
  SimulationController ctor param renamed (was `camera` w/ nullptr default);
  `SpawnStatus` enum in shared_structures.h used at the wire writes +
  documented in SpawnStructures.sdef (C# does not read status today);
  `get_min_index_of_two` deleted; `gpu_log_readme.txt` rewritten to match
  reality (it claimed the log is compiled out in Release — it is deliberately
  ON; stale code lists / filter paths / API gone).

**PLAN COMPLETE**: every block (P0–P2, Ходы 1–3, Blocks 1–8) is closed; the
deliberately deferred items live in docs/deferred_physics_fixes.md (7a-2, 7c)
and as owner-scheduled reopens (5k strategy merge, "B2" schema-driven forms,
multi-world option A).

---

## Appendix A — the multi-world fork explained (for decision 7g)

The codebase carries plumbing for MULTIPLE INDEPENDENT WORLDS: `UniPos` includes a
`world_id`, `StorageController` holds a `world_pages` map (one `SpatialPageManager` per
world), every delta carries `add_world_index`/`remove_world_index`, and
`setWorldIndex()` exists on the controller. In practice exactly ONE world is ever
created (`add_world` is called once at init). The idea appears to be: switchable
parallel worlds (e.g. separate scenes/laboratories) sharing one active set.

The review found the plumbing is speculative AND buggy if ever used:
- **L18**: on a world switch, the eviction-protection rect passed to the OLD world is
  its own full previous rect — exactly the regions that should be evicted — and since
  the calculators now track the new world, nothing ever revisits it: the old world's
  pages stay in VRAM forever.
- **M3**: `DomainContentEditor::spawnMolecules` hardcodes `world_id = 0` — after
  `setWorldIndex(1)`, spawns silently resolve against world 0.
- Constant-active zones were built world-aware (UniPos-keyed, per-world merge), so they
  are NOT part of the problem.

**Option A — FIX**: plumb the world index through spawn; make eviction protection use
the CURRENT rect per-world + an explicit old-world flush on switch; per-world pinned
pool sizing (`CacheManager` buffer size derives from the FIRST world's layout only).
**Option B — STRIP**: delete the multi-world plumbing (single `SpatialPageManager`,
no world routing) until the feature is a real requirement; reintroduce cleanly later —
possibly as part of the extracted library's API (Block 4), where "world" is just
"instance of the store".
Decision open. If multi-world is not planned, B is less code to carry
through Blocks 1/4.

## Appendix B — key references

- `docs/code_review_2026-07.md` — full findings, file:line anchors, §5 consolidation
  designs, §7 original roadmap, §8 documentation drift list.
- `docs/decouple_impl/*` — sim/render decoupling design docs (D-series); D2 (async
  sync_to_gpu) is the next decouple step and is what Block 2 prepares for.
- `docs/domain_paging_boundary_design.md` — frozen-skin design rationale (Block 7a/7b).
- Project memory (auto-loaded) — behavior rules: build toolchain, incremental-build
  discipline, no `git add -A`, web research policy (Sonnet agents only, scope agreed),
  kernel perf via Nsight only, stress tests ≥1 min.
