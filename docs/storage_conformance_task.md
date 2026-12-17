# Step 1: Storage conformance of the G3 features (fields/reactions) + settings rework

Status: TASK for the executor. All decisions below were agreed with the owner in detail
(planning session 2026-07-05); do NOT reopen the architectural questions.
Step 2 (the two-layer simulation) and the kernel optimizations (partner repacking,
grid tiling, the ncu pipeline) are SEPARATE tasks, not included here.

---

## Working mode: UNDER THE OWNER'S CONTROL (more important than everything else)

The owner watches the task and is AVAILABLE for questions. The project's practice
shows: discussion with the owner consistently yields better decisions than
pushing through on one's own. Therefore:

- **In doubt — ask.** If the real code does not fit this instruction,
  if you considered 2–3 approaches and none is clean, if the union does not fit, if
  an unexpected dependency surfaced — STOP and ask the owner in plain
  text. Do NOT answer your own question and do not continue until you have an answer.
- **Formulate the question in full**: what you found (with files/lines), which
  options you see, their trade-offs, what you recommend. The owner dislikes questions
  without context.
- **Checkpoints**: after step 1 (settings) and after step 4a (the accessor sweep)
  show the owner a short summary of the diff before the next step.
- Micro-details (names of local variables, order of fields, private helpers) —
  decide yourself, mention in the report.
- Before every commit — a brief status: what is done, what is next.

## Goal

Fit the F11/F12/F13 runtime data into the project's standard storage architecture:

1. **Zero memory allocations during the simulation** — everything is allocated once in
   `Initialize` (after it returns not a single cudaMalloc/allocate on the simulation
   path).
2. The per-domain scratch of the features moves into the **workspace slot block**, managed by
   InfiniteGpuWorld, with access through the new **`DomainWorkspaceAccessor`**.
3. `ReactionWorkspace` = a **union on the LJ scratch** inside `DomainWorkspace`
   (costs no memory at all).
4. The Coulomb structures are merged into a single **`CoulombWorkspace`**; the workspace structures
   move to `data_set`.
5. Settings rework: `fieldModule` dissolves into **three substructures
   inside `SimPhysicsSettings`** with explicit `enabled`.

## Current state (verified facts — cross-check, but do not re-verify from scratch)

Sizes (measured by a sizeof report): `DomainWorkspace` 388 KB/slot (of which
`LJVerletList` 308 KB), `ReactionWorkspace` 178 KB, `ChargeWorkspace` 320 KB,
gravity `mol_cache` 16 KB, Coulomb caches 24 KB, `domain_com/far` 96 B — all per slot.

- Storage today is controller-owned `gcore::d_array`s, blind to layers:
  `ReactionsController::prepare_tick` grows `m_workspaces` grow-on-demand
  (`reactions_controller.cu:87`); `ChargeWorkspace[]` likewise;
  the grids + `m_mol_cache` are reallocated in `FieldsController::rebind_rect`
  (`fields_controller.cu:134+`); `domain_com/far` are preallocated to
  capacity×4 (`fields_controller.cu:118`).
- The igw aux mechanics: `WorldDesc.aux_block_size` is ALREADY a runtime number of bytes
  (`TypedWorld::make_desc` passes `sizeof(DomainWorkspace)`); igw allocates
  a contiguous chunk `[capacity × block]` per layer; `RawActiveView` hands out the bases
  `front_aux`/`back_aux` WITHOUT a stride; the bridge
  (`Sim/domains/active_domains_bridge.h`) statically casts to
  `DomainWorkspace*`. igw does not touch the contents of aux (it is not paged,
  not stamped) — we keep the content-opacity.
- `KernelDataSet` carries a bare `DomainWorkspace* domains_workspaces`; the kernels
  write `&data.domains_workspaces[domain_idx]` (~40 .cuh files).
- Settings today: `SimSettings.fieldSettings` (.sdef) ↔ the subitem
  `fieldModule` in settings.json (`settings_catalog.cpp:36–42` write,
  `83–90` parse): gravityG, gravityEpsSoft, gravityLawP, cellsPerDomainAxis,
  coulombRPair. Coulomb is switched on AUTOMATICALLY by the presence of charges in the catalog
  (`m_has_charges`). `SimAPI_SetGravityG` is a runtime handle on any world.
- The feature structures: `physics/fields/fields_state.h` (`FieldGridDesc`,
  `GravityTickInput`, `CoulombTickInput`, `ChargeWorkspace`),
  `physics/reactions/reactions_state.h` (`ReactionWorkspace`,
  `ReactionsTickInput`, `ReactionRuleGpu`).

## Owner's decisions (fixed; a conflict with reality → a question to the owner)

- **D1. Workspace slot block**: `[DomainWorkspace | GravityWorkspace? | CoulombWorkspace?]`,
  the composition is determined by the settings at init. igw remains byte-opaque:
  `aux_block_size = sizeof(DomainWorkspace) + the enabled sections` (alignment
  of sections and stride — 256 B). `RawActiveView` additionally hands out the **stride**.
  The expected stride with both features ≈ 388 + 16 + 344 ≈ 750 KB (a sanity check).
- **D2. `DomainWorkspaceAccessor`** — the ONLY door to the workspaces, lives
  in `KernelDataSet`, assembled by the bridge. Strided arithmetic, NO table
  of pointers (the memory is contiguous):

  ```cpp
  struct DomainWorkspaceAccessor {
      char*    m_base;         // igw plan of the layer
      uint32_t m_stride;       // bytes per slot
      uint32_t m_gravity_off;  // section offsets (layout calculator at init)
      uint32_t m_coulomb_off;

      __device__ __forceinline__ data_set::DomainWorkspace* workspace(const int i) const {
          return reinterpret_cast<data_set::DomainWorkspace*>(m_base + size_t(i) * m_stride);
      }
      __device__ __forceinline__ data_set::GravityWorkspace* gravity(const int i) const {
          return reinterpret_cast<data_set::GravityWorkspace*>(m_base + size_t(i) * m_stride + m_gravity_off);
      }
      __device__ __forceinline__ data_set::CoulombWorkspace* coulomb(const int i) const {
          return reinterpret_cast<data_set::CoulombWorkspace*>(m_base + size_t(i) * m_stride + m_coulomb_off);
      }
  };
  ```

  A forward declaration is enough (the full type is needed by the consumer). The kernels
  of disabled sections are host-gated and not launched — the "offset of a disabled
  section" is not read by construction.
- **D3. The reactions union**: inside `LJWorkspace` the `LJVerletList` slot becomes
  `union { LJVerletList lj_verlet_list; ReactionWorkspace reaction_scratch; }`
  + `static_assert(sizeof(ReactionWorkspace) <= sizeof(LJVerletList))`
  (178 ≤ 308 KB — fits). The lifetime contract as a COMMENT at the union:
  reaction_scratch is valid strictly between molecules prep #1 and LJ prep (the Verlet
  list is dead in this window — it will be rebuilt by the LJ prep of the same update). The reaction
  kernels take the scratch through the accessor; `ReactionsController` loses
  `m_workspaces` (and grow-on-demand), `ReactionsTickInput` loses the field `workspaces`.
- **D4. `CoulombWorkspace` — a single structure**: the contents of the current
  `ChargeWorkspace` + `mol_cache_lin` + `mol_cache_ang`.
  **`GravityWorkspace`** = `{ float2 mol_cache[CACHE_STRIDE]; }`.
- **D5. Placement**: the workspace structures (`GravityWorkspace`,
  `CoulombWorkspace`, `ReactionWorkspace`) → `Sim/data_set/structures/`,
  namespace `particle_craft::data_set` (they are neighbours of `LJWorkspace` by slot
  and by nature; a dependency on `core::config::fields/reactions` is legal —
  `LJWorkspace` likewise depends on lj_config). The tick inputs, `ReactionRuleGpu`,
  the rule tables, the kernel table builders — STAY in `physics/*`
  (the tools_state pattern: "the arguments of one launch").
- **D6. `domain_com`/`domain_far` do NOT move** — this is cross-domain reduction data
  (the far tier scans all domains linearly); they stay flat
  controller arrays, preallocated to capacity (already so).
- **D7. The ρ/E grids stay FLAT** controller arrays, but
  are preallocated ONCE in `Initialize` to the full capacity × the actual K
  from the settings (`activeDomainsMaxCount × K²` cells per consumer;
  `rebind_rect` stops allocating — it only recomputes the geometry of
  `FieldGridDesc`). Tiling by domains — step 2, do not touch.
- **D8. Settings**: `fieldSettings`/`fieldModule` dissolve, three substructures
  appear in `SimPhysicsSettings` (.sdef):

  ```
  FieldsSettings                 { int   cellsPerDomainAxis; }   // shared grid geometry
  IntermolecularGravitySettings  { int enabled; float initialG; float epsSoft; int lawP; }
  CoulombSettings                { int enabled; float rPair; }
  ```

  - Gravity: `enabled=0` → the feature is statically dead for the world (the section is not
    allocated, `SimAPI_SetGravityG` is rejected with a sticky error — update the
    doc in sim_api.h); `enabled=1` → the memory is allocated, `initialG` is applied
    (0 is legal — "a world with a slider from zero").
  - Coulomb: activity = `enabled && the catalog has charges`. `enabled` without
    charges is legal (dormant). The memory of the Coulomb section is reserved by `enabled`.
    The logic "charges in the catalog switch Coulomb on by themselves" is REMOVED (the owner's
    decision: the molecule template is complete, whether to compute Coulomb is a world setting).
  - Coulomb + gravity MAY coexist — there is no mutual exclusion.
  - Range validation at init (an error → Initialize fails through the
    existing error path): K even 8..32; rPair ∈ (0, 12.5]; initialG ≥ 0
    finite; lawP ∈ {1,2}; epsSoft > 0.
  - settings.json: three subitems (`"fields"`, `"intermolecularGravity"`,
    `"coulomb"`); the OLD `"fieldModule"` is parsed as a fallback (legacy mapping:
    gravity.enabled = old gravityG > 0; coulomb.enabled = old coulombRPair > 0;
    the remaining fields by name). The absence of all subitems = everything off.
  - A .sdef edit changes the layout of `SimSettings` → the C# mirror in ParticleCraft
    must be regenerated (a companion step, the existing SharedDefs codegen path).
- **D9. The zero-runtime-allocations invariant**: after this task there is not a single
  `allocate` left in the feature controllers outside the `Initialize` path.
  The grow-on-demand of reactions and charges is removed (the moves D3/D1), the rebind reallocation — D7.
- **D10. Lookups (`lookup_tables`) — an old legitimate system, DO NOT TOUCH.**

## Order of steps (= order of commits; each step leaves the tree green)

0. **Read the code**: the files listed above + `kernel_data_set.h`,
   `domain_workspace.h`/`lj_workspace.h`, `infinite_gpu_world.h/.cu`
   (WorldDesc/RawActiveView/working set), `typed_world.h`, both feature
   controllers, `fields_apply_phase.cuh`/`fields_preparation_phase.cuh`,
   `reaction_propose.cuh`/`reaction_execute.cuh`, `.claude/CLAUDE.md`.
1. **Settings (D8)**: .sdef + `settings_catalog` (write/parse/legacy/validation)
   + `FieldsController` consumes the `enabled` flags + the reject path of `SetGravityG`.
   Gates: smokes `saveload`, `selfgrav`, `coulomb`, `reactval`; a round trip of the
   new format; loading a legacy save (generate a fixture or
   edit settings.json by hand in the test). CHECKPOINT to the owner.
2. **Moving the structures into data_set (D4, D5)**: new headers
   `gravity_workspace.h`, `coulomb_workspace.h`, `reaction_workspace.h` in
   `data_set/structures/` (+ vcxproj/filters), renames across the kernels
   and controllers. A purely mechanical step, the gate — build + smokes.
3. **The reactions union (D3)**: edit `lj_workspace.h`, the static_assert,
   the lifetime comment, the reaction kernels onto the new source, cleaning up
   `ReactionsController`. Gates: `reactval`, `reactions`, `combust` +
   in-process self-variance.
4. **Accessor and slot block — IN TWO commits**:
   - **4a — mechanical sweep**: `DomainWorkspaceAccessor` with
     `stride == sizeof(DomainWorkspace)` and zero sections; `KernelDataSet`
     replaces `DomainWorkspace*` with the accessor; ~40 kernels switch to
     `data.workspaces.workspace(i)`; igw hands out the stride in `RawActiveView`;
     the bridge assembles the accessor. NO layout changes. Gate: the full
     smoke set + self-variance BIT-FOR-BIT (pure re-addressing must be
     bit-identical). CHECKPOINT to the owner.
   - **4b — sections**: the layout calculator (a small host header: offsets from the
     enabled flags, alignment 256), `make_desc` receives the total bytes,
     the gravity/Coulomb kernels switch to `gravity(i)`/`coulomb(i)` (re-indexing of
     mol_cache: tile → slot!), the tick inputs slim down (the raw section pointers
     go away), the controllers lose the corresponding `d_array`s. Gates:
     `fieldcore`, `selfgrav`, `collapse` (short), `coulomb`,
     `coulombbudget`, self-variance with the features disabled.
5. **Preallocation of the grids (D7)**: allocation in init by capacity × K,
   `rebind_rect` — geometry only. Gates: `fieldcore`, `selfgrav`, `coulomb`.
6. **Final**: the full smoke set; an audit of zero runtime allocations (grep of all
   `allocate`/cudaMalloc across the feature controllers — list in the report where
   each call remains and why it is an init path); the report.

## Verification (cross-cutting rules)

- **In-process self-variance** — the main gate of steps 3, 4a, 4b:
  `SimAPI_DebugPrepareLJ` once → `SimAPI_DebugRunLJAndDump` twice →
  `SimTests.exe cmp` IN ONE PROCESS. Storage moves must be
  bit-neutral.
- **⚠️ NO cross-process bit comparisons**: the molecule slots are not
  reproducible between runs (atomicAdd in the chunk sort) — `cmp` of dumps from
  different processes/builds is always DIVERGED and INVALID as a gate
  (see `.claude/CLAUDE.md`, Testing). Scene checks — physical
  invariants only.
- The full smoke set from `x64\Release`: `shmem | saveload | playpause |
  constactive | genhook | rebuildproto | memcheck 6 300 | substances |
  f10accept | reactval | reactions | openworld`.
- The functional smokes of the features must give the same PHYSICAL results
  (the fieldcore point source, gravmeasure ΔP/ΔL — run after 4b).
- Settings: a round trip of the new format; a legacy save loads; a world with
  gravity.enabled=0 rejects `SetGravityG`; enabled=1 + initialG=0 —
  the slider brings gravity to life.
- ncu is NOT required (the kernel logic does not change — only addressing); watch
  the ptxas output of the build (0 spills, registers did not drift).

## ⚠️ Build — firmly confirmed pitfalls of the project

- **Incremental build and stale kernels**: MSBuild does NOT track `.cu → .cuh`
  dependencies. ANY edit of a `.cuh`/header → **touch** (update LastWriteTime)
  the instantiating `.cu` files (usually `Sim/physics/world_simulation_manager.cu` +
  `SimTests/kernel.cu` or the relevant `*_test.cu`) BEFORE `/t:Build`, otherwise the old kernels silently
  stay in Sim.dll (a "successful" build, the behaviour does not change,
  hours of lost debugging). Verify the rebuild by the `ptxas -v` lines
  in the log. A full Rebuild — ONLY for global edits; in this task such
  steps exist: 1 (.sdef/shared_structures) and 4a (`KernelDataSet` is included in all
  kernels) — one Rebuild is justified for them; the rest — targeted touch+Build.
- MSBuild strictly VS2022:
  `"C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release /p:Platform=x64`
  (NOT vswhere — it returns VS18 and fails on the CUDA props). `/m` is already in
  `Directory.Build.rsp`.
- Register new/moved files in `.vcxproj` + `.vcxproj.filters`
  (mirror of the directories; for moved ones — change the filter).
- In PowerShell do not mix Remove-Item with Program Files paths in one call.
  Do not kill other people's processes.

## Commits and report

- Commits straight to master, by the steps above, short messages following the pattern of the repo
  history, WITHOUT Co-Authored-By and attribution trailers. Do not push without the
  owner's command.
- Final report: status by step; actual numbers (the block stride by
  feature combinations, the static_assert margins of the union); the outputs of the smokes and
  self-variance; the allocation audit; the list of commits; open questions.
