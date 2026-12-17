# Architecture Review: LJPartSim vs GROMACS / LAMMPS

## 1. Executive Summary

Analysis of LJPartSim's architecture with comparison to production MD simulators (GROMACS, LAMMPS) reveals several areas for improvement. The project has strong foundations (C++20 concepts, clean kernel dispatch, SoA layout, GPU-side domain management), but accumulated complexity in grid/window duality, layout types, and data flow.

**Top concerns (by severity):**

| # | Issue | Severity | Section |
|---|-------|----------|---------|
| 1 | Grid vs Window code duplication | HIGH | 2.1 |
| 2 | Data flow complexity (3-layer indirection) | HIGH | 2.5 |
| 3 | Raw field access in kernels (no encapsulation) | MEDIUM | 2.3 |
| 4 | FixedLayout / DynamicLayout redundancy | MEDIUM | 2.2 |
| 5 | ~~Dead code (back_domains, profiling)~~ | ~~MEDIUM~~ RESOLVED | 2.4 |
| 6 | Kernel launch overhead (9 launches in preparation) | LOW (see note) | 3.1 |
| 7 | Type alias redundancy (MolWinOps / MolWindowOps) | LOW | 2.6 |

---

## 2. Internal Architecture Issues

### 2.1 Grid vs Window Duplication (HIGH)

**Problem**: `GridOperations<GridConfig>` and `InteractionWindowOperations<WindowConfig>` are parallel implementations of nearly identical spatial indexing logic.

**Files involved:**
- `grid_config.h` (lines 17-50): Template `GridConfig<Columns, Rows>`
- `grid_operations.h` (lines 14-89): `GridOperations<GridConfig>` class
- `interaction_window_config.h` (lines 21-56): Template `WindowConfig<GridConfig, additional_layers>`
- `interaction_window_operations.h` (lines 22-228): `InteractionWindowOperations<WinConfig>` class

**Duplicated methods (identical algorithms):**
- `define_chunk_coords_no_clamp()`
- `clamp_chunk_coords()`
- `define_chunk_coords()`
- `chunk_coords_to_index()`

**Additional window-only methods:**
- `isOuterWindowChunk()`, `isPointOutsideWindow()`
- `getNeighborBoundsSafe()`, `getNeighborBoundsUnsafe()`

**Instantiated 4 times** in `sim_core_import.h` (lines 67-74):
```
MoleculesGridOperations, MolWinOps, LJGridOperations, LJWinOps
```

**Root cause**: Window is fundamentally a padded grid (GridConfig + additional_layers). This should be a single generalized spatial indexing system.

**How GROMACS/LAMMPS handle this**: Neither has an explicit "window" concept. GROMACS includes halo atoms in the pair list built on CPU. LAMMPS appends "ghost atoms" after local atoms in a single array. Both treat local + halo as one unified set.

### 2.2 FixedLayout vs DynamicLayout (MEDIUM)

**Problem**: Two nearly identical templates in `lj_workspace.h` (lines 12-27):

```cpp
template<int PART_COUNT>
struct FixedLayout {
    uint16_t start[PART_COUNT];
    uint16_t length[PART_COUNT];
    int total_elements;
};

template<int MAX_PARTS>
struct DynamicLayout {
    uint16_t start[MAX_PARTS];
    uint16_t length[MAX_PARTS];
    int part_count;           // ONLY DIFFERENCE
    int total_elements;
};
```

Both are histogram + prefix sum pairs. The distinction (compile-time vs runtime partition count) is semantic, not structural. A single `HistogramLayout<MAX_PARTS, bool DYNAMIC = false>` would suffice.

### 2.3 Data Access Patterns in Kernels (MEDIUM)

**Current pattern**: Raw field access through pointer chains:
```cpp
DomainWorkspace* dw = &data.domains_workspaces[domain_idx];
const MolWinData& mol_window = dw->molecules_data.window;
Domain* domain = data.domains[domain_idx];
float2 pos = domain->molecules.position[particle_idx];
```

**Assessment**: This is actually fine for CUDA performance. `__device__` accessor methods would compile to the same code. GROMACS uses a similar flat-pointer approach through a parameter struct. LAMMPS GPU package also uses raw pointer access.

**However**, the multi-level indirection (`data` -> `domains_workspaces[i]` -> `molecules_data` -> `window`) creates cognitive complexity. Consider whether the workspace nesting depth could be flattened.

**Note**: Your split acceleration arrays (`acceleration_x[]` / `acceleration_y[]`) are the correct GPU choice -- LAMMPS KOKKOS does the same for SoA on GPU.

### 2.4 ~~Dead Code / Vestigial Infrastructure~~ — RESOLVED

**Clarification**: The front/back domain infrastructure is NOT dead code or abandoned double-buffering. The architecture intentionally supports **two independent simulation layers** (front and back), which are isolated from each other. The back layer will be activated in a future milestone.

**Cleanup performed**: The following items were removed from `world_simulation_manager.h` / `.cu` as they were unused scaffolding:
- Profiling fields (`nsight_profiling`, `front_domains_profiling`, `back_domains_profiling`, `profile_step`)
- `nvtxRangePushA` / `nvtxRangePop` instrumentation wrappers
- `back_data_set` construction and all commented-out back_domains kernel launches
- `#include <nvtx3/nvToolsExt.h>`

The `update()` method signature still accepts `back_domains` / `back_workspace` parameters for API compatibility. These will be used when the back layer is activated.

### 2.5 Data Flow Complexity (HIGH)

**Three-layer data path**: Domain -> Workspace -> Kernel -> Domain

1. **Domain** (`domain.h`): Raw particle data (position, velocity, acceleration, etc.)
2. **Workspace** (`domain_workspace.h`): Intermediate computed structures
   - `MoleculesWorkspace`: transfer + chunks + window
   - `LJWorkspace`: win_spatial + dom_spatial + win_molecular + verlet_list
3. **Kernel**: Accesses both Domain and Workspace through `KernelDataSet`

**Cross-reference mappings that must stay in sync:**
- `mol_lj_ref molecule_ref[]` -- LJ site -> source molecule
- `to_win_spatial[]` -- domain spatial -> window spatial
- `to_win_spatial[]` -- molecular -> window spatial
- `ChunkLoadingInfo` -- window chunk -> source domain direction

**How GROMACS handles this**: Single flat pair list. GPU kernel sees one array of positions (local + halo) and one pair list. No intermediate transformations.

**How LAMMPS handles this**: Atoms + ghost atoms in one array. Neighbor list built from this unified array. No workspace layer.

### 2.6 Type Alias Redundancy (LOW)

`sim_core_import.h` (lines 67-75) has duplicate aliases:
- `MolWinOps` and `MolWindowOps` (identical)
- `LJGridOps` and `LJGridOperations` (identical)
- `LJWinOps` and `LJWindowOps` (identical)

---

## 3. Comparison with GROMACS / LAMMPS

### 3.1 Pipeline Organization

| Aspect | GROMACS | LAMMPS KOKKOS | LJPartSim |
|--------|---------|---------------|-----------|
| Force kernel | Single monolithic | Single pair style | 9 preparation + 2 integration ops |
| Neighbor build | CPU-side | GPU-side, multi-phase | GPU-side, 9-kernel pipeline |
| Integration | CPU-side (mostly) | GPU-side | GPU-side |
| Domain decomp | CPU-side (MPI) | CPU-side (MPI) | GPU-side (fully) |

**Kernel launch overhead**: 9 preparation kernel launches at ~5-10us each = 45-90us overhead. However, with ~1000 domains and hundreds of thousands of LJ potentials, the total simulation cycle takes ~10ms. The launch overhead is ~1% of cycle time -- **not a significant concern at current scale**.

**Deliberate design trade-off**: Separate kernel launches per operation provide clear isolation for debugging and profiling. Each operation can be individually profiled in NSight Compute, and bugs can be localized to a specific pipeline stage. This debuggability outweighs the marginal performance cost.

**Future consideration**: If the project scales to much larger systems where launch overhead becomes proportionally significant, fusion candidates exist:
- `BuildLJHistograms` + `BuildLJOffsets` (histogram then prefix sum)
- `BuildDomainSpatialIndices` + `BuildLJTypeLambda` + `BuildMolecularCompaction` (independent per-domain)
But this is **not a current priority**.

### 3.2 Neighbor List Storage

| Aspect | GROMACS | LAMMPS | LJPartSim |
|--------|---------|--------|-----------|
| Index type | Absolute cluster indices | Absolute atom indices (CSR) | Relative int16 offsets |
| Grouping | Cluster pairs (8x8) | Per-atom flat list | Packs of 6 (VerletPartners6) |
| Storage | ~12 bytes/cluster pair | ~4 bytes/neighbor | ~1.33 bytes/neighbor |
| Max partners | Unlimited (dynamic) | Unlimited (dynamic) | 64 (fixed limit) |

Your `VerletPartners6` is very memory-compact (1.33 bytes/partner) but adds bit-packing decode overhead in the inner loop. CSR format would eliminate tic-tac complexity at the cost of more memory.

### 3.3 Force Accumulation

| Aspect | GROMACS | LAMMPS | LJPartSim |
|--------|---------|--------|-----------|
| Strategy | Warp shuffle + shared | Direct global atomics | Shared memory atomics |
| Stages | Register -> warp shuffle -> shared -> global | Global atomicAdd | shared atomicAdd -> global atomicAdd |

Your two-stage approach (shared mem atomics -> global write) is a good middle ground.

### 3.4 What LJPartSim Does Better

1. **Kernel dispatch**: C++20 concepts (`OperationConcept`, `GridMapConcept`) + `generic_kernel<Op>` is more modern and type-safe than GROMACS macros or LAMMPS Kokkos functors
2. **GPU-side domain management**: Eliminates CPU-GPU sync for particle migration
3. **SharedMemoryAllocator with realloc_from()**: Multi-stage shared memory reuse not found in GROMACS or LAMMPS
4. **Memory compactness**: VerletPartners6 bit-packing is very efficient
5. **Split acceleration arrays**: Correct SoA choice, aligned with LAMMPS KOKKOS

### 3.5 What Could Be Improved

1. **Flatten window materialization**: Both GROMACS and LAMMPS treat halo as part of a unified array, not a separate "window" copy
2. **Kernel fusion**: 9 preparation launches is high for ~1200 particles
3. **Newton's 3rd law**: `NEWTON_LAW_ENABLED = false` means computing each pair twice. GROMACS uses half-lists on GPU. Could reduce force computation ~40%
4. **Grid/Window unification**: Neither GROMACS nor LAMMPS has dual spatial indexing systems

---

## 4. Recommended Refactoring Priorities

**Approved design**: See [partition-architecture.md](partition-architecture.md) for the unified Partition hierarchy that addresses issues 2.1, 2.2, and partially 2.5.

### Phase 1: Layout types (Low risk)
1. Consolidate type aliases (MolWinOps/MolWindowOps -> pick one)
2. Rename FixedLayout/DynamicLayout to FixedPartitionLayout/DynamicPartitionLayout, add LayoutType concept

### Phase 2: Partition hierarchy (Medium risk, high impact)
3. Introduce `Bounded<Config>` + `Layouted<Layout>` base types (Config-driven, no intermediate Partition layer)
4. Unify GridOperations + InteractionWindowOperations into `SpatialPartition<Config>` (window methods via `requires`)
5. Create concrete types: LJWinSpatial, LJDomSpatial, LJPerMoleculePartition, MolChunkPartition, MolWindowPartition

### Phase 3: Performance (Higher risk, measurable gains, lower priority)
6. Re-evaluate window materialization (unified local+halo array?)
7. Enable Newton's 3rd law (requires careful validation)
8. Kernel fusion -- only if profiling shows launch overhead becoming significant (currently ~1% of cycle time at 1000 domains)

---

## 5. Key Architectural Insight

Everything in LJPartSim is infrastructure for `WorldSimulationManager::update()`. The current pipeline is:

```
WorldSimulationManager::update()
  molecules::PreparationPhase  (cleaning, transfer, chunk sort, IW build)
  lj::PreparationPhase         (9 kernel ops: histograms, offsets, scatter, spatial, verlet)
  [narrow_phase_iterations x]:
    lj::IntegrationPhase       (force computation + position update)
    molecules::IntegrationPhase (integration + reflection)
  molecules::PreparationPhase  (re-sort after movement)
```

The question to always ask: **does this abstraction layer serve the pipeline, or does it exist for its own sake?** Grid/Window/Layout/Workspace layers should justify their existence by making the pipeline clearer or faster. Where they add complexity without benefit, they should be simplified.
