# Kernel Benchmark Specification (DRAFT v0.1)

Methodology for measuring per-kernel GPU performance in LJPartSim.
Status: **draft, under iteration.** Sections marked `TBD` are intentionally open.

---

## 1. Purpose & scope

Define a **reproducible, representative** procedure to measure the cost of individual
CUDA kernels in the simulation pipeline, and a dedicated bench mode in `SimTests`
that drives it.

In scope:
- Per-kernel **Duration** under Nsight Compute (`ncu`).
- A single, fixed, parameterized scenario run (substance × fill density).
- Selecting any kernel by its `Operation` struct name without rebuilding `SimTests`.

Out of scope:
- Correctness / A/B numerical validation (that is the existing `RunLJFuseValidation`
  harness; see §10).
- End-to-end throughput (that is `RunThroughputBenchmark`).

---

## 2. Core principle — Nsight Compute Duration only

**Kernel performance is measured ONLY via `ncu` "Duration".**

`cudaEvent` / `std::chrono` micro-benchmarks of kernels are **forbidden**: a tight
host-side timing loop measures a cache-warm, steady-state absolute that is not
representative and is not comparable across machines or builds. `ncu` isolates the
kernel, replays it (~40×) for stable hardware metrics, and reports a clean Duration.

The existing `SimAPI_DebugTimeLJ` export is exactly this forbidden pattern and is
**not used** by this spec.

---

## 3. Measurement methodology

### 3.0 Build hygiene — the stale-kernel hazard (READ THIS FIRST)

⚠️ **MSBuild does NOT track `.cu` → header dependencies.** Editing a `constexpr` / config
in a `.h` / `.cuh` (a `DENSITY_LIMIT`, a block size, a pair-list bound, …) and running an
*incremental* build will relink `Sim.dll` **without recompiling the kernels** that include
that header. The kernels then still run the OLD code, and **every benchmark taken against
that build is silently garbage** — the numbers look plausible but measure the pre-change
kernel. This has bitten this project before (the 0.22→0.30 density work).

Rules — no measurement is valid without them:

1. **Force a full recompile of `Sim` after ANY header/config change** — never trust the
   incremental build:
   - `MSBuild LJPartSim.sln /t:Sim:Rebuild /p:Configuration=Release /p:Platform=x64`, **or**
   - delete `Sim/x64/Release/` (obj + `.deps`) and rebuild. Run the delete and the build
     as **separate** steps (a combined `Remove-Item ...; MSBuild "C:\Program Files\..."`
     command can be blocked by the path guard).
2. **Verify the kernel actually changed** before trusting a capture, via either:
   - the `ptxas -v` lines in the build log (the build passes `-Xptxas=-v,-warn-spills`):
     registers / smem / spills for the affected kernel must move if the change was real; or
   - the `.ncu-rep` itself: *Registers Per Thread* / static shared / SASS for the kernel
     must reflect the change.
3. **Invalidate the campaign** if you cannot point to a clean `Sim` rebuild between the
   source edit and the capture.

> A reliable touchstone: when a header change should affect a kernel but its `ptxas -v`
> registers/smem are byte-for-byte identical to the previous build, the `.cu` was NOT
> recompiled — stop and force-rebuild.

### 3.1 One fixed run, profiled region from a fixed warmup step

The bench always performs the **same** sequence:

1. Initialize the sim with the scenario parameters (§6).
2. `SimAPI_UpdateCamera(...)` — fill the (fixed) viewport.
3. **Warmup**: `SimAPI_Update()` × `WARMUP_STEPS` (= 50), profiler **OFF**.
4. `cudaProfilerStart()` → **one** `SimAPI_Update()` → `cudaProfilerStop()`.
   All pipeline phases' kernels launch inside this single Update.
5. `SimAPI_Shutdown()`.

No frozen-state plumbing is required: a single simulation step is cheap (~10 ms when
not under `ncu`), so kernels that sit mid-pipeline (e.g. `BuildBasePairList`, which
depends on all prior prep kernels) are profiled simply because the whole step runs
normally. `ncu` picks the target kernel out of that step.

`cudaProfilerStart/Stop` are called **from `SimTests` itself** (it already includes
`cuda_profiler_api.h`); the kernels run inside `Sim.dll` via `SimAPI_Update`. No new
DLL export is needed.

### 3.2 Kernel selection — `ncu -k` on the `Operation` name

Every kernel is launched as the template `generic_kernel<Operation>`
(see `generic_kernel.cuh` / `kernel_launcher.cuh`). The `Operation` struct name
(e.g. `LJInteractionOperation`) appears in the demangled kernel symbol, so it is
the selection handle:

```
--kernel-name-base demangled  -k "regex:LJInteractionOperation"
```

- `-c 1` → profile only the **first** launch of the matched kernel within the region.
  (Within one Update, prep kernels fire ~2×, integration kernels ~10×; the first is
  representative.)
- **Whole phase** → select by **NVTX range**, not by a hand-maintained name list
  (§3.4). `--nvtx --nvtx-include "<phase>/"` profiles every kernel inside that phase's
  range in a single run. The §7 table is then documentation, not the selection source.

### 3.3 Reference `ncu` invocation

```
ncu --profile-from-start off \
    --kernel-name-base demangled \
    -k "regex:<OperationName>" -c 1 \
    --clock-control none \
    --set full \
    --export "D:\Docs\Nsight\LjPartSim\<substance>_d<density>__<OperationName>__run<k>" \
    SimTests.exe bench <substance> <density>
```

- `--profile-from-start off` — nothing is profiled until `cudaProfilerStart` (§3.1).
- `--clock-control none` — `ncu` does NOT touch clocks; we lock externally (§4).
- `--set full` — full metric set (occupancy, memory, registers). For a fast pass use
  `--metrics gpu__time_duration.sum` only.
- Default replay mode is `kernel` (per-kernel memory save/restore). If a kernel fails
  to replay, fall back to `--replay-mode application`.

Primary metric: **`gpu__time_duration.sum`** ("Duration"). Secondary, recorded for
context: achieved clock (`gpc__cycles_elapsed.avg` + SM frequency), achieved
occupancy, registers/thread, spills, dynamic shared mem/block.

### 3.4 NVTX phase ranges — phase selection without a name list

Because every kernel is `generic_kernel<Operation>`, selecting a whole **phase** by
name would otherwise require a hand-maintained list of every Operation in that phase
(§7), kept in sync with the code. **NVTX removes that coupling**: each phase is wrapped
in an NVTX range *in the pipeline code* (the single source of truth), and `ncu` filters
by range.

- **Instrumentation (in `Sim.dll`):** each phase's `*Phase::execute(...)` opens a RAII
  NVTX range named with the phase key. Implemented in the `*_phase.cuh` files:
  ```cpp
  #include <nvtx3/nvtx3.hpp>   // header-only, ships with CUDA Toolkit; no link needed
  ...
  static void execute(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
  {
      nvtx3::scoped_range _nvtx{ "lj_forces" };   // pops on scope exit
      forces::LJForcesPipeline::run(data, domains_count, stream);
  }
  ```
  Range names match the §7 phase keys: `molecular_preparation`, `lj_preparation`,
  `lj_forces`, `molecular_integration` (and, when they exist,
  `molecular_completion`, `lj_completion`).
- **Selection:** `--nvtx --nvtx-include "lj_forces/"` profiles every kernel launch
  inside that range. Combine with `-k regex:Name` to target one kernel *within* a phase.
- **Bonus:** the same NVTX ranges label the Nsight **Systems** timeline, so phase
  boundaries become visible there for free.
- **Status:** **DONE & VERIFIED** for the 4 existing phases
  (`molecules_preparation_phase.cuh`, `lj_preparation_phase.cuh`,
  `lj_forces_phase.cuh`, `molecules_integration_phase.cuh`). Confirmed on
  **ncu 2025.4.1**: `--nvtx --nvtx-include "lj_forces/"` profiled exactly the
  phase's kernels (`UpdateLJPositionsOperation`, `LJInteractionOperation`) and
  nothing else. The completion phases get their ranges when they are split out.
- The codebase already nests outer ranges; the observed hierarchy is
  `SimAPI_Update › WorldSim.update › narrow.loop › lj_forces`. The trailing `/` in
  `--nvtx-include "lj_forces/"` matches kernels inside the `lj_forces` push/pop.

---

## 4. GPU clock policy

Duration in ns scales with SM clock, so the clock **must be constant and recorded**.

- **Operator step (manual):** lock the GPU clock externally before benching, e.g.
  `nvidia-smi -lgc <TARGET_GPU_CLOCK_MHZ>` (= 1800). This is the operator's
  responsibility; the bench does not set it.
- **Bench validation (automatic, NVML):** at startup the bench queries
  `nvmlDeviceGetClockInfo(NVML_CLOCK_SM)`. If it is **not** within
  `TARGET_GPU_CLOCK_MHZ ± CLOCK_TOLERANCE_MHZ`, the bench **aborts immediately** with
  a clear error. This is a safety net against forgetting to lock: without a lock the
  GPU idles down → clock ≠ target → abort.
- **Re-check before the region:** validate the clock a second time right before
  `cudaProfilerStart` (cheap; catches a lock that dropped during warmup).
- **Record:** every report records the target clock (constant) AND the achieved clock
  reported by `ncu` (self-documenting; lets a bad run be discarded post-hoc).

Constants (in the bench source):
```cpp
static constexpr unsigned TARGET_GPU_CLOCK_MHZ = 1800;
static constexpr unsigned CLOCK_TOLERANCE_MHZ  = 1;   // clocks quantize ~15 MHz; 1800 is a valid bin
```

Requires linking `nvml.lib` (ships with the CUDA Toolkit) into `SimTests`.

> Rationale note: a clock-invariant alternative is to report cycles
> (`gpc__cycles_elapsed.avg`) instead of ns. We deliberately keep **Duration** as the
> headline metric and enforce a fixed clock instead.

---

## 5. Determinism

Full byte-identical state at step 50 is **not achievable** — GPU atomic-ordering in
force accumulation makes the micro-trajectory diverge run-to-run. We therefore split
determinism into two parts:

1. **Initial state — made deterministic (fixed seed).**
   `uniform_domain_particle_filler.cu` derives each particle's velocity direction from
   `hash(seed + idx)`; the only non-deterministic input is `seed = time(nullptr)`.
   Fixing the seed makes the initial fill fully deterministic at any temperature.
   - The seed becomes a first-class, client-supplied strategy parameter (added to
     `SharedDefs`, propagated to Unity and the Flow strategy). **Tracked separately**
     — task `task_408c4d39`. Convention: `seed == 0` → random (legacy `time()`),
     `seed != 0` → deterministic. The bench passes a fixed nonzero constant.
   - **This bench depends on that task** for full initial-state reproducibility.

2. **Residual variance — characterized statistically.**
   After 50 thermalization steps the macrostate (T = 5, density, structure → pair-list
   list sizes, domain occupancy) is statistically stationary; kernel Duration depends
   on the macrostate, not the micro-trajectory. The residual atomic-ordering variance
   is small. Each measurement = **median Duration over K independent bench runs**
   (`K = 3`), reporting min/max spread.

---

## 6. Scenarios

Two CLI parameters: `bench <substance> <density>`.

- `<substance>` ∈ `{ water, benzene }`
  - Water = type 3, 1 LJ site/molecule.
  - Benzene = type 5, 6 LJ sites/molecule.
- `<density>` ∈ `[0.0, 1.0]` — fraction of the substance's hex-close-pack max density.

Fixed (parameter-independent) constants:
```cpp
static constexpr int   TARGET_SITES_AT_MAX = 1'000'000;  // LJ sites at density = 1.0
static constexpr float TEMPERATURE_FACTOR  = 5.0f;
static constexpr float GRAVITY             = 0.0f;
static constexpr int   WARMUP_STEPS        = 50;
```

### 6.1 Viewport — per substance, independent of density

The viewport is **fixed per substance** (so the active domain grid — domain count — is
constant across the density sweep), sized to hold ~`TARGET_SITES_AT_MAX` LJ sites at
density 1.0. It differs between substances because `rho_max` differs.

```
rho_max          = 2 / (sqrt(3) * spacing^2)         // spacing = SimAPI_GetMoleculeSpacing(type)
molN_at_max      = TARGET_SITES_AT_MAX / sites_per_mol
area             = molN_at_max / rho_max
vw_raw           = sqrt(area)
N_side           = round(vw_raw / DOMAIN_SIZE)        // DOMAIN_SIZE = 75
viewport         = N_side * DOMAIN_SIZE               // snap to whole domains (exact grid)
```

Worked figures (approx): Water → vw ≈ 3300 units; Benzene → vw ≈ 2640 units.

For a given `density d`: molecule number density = `d * rho_max`; molecules in the
(fixed) viewport scale linearly with `d`, so per-domain occupancy is the swept
variable while the grid stays constant — exactly the intent.

> Low-density caveat: at e.g. d = 0.1 the grid is large but ~10× emptier
> (~100k sites total) → kernels are under-occupied and Duration is dominated by launch
> overhead. This is a valid "launch-bound" regime; flag it as such in results.

---

## 7. Pipeline phases → kernel map (living document)

Target architecture — six phases in execution order, with their NVTX range key (§3.4).
Once NVTX is in place, **phase selection uses the range key**, and this table is just
documentation / the single-kernel `-k` reference. Completion phases (5, 6) currently
reuse the preparation pipelines and will diverge.

### Phase 1 — `molecular_preparation` (`molecules::PreparationPhase`)
Cleaning → Transfer → ChunkSort → IWBuild:
- `MoleculesCleaningOperation`
- `IdentifyLeavingMoleculesOperation`
- `CompactLeavingMoleculesOperation`
- `CalculateLeavingMoleculesDirectionsOperation`
- `BuildTransferDataOperation`
- `TransferMoleculesOperation`
- `BuildChunkHistogramOperation`
- `ScatterMoleculesByChunksOperation`
- `BuildMoleculesIWOperation`

### Phase 2 — `lj_preparation` (`lj::PreparationPhase`)
- `BuildMolWindowRefsOperation`
- `BuildLJHistogramsOperation`
- `BuildLJOffsetsOperation`
- `BuildLJScatterOperation`
- `BuildDomainSpatialIndicesOperation`
- `BuildLJTypeLambdaOperation`
- `UpdateLJPositionsOperation`
- `PopulateVisualDataOperation`
- `BuildBasePairListOperation`

### Phase 3 — `lj_forces` (`lj::ForcesPhase`)
- `UpdateLJPositionsOperation` (shared with prep)
- `LJInteractionOperation`

### Phase 4 — `molecular_integration` (`molecules::IntegrationPhase`)
- `LeapfrogIntegrationOperation` — launched under its own name (the historical
  `VelocityVerletIntegrationOperation` alias was removed in Block 6); the demangled
  kernel symbol is `LeapfrogIntegrationOperation` — use that name with `-k regex:`.

  (The `BoundaryReflectionOperation` / `1_molecules_reflection_pipeline.cuh` kernel
  was removed in `0abd213`; reflection no longer runs in this phase.)

### Phase 5 — `molecular_completion` — *future*
Currently identical to phase 1 (preparation); will diverge under the new architecture.

### Phase 6 — `lj_completion` — *future*
Currently identical to phase 2 (LJ preparation); will diverge.

> Note: `UpdateLJPositionsOperation` appears in both LJ prep and LJ integration. When
> targeting it by `-k`, scope it to a phase via `--nvtx-include` to avoid ambiguity.
>
> To re-derive any list, read the phase's `*_pipeline.cuh` and collect each
> `launch<Op>(...)` call.

---

## 8. Reporting

Each report (one per kernel × substance × density) records:

- Scenario: substance, density, viewport, domain count, filled molecules, LJ sites.
- Clock: `TARGET_GPU_CLOCK_MHZ`, achieved SM clock (from `ncu`).
- Kernel: `Operation` name, BLOCK_SIZE, registers/thread, spills,
  dynamic shared mem/block, achieved occupancy.
- **Duration: median over K runs + min/max.**
- Build config (Release, `-O3 --use_fast_math`), CUDA version, GPU model.

### 8.1 Report storage & naming

All `ncu` exports live under a **fixed external location**, outside the repo:

```
D:\Docs\Nsight\LjPartSim\
```

`ncu --export` appends the `.ncu-rep` extension automatically. The clock is **not** in
the name — every report is taken at the single locked frequency (§4), so it is constant
across all files.

All reports go in that **single flat folder** (no per-scenario subfolders). The scenario
moves to the **front of the filename**, followed by the selector. The file is named by
**what was selected** — there is no kernel→phase lookup, so a single-kernel report
carries the Operation name and a whole-phase report carries the phase name:

```
single kernel  (-k regex:Op):              {substance}_d{density}__{Operation}__run{k}.ncu-rep
whole phase    (--nvtx-include "Phase/"):   {substance}_d{density}__phase-{phase}__run{k}.ncu-rep
```

Examples (all in `D:\Docs\Nsight\LjPartSim\`):
```
water_d1.00__LJInteractionOperation__run1.ncu-rep
benzene_d0.50__phase-lj_forces__run1.ncu-rep
```

- `{density}` formatted to 2 decimals (`1.00`, `0.50`, `0.10`).
- A whole-phase export is a **single** `.ncu-rep` containing every kernel in that phase.
- `run{k}` for `k = 1..K` (K = 3).

### 8.2 Scope boundary — stop at the `.ncu-rep`

This spec stabilizes the process **up to producing the `.ncu-rep` files**. Everything
downstream (extracting metrics, computing medians, building a summary table, plotting
the density sweep) is **intentionally left open**: which fields matter depends on the
question being asked, and reports are inspected directly in the **Nsight Compute UI**.

The only hard requirement on the capture: the **Speed-Of-Light** section must be present
(it is included in `--set full`; do not narrow the metric set below it for the headline
runs).

---

## 9. SimTests structure

- **New file `SimTests/kernel_bench.cu`** — the entire bench mode lives here, isolated
  from `kernel.cu`:
  - NVML clock validation.
  - Scenario setup (substance/density → viewport math).
  - Warmup + `cudaProfilerStart/Stop` region.
  - (Must be added to `Sim`/`SimTests` project + filters per the vcxproj-sync rule —
    note: this file is in `SimTests`, mirror the existing test-file entries.)
- **`SimTests/kernel.cu`** — gets only a thin argv hook: when argv[1] == `bench`, parse
  `<substance> <density>` and call `RunKernelBench(...)` from `kernel_bench.cu`.
  No bench logic in `kernel.cu`.

---

## 10. Relationship to existing debug exports (NOT used here)

For reference — these exist for correctness/legacy timing and are intentionally **not**
part of this spec:

- `SimAPI_DebugPrepareLJ` — runs mol+LJ prep once and **freezes** molecule indexing +
  BasePairLists, so isolated passes see byte-identical input (for golden vs fused A/B).
- `SimAPI_DebugRunLJAndDump` — zeroes accel, runs one isolated LJ pass on the frozen
  state, dumps per-molecule accelerations to `.bin` (A/B correctness compare).
- `SimAPI_DebugTimeLJ` — `cudaEvent`/chrono micro-timing of N LJ passes. **Forbidden**
  pattern (§2).

This spec measures the **real running pipeline** via `ncu`, so none are needed.

---

## 11. Driver script — `bench.ps1` (implemented)

A **PowerShell script** at the repo root (`bench.ps1`) — chosen because the project
environment is Windows + PowerShell. It is a thin wrapper around `ncu`; no rebuild is
ever needed — only the selector and scenario change between runs.

```
.\bench.ps1 -Substance water   -Density 1.0 -Kernel LJInteractionOperation
.\bench.ps1 -Substance benzene -Density 0.5 -Phase  lj_forces -Runs 3
.\bench.ps1 -Substance water   -Density 0.1 -Kernel BuildBasePairListOperation -Set duration
```

Parameters:
- `-Substance` `water|benzene`, `-Density` `(0.01..1.0]`.
- One selector — `-Kernel <OperationName>` (→ `-k regex:<...> -c 1`) **or**
  `-Phase <key>` (→ `--nvtx --nvtx-include "<key>/"`), mutually exclusive parameter sets.
- `-Runs` (default 3) → `__run{k}` exports per §8.1.
- `-Set` `full` (default; includes Speed-Of-Light) | `duration` (fast Duration-only).
- `-Count` (phase mode only) caps profiled launches in the range (0 = no cap).

Behavior:
- Builds the `ncu` command (§3.3), runs `K` repetitions, exports to
  `D:\Docs\Nsight\LjPartSim\` with the §8.1 naming.
- Density is formatted with **InvariantCulture** (`.` separator) for both the filename
  and the `atof` arg passed to `SimTests.exe` — a locale comma would mis-parse e.g.
  `0,50` as `0` in C's `atof`.
- The clock lock is the operator's manual step; the bench binary *validates* it via NVML
  (§4). A gate abort surfaces as a non-zero `ncu` exit and the script stops.
- Aggregation of the resulting `.ncu-rep` files into a summary is **out of scope** by
  design (§8.2) — reports are inspected in the Nsight Compute UI.

---

## 12. Open items

- [x] K (repeat runs) = **3**.
- [x] Molecules-phase kernels enumerated (phases 1, 4) — §7.
- [x] NVTX phase instrumentation in `Sim.dll` — done & verified on ncu 2025.4.1 (§3.4).
- [~] Aggregation/summary-table — **deferred by design** (§8.2); scope ends at `.ncu-rep`.
- [ ] Seed plumbing dependency — `task_408c4d39`.
- [x] `bench.ps1` — implemented at repo root & smoke-tested (kernel + phase modes,
      locale-safe density) (§11).
- [x] NVML clock gate — implemented & verified end-to-end: aborts when unlocked
      (idle 1305 MHz, exit 3) and passes when locked (`nvidia-smi -lgc 1800` holds 1800
      on the RTX 4080 Laptop; happy-path + real `ncu` capture both run, exit 0).
- [x] Reports stored externally at `D:\Docs\Nsight\LjPartSim\` (no `.gitignore` needed).
- [x] `kernel_bench.cu` skeleton (NVML gate + scenario math + warmup + profiled region)
      + `bench` argv hook in `kernel.cu`; builds & links (Release, `nvml.lib`).
```
