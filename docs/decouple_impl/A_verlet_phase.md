# Step A — Extract `BuildVerletList` into its own phase

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`architecture.md`). **This step is a pure, behavior-preserving refactor** — no
threading, no pause logic yet. It is the *enabler* for `PauseLive` later (which
will gate the Verlet phase + integration), and a clean separation in its own
right (spatial-index + visual vs neighbor-search).

## Goal

`BuildVerletList` is currently the **last operation of `lj::PreparationPhase`**
(after `PopulateVisualData`). Extract it into a **separate phase**
(`VerletBuildPhase`) called between `lj::PreparationPhase` and the narrow
integration loop. Same ops, same order — only split into two phase calls.

## Scope

**In:**
- New phase wrapper + pipeline mirroring the existing LJ phase methodology.
- Move the `BuildVerletList` operation out of the preparation pipeline into the
  new phase.
- Re-wire `world_simulation_manager.cu::update()` to call the new phase between
  `lj::PreparationPhase::execute` and the narrow loop.
- Update `debugPrepareLJ` (see below — it must keep building Verlet lists).
- `Sim.vcxproj` + `Sim.vcxproj.filters`: **new filter under `6_PhysicsEngine\3_Lj`,
  exactly mirroring the other phases' methodology** (a `<PhaseName>` filter + a
  `0_Pipelines` subfilter); move the Verlet op's filter entry accordingly.
- Update the CLAUDE.md pipeline description (Verlet → its own phase).

**Out (do NOT do here):**
- No pause gating / `SimState` flag (that is step D6).
- No threading, no snapshot, no MainController.
- **No behavior change** — physics output must be identical.

## Current state (verified)

- `0_lj_preparation_pipeline.cuh` — `struct LJPreparationPipeline` (namespace
  `particle_craft::physics_engine::lj::preparation`), runs the ops; the **last**
  is `launch<BuildVerletListOperation>` (line ~50), preceded by
  `#include "5_build_verlet_list_operation.cuh"` and `using namespace verlet;`.
- `lj_preparation_phase.cuh` — `struct PreparationPhase` (namespace
  `...::physics_engine::lj`), `execute()` = nvtx + `LJPreparationPipeline::run`.
- `lj_integration_phase.cuh` — same pattern (`IntegrationPhase` → `LJIntegrationPipeline`).
- `5_build_verlet_list_operation.cuh` — `BuildVerletListOperation`, namespace
  `...::lj::preparation::verlet` (the pipeline does `using namespace verlet`).
- `world_simulation_manager.cu::update()` — calls `lj::PreparationPhase::execute`
  (which today includes Verlet) once, before the `narrow.loop`.
- `world_simulation_manager.cu::debugPrepareLJ()` — calls `molecules::PreparationPhase`
  + `lj::PreparationPhase` and is documented to **freeze the Verlet lists**; it
  must continue to do so after the split (i.e. also call the new phase).

Filter methodology (from `Sim.vcxproj.filters`):
`6_PhysicsEngine\3_Lj\PreparationPhase` (phase wrapper + ops) and
`6_PhysicsEngine\3_Lj\PreparationPhase\0_Pipelines` (the pipeline). Mirror this.

## Architecture (LOCKED — confirm names with the user before coding)

Mirror the existing phase shape exactly:

```cpp
// verlet_build_phase.cuh   (namespace particle_craft::physics_engine::lj)
struct VerletBuildPhase {
    static void execute(KernelDataSet& data, int domains_count,
                        cudaStream_t stream = nullptr);   // nvtx + Pipeline::run
};

// 0_verlet_build_pipeline.cuh   (namespace particle_craft::physics_engine::lj::<sub>)
struct VerletBuildPipeline {
    static void run(KernelDataSet& data, int domains_count,
                    cudaStream_t stream = nullptr);        // launch<BuildVerletListOperation>
};
```

Files: `verlet_build_phase.cuh`, `0_verlet_build_pipeline.cuh`; the op file
`5_build_verlet_list_operation.cuh` moves filter to the new phase. New filters:
`6_PhysicsEngine\3_Lj\VerletBuildPhase` + `…\VerletBuildPhase\0_Pipelines`.

## Decision-points for the user (ASK, do not pick alone)

1. **Names:** `VerletBuildPhase` / `VerletBuildPipeline` / filter `VerletBuildPhase`
   — or `VerletPhase` / `verlet` / something else? (The phase sits in `lj`; pick a
   name consistent with `PreparationPhase` / `IntegrationPhase`.)
2. **Namespace of `BuildVerletListOperation`:** keep `lj::preparation::verlet`, or
   re-home to e.g. `lj::verlet_build`? If re-homed, **every reference must be
   updated** (grep `BuildVerletListOperation` / `preparation::verlet` first — incl.
   any diag / A-B-harness consumers).
3. Whether the new pipeline keeps `DEBUG_SYNC()` after the launch (mirror the prep
   pipeline's style).

## Acceptance / verification

- Builds clean with the **VS2022** MSBuild (NOT VS18), the **.sln**, Release x64.
  New files appear in `Sim.vcxproj` + correct filters; the moved op's filter entry
  is updated. (Incremental build per the project's build notes.)
- `SimTests.exe` runs warmup + profiling with **no crash** and **identical
  behavior** — the op set and order are preserved, only split into two phase
  calls, so physics output is unchanged.
- `debugPrepareLJ` still builds Verlet lists (so `debugRunLJAndDump` /
  `debugTimeLJ`, which consume them, keep working).
- CLAUDE.md pipeline section updated.

## Working style (match exactly)

- Respond in Russian; code/docs/identifiers in English.
- Do NOT use the AskUserQuestion popup — ask in plain text.
- This is collaborative under the user's strict control: **lock the architecture
  (names/structure/filters) with the user FIRST**; you draft the implementation,
  the user corrects. **Ask before any structural choice**; verify every step
  against the real code.
- Constraints: preserve behavior; vcxproj + filters MUST be updated for new/moved
  files (project rule); build with VS2022 MSBuild / .sln / Release x64; do not
  Rebuild unnecessarily (touch instantiating `.cu` + Build — header-only `.cuh`
  changes are not auto-tracked by MSBuild).
- Source of truth: `docs/decouple_impl/architecture.md`,
  `docs/decouple_sim_render_decisions.md`. If something is decided differently
  during work, flag it so the parent session can reconcile those docs.
