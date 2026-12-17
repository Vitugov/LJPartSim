#pragma once

// Throughput / profiling scenarios (SimTests dispatch lives in main.cpp):
//   ncu <type>       — freeze prep, ONE fused LJ pass inside profiler start/stop.
//   ncufull <type>   — one full SimAPI_Update inside profiler start/stop.
//   time <type>      — end-to-end ms/Update wall-clock timing.
//   ncugather        — F4 gate: both snapshot gather kernels under ncu.
// RunThroughputBenchmark / RunGridBenchmarkSweep / TestCameraUpdate /
// WarmupAndProfileSingleIteration are command-less recompile-and-call
// scenarios kept from kernel.cu.

void TestCameraUpdate(int iterations, double moveStep = 0.0);

void WarmupAndProfileSingleIteration(int warmupIterations);

// Throughput benchmark: activate + fill a STATIC region (camera fixed), then
// time PURE SimAPI_Update() calls. Reports atom-steps/s for comparison with
// HOOMD / LAMMPS. The caller must have initialized the sim.
void RunThroughputBenchmark(
    const char* label,
    int sitesPerMolecule,
    double cameraWorldX, double cameraWorldY,
    double viewportWidth, double viewportHeight,
    int warmupUpdates, int timedUpdates);

// Grid benchmark sweep — one grid config per build (recompile to change grid).
void RunGridBenchmarkSweep(const char* gridLabel);

// F4 ncu harness: profile the snapshot gather kernels (Molecules + Atoms).
void RunNcuGatherScenario();

// Bond-render ncu harness (docs/bond_render_plan.md §5): a large fully bonded
// lattice (bond lattice filler, latticeBonds = 1, ~targetSites molecules),
// snapshot-only render, `updates` real updates inside profiler start/stop —
// the fused resolve and the bond gather/fill kernels at full bond load.
void RunNcuBondScenario(int targetSites, int updates, int displayMode, int latticeBonds);

// NCU profiling scenario: freeze prep, ONE LJ pass inside profiler start/stop.
void RunNcuProfile(const char* name, int type, int sitesPerMol, int targetSites);

// NCU full-pipeline scenario: ONE SimAPI_Update inside profiler start/stop.
void RunNcuFullPipeline(const char* name, int type, int sitesPerMol, int targetSites);

// NCU collision-pass scenario (collision plan step 1 gate): ncufull + an
// inert reaction catalog (Ea=1e9) so the collision pass runs at full cost
// with zero commits.
void RunNcuCollisionPipeline(const char* name, int type, int sitesPerMol, int targetSites);

// Full-pipeline wall-clock timing (end-to-end ms/Update at RHO_FACTOR*hex-max).
// timedUpdates / warmupUpdates <= 0 select the defaults (300 / 50); a run of 1000+
// timed Updates is reported in ten chunks (steady-state check).
void RunFullUpdateTiming(const char* name, int type, int sitesPerMol, int targetSites,
                         int timedUpdates = 0, int warmupUpdates = 0);
