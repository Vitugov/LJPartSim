#include "bench/throughput_bench.h"
#include "harness.h"

#include <iostream>
#include <iomanip>
#include <chrono>
#include <string>
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdio>
#include <cuda_runtime.h>
#include <cuda_profiler_api.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/bond_dump.h"

using namespace particle_craft::core::shared;

// Function for testing camera updates
void TestCameraUpdate(int iterations, double moveStep) {
    double worldX = 0.0;
    double worldY = 0.0;
    double viewportWidth = 2000.0;
    double viewportHeight = 2000.0;

    std::cout << "Starting camera update test..." << std::endl;
    std::cout << "Scheduled " << iterations << " iterations" << std::endl;

    double totalTimeCamera = 0.0;
    double totalTimeSimulation = 0.0;

    for (int i = 0; i < iterations; i++) {
        std::cout << "Iteration " << (i + 1) << ": UpdateCamera(" << worldX << ", " << worldY
            << ", " << viewportWidth << ", " << viewportHeight << ")" << std::endl;

        auto start = std::chrono::high_resolution_clock::now();
        int particleCount = SimAPI_UpdateCamera(worldX, worldY, viewportWidth, viewportHeight);
        cudaDeviceSynchronize();
        auto end = std::chrono::high_resolution_clock::now();
        totalTimeCamera += std::chrono::duration<double, std::micro>(end - start).count();

        // Print the particle count after measuring the time
        std::cout << "  Displayed particles: " << particleCount << std::endl;

        start = std::chrono::high_resolution_clock::now();
        SimAPI_Update();
        cudaDeviceSynchronize();
        end = std::chrono::high_resolution_clock::now();
        totalTimeSimulation += std::chrono::duration<double, std::micro>(end - start).count();

        worldX += moveStep;
        worldY += moveStep;
    }

    std::cout << "Test completed successfully" << std::endl;

    double avgTime = totalTimeCamera / iterations;
    std::cout << "Average SimAPI_UpdateCamera execution time: " << avgTime << " us" << std::endl;

    avgTime = totalTimeSimulation / iterations;
    std::cout << "Average SimAPI_Update execution time: " << avgTime << " us" << std::endl;
}

// Function for warmup + profiling of a single iteration
void WarmupAndProfileSingleIteration(int warmupIterations) {
    double worldX = 0.0;
    double worldY = 0.0;
    double viewportWidth = 2000.0;
    double viewportHeight = 2000.0;

    std::cout << "\n=== Warmup + Profiling ===" << std::endl;
    std::cout << "Warmup iterations: " << warmupIterations << std::endl;

    // Disable profiling during warmup
    cudaProfilerStop();

    // Warmup: let the simulation spin up
    std::cout << "Running warmup..." << std::endl;
    for (int i = 0; i < warmupIterations; i++) {
        SimAPI_UpdateCamera(worldX, worldY, viewportWidth, viewportHeight);
        SimAPI_Update();

        if ((i + 1) % 100 == 0) {
            std::cout << "  Warmup: " << (i + 1) << "/" << warmupIterations << std::endl;
        }
    }
    cudaDeviceSynchronize();
    std::cout << "Warmup completed" << std::endl;

    // Enable profiling for a single iteration
    std::cout << "Launching profiled iteration..." << std::endl;
    cudaProfilerStart();

    SimAPI_UpdateCamera(worldX, worldY, viewportWidth, viewportHeight);
    SimAPI_Update();
    cudaDeviceSynchronize();

    cudaProfilerStop();
    std::cout << "Profiling completed" << std::endl;
}

// ============================================================================
// Throughput benchmark: activate + fill a STATIC region (camera fixed), then
// time PURE SimAPI_Update() calls (no per-frame camera/prepare overhead).
// Reports atom-steps/s for comparison with HOOMD / LAMMPS.
// One SimAPI_Update = NARROW_PHASE_ITERATIONS integration timesteps
// (= 10, see core::config::base::NARROW_PHASE_ITERATIONS).
// ============================================================================
void RunThroughputBenchmark(
    const char* label,
    int sitesPerMolecule,
    double cameraWorldX, double cameraWorldY,
    double viewportWidth, double viewportHeight,
    int warmupUpdates, int timedUpdates)
{
    const int NARROW_PHASE_ITERATIONS = 10;  // integration steps per Update

    std::cout << "\n=== Throughput Benchmark [" << label << "] (single-site, 2D) ===" << std::endl;
    std::cout << "Viewport: " << viewportWidth << " x " << viewportHeight
              << "  warmup=" << warmupUpdates << " timed=" << timedUpdates << std::endl;

    // Activate + fill the (static) region
    int particleCount = SimAPI_UpdateCamera(cameraWorldX, cameraWorldY,
                                            viewportWidth, viewportHeight);
    cudaDeviceSynchronize();
    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "CUDA error after UpdateCamera: " << cudaGetErrorString(err) << std::endl;
        return;
    }
    std::cout << "Reported visible molecules (single-site => LJ sites): "
              << particleCount << std::endl;

    // Warmup (PairList build + GPU kernel autotune) — untimed
    for (int i = 0; i < warmupUpdates; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "CUDA error during warmup: " << cudaGetErrorString(err) << std::endl;
        return;
    }

    // Timed pure-Update loop
    auto t0 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < timedUpdates; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    auto t1 = std::chrono::high_resolution_clock::now();
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "CUDA error after timed loop: " << cudaGetErrorString(err) << std::endl;
        return;
    }

    double total_s = std::chrono::duration<double>(t1 - t0).count();
    double ms_per_update = total_s * 1000.0 / timedUpdates;
    double mol_steps_per_s = static_cast<double>(particleCount)
                           * NARROW_PHASE_ITERATIONS * timedUpdates / total_s;
    double site_steps_per_s = mol_steps_per_s * sitesPerMolecule;

    std::cout << "--- RESULTS ---" << std::endl;
    std::cout << "ms per Update:           " << ms_per_update << std::endl;
    std::cout << "Updates/s:               " << (timedUpdates / total_s) << std::endl;
    std::cout << "Molecule-steps/s:        " << (mol_steps_per_s / 1e6) << " M" << std::endl;
    std::cout << "LJ-site-steps/s:         " << (site_steps_per_s / 1e6) << " M  (x"
              << sitesPerMolecule << " sites/molecule)" << std::endl;

    // Compact machine-readable row for the sweep table
    std::cout << "ROW," << label
              << ",sites_per_mol=" << sitesPerMolecule
              << ",molecules=" << particleCount
              << ",ms_per_update=" << ms_per_update
              << ",Mmol_steps_per_s=" << (mol_steps_per_s / 1e6)
              << ",Msite_steps_per_s=" << (site_steps_per_s / 1e6) << std::endl;
}

// ============================================================================
// GRID BENCHMARK SWEEP — one grid config per build (recompile to change grid).
// Per substance: query the optimal hex spacing -> rho_max = 2/(sqrt3*spacing^2).
//   Regime A (near-max): rho = 0.95 * rho_max for every count.
//   Regime B (% ramp):   rho = pct * rho_max, pct paired with the count.
// Uniform fill, temperatureFactor 5, gravity 0. Emits machine-readable
// "SPACING," and "ROW," lines (label = grid;substance;regime;targetN) for the md.
// ============================================================================
void RunGridBenchmarkSweep(const char* gridLabel) {
    if (!load_substances_file("substances.json")) {
        std::cerr << "Bench: LoadSubstances failed" << std::endl; return;
    }

    struct Scn { const char* name; int type; int sites; };
    const Scn   scns[]  = { { "Benzene", 5, 6 }, { "Water", 3, 1 } };
    // Counts are LJ-SITE targets; molecule count = sites / sites_per_molecule
    // (so Benzene gets 6x fewer molecules -> comparable LJ work to Water at the
    // same site target, and far fewer domains).
    const int   siteTargets[] = { 100000, 200000, 300000, 500000, 800000 };
    const float pctB[]   = { 0.10f, 0.20f, 0.30f, 0.50f, 0.80f };
    const float REG_A_FRAC = 0.95f;

    // SimAPI_GetMoleculeSpacing needs an initialized sim (the table is built in the
    // controller ctor). Do a tiny throwaway init just to read both spacings.
    {
        UniformFillStrategyParameters probe{ 2, 0.001f, 0.0f, 0 };  // seed 0 = random  // type 2 = Methane, near-empty
        const auto gen = createWorldGenSettings(probe);
        SimPhysicsSettings phys{}; phys.gravity = 0.0f;
        SimVisualSettings  vis{ 2.0f, 8192, 1 };
        SimSettings settings{ phys, gen, { 0, 1, 8192 } };
        if (!SimAPI_Initialize(settings)) { std::cerr << "Bench: probe init failed" << std::endl; return; }
    }
    double rhoMax[2];
    for (int i = 0; i < 2; ++i) {
        float spacing = SimAPI_GetMoleculeSpacing(scns[i].type);
        rhoMax[i] = SimAPI_GetMaxFillDensity(scns[i].type);   // capped by FILL_DENSITY_LIMIT
        std::cout << "SPACING," << gridLabel << "," << scns[i].name
                  << ",spacing=" << spacing << ",rho_max=" << rhoMax[i] << std::endl;
    }
    SimAPI_Shutdown();

    for (int si = 0; si < 2; ++si) {
        if (rhoMax[si] <= 0.0) { std::cerr << "Bench: bad spacing " << scns[si].name << std::endl; continue; }
        for (int regime = 0; regime < 2; ++regime) {     // 0 = A (near-max), 1 = B (% ramp)
            for (int ci = 0; ci < 5; ++ci) {
                const int sitesN = siteTargets[ci];
                const int molN = sitesN / scns[si].sites;   // Benzene /6, Water /1
                const double factor = (regime == 0) ? (double)REG_A_FRAC : (double)pctB[ci];
                const double rho = factor * rhoMax[si];   // absolute density, for viewport sizing
                const double vw = std::sqrt((double)molN / rho);

                char label[160];
                snprintf(label, sizeof(label), "%s;%s;%s;sites=%d",
                         gridLabel, scns[si].name, regime == 0 ? "A" : "B", sitesN);

                UniformFillStrategyParameters up{ scns[si].type, (float)factor, 5.0f, 0 };  // densityFactor; seed 0 = random
                const auto gen = createWorldGenSettings(up);
                SimPhysicsSettings phys{}; phys.gravity = 0.0f;
                SimVisualSettings  vis{ 2.0f, 8192, 1 };
                SimSettings settings{ phys, gen, { 0, 1, 8192 } };

                if (!SimAPI_Initialize(settings)) {
                    std::cerr << "Bench: init failed [" << label << "]" << std::endl;
                    continue;
                }
                try {
                    RunThroughputBenchmark(label, scns[si].sites, 0.0, 0.0, vw, vw, 50, 200);
                } catch (const std::exception& e) {
                    std::cerr << "Bench: exception [" << label << "]: " << e.what() << std::endl;
                } catch (...) {
                    std::cerr << "Bench: unknown exception [" << label << "]" << std::endl;
                }
                SimAPI_Shutdown();
            }
        }
    }
    std::cout << "\n=== GRID " << gridLabel << " SWEEP COMPLETE (grep 'ROW,' and 'SPACING,') ===" << std::endl;
}

// ============================================================================
// Bond-render ncu harness (docs/bond_render_plan.md §5). Run with:
//   ncu --profile-from-start off -k regex:"BondResolveFused" \
//       --metrics gpu__time_duration.sum --csv SimTests.exe ncubond
// The lattice sits at the LJ minimum (densityFactor 1.0) and cold, so the
// static lattice bonds survive the whole window — a full bond load.
// ============================================================================
// The MULTIPLE-bond load (bonds = 2; docs/bond_render_plan.md §9): a two-site
// bondable "Dimer" (sites at ±D/2, D = the bond rest length r_e) spawned as
// cold brick blocks — dimer (i, j) bonds to (i, j+1) TWICE (site 0–0 and
// 1–1: a double bond, m = 2) and to (i+1, j) once (site 1 – site 0). Spawn
// bonds live inside one batch, so the blocks are separate bodies.
static const char* NCU_DIMER_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "DimerSite", "mass": 18.0, "sigma": 3.166, "epsilon": 65.00, "color": "16B5C9", "size": 3.166,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } }
  ],
  "molecules": [
    { "name": "Dimer", "momentOfInertia": 113.7, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "0E9AC4", "size": 7.0,
      "sites": [ { "atom": "DimerSite", "x": -1.77685, "y": 0.0 },
                 { "atom": "DimerSite", "x":  1.77685, "y": 0.0 } ] }
  ]
})json";

static void RunNcuBondDimerScenario(int targetSites, int updates, int displayMode) {
    std::cout << "\n=== NCU Bond Scenario — dimer bricks (multiple bonds) ===" << std::endl;
    if (SimAPI_SetSubstances(NCU_DIMER_SUBSTANCES) == 0) {
        char buf[512] = {};
        SimAPI_GetLastError(buf, sizeof(buf));
        std::cerr << "  SetSubstances failed: " << buf << std::endl;
        return;
    }
    constexpr double D = 3.5537;            // 2^(1/6)·σ: every spawned bond at rest
    constexpr int BW = 100, BH = 200;       // dimers per block (x, y)
    const double block_w = BW * 2.0 * D, block_h = BH * D;
    const int blocks = std::max(1, targetSites / (2 * BW * BH));
    const int side = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(blocks))));
    const double gap = 4.0 * D;
    const double vw = side * (std::max(block_w, block_h) + gap) + 300.0;

    EmptyStrategyParameters ep{};
    const auto gen = createWorldGenSettings(ep);
    SimPhysicsSettings phys{};
    phys.bond.enabled        = 1;
    phys.bond.formation      = 0;    // the graph is exactly the spawned one
    phys.energy.enabled      = 1;
    phys.energy.exchangeBeta = 0.5f;
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 0, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }
    UnityRenderSettings render{};
    render.bondBufferSize = 4000000;
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "  RegisterUnityRender failed\n"; SimAPI_Shutdown(); return;
    }
    cudaProfilerStop();
    SimAPI_SetDisplayMode(displayMode);
    SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    for (int i = 0; i < 5; ++i) SimAPI_Update();
    cudaDeviceSynchronize();

    std::vector<SpawnMoleculeRequest> reqs(BW * BH);
    std::vector<SpawnResult> res(BW * BH);
    std::vector<SpawnBondRequest> links;
    for (int j = 0; j < BH; ++j)
        for (int i = 0; i < BW; ++i) {
            const int k = j * BW + i;
            if (j + 1 < BH) {
                links.push_back(SpawnBondRequest{ k, 0, k + BW, 0 });
                links.push_back(SpawnBondRequest{ k, 1, k + BW, 1 });
            }
            if (i + 1 < BW) links.push_back(SpawnBondRequest{ k, 1, k + 1, 0 });
        }
    int placed = 0;
    for (int b = 0; b < blocks; ++b) {
        const double ox = -0.5 * side * (block_w + gap) + (b % side) * (block_w + gap);
        const double oy = -0.5 * side * (block_h + gap) + (b / side) * (block_h + gap);
        for (int j = 0; j < BH; ++j)
            for (int i = 0; i < BW; ++i) {
                SpawnMoleculeRequest& r = reqs[j * BW + i];
                r = SpawnMoleculeRequest{};
                r.moleculeTypeId = 0;
                r.worldX = ox + (2 * i + 0.5) * D + 0.137;
                r.worldY = oy + j * D + 0.219;
            }
        placed += SimAPI_SpawnMolecules(reqs.data(), BW * BH, res.data(), 0,
            links.data(), static_cast<int>(links.size()), 0);
        SimAPI_Update();
    }
    for (int i = 0; i < 10; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    {
        // SimAPI_Update is asynchronous (the owner inbox) — the dump is the
        // sync point; the API counts below then come from fresh publishes.
        const std::string path = harness::out_path("ncubond_lbnd.bin");
        LbndDump d;
        if (SimAPI_DebugDumpBonds(path.c_str(), 0) == 1 && load_lbnd_dump(path.c_str(), d)) {
            std::cout << "  molecules " << d.total_molecules() << ", live half-records "
                      << d.total_records() << " (~" << d.total_records() / 2 << " bonds)" << std::endl;
        }
    }
    SimAPI_DebugRefresh(2);
    cudaDeviceSynchronize();
    const int visible = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    std::cout << "  blocks " << blocks << ", placed dimers " << placed << ", visible " << visible
              << ", display mode " << displayMode << ", bond segments (API) " << SimAPI_GetBondCount() << std::endl;

    cudaProfilerStart();
    for (int i = 0; i < updates; ++i) SimAPI_Update();
    cudaProfilerStop();
    cudaDeviceSynchronize();
    arm_exit_watchdog(0);
    SimAPI_Shutdown();
    std::cout << "  NCU bond region done" << std::endl;
}

void RunNcuBondScenario(int targetSites, int updates, int displayMode, int latticeBonds) {
    if (latticeBonds == 2) { RunNcuBondDimerScenario(targetSites, updates, displayMode); return; }
    std::cout << "\n=== NCU Bond Scenario (bond render plan) ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return; }
    constexpr int WATER = 3;   // single-site, bondable (the bondstorage scene type)

    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ WATER, 0.001f, 0.0f, 0 };
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f;
        SimSettings s0{ ph0, g0, { 0, 0, 8192 } };
        if (SimAPI_Initialize(s0)) { rhoMax = SimAPI_GetMaxFillDensity(WATER); SimAPI_Shutdown(); }
    }
    if (rhoMax <= 0.0) { std::cerr << "  bad spacing\n"; return; }
    const double vw = std::sqrt(static_cast<double>(targetSites) / rhoMax);

    BondLatticeFillStrategyParameters p{};
    p.particleType      = WATER;
    p.densityFactor     = 1.0f;      // lattice at the LJ minimum = at rest
    p.temperatureFactor = 0.5f;      // cold: the lattice bonds hold
    p.seed              = 20261022u;
    p.latticeBonds      = latticeBonds;   // 0 = the early-exit probe (tags, no bonds)
    const auto gen = createWorldGenSettings(p);
    SimPhysicsSettings phys{};
    phys.bond.enabled        = 1;
    phys.energy.enabled      = 1;    // bonds require the energy buffers
    phys.energy.exchangeBeta = 0.5f;
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 0, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }

    UnityRenderSettings render{};   // snapshot-only: gathers run, nothing drawn
    render.bondBufferSize = 4000000;   // a bond snapshot (null buffer): the bond gather runs
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "  RegisterUnityRender failed\n"; SimAPI_Shutdown(); return;
    }

    cudaProfilerStop();   // OFF during fill + warmup
    SimAPI_SetDisplayMode(displayMode);   // 0 = Molecules (COM ends), 1 = Atoms (site ends)
    SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    for (int i = 0; i < 15; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    const int visible = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    std::cout << "  display mode " << displayMode << ", latticeBonds " << latticeBonds
              << ", bond segments (API) " << SimAPI_GetBondCount() << std::endl;
    std::cout << "  viewport " << vw << " -> visible molecules " << visible << std::endl;
    {
        // Live bond load: half-records / 2 = bonds (the window the render
        // kernels and the fused resolve will see).
        const std::string path = harness::out_path("ncubond_lbnd.bin");
        LbndDump d;
        if (SimAPI_DebugDumpBonds(path.c_str(), 0) == 1 && load_lbnd_dump(path.c_str(), d)) {
            std::cout << "  molecules " << d.total_molecules() << ", live half-records "
                      << d.total_records() << " (~" << d.total_records() / 2 << " bonds)" << std::endl;
        }
    }

    cudaProfilerStart();
    for (int i = 0; i < updates; ++i) SimAPI_Update();
    cudaProfilerStop();
    cudaDeviceSynchronize();
    arm_exit_watchdog(0);   // NCU exit-hang guard: teardown is bounded from here
    SimAPI_Shutdown();
    std::cout << "  NCU bond region done" << std::endl;
}

// ============================================================================
// F4 ncu harness: profile the snapshot gather kernels (Molecules + Atoms
// sources) under Nsight Compute. Fill ~1M LJ sites (Water), register
// snapshot-only visuals, then run update windows in BOTH display modes inside
// cudaProfilerStart/Stop. Run with:
//   ncu --profile-from-start off -k regex:gather_snapshot \
//       --metrics gpu__time_duration.sum --csv SimTests.exe ncugather
// The two template instantiations (MoleculesSource / AtomsSource) appear as
// distinct kernel names in the report.
// ============================================================================
void RunNcuGatherScenario() {
    std::cout << "\n=== NCU Gather Scenario (F4 gate) ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return; }

    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ 3, 0.001f, 0.0f, 0 };
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f;
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) { rhoMax = SimAPI_GetMaxFillDensity(3); SimAPI_Shutdown(); }
    }
    if (rhoMax <= 0.0) { std::cerr << "  bad spacing\n"; return; }
    const double rho = 0.95 * rhoMax;
    const double vw = std::sqrt(1000000.0 / rho);

    UniformFillStrategyParameters up{ 3, 0.95f, 5.0f, 20260704u };
    const auto gen = createWorldGenSettings(up);
    SimPhysicsSettings phys{}; phys.gravity = 0.0f;
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }

    UnityRenderSettings render{};   // snapshot-only: gathers run, nothing drawn
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "  RegisterUnityRender failed\n"; SimAPI_Shutdown(); return;
    }

    cudaProfilerStop();   // ensure OFF during fill + warmup
    SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    for (int i = 0; i < 15; ++i) SimAPI_Update();
    cudaDeviceSynchronize();

    // Molecules-mode window, then Atoms-mode window (mode applies on the next
    // owner tick; one settle update between the switch and the window).
    cudaProfilerStart();
    for (int i = 0; i < 5; ++i) SimAPI_Update();
    SimAPI_SetDisplayMode(1);   // Atoms
    SimAPI_Update();            // settle: mode applied, first atoms gather
    for (int i = 0; i < 5; ++i) SimAPI_Update();
    cudaProfilerStop();
    cudaDeviceSynchronize();
    arm_exit_watchdog(0);   // NCU exit-hang guard: teardown is bounded from here
    SimAPI_Shutdown();
    std::cout << "  NCU gather region done" << std::endl;
}

// ============================================================================
// NCU profiling scenario: fill + warmup (profiler OFF), freeze prep, then run
// exactly ONE fused LJ pass inside cudaProfilerStart/Stop so Nsight Compute
// (run with --profile-from-start off) profiles only that kernel.
// ============================================================================
void RunNcuProfile(const char* name, int type, int sitesPerMol, int targetSites) {
    std::cout << "\n=== NCU Profile [" << name << "] ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return; }
    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ type, 0.001f, 0.0f, 0 };  // seed 0 = random
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f; SimVisualSettings vi0{ 2.0f, 8192, 1 };
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) { rhoMax = SimAPI_GetMaxFillDensity(type); SimAPI_Shutdown(); }
    }
    if (rhoMax <= 0.0) { std::cerr << "  bad spacing\n"; return; }
    const double rho = RHO_FACTOR * rhoMax;
    const int molN = targetSites / sitesPerMol;
    const double vw = std::sqrt((double)molN / rho);
    UniformFillStrategyParameters up{ type, (float)RHO_FACTOR, 5.0f, 0 };  // seed 0 = random
    const auto gen = createWorldGenSettings(up);
    SimPhysicsSettings phys{}; phys.gravity = 0.0f; SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }
    int particles = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    cudaDeviceSynchronize();
    std::cout << "  rho(" << RHO_FACTOR << ")=" << rho << " filled molecules=" << particles << " viewport=" << (int)vw << "^2" << std::endl;

    cudaProfilerStop();  // ensure OFF during warmup
    for (int i = 0; i < 30; ++i) SimAPI_Update();
    cudaDeviceSynchronize();

    SimAPI_DebugPrepareLJ();      // freeze prep (locks indexing + pair lists)
    cudaProfilerStart();
    SimAPI_DebugRunLJAndDump(harness::out_path("ncu_fused.bin").c_str());
    cudaProfilerStop();
    cudaDeviceSynchronize();
    arm_exit_watchdog(0);   // NCU exit-hang guard: teardown is bounded from here
    SimAPI_Shutdown();
    std::cout << "  NCU region done" << std::endl;
}

// ============================================================================
// NCU full-pipeline profiling scenario. Fills at RHO_FACTOR * hex-max (same
// physical state regardless of DENSITY_LIMIT), warms up with the profiler OFF,
// then runs exactly ONE SimAPI_Update() inside cudaProfilerStart/Stop. One
// Update = LJ-prep phase ONCE (all prep kernels) + NARROW_PHASE_ITERATIONS(=10)
// integration steps (UpdateLJPositions + LJInteraction). Run under
//   ncu --profile-from-start off --kernel-name "regex:...OpName..." -c 1 ...
// to capture each affected kernel. Identical fill math to RunNcuProfile so the
// 0.22-vs-0.30 A/B stays apples-to-apples.
// ============================================================================
void RunNcuFullPipeline(const char* name, int type, int sitesPerMol, int targetSites) {
    std::cout << "\n=== NCU Full-Pipeline Profile [" << name << "] ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return; }
    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ type, 0.001f, 0.0f, 0 };  // seed 0 = random
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f; SimVisualSettings vi0{ 2.0f, 8192, 1 };
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) {
            rhoMax = SimAPI_GetMaxFillDensity(type);   // effective max fill density (capped by FILL_DENSITY_LIMIT)
            SimAPI_Shutdown();
        }
    }
    if (rhoMax <= 0.0) { std::cerr << "  bad spacing\n"; return; }
    const double rho = RHO_FACTOR * rhoMax;
    const int molN = targetSites / sitesPerMol;
    const double vw = std::sqrt((double)molN / rho);
    UniformFillStrategyParameters up{ type, (float)RHO_FACTOR, 5.0f, 0 };  // seed 0 = random
    const auto gen = createWorldGenSettings(up);
    SimPhysicsSettings phys{}; phys.gravity = 0.0f; SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }
    int particles = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    cudaDeviceSynchronize();
    std::cout << "  rho(" << RHO_FACTOR << ")=" << rho << " filled molecules=" << particles
              << " (~" << (particles * sitesPerMol) << " LJ sites) viewport=" << (int)vw << "^2" << std::endl;

    cudaProfilerStop();  // ensure OFF during warmup
    for (int i = 0; i < 40; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "  CUDA error after warmup: " << cudaGetErrorString(e) << std::endl;
        SimAPI_Shutdown(); return;
    }

    cudaProfilerStart();
    SimAPI_Update();          // one full pipeline: prep x1 + integration x10
    cudaProfilerStop();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "  CUDA error in profiled Update: " << cudaGetErrorString(e)
                  << "  (a >48KB dynamic-shared launch would fail here)" << std::endl;
    }
    arm_exit_watchdog(0);   // NCU exit-hang guard: teardown is bounded from here
    SimAPI_Shutdown();
    std::cout << "  NCU full-pipeline region done" << std::endl;
}

// ============================================================================
// Collision-pass ncu scenario (collision plan step 1 gate): the SAME dense
// fill as RunNcuFullPipeline, but with a reaction catalog installed whose one
// rule can never fire (activationEnergy 1e9) — the collision pass (and the
// legacy propose sandwich) run their FULL cost while the physics scene stays
// untouched by commits. Profile with
//   ncu --profile-from-start off -k regex:collision --metrics
//       gpu__time_duration.sum --csv SimTests.exe ncucollision
// ============================================================================
void RunNcuCollisionPipeline(const char* name, int type, int sitesPerMol, int targetSites) {
    std::cout << "\n=== NCU Collision-Pass Profile [" << name << "] ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return; }
    // Inert catalog: benzene-benzene fusion gated by an impossible Ea — the
    // pairing + decision kernels do full work, zero events commit.
    static const char* INERT_RULES = R"json({
      "version": 1,
      "reactions": [
        { "name": "bench-never",
          "fusion": { "a": "Benzene", "b": "Benzene", "products": ["Benzene"] },
          "reactionRadius": 4.0, "activationEnergy": 1e9, "probability": 1.0, "deltaE": 0.0 }
      ]
    })json";
    if (SimAPI_SetReactions(INERT_RULES) == 0) {
        char buf[512] = {};
        SimAPI_GetLastError(buf, sizeof(buf));
        std::cerr << "  SetReactions failed: " << buf << std::endl;
        return;
    }
    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ type, 0.001f, 0.0f, 0 };  // seed 0 = random
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f; SimVisualSettings vi0{ 2.0f, 8192, 1 };
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) { rhoMax = SimAPI_GetMaxFillDensity(type); SimAPI_Shutdown(); }
    }
    if (rhoMax <= 0.0) { std::cerr << "  bad spacing\n"; return; }
    const double rho = RHO_FACTOR * rhoMax;
    const int molN = targetSites / sitesPerMol;
    const double vw = std::sqrt((double)molN / rho);
    UniformFillStrategyParameters up{ type, (float)RHO_FACTOR, 5.0f, 0 };  // seed 0 = random
    const auto gen = createWorldGenSettings(up);
    SimPhysicsSettings phys{}; phys.gravity = 0.0f; SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }
    int particles = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    cudaDeviceSynchronize();
    std::cout << "  rho(" << RHO_FACTOR << ")=" << rho << " filled molecules=" << particles
              << " (~" << (particles * sitesPerMol) << " LJ sites) viewport=" << (int)vw << "^2" << std::endl;

    cudaProfilerStop();  // ensure OFF during warmup
    for (int i = 0; i < 40; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "  CUDA error after warmup: " << cudaGetErrorString(e) << std::endl;
        SimAPI_Shutdown(); return;
    }

    cudaProfilerStart();
    SimAPI_Update();          // one full pipeline incl. reactions + collision pass
    cudaProfilerStop();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "  CUDA error in profiled Update: " << cudaGetErrorString(e) << std::endl;
    }
    arm_exit_watchdog(0);   // NCU exit-hang guard: teardown is bounded from here
    SimAPI_Shutdown();
    SimAPI_SetReactions(nullptr);   // clear back to dormant
    std::cout << "  NCU collision region done" << std::endl;
}

// ============================================================================
// Full-pipeline wall-clock timing: fill at RHO_FACTOR * hex-max (same physical
// state regardless of DENSITY_LIMIT), warm up, then time N full SimAPI_Update()
// calls (prep once per 10 integration steps + integration). This is the
// end-to-end perf-safety number for the 0.22-vs-0.30 A/B. Locked-clock only.
// ============================================================================
//
// timedUpdates / warmupUpdates default to the short A/B form (300 / 50). A long
// run (e.g. timed = 5000, about 45 s at ~9 ms/Update) is the steady-state form:
// the timed loop is then reported in ten equal chunks, so a drift of ms/Update
// over the run (thermal or power-limit throttling) is visible in the output.
// ============================================================================
void RunFullUpdateTiming(const char* name, int type, int sitesPerMol, int targetSites,
                         int timedUpdates, int warmupUpdates) {
    std::cout << "\n=== Full-Update Timing [" << name << "] ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return; }
    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ type, 0.001f, 0.0f, 0 };  // seed 0 = random
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f; SimVisualSettings vi0{ 2.0f, 8192, 1 };
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) { rhoMax = SimAPI_GetMaxFillDensity(type); SimAPI_Shutdown(); }
    }
    if (rhoMax <= 0.0) { std::cerr << "  bad spacing\n"; return; }
    const double rho = RHO_FACTOR * rhoMax;
    const int molN = targetSites / sitesPerMol;
    const double vw = std::sqrt((double)molN / rho);
    UniformFillStrategyParameters up{ type, (float)RHO_FACTOR, 5.0f, 0 };  // seed 0 = random
    const auto gen = createWorldGenSettings(up);
    SimPhysicsSettings phys{}; phys.gravity = 0.0f; SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 1, 8192 } };

    // Count pass. A headless run has no snapshot machinery, so SimAPI_UpdateCamera
    // returns 0 there. The same fill is built once with a snapshot-only render
    // registration (gathers run, nothing is drawn) just to read the number of
    // visible molecules; the timed pass below is headless and pays no gather.
    int counted = 0;
    {
        if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed (count pass)\n"; return; }
        UnityRenderSettings render{};
        if (SimAPI_RegisterUnityRender(render, vis)) {
            SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
            for (int i = 0; i < 15; ++i) SimAPI_Update();
            cudaDeviceSynchronize();
            counted = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
        }
        else std::cerr << "  RegisterUnityRender failed (count pass) - the molecule count is unknown\n";
        SimAPI_Shutdown();
    }

    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }
    int particles = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    if (particles <= 0) particles = counted;
    cudaDeviceSynchronize();
    const int WARMUP = (warmupUpdates > 0) ? warmupUpdates : 50;
    const int TIMED  = (timedUpdates  > 0) ? timedUpdates  : 300;
    const int NARROW_PHASE_ITERATIONS = 10;   // integration steps per Update
    for (int i = 0; i < WARMUP; ++i) SimAPI_Update();
    cudaDeviceSynchronize();

    // Timed loop in up to ten equal chunks; each chunk ends with a device sync,
    // so its wall time is the time of the work it submitted.
    const int CHUNKS = (TIMED >= 1000) ? 10 : 1;
    const int perChunk = TIMED / CHUNKS;
    const int timedTotal = perChunk * CHUNKS;
    double chunkMs[10] = {};
    auto t0 = std::chrono::high_resolution_clock::now();
    for (int c = 0; c < CHUNKS; ++c) {
        auto c0 = std::chrono::high_resolution_clock::now();
        for (int i = 0; i < perChunk; ++i) SimAPI_Update();
        cudaDeviceSynchronize();
        auto c1 = std::chrono::high_resolution_clock::now();
        chunkMs[c] = std::chrono::duration<double, std::milli>(c1 - c0).count() / perChunk;
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "  CUDA error after the timed loop: " << cudaGetErrorString(err) << std::endl;
        SimAPI_Shutdown();
        return;
    }
    const double totalS = std::chrono::duration<double>(t1 - t0).count();
    const double ms = totalS * 1000.0 / timedTotal;
    const long long sites = (long long)particles * sitesPerMol;
    const double siteStepsPerS = (double)sites * NARROW_PHASE_ITERATIONS * timedTotal / totalS;
    std::cout << "  filled molecules=" << particles << " (~" << sites
              << " LJ sites)  ms/Update=" << std::fixed << std::setprecision(4) << ms << std::endl;
    std::cout << "  warmup=" << WARMUP << " timed=" << timedTotal << " Updates in "
              << std::setprecision(2) << totalS << " s;  site-steps/s="
              << std::setprecision(1) << (siteStepsPerS / 1e6) << " M" << std::endl;
    if (CHUNKS > 1) {
        double lo = chunkMs[0], hi = chunkMs[0];
        std::cout << "  ms/Update by chunk (" << perChunk << " Updates each):" << std::setprecision(3);
        for (int c = 0; c < CHUNKS; ++c) {
            std::cout << " " << chunkMs[c];
            if (chunkMs[c] < lo) lo = chunkMs[c];
            if (chunkMs[c] > hi) hi = chunkMs[c];
        }
        std::cout << std::endl << "  chunk spread: min " << lo << "  max " << hi
                  << "  (max/min - 1 = " << std::setprecision(1) << ((hi / lo - 1.0) * 100.0) << " %)" << std::endl;
    }
    std::cout << "ROW," << name << ",sites=" << sites << ",timed_updates=" << timedTotal
              << std::setprecision(3) << ",seconds=" << totalS
              << std::setprecision(4) << ",ms_per_update=" << ms
              << std::setprecision(1) << ",Msite_steps_per_s=" << (siteStepsPerS / 1e6) << std::endl;
    SimAPI_Shutdown();
}
