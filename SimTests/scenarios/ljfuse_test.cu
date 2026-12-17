#include "scenarios/ljfuse_test.h"
#include "harness.h"

#include <iostream>
#include <string>
#include <cmath>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

// One substance: fill ~targetSites LJ sites at RHO_FACTOR*rho_max, T=5, dump+compare.
void RunLJFuseValidation(const char* name, int type, int sitesPerMol,
                         int targetSites, double rel_tol) {
    std::cout << "\n=== LJ Fuse Validation [" << name << "] ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return; }


    // Probe init to read hex spacing -> rho_max.
    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ type, 0.001f, 0.0f, 0 };  // seed 0 = random
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f;
        SimVisualSettings vi0{ 2.0f, 8192, 1 };
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) {
            rhoMax = SimAPI_GetMaxFillDensity(type);   // effective max fill density (capped by FILL_DENSITY_LIMIT)
            SimAPI_Shutdown();
        }
    }
    if (rhoMax <= 0.0) { std::cerr << "  bad spacing\n"; return; }

    const double rho = RHO_FACTOR * rhoMax;          // molecule number density
    const int    molN = targetSites / sitesPerMol;
    const double vw = std::sqrt((double)molN / rho); // square viewport
    std::cout << "  rho_max=" << rhoMax << " rho(" << RHO_FACTOR << ")=" << rho
              << " target_sites=" << targetSites << " molecules=" << molN
              << " viewport=" << (int)vw << "^2" << std::endl;

    // FIXED seed: same fill every run (debuggability). NOTE this does NOT make
    // dumps comparable across runs — the chunk-sort assigns molecule indices
    // via atomics, so per-index dump comparison is only valid within one
    // process on one frozen prep (the self-variance A/B below).
    UniformFillStrategyParameters up{ type, (float)RHO_FACTOR, 5.0f, 20260704u };  // temperature factor 5
    const auto gen = createWorldGenSettings(up);
    SimPhysicsSettings phys{}; phys.gravity = 0.0f;
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return; }

    int particles = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    cudaDeviceSynchronize();
    std::cout << "  filled molecules=" << particles << std::endl;

    // Warmup so the state settles (and BasePairLists / counts stabilize).
    for (int i = 0; i < 50; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "  CUDA error after warmup: " << cudaGetErrorString(e) << std::endl;
        SimAPI_Shutdown(); return;
    }

    // Freeze prep ONCE (locks molecule indexing + BasePairLists), then run the LJ
    // pass twice on that identical frozen state: self-variance (determinism) check.
    // Dumps also serve as cross-build golden references via `SimTests.exe cmp`.
    const std::string dumpA = harness::out_path(std::string(name) + "_a.bin");
    const std::string dumpB = harness::out_path(std::string(name) + "_b.bin");
    SimAPI_DebugPrepareLJ();
    bool ok = true;
    ok &= (SimAPI_DebugRunLJAndDump(dumpA.c_str()) == 1);
    ok &= (SimAPI_DebugRunLJAndDump(dumpB.c_str()) == 1);
    cudaDeviceSynchronize();
    if (!ok) { std::cerr << "  DebugDumpLJAccel failed\n"; SimAPI_Shutdown(); return; }

    AccelDump dA, dB;
    if (loadAccelDump(dumpA.c_str(), dA) &&
        loadAccelDump(dumpB.c_str(), dB)) {
        const bool var_ok = compareAccelDumps(dA, dB, rel_tol, "self-variance", /*torque_aware=*/true);
        std::cout << "  RESULT [" << name << "]: self-variance "
                  << (var_ok ? "PASS" : "FAIL") << std::endl;
    }

    SimAPI_Shutdown();
}
