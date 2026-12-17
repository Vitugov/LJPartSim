#include "scenarios/memcheck_test.h"

#include <cstdio>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

// ============================================================================
// MEMCHECK SCENARIO — bounded-step run for compute-sanitizer. Small world +
// camera choreography that exercises the P0-fix paths:
//   - every Update: LJ prep scans/histograms (B1 warp_sums guard, B2 clamps);
//   - slow pan: rect-diff deltas -> apply_deltas remove-before-add (B4);
//   - teleport 3 regions away + immediate return: re-add of regions whose
//     eviction save is still pending/in-flight -> take_evicted_page (B5;
//     look for "reclaimed just-evicted page" in simulation.log).
// `SimTests.exe memcheck [type=6] [updates=1000]`, updates hard-capped at 2000
// (one Update = NARROW_PHASE_ITERATIONS integration steps).
// ============================================================================
bool RunMemcheckScenario(int type, int updates) {
    if (updates > 2000) updates = 2000;  // keep sanitizer runs within tens of minutes
    if (updates < 100)  updates = 100;

    if (!load_substances_file("substances.json")) {
        printf("MEMCHECK: LoadSubstances failed\n");
        return false;
    }

    UniformFillStrategyParameters fill{ type, 0.5f, 1.0f, 42 };  // fixed seed = reproducible
    SimPhysicsSettings phys{}; phys.gravity = 0.0f;
    const auto gen = createWorldGenSettings(fill);
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { printf("MEMCHECK: Initialize FAILED\n"); return false; }

    // G1: graphics is a second init step. Snapshot-only registration (null interop
    // buffers) — without it SimAPI_UpdateCamera has no UnityBufferFiller and always
    // returns 0, so the final world-not-empty check below could never pass.
    UnityRenderSettings render{};
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        printf("MEMCHECK: RegisterUnityRender (snapshot-only) FAILED\n");
        SimAPI_Shutdown();
        return false;
    }

    const double vw = 450.0, vh = 450.0;  // 6x6 domains: small world, memcheck-friendly
    double camX = 0.0, camY = 0.0;
    // 48 domains = 3 regions (REGION_SIZE 16): the origin regions fully leave
    // the storage rect and get evicted.
    const double FAR_Y = 48.0 * 75.0;

    int visible = SimAPI_UpdateCamera(camX, camY, vw, vh);
    printf("MEMCHECK type=%d updates=%d initial_visible=%d\n", type, updates, visible);

    bool ok = true;
    auto tick = [&](int i, const char* phase) {
        SimAPI_UpdateCamera(camX, camY, vw, vh);
        SimAPI_Update();
        if ((i + 1) % 50 == 0) {
            cudaDeviceSynchronize();
            cudaError_t e = cudaGetLastError();
            printf("  [%s %d/%d] cuda=%s\n", phase, i + 1, updates, cudaGetErrorString(e));
            if (e != cudaSuccess) ok = false;
        }
    };

    const int warm  = updates * 20 / 100;
    const int pan   = updates * 40 / 100;
    const int far1  = updates * 5 / 100;
    const int back1 = updates * 5 / 100;

    int step = 0;
    for (int i = 0; i < warm && ok; ++i, ++step) tick(step, "warm");
    // Pan: ~1 domain per 5 updates -> a steady stream of rect-diff deltas.
    for (int i = 0; i < pan && ok; ++i, ++step) { camX += 15.0; tick(step, "pan"); }
    camY = FAR_Y;                     // teleport out: full active-set replacement
    for (int i = 0; i < far1 && ok; ++i, ++step) tick(step, "far");
    camY = 0.0;                       // teleport back: B5 resurrection window
    for (int i = 0; i < back1 && ok; ++i, ++step) tick(step, "back");
    // Fast out-and-back flips: maximize the chance of re-adding a region whose
    // eviction save has not finished writing yet.
    for (int r = 0; r < 3 && ok; ++r) {
        camY = FAR_Y; tick(step++, "flip-out");
        camY = 0.0;   tick(step++, "flip-back");
    }
    while (step < updates && ok) { tick(step, "settle"); ++step; }

    cudaDeviceSynchronize();
    cudaError_t e = cudaGetLastError();
    if (e != cudaSuccess) ok = false;
    // The published count trails the GPU by 1-2 publishes (bounded in-flight run-ahead):
    // settle the device, then step once more so the read is deterministic.
    SimAPI_Update();
    cudaDeviceSynchronize();
    visible = SimAPI_UpdateCamera(camX, camY, vw, vh);
    if (visible <= 0) {
        printf("MEMCHECK FAILED: world empty after teleports (dropped-adds symptom)\n");
        ok = false;
    }
    printf("MEMCHECK %s: %d updates, final_visible=%d, cuda=%s\n",
           ok ? "PASSED" : "FAILED", step, visible, cudaGetErrorString(e));
    SimAPI_Shutdown();
    return ok;
}
