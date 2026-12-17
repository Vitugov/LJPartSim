#include "scenarios/stress_test.h"

#include <iostream>
#include <iomanip>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

// ============================================================================
// Timed run: fix the run time, count iterations, catch CUDA errors
// after each SimAPI_Update. Reproduces the crash we saw in Unity
// at large n_active. Parameters (density, gravity, world size,
// camera movement, temperature) are set by the caller — recompile for
// each scenario.
// ============================================================================
void RunStressTest(
    int durationSeconds,
    double cameraWorldX,
    double cameraWorldY,
    double viewportWidth,
    double viewportHeight,
    double moveStep,
    CameraMode cameraMode)
{
    std::cout << "\n=== Stress Test ===" << std::endl;
    std::cout << "Duration: " << durationSeconds << " sec" << std::endl;
    std::cout << "Camera: world=(" << cameraWorldX << "," << cameraWorldY
              << ") viewport=" << viewportWidth << "x" << viewportHeight << std::endl;
    std::cout << "Camera moveStep per iter: " << moveStep << std::endl;
    std::cout << "Camera mode: " << (cameraMode == CameraMode::Calm ? "Calm (static)" : "Stress (zoom churn)") << std::endl;

    // Activate domains under the camera viewport, fill domains with particles via
    // UniformFillStrategy (the actual filling happens on the DLL side
    // when domains are added to the active set).
    int firstParticleCount = SimAPI_UpdateCamera(
        cameraWorldX, cameraWorldY, viewportWidth, viewportHeight);
    cudaDeviceSynchronize();
    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "CUDA error after initial UpdateCamera: "
                  << cudaGetErrorString(err) << std::endl;
        return;
    }
    const int approxDomainsX = static_cast<int>(viewportWidth / 75.0) + 1;
    const int approxDomainsY = static_cast<int>(viewportHeight / 75.0) + 1;
    const int approxDomains = approxDomainsX * approxDomainsY;
    std::cout << "Initial particles: " << firstParticleCount
              << ", approx active domains: " << approxDomainsX << "x"
              << approxDomainsY << " = " << approxDomains << std::endl;

    auto t_start = std::chrono::high_resolution_clock::now();
    auto t_last_log = t_start;
    long long iterations = 0;
    int particleCount = firstParticleCount;
    double cx = cameraWorldX, cy = cameraWorldY;

    while (true) {
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t_start).count();
        if (elapsed >= durationSeconds) break;

        double vw = viewportWidth;
        double vh = viewportHeight;

        if (cameraMode == CameraMode::Stress) {
            // Pan (optional) + zoom wave: continuously churn the active domain set
            // (reproduces Unity "closer-farther"). Worst-case stress on storage paging.
            if (moveStep != 0.0) {
                cx += moveStep;
                cy += moveStep;
            }
            // Triangular wave over iterations: viewport scale 0.5 .. 1.4, period 120 iterations.
            const double phase = static_cast<double>(iterations % 120) / 120.0;        // 0..1
            const double tri = (phase < 0.5) ? (phase * 2.0) : (2.0 - phase * 2.0);    // 0..1..0
            const double zoom = 0.5 + 0.9 * tri;                                       // 0.5 .. 1.4
            vw = viewportWidth * zoom;
            vh = viewportHeight * zoom;
        }
        // Calm mode: camera fixed -> UpdateCamera detects no delta and early-exits
        // -> the loop measures pure simulation cost.

        particleCount = SimAPI_UpdateCamera(cx, cy, vw, vh);
        SimAPI_Update();

        // Check for CUDA errors after each Update — surfaces our OOB bug
        // on the same iteration (without a clear sync error it may "drift" further).
        err = cudaGetLastError();
        if (err != cudaSuccess) {
            std::cerr << "CUDA ERROR at iter " << iterations
                      << " (elapsed " << elapsed << "s): "
                      << cudaGetErrorString(err) << std::endl;
            return;
        }
        iterations++;

        // Log every ~5 sec
        double sinceLog = std::chrono::duration<double>(now - t_last_log).count();
        if (sinceLog >= 5.0) {
            std::cout << "[" << std::fixed << std::setprecision(1)
                      << elapsed << "s] iter=" << iterations
                      << " particles=" << particleCount
                      << " avg ms/iter=" << (elapsed * 1000.0 / iterations)
                      << std::endl;
            t_last_log = now;
        }
    }

    // Final sync to surface deferred CUDA errors
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "CUDA ERROR at final sync after " << iterations
                  << " iters: " << cudaGetErrorString(err) << std::endl;
        return;
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double total = std::chrono::duration<double>(t_end - t_start).count();
    std::cout << "Stress test PASSED: " << iterations << " iterations in "
              << total << "s, avg " << (total * 1000.0 / iterations) << " ms/iter"
              << std::endl;
}

// ============================================================================
// VALIDATION: compression stress — flow a substance straight DOWN at its max
// (hex close-pack) density, gravity -1, hold >=60 s. Watch simulation.log for
// CAP_OVERFLOW_LJ_* / STALE_* to see if the current config holds.
// ============================================================================
void RunCompressionStress(const char* name, int type, double vwW, double vwH, int durationSeconds) {
    if (!load_substances_file("substances.json")) { printf("STRESS %s: LoadSubstances failed\n", name); return; }

    // Query the substance's optimal hex spacing (auto-adapts to its current sigma) -> max density.
    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ 2, 0.001f, 0.0f, 0 };  // seed 0 = random
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f;
        SimVisualSettings  vi0{ 2.0f, 8192, 1 };
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) {
            float sp = SimAPI_GetMoleculeSpacing(type);
            rhoMax = SimAPI_GetMaxFillDensity(type);
            printf("STRESS %s: spacing=%.4f rho_max=%.5f\n", name, sp, rhoMax);
            SimAPI_Shutdown();
        }
    }
    if (rhoMax <= 0.0) { printf("STRESS %s: bad spacing\n", name); return; }

    // flow 63.9 ~= VELOCITY_LIMIT (max speed), straight DOWN (-Y); gravity -1; fill at max density.
    FlowFillStrategyParameters fp{ type, 1.0f, 63.9f, -1.5707963f, 0 };  // densityFactor 1.0 = max fill density
    SimPhysicsSettings phys{}; phys.gravity = -1.0f;
    SimVisualSettings  vis{ 2.0f, 8192, 1 };
    const auto gen = createWorldGenSettings(fp);
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { printf("STRESS %s: Initialize FAILED\n", name); return; }

    int c = SimAPI_UpdateCamera(0.0, 0.0, vwW, vwH);
    printf("STRESS %s: viewport=%.0fx%.0f molecules=%d gravity=-1 flow=63.9_down\n", name, vwW, vwH, c);

    const auto t0 = std::chrono::high_resolution_clock::now();
    int i = 0;
    while (true) {
        SimAPI_Update();
        ++i;
        if (i % 200 == 0) {
            cudaDeviceSynchronize();
            cudaError_t e = cudaGetLastError();
            const double el = std::chrono::duration<double>(
                std::chrono::high_resolution_clock::now() - t0).count();
            int vc = SimAPI_UpdateCamera(0.0, 0.0, vwW, vwH);
            printf("  [%s tick %d, %.1fs] visible=%d cuda=%s\n", name, i, el, vc, cudaGetErrorString(e));
            if (e != cudaSuccess) break;
            if (el >= (double)durationSeconds) break;   // hold for the requested duration
        }
    }
    cudaDeviceSynchronize();
    printf("STRESS %s: DONE %d ticks, final cuda=%s\n", name, i, cudaGetErrorString(cudaGetLastError()));
    SimAPI_Shutdown();
}

// ============================================================================
// CORNER COMPRESSION STRESS — flow a substance into the BOTTOM-RIGHT corner at
// max density (densityFactor=1.0) and max speed, direction 315 deg, gravity -1,
// while material piles up in the corner. Used to find the safe simulated-zone
// HEIGHT for a fixed width: width stays constant, height is swept. Watch
// simulation.log for CAP_OVERFLOW_* / VERLET_READ_OOB / STALE_*.
//   dir 315 deg = -pi/4: (cos,sin) = (+0.707, -0.707) = right + down.
// ============================================================================
void RunCornerCompressionStress(int type, int widthDomains, int heightDomains, int durationSeconds) {
    static constexpr double DOMAIN_EDGE = 75.0;          // domain edge (units)
    static constexpr float  FLOW_SPEED  = 63.9f;         // ~VELOCITY_LIMIT (max speed)
    static constexpr float  DIR_315     = -0.78539816f;  // 315 deg = -pi/4 -> right+down
    const double vwW = (double)widthDomains  * DOMAIN_EDGE;
    const double vwH = (double)heightDomains * DOMAIN_EDGE;

    if (!load_substances_file("substances.json")) { printf("CORNER: LoadSubstances failed\n"); return; }

    // Probe init to read this substance's max fill density (informational).
    double rhoMax = -1.0;
    {
        UniformFillStrategyParameters probe{ type, 0.001f, 0.0f, 0 };
        const auto g0 = createWorldGenSettings(probe);
        SimPhysicsSettings ph0{}; ph0.gravity = 0.0f;
        SimVisualSettings  vi0{ 2.0f, 8192, 1 };
        SimSettings s0{ ph0, g0, { 0, 1, 8192 } };
        if (SimAPI_Initialize(s0)) {
            float sp = SimAPI_GetMoleculeSpacing(type);
            rhoMax = SimAPI_GetMaxFillDensity(type);
            printf("CORNER type=%d: spacing=%.4f rho_max=%.5f\n", type, sp, rhoMax);
            SimAPI_Shutdown();
        }
    }
    if (rhoMax <= 0.0) { printf("CORNER: bad spacing for type %d\n", type); return; }

    FlowFillStrategyParameters fp{ type, 1.0f, FLOW_SPEED, DIR_315, 0 };  // densityFactor 1.0 = max
    SimPhysicsSettings phys{}; phys.gravity = -1.0f;
    SimVisualSettings  vis{ 2.0f, 8192, 1 };
    const auto gen = createWorldGenSettings(fp);
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { printf("CORNER: Initialize FAILED\n"); return; }

    int c = SimAPI_UpdateCamera(0.0, 0.0, vwW, vwH);
    printf("CORNER type=%d: WxH=%dx%d domains (%.0fx%.0f units) molecules=%d "
           "factor=1.0 flow=%.1f dir=315deg gravity=-1 dur=%ds\n",
           type, widthDomains, heightDomains, vwW, vwH, c, FLOW_SPEED, durationSeconds);

    const auto t0 = std::chrono::high_resolution_clock::now();
    int i = 0;
    while (true) {
        SimAPI_Update();
        ++i;
        if (i % 200 == 0) {
            cudaDeviceSynchronize();
            cudaError_t e = cudaGetLastError();
            const double el = std::chrono::duration<double>(
                std::chrono::high_resolution_clock::now() - t0).count();
            int vc = SimAPI_UpdateCamera(0.0, 0.0, vwW, vwH);
            printf("  [CORNER h=%d tick %d, %.1fs] visible=%d cuda=%s\n",
                   heightDomains, i, el, vc, cudaGetErrorString(e));
            if (e != cudaSuccess) break;
            if (el >= (double)durationSeconds) break;   // hold for the requested duration
        }
    }
    cudaDeviceSynchronize();
    printf("CORNER h=%d: DONE %d ticks, final cuda=%s\n",
           heightDomains, i, cudaGetErrorString(cudaGetLastError()));
    SimAPI_Shutdown();
}

// ============================================================================
// REPRO: Unity bug — "New world, Flow fill, Water, density 100%, speed 30, dir 0".
// Mirrors NewSimulationForm.OnCreate:
//   particleType   = 3  (Water, single site, sigma 3.0)
//   particleDensity = 1.0 * MaxDensity(Water) = 2/(sqrt(3)*spacing^2)
//                     spacing = 2^(1/6)*sigma = 1.122462*3.0 = 3.367386
//                     -> density ~= 0.10183 /unit^2 (100% hex close-pack)
//   flowSpeed      = 30 (A/s), direction = 0 (+X)
// Initial camera mirrors SimCamera default: viewportWidth 600, center (0,0).
// Run updates and watch for CUDA errors / crashes.
// ============================================================================
bool RunWaterFlowBugRepro() {
    std::cout << "\n=== Benzene Flow+Gravity LJ-overflow Repro ===" << std::endl;

    if (!load_substances_file("substances.json")) {
        std::cerr << "Repro: LoadSubstances failed" << std::endl;
        return false;
    }

    // Benzene (type 5): 6 ArCH sites/molecule. Molecule count stays modest (capped now), but the LJ-SITE
    // count (win_spatial.layout.total_elements) is ~6x and is NOT capped by the IW molecule fix. High flow
    // + gravity pile-up at a boundary corner should push the window LJ-site density past lj DENSITY_LIMIT
    // -> total_elements(LJ) > LJ_LIMIT -> same overflow cascade as the Water bug, but on the LJ side.
    //   Benzene 100% close-pack: spacing = 2*1.40 + 2^(1/6)*3.695 = 6.9475 ; density = 2/(sqrt(3)*spacing^2)
    //   ~= 0.02392 /unit^2.
    SimPhysicsSettings phys{}; phys.gravity = -2.0f;
    SimVisualSettings  vis { 2.0f, 8192, 1 };
    FlowFillStrategyParameters fp { 5, 0.02392f, 60.0f, 0.0f, 0 };  // type 5 = Benzene (6 sites)
    const auto gen = createWorldGenSettings(fp);
    SimSettings s { phys, gen, { 0, 1, 8192 } };

    if (!SimAPI_Initialize(s)) {
        std::cerr << "Repro: Initialize failed" << std::endl;
        return false;
    }

    // Mirror the Unity scenario: start at the default viewport and ZOOM OUT to the
    // max over ~2 seconds (~120 frames @ 60 fps), churning the active-domain set
    // each frame. Aspect 16:9 (game view). Geometric ramp 600 -> ~2300 wide.
    const double camX = 0.0, camY = 0.0;
    const double ASPECT = 16.0 / 9.0;
    const double VW_START = 600.0;
    const double ZOOM_PER_FRAME = 1.0115;   // 1.0115^120 ~= 3.9 -> ~2340 wide
    const int    ZOOM_FRAMES = 120;
    const int    HOLD_FRAMES = 2000;        // hold at max zoom; crash reported 300-1000 frames in

    auto step = [&](double vw, int i, const char* phase) -> bool {
        double vh = vw / ASPECT;
        int c = SimAPI_UpdateCamera(camX, camY, vw, vh);
        SimAPI_Update();
        // Periodically force a device sync so async kernel faults surface on THIS frame
        // (cudaGetLastError alone may not catch an async illegal-address until a sync).
        cudaError_t e = (i % 25 == 0) ? cudaDeviceSynchronize() : cudaGetLastError();
        if (i % 50 == 0 || c < 0) {
            std::cout << "  [" << phase << " " << i << "] vw=" << (int)vw
                      << " particles=" << c << std::endl;
        }
        if (c < 0) {
            std::cerr << "Repro: UpdateCamera returned " << c
                      << " (capacity overflow / degraded) at " << phase << " frame " << i << std::endl;
            return false;
        }
        if (e != cudaSuccess) {
            std::cerr << "Repro: CUDA ERROR at " << phase << " frame " << i << ": "
                      << cudaGetErrorString(e) << std::endl;
            return false;
        }
        return true;
    };

    // Initial fill at the default viewport.
    int count = SimAPI_UpdateCamera(camX, camY, VW_START, VW_START / ASPECT);
    cudaDeviceSynchronize();
    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "Repro: CUDA error after fill UpdateCamera: "
                  << cudaGetErrorString(err) << std::endl;
        return false;
    }
    std::cout << "Repro: particles after initial fill = " << count << std::endl;

    double vw = VW_START;
    for (int i = 0; i < ZOOM_FRAMES; ++i) {
        vw *= ZOOM_PER_FRAME;
        if (!step(vw, i, "zoom")) return false;
    }
    std::cout << "Repro: reached max viewport vw=" << (int)vw << std::endl;
    for (int i = 0; i < HOLD_FRAMES; ++i) {
        if (!step(vw, i, "hold")) return false;
    }

    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "Repro: CUDA ERROR at final sync: "
                  << cudaGetErrorString(err) << std::endl;
        return false;
    }

    std::cout << "Repro: completed zoom-out + hold with NO error" << std::endl;
    SimAPI_Shutdown();
    return true;
}
