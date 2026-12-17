#include "scenarios/thermo_test.h"

#include <iostream>
#include <chrono>
#include <cmath>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

// One measured domain temperature at a world point (1x1 domain rect), or -99
// on readback error.
static float thermo_read_temp(double wx, double wy) {
    float t = -99.0f;
    const int r = SimAPI_GetDomainTemperatures(wx, wy, wx, wy, &t, 1, 0);
    return (r == 1) ? t : -99.0f;
}

static bool thermo_check(bool cond, const char* what) {
    std::cout << "  " << (cond ? "PASS" : "FAIL") << ": " << what << std::endl;
    return cond;
}

bool RunThermoAcceptance(int soakSecs) {
    std::cout << "\n=== F5 Thermo Acceptance (soak " << soakSecs << " s) ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return false; }
    bool ok = true;
    const double vw = 450.0;   // 6x6 viewed domains
    UnityRenderSettings render{};
    SimVisualSettings vis{ 2.0f, 8192, 1 };

    // ---- part 1: temperature scale + readback + zone counts (dilute gas) ----
    {
        const float tF = 3.0f;
        UniformFillStrategyParameters up{ 2, 0.05f, tF, 424242u };   // dilute Methane
        const auto gen = createWorldGenSettings(up);
        SimPhysicsSettings phys{}; phys.gravity = 0.0f;
        SimSettings s{ phys, gen, { 0, 1, 8192 } };
        if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return false; }
        if (!SimAPI_RegisterUnityRender(render, vis)) { std::cerr << "  Register failed\n"; return false; }
        SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
        for (int i = 0; i < 6; ++i) SimAPI_Update();   // fill + settle

        // Readback gates: -3 before anything measured (monitoring off, no tools).
        float dummy = 0.0f;
        ok &= thermo_check(SimAPI_GetDomainTemperatures(0, 0, 0, 0, &dummy, 1, 0) == -3,
                           "readback reports 'nothing measured' while dormant");
        SimAPI_SetTemperatureMonitoring(1);
        for (int i = 0; i < 4; ++i) SimAPI_Update();   // measure + publish
        cudaDeviceSynchronize();

        // Capacity error: a 6x6-domain rect into a 1-slot buffer.
        ok &= thermo_check(SimAPI_GetDomainTemperatures(-220, -220, 220, 220, &dummy, 1, 0) == -2,
                           "readback reports capacity-too-small");

        const float t0 = thermo_read_temp(35.0, 35.0);
        std::cout << "  fresh fill tF=" << tF << " measured t=" << t0 << std::endl;
        ok &= thermo_check(std::fabs(t0 - tF) < 0.15f * tF,
                           "fresh fill measures ~temperatureFactor (readback sanity)");

        // Zone count bookkeeping: a rect covering exactly 2x2 domains.
        const int added = SimAPI_AddThermoZone(10.0, 10.0, 100.0, 100.0, 2.0f, 0.3f, 0);
        ok &= thermo_check(added == 4, "AddThermoZone stamps the intersected 2x2 domains");
        const int cleared_rect = SimAPI_ClearThermoZonesInRect(10.0, 10.0, 80.0, 10.0, 0);
        ok &= thermo_check(cleared_rect == 2, "ClearThermoZonesInRect clears the row");
        const int cleared_all = SimAPI_ClearThermoZones();
        ok &= thermo_check(cleared_all == 2, "ClearThermoZones clears the rest");

        // Heat-up convergence: stamp the center domain to target 6 (kin 36).
        SimAPI_AddThermoZone(10.0, 10.0, 60.0, 60.0, 6.0f, 0.3f, 0);
        for (int i = 0; i < 40; ++i) SimAPI_Update();
        cudaDeviceSynchronize();
        const float t_hot = thermo_read_temp(35.0, 35.0);
        std::cout << "  after hot stamp (target 6): t=" << t_hot << std::endl;
        ok &= thermo_check(t_hot > tF + 1.0f && t_hot < 9.0f,
                           "hot stamp heats the domain toward target (no blowup)");

        // Cool-down: retarget the same domain to 0.5.
        SimAPI_AddThermoZone(10.0, 10.0, 60.0, 60.0, 0.5f, 0.5f, 0);
        for (int i = 0; i < 60; ++i) SimAPI_Update();
        cudaDeviceSynchronize();
        const float t_cold = thermo_read_temp(35.0, 35.0);
        std::cout << "  after cold re-stamp (target 0.5): t=" << t_cold << std::endl;
        ok &= thermo_check(t_cold >= 0.0f && t_cold < t_hot - 1.0f,
                           "re-stamping with a cold target cools the domain");

        SimAPI_Shutdown();
    }

    // ---- part 2: bulk-flow preservation (F5-R4, hard requirement) ----
    {
        // Uniform stream vx=5 (FlowFill: pure bulk). LJ dynamics develops some
        // thermal energy; the readback t = sqrt(bulk² + thermal²) >= 5 as long
        // as the bulk survives. A broken (non-thermal-only) rescale would damp
        // the stream toward the cold target and t would collapse below it.
        FlowFillStrategyParameters fp{ 2, 0.20f, 5.0f, 0.0f, 0 };
        const auto gen = createWorldGenSettings(fp);
        SimPhysicsSettings phys{}; phys.gravity = 0.0f;
        SimSettings s{ phys, gen, { 0, 1, 8192 } };
        if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return false; }
        if (!SimAPI_RegisterUnityRender(render, vis)) { std::cerr << "  Register failed\n"; return false; }
        SimAPI_SetTemperatureMonitoring(1);
        SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
        for (int i = 0; i < 20; ++i) SimAPI_Update();   // fill + develop thermal
        cudaDeviceSynchronize();
        const float t_before = thermo_read_temp(35.0, 35.0);

        SimAPI_AddThermoZone(0.0, 0.0, 74.0, 74.0, 1.0f, 0.5f, 0);   // cold stamp on the stream
        for (int i = 0; i < 60; ++i) SimAPI_Update();
        cudaDeviceSynchronize();
        const float t_after = thermo_read_temp(35.0, 35.0);
        std::cout << "  stream through cold stamp: t before=" << t_before
                  << " after=" << t_after << " (flow 5)" << std::endl;
        ok &= thermo_check(t_after > 4.5f,
                           "bulk flow survives a cold thermostat (thermal-only rescale)");
        SimAPI_Shutdown();
    }

    // ---- part 3: brush rate-independence + force hand ----
    {
        const float tF = 1.0f;
        auto run_brush = [&](int posts_per_update) -> float {
            UniformFillStrategyParameters up{ 2, 0.20f, tF, 777777u };
            const auto gen = createWorldGenSettings(up);
            SimPhysicsSettings phys{}; phys.gravity = 0.0f;
            SimSettings s{ phys, gen, { 0, 1, 8192 } };
            if (!SimAPI_Initialize(s)) return -99.0f;
            if (!SimAPI_RegisterUnityRender(render, vis)) return -99.0f;
            SimAPI_SetTemperatureMonitoring(1);
            SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
            for (int i = 0; i < 8; ++i) SimAPI_Update();
            for (int u = 0; u < 30; ++u) {
                for (int p = 0; p < posts_per_update; ++p) {
                    SimAPI_SetThermoBrush(1, 37.0f, 37.0f, 40.0f, 4.0f, 0.3f, 0);
                }
                SimAPI_Update();
            }
            cudaDeviceSynchronize();
            const float t = thermo_read_temp(37.0, 37.0);
            SimAPI_Shutdown();
            return t;
        };
        const float t_slow = run_brush(1);
        const float t_fast = run_brush(10);
        std::cout << "  brush 1 post/update: t=" << t_slow
                  << " | 10 posts/update: t=" << t_fast << std::endl;
        ok &= thermo_check(t_slow > tF + 0.5f, "brush heats its disk");
        ok &= thermo_check(std::fabs(t_fast - t_slow) < 0.25f * std::fabs(t_slow),
                           "brush heating is posting-rate independent (latched per update)");

        // Force hand: push at the center, then dormant again — clean run both ways.
        UniformFillStrategyParameters up{ 2, 0.20f, tF, 555555u };
        const auto gen = createWorldGenSettings(up);
        SimPhysicsSettings phys{}; phys.gravity = 0.0f;
        SimSettings s{ phys, gen, { 0, 1, 8192 } };
        if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return false; }
        if (!SimAPI_RegisterUnityRender(render, vis)) { std::cerr << "  Register failed\n"; return false; }
        SimAPI_SetTemperatureMonitoring(1);
        SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
        for (int i = 0; i < 8; ++i) SimAPI_Update();
        const float t_pre_hand = thermo_read_temp(37.0, 37.0);
        for (int u = 0; u < 30; ++u) {
            SimAPI_SetForceHand(1, 37.0f, 37.0f, 50.0f, 500.0f, 0);   // push
            SimAPI_Update();
        }
        SimAPI_SetForceHand(0, 0, 0, 0, 0, 0);
        for (int i = 0; i < 5; ++i) SimAPI_Update();
        cudaDeviceSynchronize();
        cudaError_t e = cudaGetLastError();
        const float t_post_hand = thermo_read_temp(37.0, 37.0);
        std::cout << "  hand push: t " << t_pre_hand << " -> " << t_post_hand << std::endl;
        ok &= thermo_check(e == cudaSuccess, "force hand runs clean");
        ok &= thermo_check(t_post_hand > t_pre_hand,
                           "hand sweep stirs the region (KE visibly rises)");
        SimAPI_Shutdown();
    }

    // ---- part 4: convection soak (hot floor + cold ceiling + gravity) ----
    {
        UniformFillStrategyParameters up{ 2, 0.35f, 1.5f, 999999u };
        const auto gen = createWorldGenSettings(up);
        SimPhysicsSettings phys{}; phys.gravity = -0.3f;
        SimSettings s{ phys, gen, { 0, 1, 8192 } };
        if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return false; }
        if (!SimAPI_RegisterUnityRender(render, vis)) { std::cerr << "  Register failed\n"; return false; }
        SimAPI_SetTemperatureMonitoring(1);
        SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
        for (int i = 0; i < 6; ++i) SimAPI_Update();
        // Floor row hot, ceiling row cold (viewport rows at ~y=-200 / +200).
        SimAPI_AddThermoZone(-220.0, -220.0, 220.0, -160.0, 5.0f, 0.2f, 0);
        SimAPI_AddThermoZone(-220.0, 160.0, 220.0, 220.0, 0.5f, 0.2f, 0);

        const auto t_start = std::chrono::steady_clock::now();
        int updates = 0;
        bool clean = true;
        while (std::chrono::duration_cast<std::chrono::seconds>(
                   std::chrono::steady_clock::now() - t_start).count() < soakSecs) {
            SimAPI_Update();
            ++updates;
            if ((updates % 200) == 0) {
                cudaDeviceSynchronize();
                if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
                    std::cerr << "  CUDA error at update " << updates << ": "
                              << cudaGetErrorString(e) << std::endl;
                    clean = false;
                    break;
                }
            }
        }
        cudaDeviceSynchronize();
        clean = clean && (cudaGetLastError() == cudaSuccess);
        const float t_floor = thermo_read_temp(0.0, -190.0);
        const float t_ceil  = thermo_read_temp(0.0, 190.0);
        std::cout << "  soak: " << updates << " updates, floor t=" << t_floor
                  << " ceiling t=" << t_ceil << std::endl;
        ok &= thermo_check(clean, "convection soak runs clean");
        ok &= thermo_check(t_floor > t_ceil, "floor stays hotter than ceiling");
        SimAPI_Shutdown();
    }

    std::cout << "THERMO RESULT: " << (ok ? "PASS" : "FAIL") << std::endl;
    return ok;
}
