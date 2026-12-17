#include "scenarios/gravity_smoke_test.h"
#include "harness.h"

#include <iostream>
#include <fstream>
#include <string>
#include <chrono>
#include <thread>
#include <cmath>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

bool RunGravitySmoke() {
    std::cout << "\n=== Gravity Vector Smoke (F6) ===" << std::endl;
    const std::string saveDir = harness::out_path("test_save_gravity");

    if (!load_substances_file("substances.json")) {
        std::cerr << "GRV: LoadSubstances failed" << std::endl; return false;
    }
    SimPhysicsSettings phys{}; phys.gravity = -1.0f;   // gravityX defaults to 0
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    FlowFillStrategyParameters fp{ 2, 0.03f, 0.0f, 0.0f, 0 };   // static Methane fill
    const auto gen = createWorldGenSettings(fp);
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "GRV: Initialize failed" << std::endl; return false; }
    UnityRenderSettings render{};
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "GRV: RegisterUnityRender failed" << std::endl; return false;
    }
    SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
    for (int i = 0; i < 10; ++i) SimAPI_Update();   // fill + settle

    bool ok = true;

    // --- validation ---
    ok &= (SimAPI_SetGravity(0.5f, -1.0f) == 1);
    ok &= (SimAPI_SetGravity(NAN, 0.0f) == 0);
    ok &= (SimAPI_SetGravity(0.0f, 1000.0f) == 0);   // beyond GRAVITY_LIMIT
    std::cout << "GRV: validation (accept/NaN/limit) " << (ok ? "OK" : "FAIL") << std::endl;

    // --- runtime apply: tilted integration must run clean ---
    for (int i = 0; i < 20; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "GRV: CUDA error after tilted updates: " << cudaGetErrorString(e) << std::endl;
        SimAPI_Shutdown(); return false;
    }

    // --- persistence: Save must stamp the CURRENT vector, not the init one ---
    if (!SimAPI_Save(saveDir.c_str())) { std::cerr << "GRV: Save failed" << std::endl; SimAPI_Shutdown(); return false; }
    while (SimAPI_SaveInProgress()) std::this_thread::sleep_for(std::chrono::milliseconds(20));
    SimAPI_Shutdown();
    {
        std::ifstream f(saveDir + "/settings.json");
        std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
        const bool has_x = text.find("\"gravityX\": 0.5") != std::string::npos;
        const bool has_y = text.find("\"gravity\": -1.0") != std::string::npos;
        std::cout << "GRV: settings.json carries runtime vector: x=" << has_x
                  << " y=" << has_y << std::endl;
        ok &= has_x && has_y;
    }

    // --- reload the tilted world (gravityX read back) + resumed updates ---
    if (!SimAPI_Load(saveDir.c_str())) { std::cerr << "GRV: Load failed" << std::endl; return false; }
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "GRV: RegisterUnityRender after Load failed" << std::endl; return false;
    }
    SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
    for (int i = 0; i < 10; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "GRV: CUDA error after reload: " << cudaGetErrorString(e) << std::endl;
        SimAPI_Shutdown(); return false;
    }
    // runtime change on the loaded instance
    ok &= (SimAPI_SetGravity(-0.25f, -0.5f) == 1);
    for (int i = 0; i < 5; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    SimAPI_Shutdown();

    std::cout << "GRAVITY RESULT: " << (ok ? "PASS" : "FAIL") << std::endl;
    return ok;
}
