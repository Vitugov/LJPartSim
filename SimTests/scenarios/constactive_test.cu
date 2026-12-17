#include "scenarios/constactive_test.h"

#include <iostream>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "harness.h"

using namespace particle_craft::core::shared;

bool RunConstantActiveSmoke() {
    std::cout << "\n=== Constant-Active Smoke ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return false; }

    UniformFillStrategyParameters fill{ 6, 0.5f, 1.0f, 42 };  // Hydrogen, fixed seed
    SimPhysicsSettings phys{}; phys.gravity = 0.0f;
    const auto gen = createWorldGenSettings(fill);
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return false; }

    UnityRenderSettings render{};   // snapshot-only graphics (counts work)
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "  RegisterUnityRender failed\n"; SimAPI_Shutdown(); return false;
    }

    const double vw = 450.0;   // 6x6 domains
    SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    for (int i = 0; i < 3; ++i) SimAPI_Update();

    bool ok = true;
    auto expect = [&ok](const char* what, bool cond) {
        ok &= CHECK(cond, what);
    };

    // Zone 20 domains up: a 2x2-domain world rect (150x150 units at 1500..1650).
    const double zx1 = 1500.0, zy1 = 1500.0, zx2 = 1650.0, zy2 = 1650.0;
    const int marked = SimAPI_SetDomainsConstantActive(zx1, zy1, zx2, zy2);
    std::cout << "  marked = " << marked << std::endl;
    expect("Set returns > 0", marked > 0);
    expect("GetCount == marked", SimAPI_GetConstantActiveCount() == marked);

    // Re-Set of the same rect must mark nothing new.
    expect("re-Set returns 0", SimAPI_SetDomainsConstantActive(zx1, zy1, zx2, zy2) == 0);

    // Let the activation rebuild land, then step a few times.
    for (int i = 0; i < 5; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    expect("no CUDA error after steps", cudaGetLastError() == cudaSuccess);

    // Teleport the camera INTO the zone: its domains are active and populated.
    SimAPI_UpdateCamera(1575.0, 1575.0, vw, vw);
    for (int i = 0; i < 3; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    SimAPI_Update();
    const int visible = SimAPI_UpdateCamera(1575.0, 1575.0, vw, vw);
    std::cout << "  visible in zone = " << visible << std::endl;
    expect("zone is populated", visible > 0);

    // Clear a sub-rect, then everything.
    const int cleared = SimAPI_ClearDomainsConstantActive(zx1, zy1, zx1 + 10.0, zy1 + 10.0);
    expect("partial Clear > 0", cleared > 0);
    expect("ClearAll clears the rest",
           SimAPI_ClearAllConstantActive() == marked - cleared);
    expect("GetCount == 0", SimAPI_GetConstantActiveCount() == 0);

    // Camera away from the ex-zone; the removal rebuild must land cleanly.
    SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    for (int i = 0; i < 5; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    expect("no CUDA error after clear", cudaGetLastError() == cudaSuccess);

    harness::summary();
    std::cout << "  RESULT: " << (ok ? "PASS" : "FAIL") << std::endl;
    SimAPI_Shutdown();
    return ok;
}
