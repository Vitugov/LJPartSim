#include "scenarios/saveload_test.h"
#include "harness.h"

#include <iostream>
#include <chrono>
#include <thread>
#include <string>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

// ============================================================================
// Save/Load round-trip smoke test.
// Initialize a small scenario, fill + advance it, SimAPI_Save, Shutdown,
// then SimAPI_Load (self-contained) and verify the restored state matches:
// same visible particle count, no CUDA errors on resumed updates.
// ============================================================================
bool RunSaveLoadRoundTrip() {
    std::cout << "\n=== Save/Load Round-Trip Test ===" << std::endl;
    const std::string saveDir = harness::out_path("test_save");
    const double camX = 0.0, camY = 0.0, vw = 600.0, vh = 600.0;

    // --- Save half ---
    if (!load_substances_file("substances.json")) {
        std::cerr << "RT: LoadSubstances failed" << std::endl; return false;
    }
    SimPhysicsSettings phys{}; phys.gravity = 0.0f;
    SimVisualSettings vis { 2.0f, 8192, 1 };
    // Static fill (flowSpeed 0, gravity 0): the make_steps that drive the
    // rebuild/publish machinery do not move anything, so the saved and loaded
    // counts must match EXACTLY.
    FlowFillStrategyParameters fp { 2, 0.03f, 0.0f, 0.0f, 0 };   // type 2 = Methane (1 site)
    const auto gen = createWorldGenSettings(fp);
    SimSettings s { phys, gen, { 0, 1, 8192 } };

    if (!SimAPI_Initialize(s)) { std::cerr << "RT: Initialize failed" << std::endl; return false; }

    // Counts come from the snapshot channel: register snapshot-only visuals
    // (null interop buffers) and read via the paused refresh (camera post ->
    // owner rebuild + publish; the count is 1-frame-late — post, settle, read).
    UnityRenderSettings render{};
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "RT: RegisterUnityRender (snapshot-only) failed" << std::endl; return false;
    }
    // The paused rebuild machine advances on owner ticks (make_step) and the
    // published count is 1-frame-late: step, settle the device, step again,
    // read — repeated until the count is positive and stable across two rounds
    // (the initial world generation takes several rounds).
    auto settled_count = [&]() {
        int prev = -1;
        for (int round = 0; round < 40; ++round) {
            SimAPI_UpdateCamera(camX, camY, vw, vh);
            SimAPI_Update();
            cudaDeviceSynchronize();
            SimAPI_Update();
            const int c = SimAPI_UpdateCamera(camX, camY, vw, vh);
            if (c > 0 && c == prev) return c;
            prev = c;
            std::this_thread::sleep_for(std::chrono::milliseconds(50));
        }
        return prev;
    };

    // Fill the viewport.
    int countFull = settled_count();
    cudaDeviceSynchronize();
    std::cout << "RT: particles after fill        = " << countFull << std::endl;

    // Punch a "hole": remove molecules in a sub-rectangle. Deterministic FlowFill
    // generation would NEVER produce this hole, so it is the discriminator between
    // "restored from disk" and "silently regenerated".
    SimAPI_RemoveMolecules(-150.0, -150.0, 150.0, 150.0, 0);
    cudaDeviceSynchronize();
    int countAfterRemove = settled_count();
    cudaDeviceSynchronize();
    std::cout << "RT: particles after remove-hole = " << countAfterRemove << std::endl;

    if (countAfterRemove >= countFull) {
        std::cerr << "RT: removal did not reduce the count — test inconclusive" << std::endl;
        SimAPI_Shutdown();
        return false;
    }

    if (!SimAPI_Save(saveDir.c_str())) { std::cerr << "RT: Save failed" << std::endl; return false; }
    SimAPI_Shutdown();

    // --- Load half (self-contained: reads substances.json + settings.json from saveDir) ---
    if (!SimAPI_Load(saveDir.c_str())) { std::cerr << "RT: Load failed" << std::endl; return false; }

    // Fresh instance -> register visuals again (one-shot per instance).
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "RT: RegisterUnityRender after Load failed" << std::endl; return false;
    }
    int countAfterLoad = settled_count();
    cudaDeviceSynchronize();
    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "RT: CUDA error after load UpdateCamera: " << cudaGetErrorString(err) << std::endl;
        return false;
    }
    std::cout << "RT: particles after load        = " << countAfterLoad << std::endl;

    // Resumed updates must not crash.
    for (int i = 0; i < 20; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "RT: CUDA error after resumed updates: " << cudaGetErrorString(err) << std::endl;
        return false;
    }
    SimAPI_Shutdown();

    // The loaded count must match the SAVED (holed) state, NOT the full regenerated state.
    const bool restored_not_regenerated = (countAfterLoad == countAfterRemove);
    const bool distinct_from_fresh      = (countAfterLoad < countFull);
    const bool ok = restored_not_regenerated && distinct_from_fresh && (countAfterLoad > 0);

    std::cout << "RT: " << (ok ? "PASSED" : "FAILED")
              << " (full=" << countFull
              << ", holed/saved=" << countAfterRemove
              << ", loaded=" << countAfterLoad << ")" << std::endl;
    if (!ok && countAfterLoad == countFull) {
        std::cerr << "RT: loaded count equals FULL — load regenerated instead of restoring!" << std::endl;
    }
    return ok;
}
