#include "scenarios/playpause_test.h"
#include "harness.h"

#include <iostream>
#include <chrono>
#include <thread>
#include <limits>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

// Millisecond process timer resolution for the speed-cap phase (a bare console
// process defaults to ~15.6 ms quantum -> the cv-based pacing wait oversleeps and
// the assert would be timing-noise; Unity already runs at 1 ms).
#pragma comment(lib, "winmm.lib")
extern "C" __declspec(dllimport) unsigned int __stdcall timeBeginPeriod(unsigned int period);
extern "C" __declspec(dllimport) unsigned int __stdcall timeEndPeriod(unsigned int period);

bool RunPlayPauseSmoke() {
    std::cout << "\n=== Play/Pause Smoke (D1b) ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return false; }
    SimPhysicsSettings phys{}; phys.gravity = 0.0f;
    SimVisualSettings vis{ 2.0f, 8192, 1 };
    FlowFillStrategyParameters fp{ 2, 0.03f, 8.0f, 0.0f, 0 };   // type 2 = Methane (1 site)
    const auto gen = createWorldGenSettings(fp);
    SimSettings s{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return false; }

    // G1: graphics is a second init step. Register in SNAPSHOT-ONLY mode (null
    // interop buffers) — the visual policy is real, so counts/snapshots work.
    UnityRenderSettings render{};   // zero-initialized: null buffers
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "  RegisterUnityRender (snapshot-only) failed\n"; return false;
    }

    const double vw = 600.0;
    SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    // Paused (initial state): deterministic make_steps. The published count trails
    // the GPU by 1-2 publishes (host runs ahead, bounded in-flight), so settle the
    // device before the last step to make the read deterministic.
    for (int i = 0; i < 3; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    SimAPI_Update();
    const int paused_count = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    std::cout << "  paused count after steps       = " << paused_count << std::endl;

    // Self-driven run.
    SimAPI_Play();
    std::this_thread::sleep_for(std::chrono::seconds(3));
    SimAPI_Update();          // make_step while Running: no-op + warning, must not hang
    SimAPI_Pause();
    const int run_count = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    std::cout << "  count after 3s self-driven run = " << run_count << std::endl;

    // Paused again: make_step still works; a camera move exercises the owner's
    // paused refresh (rebuild + prep + publish, no integration).
    SimAPI_Update();
    SimAPI_UpdateCamera(150.0, 0.0, vw, vw);
    std::this_thread::sleep_for(std::chrono::milliseconds(300));
    const int panned_count = SimAPI_UpdateCamera(150.0, 0.0, vw, vw);
    std::cout << "  count after paused pan         = " << panned_count << std::endl;

    // Pan storm while Running (D2 guard-event exercise): rebuilds land back-to-back
    // between ticks — each apply_deltas mutates the pinned host tables right after
    // the previous rebuild's async upload was enqueued.
    SimAPI_Play();
    for (int i = 0; i < 40; ++i) {
        SimAPI_UpdateCamera(150.0 + i * 75.0, 0.0, vw, vw);   // one domain per post
        std::this_thread::sleep_for(std::chrono::milliseconds(15));
    }
    SimAPI_Pause();
    std::this_thread::sleep_for(std::chrono::milliseconds(200));
    const int storm_count = SimAPI_UpdateCamera(150.0 + 39 * 75.0, 0.0, vw, vw);
    std::cout << "  count after running pan storm  = " << storm_count << std::endl;

    // Save right after the pan storm (D3): the storage sync must flush any
    // collected-but-unlaunched eviction batch into the cache before the .spp
    // files are copied — otherwise the save would reference missing files.
    const int save_ok = SimAPI_Save(harness::out_path("test_save_playpause").c_str());
    std::cout << "  save after pan storm           = " << (save_ok ? "OK" : "FAIL") << std::endl;

    // Speed limit (D5 + the grid fix): cap at 1000 integrations/s (= 100 updates/s,
    // 10 ms period — sensitive to the old per-tick wake-latency leak that measured
    // ~860), run 2 s at 1 ms timer resolution, expect the EXACT average (readout
    // quantized to whole updates = x10, plus window-boundary jitter). Pause must
    // return promptly — commands stay responsive under the cap (bounded inbox wait).
    timeBeginPeriod(1);
    SimAPI_SetSimulationSpeedLimit(1000);
    SimAPI_Play();
    std::this_thread::sleep_for(std::chrono::seconds(2));
    const int capped_speed = SimAPI_GetSimulationSpeed();
    SimAPI_Pause();
    SimAPI_SetSimulationSpeedLimit(std::numeric_limits<int>::max());   // unlimited again
    timeEndPeriod(1);
    const bool cap_ok = (capped_speed >= 950) && (capped_speed <= 1050);
    std::cout << "  capped speed (target 1000/s)   = " << capped_speed << std::endl;

    cudaDeviceSynchronize();
    const cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess) std::cerr << "  CUDA error: " << cudaGetErrorString(err) << std::endl;
    const bool ok = (err == cudaSuccess)
                 && (paused_count > 0) && (run_count > 0) && (panned_count > 0)
                 && (storm_count > 0) && (save_ok == 1) && cap_ok;
    std::cout << "  RESULT: " << (ok ? "PASS" : "FAIL")
              << " (paused=" << paused_count << ", run=" << run_count
              << ", panned=" << panned_count << ", storm=" << storm_count
              << ", save=" << save_ok << ", capped=" << capped_speed << ")" << std::endl;
    SimAPI_Shutdown();
    return ok;
}
