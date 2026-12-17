#include "scenarios/vrambudget_test.h"

#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "harness.h"

using namespace particle_craft::core::shared;

namespace
{
    constexpr unsigned long long MB = 1024ull * 1024ull;
    constexpr unsigned long long GB = 1024ull * MB;
    constexpr double DOMAIN_SIZE = 75.0;   // world units per domain (450 = 6 domains)

    double gb(unsigned long long bytes) { return static_cast<double>(bytes) / static_cast<double>(GB); }

    std::string last_error() {
        char buf[1024] = {};
        SimAPI_GetLastError(buf, sizeof(buf));
        return buf;
    }

    unsigned long long held_now() {
        unsigned long long current = 0;
        SimAPI_GetVramUsage(&current, nullptr);
        return current;
    }

    unsigned long long peak_now() {
        unsigned long long peak = 0;
        SimAPI_GetVramUsage(nullptr, &peak);
        return peak;
    }
}

bool RunVramBudgetTest() {
    std::cout << "\n=== VRAM Budget ===" << std::endl;
    if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return false; }

    bool ok = true;
    auto expect = [&ok](const char* what, bool cond) { ok &= CHECK(cond, what); };

    UniformFillStrategyParameters fill{ 6, 0.5f, 1.0f, 42 };  // Hydrogen, fixed seed
    SimPhysicsSettings phys{}; phys.gravity = 0.0f;
    const auto gen = createWorldGenSettings(fill);
    const SimVisualSettings vis{ 2.0f, 1024, 1 };
    const unsigned long long budget = 3 * GB;

    // ---- A: capacity from the budget (pure arithmetic, no instance) ----
    SECTION("capacity from the budget");
    SimSettings two{ phys, gen, { 0, 1, 8192 } };
    SimSettings one{ phys, gen, { 0, 0, 8192 } };
    const int fit_two = SimAPI_GetMaxActiveDomains(two, vis, 0, 1, budget);
    const int fit_one = SimAPI_GetMaxActiveDomains(one, vis, 0, 1, budget);
    std::cout << "  3 GB fits: two layers " << fit_two << " slots, one layer " << fit_one << " slots" << std::endl;
    expect("two-layer capacity > 0", fit_two > 0);
    expect("one layer fits more slots than two", fit_one > fit_two);

    two.generalSettings.activeDomainsMaxCount = fit_two;
    const unsigned long long est_fit = SimAPI_EstimateVram(two, vis, 0, 1);
    two.generalSettings.activeDomainsMaxCount = fit_two + 1;
    const unsigned long long est_over = SimAPI_EstimateVram(two, vis, 0, 1);
    std::cout << "  estimate at the fit: " << gb(est_fit) << " GB; one slot more: " << gb(est_over) << " GB" << std::endl;
    expect("the fit is inside the budget", est_fit <= budget);
    expect("one slot more is outside the budget", est_over > budget);
    expect("no budget fits nothing", SimAPI_GetMaxActiveDomains(two, vis, 0, 1, 0) == 0);

    // ---- B: the init refusal ----
    SECTION("init refusal");
    const unsigned long long held_before = held_now();
    SimAPI_SetVramBudget(budget);
    expect("the budget reads back", SimAPI_GetVramBudget() == budget);
    two.generalSettings.activeDomainsMaxCount = 8192;
    SimAPI_ClearLastError();
    const bool refused = !SimAPI_Initialize(two);
    const std::string refusal = last_error();
    std::cout << "  refusal: " << refusal << std::endl;
    expect("8192 x 2 is refused under 3 GB", refused);
    expect("the error names the budget", refusal.find("VRAM budget") != std::string::npos);
    expect("the error names the capacity that fits",
           refusal.find("that fits: " + std::to_string(SimAPI_GetMaxActiveDomains(two, vis, 0, 0, budget))) != std::string::npos);
    expect("a refused init leaves no device memory behind", held_now() == held_before);
    if (!refused) SimAPI_Shutdown();

    // ---- C: a world sized by the budget stays under it ----
    SECTION("a budget-sized world stays under the budget");
    two.generalSettings.activeDomainsMaxCount = fit_two;
    SimAPI_ClearLastError();
    if (!SimAPI_Initialize(two)) {
        std::cerr << "  Initialize failed: " << last_error() << std::endl;
        SimAPI_SetVramBudget(0);
        return false;
    }
    const unsigned long long est_headless = SimAPI_EstimateVram(two, vis, 0, 0);
    const unsigned long long held_init = held_now();
    std::cout << "  after init: holds " << gb(held_init) << " GB; headless estimate " << gb(est_headless) << " GB" << std::endl;
    expect("after init the library holds less than the headless estimate", held_init <= est_headless);

    UnityRenderSettings render{};   // snapshot-only graphics
    if (!SimAPI_RegisterUnityRender(render, vis)) {
        std::cerr << "  RegisterUnityRender failed: " << last_error() << std::endl;
        SimAPI_Shutdown(); SimAPI_SetVramBudget(0);
        return false;
    }

    // The largest square view the capacity allows, then pans by fractions of a
    // region so the active rect crosses page boundaries at different offsets.
    const int side = static_cast<int>(std::floor(std::sqrt(static_cast<double>(fit_two)))) - 2;
    const double view = side * DOMAIN_SIZE;
    const double region = 16.0 * DOMAIN_SIZE;
    auto fly = [&](const double x, const double y) {
        SimAPI_UpdateCamera(x, y, view, view);
        for (int i = 0; i < 6; ++i) SimAPI_Update();
    };
    const double pans[][2] = {
        { 0.0, 0.0 }, { 0.47 * region, 0.0 }, { 0.47 * region, 0.53 * region },
        { 0.97 * region, 0.97 * region }, { -0.51 * region, 0.26 * region }, { 0.0, 0.0 },
    };
    for (const auto& pan : pans) fly(pan[0], pan[1]);
    cudaDeviceSynchronize();
    expect("no CUDA error after the pans", cudaGetLastError() == cudaSuccess);

    const unsigned long long held_pans = held_now();
    const unsigned long long peak_pans = peak_now();
    std::cout << "  view " << side << "x" << side << " domains, pans: holds " << gb(held_pans)
              << " GB, peak " << gb(peak_pans) << " GB; estimate " << gb(est_fit)
              << " GB; budget " << gb(budget) << " GB" << std::endl;
    expect("content pages were allocated on demand", held_pans > held_init);
    expect("pans: the peak stays under the estimate", peak_pans <= est_fit);
    expect("pans: the peak stays under the budget", peak_pans <= budget);

    // KNOWN LIMIT (reported, not gated): camera JUMPS. An evicted batch is
    // freed only when the NEXT eviction is launched (SpatialPageManager::
    // launch_eviction_save -> finish_saving_batch), so after a jump the old
    // set lingers next to the new one, and jumps in quick succession stack a
    // third set (new pages + the batch still pending + the batch being
    // saved). The estimate covers continuous motion (the pans above); the
    // fix for jumps belongs to the page manager - free an evicted batch as
    // soon as its save is joined - not to the estimate.
    fly(40.0 * region, 40.0 * region);
    cudaDeviceSynchronize();
    const unsigned long long peak_jump = peak_now();
    std::cout << "  [info] one jump: holds " << gb(held_now()) << " GB, peak " << gb(peak_jump)
              << " GB (" << (peak_jump > budget ? "OVER" : "under") << " the budget)" << std::endl;
    fly(-40.0 * region, 12.0 * region);
    fly(0.0, 0.0);
    cudaDeviceSynchronize();
    expect("no CUDA error after the jumps", cudaGetLastError() == cudaSuccess);
    const unsigned long long peak_storm = peak_now();
    std::cout << "  [info] three jumps in a row: holds " << gb(held_now()) << " GB, peak " << gb(peak_storm)
              << " GB (" << (peak_storm > budget ? "OVER" : "under") << " the budget)" << std::endl;
    SimAPI_Shutdown();
    expect("shutdown returns the device memory", held_now() == held_before);

    // ---- D: the graphics-step refusal ----
    SECTION("graphics-step refusal");
    const SimVisualSettings big_vis{ 2.0f, 8192, 1 };
    two.generalSettings.activeDomainsMaxCount = 64;
    const unsigned long long tight = SimAPI_EstimateVram(two, big_vis, 0, 0) + 16 * MB;
    SimAPI_SetVramBudget(tight);
    SimAPI_ClearLastError();
    if (!SimAPI_Initialize(two)) {
        std::cerr << "  Initialize failed: " << last_error() << std::endl;
        SimAPI_SetVramBudget(0);
        return false;
    }
    SimAPI_ClearLastError();
    const bool vis_refused = !SimAPI_RegisterUnityRender(render, big_vis);
    const std::string vis_refusal = last_error();
    std::cout << "  refusal: " << vis_refusal << std::endl;
    expect("a snapshot stack past the budget is refused", vis_refused);
    expect("the error names the snapshot stack", vis_refusal.find("snapshot stack") != std::string::npos);
    SimAPI_Shutdown();
    SimAPI_SetVramBudget(0);

    harness::summary();
    std::cout << "  RESULT: " << (ok ? "PASS" : "FAIL") << std::endl;
    return ok;
}
