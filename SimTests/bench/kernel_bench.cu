// ============================================================================
// kernel_bench.cu — isolated kernel-benchmark driver.
// Specification: docs/kernel_bench_spec.md.
//
// One fixed run: init (fixed scenario) -> fill -> warmup (profiler OFF) ->
// cudaProfilerStart -> ONE SimAPI_Update -> cudaProfilerStop. All pipeline
// kernels launch inside that single Update; ncu picks the target by name/NVTX.
// Performance is read from the resulting .ncu-rep (Duration), never timed here.
// ============================================================================

#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <cuda_runtime.h>
#include <cuda_profiler_api.h>
#include <nvml.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "kernel_bench.h"

using namespace particle_craft::core::shared;

namespace {

// ----------------------------------------------------------------------------
// Bench-wide constants (see docs/kernel_bench_spec.md §4, §6).
// ----------------------------------------------------------------------------
constexpr unsigned TARGET_GPU_CLOCK_MHZ = 1800;        // externally locked (nvidia-smi -lgc)
constexpr unsigned CLOCK_TOLERANCE_MHZ  = 1;           // clocks quantize ~15 MHz; 1800 is a valid bin
constexpr int      TARGET_SITES_AT_MAX  = 1000000;     // LJ sites at density = 1.0
constexpr float    TEMPERATURE_FACTOR   = 5.0f;
constexpr float    GRAVITY              = 0.0f;
constexpr int      WARMUP_STEPS         = 50;          // profiler OFF; measure step 50
constexpr unsigned BENCH_FILL_SEED      = 0x9E3779B9u; // fixed nonzero -> deterministic initial fill
constexpr double   DOMAIN_SIZE          = 75.0;        // domain edge (units); viewport snaps to a multiple

struct Substance {
    const char* name;
    int         type;          // substance id in substances.json
    int         sitesPerMol;   // LJ sites per molecule
};

// F10: the library takes the catalog as one JSON string; file reading is the
// client's job (same shim as kernel.cu's load_substances_file).
bool loadSubstancesFile(const char* path) {
    std::ifstream file(path, std::ios::binary);
    if (!file.is_open()) {
        std::cerr << "  loadSubstancesFile: cannot open " << path << std::endl;
        return false;
    }
    std::stringstream buffer;
    buffer << file.rdbuf();
    const std::string text = buffer.str();
    return SimAPI_SetSubstances(text.c_str()) != 0;
}

bool resolveSubstance(const std::string& key, Substance& out) {
    if (key == "water")   { out = { "water",   3, 1 }; return true; }   // single-site
    if (key == "benzene") { out = { "benzene", 5, 6 }; return true; }   // 6 sites
    return false;
}

// ----------------------------------------------------------------------------
// NVML clock gate (§4). Returns the current SM clock in MHz, or 0 on failure.
// ----------------------------------------------------------------------------
unsigned querySmClockMHz() {
    nvmlReturn_t r = nvmlInit_v2();
    if (r != NVML_SUCCESS) {
        std::cerr << "  NVML init failed: " << nvmlErrorString(r) << std::endl;
        return 0;
    }
    nvmlDevice_t dev{};
    unsigned sm = 0;
    r = nvmlDeviceGetHandleByIndex_v2(0, &dev);   // device 0
    if (r == NVML_SUCCESS) r = nvmlDeviceGetClockInfo(dev, NVML_CLOCK_SM, &sm);
    nvmlShutdown();
    if (r != NVML_SUCCESS) {
        std::cerr << "  NVML clock query failed: " << nvmlErrorString(r) << std::endl;
        return 0;
    }
    return sm;
}

// Validates the SM clock is locked at the target; the gate is a safety net
// against forgetting `nvidia-smi -lgc`. Returns false (caller must abort the run)
// when the clock is outside the band or NVML is unavailable.
bool assertClockLocked(const char* where) {
    const unsigned sm = querySmClockMHz();
    if (sm == 0) {
        std::cerr << "  [clock-gate " << where << "] NVML unavailable -> cannot validate clock" << std::endl;
        return false;
    }
    const unsigned lo = TARGET_GPU_CLOCK_MHZ - CLOCK_TOLERANCE_MHZ;
    const unsigned hi = TARGET_GPU_CLOCK_MHZ + CLOCK_TOLERANCE_MHZ;
    std::cout << "  [clock-gate " << where << "] SM clock = " << sm << " MHz (target "
              << TARGET_GPU_CLOCK_MHZ << " +-" << CLOCK_TOLERANCE_MHZ << ")" << std::endl;
    if (sm < lo || sm > hi) {
        std::cerr << "  FATAL: GPU SM clock " << sm << " MHz is outside the locked band.\n"
                  << "         Lock it first, e.g.:  nvidia-smi -lgc " << TARGET_GPU_CLOCK_MHZ << std::endl;
        return false;
    }
    return true;
}

// ----------------------------------------------------------------------------
// Scenario math (§6.1). Per-substance square viewport sized for ~TARGET_SITES_AT_MAX
// LJ sites at density 1.0, snapped to a whole number of domains. Independent of the
// density knob, so the domain grid is constant across a density sweep.
// Returns the viewport edge (units); fills rhoMaxOut. Returns <=0 on failure.
// ----------------------------------------------------------------------------
double computeViewport(const Substance& s, double& rhoMaxOut) {
    // Throwaway probe init to read this substance's hex spacing -> rho_max.
    double rhoMax = -1.0;
    UniformFillStrategyParameters probe{ s.type, 0.001f, 0.0f, BENCH_FILL_SEED };
    const auto gen = createWorldGenSettings(probe);
    SimPhysicsSettings phys{}; phys.gravity = GRAVITY;
    SimVisualSettings  vis{ 2.0f, 8192, 1 };
    SimSettings settings{ phys, gen, { 0, 1, 8192 } };
    if (SimAPI_Initialize(settings)) {
        rhoMax = SimAPI_GetMaxFillDensity(s.type);   // effective max fill density (capped by FILL_DENSITY_LIMIT)
        SimAPI_Shutdown();
    }
    rhoMaxOut = rhoMax;
    if (rhoMax <= 0.0) return -1.0;

    const double molN_at_max = (double)TARGET_SITES_AT_MAX / (double)s.sitesPerMol;
    const double area        = molN_at_max / rhoMax;
    const double vw_raw      = std::sqrt(area);
    const int    n_side      = std::max(1, (int)std::llround(vw_raw / DOMAIN_SIZE));
    return (double)n_side * DOMAIN_SIZE;   // snapped to whole domains
}

} // namespace

// ============================================================================
// Bench entry point. Return codes: 0 ok, 2 bad args, 3 clock gate, 4 init/setup,
// 5 CUDA error.
// ============================================================================
int RunKernelBench(const std::string& substanceKey, double density) {
    Substance s{};
    if (!resolveSubstance(substanceKey, s)) {
        std::cerr << "Unknown substance '" << substanceKey << "' (expected water|benzene)" << std::endl;
        return 2;
    }
    if (density <= 0.0 || density > 1.0) {
        std::cerr << "Density " << density << " out of range (0..1]" << std::endl;
        return 2;
    }

    std::cout << "\n=== Kernel Bench [" << s.name << " d=" << std::fixed << std::setprecision(2)
              << density << "] ===" << std::endl;

    // Clock gate #1 — at startup (before any heavy work).
    if (!assertClockLocked("startup")) return 3;

    if (!loadSubstancesFile("substances.json")) {
        std::cerr << "  SetSubstances failed" << std::endl;
        return 4;
    }

    double rhoMax = -1.0;
    const double vw = computeViewport(s, rhoMax);
    if (vw <= 0.0) {
        std::cerr << "  bad spacing / viewport for " << s.name << std::endl;
        return 4;
    }
    const double rho = density * rhoMax;
    std::cout << "  rho_max=" << std::setprecision(5) << rhoMax << " rho=" << rho
              << " viewport=" << (int)vw << "^2 (" << (int)(vw / DOMAIN_SIZE) << "^2 domains)"
              << " seed=0x" << std::hex << BENCH_FILL_SEED << std::dec << std::endl;

    // Real scenario init (fixed seed -> deterministic initial state, §5).
    // `density` is the 0..1 knob = densityFactor (fraction of close-pack).
    UniformFillStrategyParameters up{ s.type, (float)density, TEMPERATURE_FACTOR, BENCH_FILL_SEED };
    const auto gen = createWorldGenSettings(up);
    SimPhysicsSettings phys{}; phys.gravity = GRAVITY;
    SimVisualSettings  vis{ 2.0f, 8192, 1 };
    SimSettings settings{ phys, gen, { 0, 1, 8192 } };
    if (!SimAPI_Initialize(settings)) {
        std::cerr << "  Initialize failed" << std::endl;
        return 4;
    }

    const int filled = SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
    cudaDeviceSynchronize();
    std::cout << "  filled molecules=" << filled << " (~" << ((long long)filled * s.sitesPerMol)
              << " LJ sites)" << std::endl;

    // Warmup with the profiler OFF (reach the thermalized step-50 state).
    cudaProfilerStop();
    for (int i = 0; i < WARMUP_STEPS; ++i) SimAPI_Update();
    cudaDeviceSynchronize();
    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "  CUDA error during warmup: " << cudaGetErrorString(e) << std::endl;
        SimAPI_Shutdown();
        return 5;
    }

    // Clock gate #2 — right before the measured region (catch a lock that dropped).
    if (!assertClockLocked("pre-region")) {
        SimAPI_Shutdown();
        return 3;
    }

    // ---- Measured region: exactly ONE Update. ncu selects the kernel. ----
    cudaProfilerStart();
    SimAPI_Update();
    cudaProfilerStop();
    cudaDeviceSynchronize();

    if (cudaError_t e = cudaGetLastError(); e != cudaSuccess) {
        std::cerr << "  CUDA error in profiled region: " << cudaGetErrorString(e) << std::endl;
        SimAPI_Shutdown();
        return 5;
    }

    arm_exit_watchdog(0);   // NCU exit-hang guard: teardown is bounded from here
    SimAPI_Shutdown();
    std::cout << "  Bench region complete." << std::endl;
    return 0;
}
