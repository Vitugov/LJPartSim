#pragma once

// Shared helpers for SimTests scenarios, extracted from kernel.cu (P0.1).
// Host-only surface (the .cu TU calls the CUDA runtime and SimAPI internally).

#include <cstdint>
#include <vector>

// Prints "Running on <GPU>, CC x.y" + the build stamp.
void print_device_banner();

// F10: the library takes the catalog as ONE JSON string (SimAPI_SetSubstances);
// reading files is the client's job. Test-side shim: read the file, set it.
bool load_substances_file(const char* path);

// Density factor for the register-probe measurement: push toward real hex-max
// (occupancy effects are sharper at top density than at 0.8x).
inline constexpr double RHO_FACTOR = 0.95;

// ============================================================================
// Accel-dump load/compare (the `cmp` core + the LJ-fuse golden A/B gate).
// Dump format must match WorldSimulationManager::debugDumpLJAccel:
// [magic i32][version i32][domains i32], then per domain
// [count u32][count*ax f32][count*ay f32][count*ang f32].
// ============================================================================
struct AccelDump {
    int32_t domains = 0;
    std::vector<uint32_t> counts;     // per domain
    std::vector<float> ax, ay, ang;   // concatenated across domains, in domain order
    uint64_t total = 0;
};

bool loadAccelDump(const char* path, AccelDump& out);

// Compares two dumps; returns false if structurally mismatched or over gate.
//
// torque_aware: when true (LJ-fuse golden A/B and self-variance checks), the
// angular component gets its OWN, looser acceptance criterion (see the gate
// block in the implementation). When false (the `cmp` bit-exact register-probe
// gate), all three components share the single tight rel_tol, preserving the
// strict behavior.
bool compareAccelDumps(const AccelDump& A, const AccelDump& B,
                       double rel_tol, const char* label,
                       bool torque_aware = false);

// NCU-hang guard (qa_determinism_progress deferred ledger, item 1): under
// Nsight Compute injection a SimTests child could fail to exit after its
// scenario completed — a zombie holding GPU memory (observed hard 2026-07-04..05,
// not reproducible 2026-07-07; root cause never caught in a debugger). Profiling
// scenarios arm this watchdog once all profiling output/artifacts are flushed:
// if the process is still alive `seconds` later, a detached thread reports on
// stderr and TerminateProcess()es with `exit_code` — no CRT/static-dtor/DLL-detach
// teardown, which is exactly the machinery the injection layer can deadlock.
// On a normal exit the sleeping thread just dies with the process. Idempotent:
// only the first arm counts.
void arm_exit_watchdog(int exit_code, int seconds = 120);

// Activate a const-active zone WITHOUT ticking: the owner's paused loop applies
// camera and zone rebuilds by itself; a make_step spent on a not-yet-valid
// world does not advance the update counters, so ticking here would make their
// start values race-dependent and break run-to-run determinism (F13-R9).
// Polls via the (non-ticking) molecule dump until the active count reaches
// want_domains. Zone rect = size x size domains starting at grid (min_dom, min_dom).
bool activate_zone_no_tick(int min_dom, int size, int want_domains);
