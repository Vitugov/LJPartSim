#pragma once

// Stress scenarios (SimTests dispatch lives in main.cpp):
//   stress <type> <seconds> — max-density flow-down + gravity compression
//     pile-up; watch simulation.log for VERLET_READ_OOB / CAP_OVERFLOW.
//   corner <heightDomains> [secs] [widthDomains] [type] — bottom-right corner
//     compression (max density + speed, dir 315, g=-1).
// RunStressTest and RunWaterFlowBugRepro currently have no command of their
// own (kept from kernel.cu as recompile-and-call scenarios).

// Camera behaviour for the timed run:
//   Calm   — camera fixed: no pan, no zoom. UpdateCamera early-exits (no delta),
//            so the loop measures the PURE simulation cost (steady state).
//   Stress — continuous zoom wave (+ optional pan) churns the active domain set
//            every iteration. Worst-case stress on storage paging / barriers.
enum class CameraMode {
    Calm,
    Stress
};

void RunStressTest(
    int durationSeconds,
    double cameraWorldX,
    double cameraWorldY,
    double viewportWidth,
    double viewportHeight,
    double moveStep,
    CameraMode cameraMode);

void RunCompressionStress(const char* name, int type, double vwW, double vwH, int durationSeconds = 180);

void RunCornerCompressionStress(int type, int widthDomains, int heightDomains, int durationSeconds);

bool RunWaterFlowBugRepro();
