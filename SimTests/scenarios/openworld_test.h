#pragma once

// Open-boundary mode test (SimTests dispatch lives in kernel.cu):
//   openworld [soakSecs=60] [updatesCap=0]
// Const-active island in an EMPTY world; a stationary center blob + movers
// with outward velocities near every edge. Assertions are PHYSICAL, not
// bitwise (slot order is not run-reproducible):
//   open   — total molecule count decreases and stabilizes; NO
//            MOL_LEAVE_NO_RECEIVER / CAP_OVERFLOW_LEAVE_LIST in the log;
//            Save/Load round-trips openBoundary=1 and the loaded instance
//            still vanishes boundary leavers.
//   closed — control run of the SAME scene: the count stays constant (movers
//            freeze in the skin) + the in-process LJ self-variance gate
//            (DebugPrepareLJ once -> DebugRunLJAndDump twice -> bit-compare).
// updatesCap > 0 = bounded make_step soak (compute-sanitizer mode; the
// wall-clock soak requirement is skipped).
int RunOpenWorldTest(int soakSecs, int updatesCap);

// Diagnostic: 3-molecule trace near the zone's west edge in both modes
// (positions printed per update window).
int RunOpenWorldProbe();
