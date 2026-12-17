#pragma once

// E5 (energy design §8): auto-calibration of the thermal fission channel —
// fit (K_T, K_P) so the buffers-ON self-decay rate reproduces the legacy
// impact-channel rate at two temperature points; report the deviation at a
// mid point. Returns 0 on PASS (fit converged + fit-point verification);
// the match tolerance itself is the owner's acceptance call (reported).
int RunFissionCal();
