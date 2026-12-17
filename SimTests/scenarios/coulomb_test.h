#pragma once

// F12 Coulomb test modes (SimTests dispatch lives in kernel.cu):
//   coulomb  — directed tests: (1) opposite-ion pair force vs the analytic
//              capped/switched law (pair zone, LJ off); (2) dipole force +
//              torque from the grid tier vs the host-recomputed discrete
//              convolution; (3) opposite ions bind into a stable dimer with
//              LJ on (the cap + clamps keep it stable).
//   coulombbudget [nmol] [updates] — G10: all-ion scene vs the same scene
//              with an uncharged twin catalog, end-to-end wall-clock ratio
//              (budget <= 2x).
int RunCoulombDirected();
int RunCoulombBudget(int nmol, int updates);
int RunLJTwin(int nmol, int updates);
int RunIonProfile(int nmol, int updates, int coulomb_on);
