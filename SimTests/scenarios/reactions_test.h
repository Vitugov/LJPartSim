#pragma once

// F13 reactions test modes (SimTests dispatch lives in kernel.cu):
//   reactval  — validator negative matrix (one bad document per violation
//               class) + positive Set/Get round-trip.
//   reactions — directed unit scenes: single-pair fusion with exact momentum,
//               conflict triple -> exactly one event, straddling seam pair ->
//               exactly one event, impact fission with momentum check,
//               stochastic-rate half-life sanity + determinism re-run.
//   combust [updates] — step-6 scenes: premixed combustion front (Ea/P
//               monotonicity 3-point sweep) + explosive-crystal chain
//               reaction with the capacity-drop signal demo.
int RunReactionValidatorMatrix();
int RunReactionUnitScenes();
int RunCombustionScenes(int updates);
