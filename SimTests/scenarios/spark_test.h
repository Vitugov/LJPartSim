#pragma once

// Spark plug gates (docs/spark_plug_plan.md §6): reject matrix, deposit +
// ledger, seam, pulse, ignition, determinism x2, save/load, pause invariance.
// Returns the harness exit code (0 = all gates green).
int RunSpark();
