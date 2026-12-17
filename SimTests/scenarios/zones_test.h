#pragma once

// Feed / sink zones gates (docs/feed_sink_zones_plan.md): reject matrix, fill +
// the birth-clearance invariant, mixture, velocity, throughput, steady flow
// ledger, sink filters + floor, skin / layer / capacity, bond world, buffer
// temperature, pause invariance, determinism x2, save/load, dormancy.
// Returns the harness exit code (0 = all gates green).
int RunZones();
