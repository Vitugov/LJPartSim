#pragma once

// Two-layer simulation test (SimTests dispatch lives in kernel.cu):
//   twolayer [soakSecs=60] — physical-invariant scenes for the back-layer
//     simulation + the layer-aware API:
//       A. reject matrix: all 7 layer methods reject layer 1 in a one-layer
//          world and layer 2 always; layer 0 (+1 in two-layer) accepted.
//       B. temperature independence: a hot thermostat on one layer heats that
//          layer and leaves the other cold (get_domain_temperatures per layer).
//       C. reaction unit-pair in the BACK layer fuses exactly once (layer-aware
//          DebugDumpMolecules), front stays empty — parallel universes.
//       D. self-gravity acts on both layers: two clouds contract independently.
//       E. save/load round-trip of a two-layer world: both layers' content is
//          restored and the back layer keeps simulating after Load.
//       F. dormancy: a one-layer world rejects every back access.
//       G. soak >= soakSecs wall-clock on a populated two-layer world (clean).
//       H. perf: wall-clock/update, two-layer vs one-layer at the same front
//          density (reported, not gated).
int RunTwoLayerTest(int soakSecs);
