#pragma once

// F11 self-gravity test modes (SimTests dispatch lives in kernel.cu):
//   selfgrav                      — Gravity-1 smoke: two-cluster attraction
//                                   (LJ off, clean gravity signal) + G=0
//                                   control (no drift).
//   collapse [p] [nmol] [updates] — Gravity-2 prototype (§4.1): rotating
//                                   dilute cloud; prints ΔP/ΔL/inertia
//                                   metrics per interval. Owner runs p=1 and
//                                   p=2 and picks the default BY LOOK (G8).
//   gravmeasure [updates]         — F11-R7/R8: |ΔP| and |ΔL/L| over the
//                                   gravity-only collapse run (LJ off).
//   gravrms [n]                   — F11-R9: RMS force error of the module
//                                   (grid + COM tier) vs exact pairwise on a
//                                   frozen random configuration.
int RunSelfGravitySmoke();
int RunCollapsePrototype(int law_p, int nmol, int updates, int cells_per_domain);
int RunGravityMeasure(int updates);
int RunGravityRms(int n, int cells_per_domain);
