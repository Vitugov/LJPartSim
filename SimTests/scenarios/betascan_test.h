#pragma once

// beta-scan — the numerical-heating audit of the exchange machinery (X1/X2).
// Measures the slope of the FULL ledger Σ(T + V + E_int) vs exchangeBeta on a
// self-equilibrated single-site LJ-ON scene (V = host mirror of the engine
// pair force law). Decomposition: the energy-OFF point = integrator +
// non-exchange baseline; the beta-linear part = first-order impulse pump
// (curable by a synchronized frame); curvature in beta = second-order
// residual. Measurement scenario (the fissioncal pattern): sanity gates only,
// the numbers are the product; raw curves persist to test_out/betascan_*.csv.
// Returns 0 on PASS.
int RunBetaScan(int measure_updates = 4000, int narrow = 0);

// `betascan c` — the catalog-v3 per-species c stand (У3, catalog v3 plan §7):
// (1) the f(c) curve on singles c ∈ {0.5, 3, 6} — stationary buffer share
// E/(T+E) vs the ideal c/(2+c); (2) the MIXED scene c = 0.5 × 6 (checkerboard
// spawn, thermostat OFF, exchange ON): per-species kinetic temperatures must
// CONVERGE while the per-molecule buffer means split as c_A : c_B —
// ⟨e⟩_low/⟨e⟩_high → 0.5/6 = 1/12 (the OLD global-c convention would give 1 —
// the gate separates the conventions by an order of magnitude). Raw series
// persist to test_out/cscan_*.csv. Returns 0 on PASS.
// time_scale multiplies BOTH the equilibration and the measurement window
// (the finite-time-vs-rectification discriminator: a finite-time bias must
// shrink with scale, a floor-induced one must not).
int RunCScan(int time_scale = 1);
