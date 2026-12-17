#pragma once

// bonddrift — NVE drift of a SPAWNED bond solid vs the stiffness budget
// (owner order 2026-07-29). The engine question behind it: can the
// construction material carry eps_B = 2000..10000? The validator's plank
// (PAIR_STIFFNESS_BUDGET, pair-stand calibrated) says yes for m=12/sigma=3 —
// this stand measures what the plank cannot: the LATTICE drift (hex
// coordination lifts the top phonon mode ~x2 over the pair) on a body born
// through SimAPI_SpawnMolecules(autoBonds) — the solid-authoring S2 path.
//
// Legs: eps_B ladder {480, 2000, 4186, 10000, 16700} on the steel catalog
// (m 12 / sigma 3 / alpha_bar 6 / c 10 / window {1000,1500}) x two thermal
// excitations, plus the m=1 FULL-SCALING control (eps_B, eps_M, c all /12 —
// same trajectories by a=F/m invariance): fractional drift equality tests
// whether the drift is physical (integrator, scales) or a fixed-point
// quantization pump (does not scale). 2500 metered updates per leg (owner:
// linear interpolation from there); raw meter files stay in test_out/.
// NOT in the smoke set (research stand).
// filter: comma-separated tag substrings — a leg runs iff its tag contains
// any of them; nullptr = all legs (owner 2026-08-05: long windows on subsets).
int RunBondDrift(int updates, const char* filter = nullptr);
