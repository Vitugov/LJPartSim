#pragma once

// Bond rupture gate (docs/bond_dynamics_plan.md §B4): a drifting lattice with
// rupture ON loses EXACTLY the pairs the canonical-frame formula predicts
// (2σ forced cut), mirror-symmetrically, deterministically. Returns 0 on
// success (harness exit code).
int RunBondRupture();
