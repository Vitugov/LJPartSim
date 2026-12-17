#pragma once

// Bond formation gate (docs/bond_dynamics_plan.md §C5): a bond-capable gas
// (tags, no bonds) + energy buffers + an F5 cooling zone -> condensation ->
// bonds FORM through the §0 gate cascade; then the combined B+C cycle (reheat
// -> ruptures). Necessary-condition CPU checks + the nonzero-liq value gate +
// mirror symmetry. Returns 0 on success (harness exit code).
int RunBondFormation();
