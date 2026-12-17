#pragma once

// Variant Г patch P4 — the physics gate scenes (the compact core):
// crystallization by slow cooling through the liq window (the freeze-stand
// comparison gate: bonds/molecule ≥ 1.06 — differential detachment must
// beat the frozen-defect toy), and the «закалка в пыль» rate threshold
// (a hard quench captures FEWER bonds than the slow cool — the named
// regime). Returns 0 on success.
int RunBondPhys();
