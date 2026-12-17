#pragma once

// E3 (energy design §7): ledger / thermometer / relaxation-time / matched-rate
// observability scenario for the internal-energy buffers. Returns 0 on PASS.
// smoke_only = the SMOKE_SET subset: leg A (exact integer ledger) + leg E
// (seam bit-identity tripwire of the X1 axis grouping); the measurement legs
// B/C/D stay manual/nightly.
int RunEnergyLedger(bool smoke_only = false);
