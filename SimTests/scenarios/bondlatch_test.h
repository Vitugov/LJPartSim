#pragma once

// Bond latch stationarity gate (schema Б′ Ф4, plan §6 line 4): a bonded hex
// solid with e_int seeded mid-window (on the RAMP, below the band base) and
// EVERY external energy door closed (β sub-quantum, no zones, formation off)
// must transit ONCE and FREEZE — liq and e_int byte-identical across 20
// updates ("the front does not buzz"), at St ≈ 4 / 15 / 74 (the Ф5 ramp
// span); plus in-process determinism ×2 per leg. Returns 0 on success
// (harness exit code).
int RunBondLatch();
