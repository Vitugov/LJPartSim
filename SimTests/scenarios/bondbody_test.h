#pragma once

#include <vector>

// bondbody — Б′ gameplay stand #1 (owner protocol 2026-07-27): the CLEAN
// three-phase ideal-crystal experiment at c = 10, R = 3. Phase 1: spawn HOT
// (uniform DebugSeedEInt well above the window — no upward transit, no
// heat-up weld, no wall welds). Phase 2: fast descend + HOLD in the ordering
// band (t_high < T̄_buf < LJ crystallization) — the hold duration is the
// experiment's ONLY knob (the ladder passed in `holds`). Phase 3: fast cool
// through the window (~1000 upd) + park. REPORT stand: loose sanity + the
// clean-hold invariant (no stable bonds above t_high) + shortfall == 0; raw
// series to test_out/ CSV (tools/bondbody_report.py renders npz + maps).
// NOT in the smoke set.
int RunBondBody(const std::vector<int>& holds);

// The energy / self-heating passport (owner order 2026-07-27): three SHORT
// metered NVE legs on the standard-protocol body — cold g=-1 (flagship),
// cold g=0 (load discriminator + clean closure), mid-window g=-1 (live
// fade/formation equilibrium). Rates extrapolated to an hour at 100 upd/s
// as an upper-bound estimate.
int RunBondBodyDrift(int nveUpdates);

// The hot-hold buffer-pump discriminator rig (c = 25): zone target/coupling,
// hold length, an optional thermostat-OFF NVE tail (the thermostat-source
// fork), top cut (free-surface fork), gravity. The poll traces both the
// buffer side (T̄_buf) and the kinetic side (mean ½m|v|², mean |v|).
int RunBondBodyPump(double target, double coupling, int holdUpdates,
                    int nveUpdates, int doCut, float gravityY);
