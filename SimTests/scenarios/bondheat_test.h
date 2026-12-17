#pragma once

// bondheat — the Б′ BAND PASSPORT (Ф6 rework): a hard quench of a
// bond-capable gas at the κ_exo floor catalog, per-molecule time-in-band
// (the cap guarantee >= N_MIN) + n_b at the band exit (>= z/R = 4) + closed
// NVE + shortfall ≡ 0; raw series to test_out/ CSV (tools/bandpass_report.py
// renders npz + plot). The quench-mode sweep (N_MIN 60/1, BAND 0) re-runs
// this command on one-constant rebuilds. NOT in the smoke set
// (nightly-class: >= min_seconds wall-clock).
int RunBondHeat(int min_seconds);

// k-sweep on the S1 standing-lattice rig (owner order 2026-07-22): class-B
// catalog with eps_B varied ×3 per leg, everything else fixed — the pump-rate
// curve vs bond stiffness discriminates the noise channel (flat = saturated
// accel-quant class; ~linear = store-quantization kicks; ~quadratic = force
// evaluated on the int16 lj_pos_t window grid, deltaF ≈ k·deltaR).
int RunBondHeatKSweep(int min_seconds);

// Formation-ON passport on the directive-normal catalog (owner order
// 2026-07-22): F1 parked-lattice null (zero churn below the window), F2
// mid-window conveyor ON/OFF twins (churn + buffer charging vs thermostat
// work), F3 gentle cementation sweep (bonds/molecule + the recalescence-fed
// shortfall + closure). The main bondheat stands run formation OFF — this is
// the other injector's own passport.
int RunBondHeatFormOn(int min_seconds);
