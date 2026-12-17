#pragma once

// Energymeter smoke (docs/energy_meter_design.md §10.1):
//   1. observer invisibility — trajectories with/without the meter are
//      bit-exact (LMOL dump compare on the determinism scene);
//   2. file contract — header + one W record per measured update; M/P columns
//      live (kinetics/e_buf/u_ext/u_lj), flow zero until step 4;
//   3. e_buf cross-check — the file column equals the CPU integer sum of the
//      seeded e_int from the dump EXACTLY (native 2^-7 quanta both sides);
//   4. reproducibility — meter files of two identical runs match byte-for-byte;
//   5. u_lj analytic micro-scene — a static pair at the LJ minimum books the
//      truncated-SHIFTED potential within a tight analytic band;
//   6. balance sanity — a coarse energy_drift_gate over the smoke window;
//   7. de_rules/n_events — an E1 fusion scene cross-checked against the
//      catalog deltaE and the committed collision counter.
// Returns 0 on pass (harness summary).
int RunEnergymeterTest();

// NVE calibration/nightly driver (design §10.2): a scene metered at stride 1
// for `updates`; decodes the meter file into test_out/energymeter_nve[_scene]
// .csv (E_total(t) + components incl. u_grav/u_coulomb) and prints the
// end-to-end drift + the post-warmup tail drift. Scenes: "plain" (the
// determinism scene, v1 gate), "grav" (self-gravitating gas, v1.5), "coulomb"
// (mixed ion gas — the plateau-step noise class, v1.5). Returns 0 on success
// (produces data, passes no verdict).
int RunEnergymeterNve(int updates, const char* scene);

// Diagnostic probe of the condensation runaway (owner 2026-07-16): the
// UNSTABLE Propane fill (substances.json type 1 at 0.5/1.0, plain pipeline,
// no fields) stepped with periodic molecule dumps + host analysis — max
// molecules/domain vs the Dom site cap, min pair distance, deep-overlap
// counts, max speed vs VELOCITY_LIMIT, KE. Hunts the heating mechanism
// (structure-cap truncation vs integration stiffness). Returns 0.
int RunEnergymeterMelt(int updates, int fill_type);
