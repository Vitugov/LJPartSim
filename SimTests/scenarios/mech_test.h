#pragma once

// Mech objects test (dispatched from the main.cpp Command table):
//   mech [soakSecs=60] — tunnel / axis / pin scenes. Grows with the mech
//   implementation steps; currently:
//     A. reject matrix: one-layer world rejects all 4 mech exports (sticky
//        error); two-layer world rejects oversize tunnel rects, out-of-active
//        placements, bad type ids, unknown remove ids; registry caps hit
//        loudly (0) and free slots are reusable after removal.
//     B. persistence: mech.json travels with save; after Load the objects
//        exist (remove by known id succeeds exactly once) and the id counter
//        continues past the loaded maximum.
//     C. twins + rebind: AddAxis/AddPin spawn one twin per layer (bit-identical
//        pairs); the twins survive 20 updates, a camera pan away + back
//        (page-out -> dormant -> page-in -> rebind), and a save/load round
//        trip — molecule counts and cross-layer bit-identity assert it.
//     D/E. axis/pin physics (coupling, pinning, domain crossing);
//     E2. open-boundary death; F. reaction decay + protected twin; G. owner
//     removal; H/I. tunnel equalization + hot/cold; J. soak + perf.
//   mechsoak [secs] — scene J only (the compute-sanitizer target).
int RunMechTest(int soakSecs, bool soakOnly = false);

// Mech BIT FIXTURE (`mech fixture <tag>`): one fixed two-layer scene —
// axis + pin + aperture (tunnel) + gas in both layers, a fixed number of
// updates, then a molecule dump per layer into test_out/<tag>_{0,1}.bin plus
// an FNV digest on stdout. The scene advances physics ONLY through
// SimAPI_Update (the settle polls do not step), so two runs of the SAME
// binary — and of two binaries that are physically equivalent — produce
// byte-identical dumps. Used as the mech v2 step-1 gate: a pure data
// refactor must not move a single bit. `mode`: 0 = plain, 1 = a live THETA
// regulator on the axis, 2 = the same plus a MOBILE portal (a driven
// single-payload carrier with an aperture) — the determinism gate of the
// paths whose host coverage is resolved from the ASYNC mirror pose.
int RunMechFixture(const char* tag, int mode = 0);
