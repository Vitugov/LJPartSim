#pragma once

// Demo scenes — frame recorders for the showcase (docs/… demo plan,
// 2026-11-09). Each scene replays an existing stand's physics UNCHANGED and
// dumps LMOL + LBND frames every N updates into <outdir>/<branch>/fNNNNN.*
// plus a timeline.csv (frame, update, phase) per branch. Rendering is done
// offline by tools/demo_render.py. Returns 0 on success.
//
//   demo bondphys <outdir> [key=value ...]
//       every=25 anneal=1500 cool=3000 ramp=30   — the slow branch's protocol
//       dens=1.0 half=224 wall=0 gravity=0       — the gas (fraction of the
//                                                  crystal density) and the vessel
//       meltT=0 melt=0 vrms=2.5                  — the start: hot buffer seed at
//                                                  T = meltT + `melt` updates of
//                                                  recorded melt before the branches
//                                                  diverge (0 = born-empty buffers)
//     slow (anneal at the window's top + stepped descent) vs quench (cold
//     thermostat from the divergence), two worlds, one timeline
int RunDemo(int argc, char** argv);
