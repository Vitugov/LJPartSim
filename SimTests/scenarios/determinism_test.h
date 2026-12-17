#pragma once

// `SimTests.exe determinism [updates=200] [mode=full|layout]` — run the fixed
// determinism scene twice IN ONE PROCESS (full re-init between runs), dump the
// LMOL payload after `updates` stepped make_steps (mode=layout dumps right
// after activation, zero integration steps) and byte-compare the two dumps.
// Exit 0 = bit-exact, 1 = DIVERGED.
//
// `SimTests.exe determinism dump <path> [updates=200]` — one scene run, one
// dump: the cross-process building block (the smoke runner invokes the exe
// twice and compares).
//
// `SimTests.exe determinism cmp <a> <b>` — bit-exact compare of two LMOL
// dumps (the cross-process check's second half).
int RunDeterminismTest(int updates, bool layout_mode);
int RunDeterminismDump(const char* path, int updates);
int RunDeterminismCmp(const char* path_a, const char* path_b);

// Initialize the fixed determinism scene: catalog + seeded worldgen +
// camera + const-active zone, activated via the poll-without-tick pattern.
// Returns false on failure (already shut down). The caller owns make_steps,
// dumps and SimAPI_Shutdown. Used by `saveloadeq` (G2) and `golden` (G1)
// through RunDeterminismDump.
bool SetupDeterminismScene();
// Camera + const-active zone activation of the same scene (poll without
// ticking). Save/Load does NOT restore the active set — a loaded instance
// re-runs exactly this activation (same fixed schedule as the fresh side).
bool ActivateDeterminismScene();
