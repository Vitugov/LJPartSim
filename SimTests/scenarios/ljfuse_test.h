#pragma once

// `SimTests.exe ljfuse` — LJ fuse validation (Task A harness; the pre-P0.1
// no-arg default). Runs an isolated LJ-interaction pass twice on the SAME
// frozen state (DebugPrepareLJ once, DebugRunLJAndDump twice) and compares
// per-molecule accelerations: the in-process self-variance gate.
void RunLJFuseValidation(const char* name, int type, int sitesPerMol,
                         int targetSites, double rel_tol);
