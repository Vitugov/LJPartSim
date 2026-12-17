#pragma once

// `SimTests.exe memcheck [type=6] [updates=1000]` — bounded-step run for
// compute-sanitizer (memcheck is 30-100x slower than a native run, so
// everything here is step-count-bound, never time-bound). Small world +
// camera choreography that exercises the P0-fix paths.
bool RunMemcheckScenario(int type, int updates);
