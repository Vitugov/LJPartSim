#pragma once

// Steam engine stand (docs/steam_engine_worklog.md): the Steam-1 machine on the
// 2:3 materials — Э4 crank/rod/piston, a vertical spool valve in its own bore
// beside the cylinder, a charged chest on top, a software eccentric.
// Modes: `build` (no gas), `valve` (static valve/flow passport), `run` (self-run).
int RunSteam(int argc, char** argv);
