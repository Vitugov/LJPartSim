#pragma once

// starsystem key=value ... — a stand for the "birth of a star system" scene:
// two clouds of ONE substance (Water) approach each other with an offset
// (impact parameter) under F11 self-gravity. Writes LMOL dumps at regular
// intervals (tools/starsystem_view.py renders them and lists the clumps).
// Not a pass/fail test: it prints metrics and always returns 0 unless the
// engine reports an error. See the argument table in starsystem_test.cu.
int RunStarSystem(int argc, char** argv);
