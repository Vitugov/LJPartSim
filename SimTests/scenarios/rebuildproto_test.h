#pragma once

// `SimTests.exe rebuildproto` — HOST-ONLY unit test of igw::RebuildProtocol
// (the sans-IO deferred-rebuild machine, Ход 3). No CUDA. Directed scenarios
// assert the exact COMMAND ORDER (the pump contract) and ticket outcomes;
// a fixed-seed fuzz loop then checks the invariants over random interleavings.
bool RunRebuildProtoTest();
