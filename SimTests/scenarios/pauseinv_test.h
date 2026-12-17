#pragma once

// `SimTests.exe pauseinv` — the pause-invariance gate
// (docs/snapshot_staged_plan.md §2): a paused refresh must not change the
// persistent world state.
//   leg A (every scene): N real updates -> raw content dump (LCNT) + host
//     state -> K paused refreshes (SimAPI_DebugRefresh) -> dump again ->
//     byte-identical.
//   leg B (deterministic scenes): the leg-A run continues M updates and is
//     compared byte-for-byte with a fresh run of N + M updates without the
//     pause — catches scratch carried into the next update and consumed
//     counters, which leg A cannot see.
// Scenes: plain (the determinism scene), bond (formation + BondZone +
// thermostat + exchange + reactions + energymeter), twolayer (mech body with a
// drive + gravity + Coulomb; leg A only — fields void the bit guarantee).
// Exit 0 = all legs pass.
int RunPauseInv();
