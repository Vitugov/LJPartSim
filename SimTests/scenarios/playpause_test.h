#pragma once

// `SimTests.exe playpause` — D1b owner-thread smoke: Paused (initial) ->
// deterministic make_step -> Play (self-driven run) -> make_step while Running
// (no-op, must not hang) -> Pause -> make_step again -> paused camera pan ->
// running pan storm + save -> speed cap. Verifies counts sane + no CUDA error.
bool RunPlayPauseSmoke();
