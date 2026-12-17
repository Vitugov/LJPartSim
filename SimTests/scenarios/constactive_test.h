#pragma once

// `SimTests.exe constactive` — constant-active zones smoke: mark a zone away
// from the camera, verify counts, step (paused make_steps), teleport the
// camera into the zone (its domains must be alive and populated), clear
// everything, step again. PASS = expected counts + no CUDA errors.
bool RunConstantActiveSmoke();
