#pragma once

// `SimTests.exe gravity` — F6 runtime-gravity smoke: API validation, runtime
// apply (owner drain -> H2D -> tilted integration), persistence (Save patches
// the CURRENT vector into settings.json), self-contained reload of the tilted
// world. NOTE: this is the F6 command; the F11 self-gravity tests live in
// gravity_test.cu (`selfgrav` / `collapse` / `gravmeasure` / `gravrms`).
bool RunGravitySmoke();
