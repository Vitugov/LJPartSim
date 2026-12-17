#pragma once

// `SimTests.exe layerdisplay` — layer display modes (docs/layer_display_plan.md):
// the draw count the API returns (SimAPI_UpdateCamera) must match what the
// render fill packs — front only / back only / front + back — with distinct
// gas counts per layer; the default is front-over-back; bad modes are
// rejected and leave the mode unchanged; a mode set BEFORE the graphics step
// is cached and applied; a one-layer world needs no special casing (back
// only = 0). The fill kernel itself needs real interop buffers — that part
// is the Editor check. Exit 0 = pass.
int RunLayerDisplay();
