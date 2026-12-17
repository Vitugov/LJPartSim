#pragma once

// spawnskin — diagnosis stand for "a bonded spawn batch comes back with no
// bonds". Shows that the real boundary is the FROZEN SKIN of the active set
// (a bonded batch is atomic: one skin-rejected molecule refuses the whole
// batch), not the 75 A domain width.
int RunSpawnSkin();
