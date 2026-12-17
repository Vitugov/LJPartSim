#pragma once

// `SimTests.exe saveload` — save/load round-trip (PageIO): Save (async world
// export), Shutdown (joins the background write), self-contained Load, verify
// restored-not-regenerated via the punched-hole count.
bool RunSaveLoadRoundTrip();
