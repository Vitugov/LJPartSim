#pragma once

// `SimTests.exe bondvis` — bond rendering gates (docs/bond_render_plan.md §5):
// the bond snapshot (SimAPI_DebugDumpBondSegments) carries exactly one segment
// per live bond (count == LBND half-records / 2, no duplicates), every
// endpoint sits on a bonded molecule (single-site type: site == COM — both
// display modes), a body across a domain seam is drawn once per bond, the
// pause (Viewable) shows the same segments, a removal drops its bonds from the
// next snapshot, SimAPI_GetBondCount matches, and a bond-free world has no
// bond snapshot at all. Exit 0 = pass.
int RunBondVis();
