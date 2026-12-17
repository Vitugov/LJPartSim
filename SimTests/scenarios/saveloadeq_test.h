#pragma once

// `SimTests.exe saveloadeq [n1=100] [n2=100]` — save/load BIT-EQUIVALENCE
// (G2): init the fixed determinism scene, n1 updates, Save (wait for
// completion), n2 more updates, dump A; then a fresh instance Loads that
// save, runs the same n2 updates, dump B. Gate: A == B bit-exact — a saved
// world resumes EXACTLY, not just "loads without crashing". Valid since
// D1/D2 (canonical layout + int accumulators). Not in the smoke set.
int RunSaveLoadEq(int n1, int n2);
