#pragma once

// bondseam — a bond ASTRIDE a domain seam while ONE side is out of the active
// set and the other keeps simulating (the case bondstorage D does not reach:
// there the whole world leaves and returns at once, and the lattice filler
// never bonds across a seam). Gates: the stayer's half-records sleep
// byte-untouched, the pair multiset / seam mutuality / live resolve come back
// exactly after the return; both directions, by camera shift (page resident)
// and by a constant-active pin + far camera (page evicted to disk).
// Returns 0 on success (harness exit code). NOT in SMOKE_SET (owner's call).
int RunBondSeam();
