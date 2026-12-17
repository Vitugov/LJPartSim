#pragma once

// Bond storage lifecycle gate (docs/bond_storage_plan.md §5): static lattice
// bonds through drift / migration / paging / save-load / determinism.
// Returns 0 on success (harness exit code).
int RunBondStorage();
