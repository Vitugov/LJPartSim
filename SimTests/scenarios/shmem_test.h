#pragma once

// `SimTests.exe shmem` — shared-memory / limit gate report: prints the
// resolved density limits, derived buffer limits, and each affected kernel's
// compile-time DYNAMIC_SHARED_MEMORY_BYTES; verifies the hard 48 KB ceiling.
// Host-only computation over compile-time constants — instant.
void PrintSharedMemReport();
