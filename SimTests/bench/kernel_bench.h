#pragma once

#include <string>

// ============================================================================
// Isolated kernel-benchmark driver. See docs/kernel_bench_spec.md.
//
// Runs a fixed, reproducible scenario (substance x fill density), warms up with
// the profiler OFF, then runs exactly ONE SimAPI_Update() inside
// cudaProfilerStart/Stop. Nsight Compute selects which kernel to measure via
// `-k regex:<Operation>` (single kernel) or `--nvtx --nvtx-include "<phase>/"`
// (whole phase). This driver does NOT time anything itself.
//
//   substanceKey : "water" | "benzene"
//   density      : fraction of the substance's hex-close-pack max density, (0..1]
//
// Returns 0 on success; nonzero on bad args / failed GPU-clock gate / CUDA error.
// ============================================================================
int RunKernelBench(const std::string& substanceKey, double density);
