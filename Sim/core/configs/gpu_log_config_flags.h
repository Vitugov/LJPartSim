#pragma once

// Compile-time flag to enable/disable the GPU log (diagnostic push_fields in kernels).
// Defined ONCE for the whole project.
// When 0, GpuLogBufferDesc is an empty stub: all push_fields compile to nothing, argument
// preparation is eliminated by DCE → zero cost, including in deep loops. The protective bound checks
// (break/continue) do NOT depend on the flag and are always present — that is memory-safety, not diagnostics.
// Overridden externally via /D PC_GPU_LOG_ENABLED=1 (field diagnostics without editing the file).
#ifndef PC_GPU_LOG_ENABLED
#ifdef _DEBUG
#define PC_GPU_LOG_ENABLED 1   // Debug: log enabled
#else
// Release/Unity: log ENABLED. Costs almost nothing when there are no errors — push is called only on
// the error path of the guards (while the bound checks themselves are always present), yet it provides field diagnostics.
// For absolutely zero cost (incl. host-flush) you can set it to 0 — the stub now works.
#define PC_GPU_LOG_ENABLED 1
#endif
#endif

// Data-inconsistency diagnostics: pre-loop bound checks (a runtime iteration count vs the buffer
// capacity it indexes) and NaN/Inf sanitization logging. When 1, these shout into the GPU log the
// moment data goes out of its expected envelope — never a silent clamp/continue. When 0, all such
// checks compile to nothing (zero cost). Requires PC_GPU_LOG_ENABLED to actually emit (push is a
// no-op stub otherwise). Override externally via /D PC_LOG_DATA_INCONSISTENCY=0.
#ifndef PC_LOG_DATA_INCONSISTENCY
#define PC_LOG_DATA_INCONSISTENCY 1
#endif
