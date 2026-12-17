#pragma once

// ============================================================================
// NVTX profiling markers for Nsight Systems timeline annotation.
//
// Ranges are emitted only when PC_NVTX_ENABLED is defined (e.g. via the
// preprocessor definition /D PC_NVTX_ENABLED on a profiling build). In any
// build without the macro all markers compile to nothing — zero runtime cost,
// so the header can stay included in production code.
//
// NVTX (nvtx3) is header-only; no extra library needs to be linked.
//
// Usage:
//   PC_NVTX_SCOPE("Sim.update");        // RAII range for the enclosing scope
//   PC_NVTX_PUSH("phase"); ...; PC_NVTX_POP();   // manual push/pop pair
// ============================================================================

#ifdef PC_NVTX_ENABLED

#include <nvtx3/nvToolsExt.h>

namespace particle_craft::profiling
{
	// RAII range: pushes an NVTX range on construction, pops it on destruction.
	struct NvtxScope {
		explicit NvtxScope(const char* name) { nvtxRangePushA(name); }
		~NvtxScope() { nvtxRangePop(); }
		NvtxScope(const NvtxScope&) = delete;
		NvtxScope& operator=(const NvtxScope&) = delete;
	};
}

#define PC_NVTX_CONCAT_(a, b) a##b
#define PC_NVTX_CONCAT(a, b) PC_NVTX_CONCAT_(a, b)
#define PC_NVTX_SCOPE(name) ::particle_craft::profiling::NvtxScope PC_NVTX_CONCAT(pc_nvtx_scope_, __LINE__)(name)
#define PC_NVTX_PUSH(name) nvtxRangePushA(name)
#define PC_NVTX_POP() nvtxRangePop()

#else

#define PC_NVTX_SCOPE(name) ((void)0)
#define PC_NVTX_PUSH(name) ((void)0)
#define PC_NVTX_POP() ((void)0)

#endif
