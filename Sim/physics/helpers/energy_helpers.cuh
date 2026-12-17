#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/energy_config.h"
#include "data_set/structures/base_types_declaration.h"

// ============================================================================
// e_int fixed-point helpers (energy design §3) — the ONLY sanctioned door for
// writers into the internal-energy buffers (the encode_accel rule applied to
// e_int): quantization and the unsigned-specific guards live here, not at
// call sites. Consumers: the tail deposit (E1), the X1/X2 exchange (E2).
// ============================================================================

namespace particle_craft::physics_engine::energy
{
	namespace ecfg = core::config::energy;

	__device__ __forceinline__
	float e_int_to_float(const data_set::e_int_t q) {
		return static_cast<float>(q) * ecfg::E_INT_QUANTUM;
	}

	// Energy units -> quanta, clamping negatives/NaN to 0 and saturating at
	// the uint32 cap (design §3.2 guard 1). `saturated` flags the clamp so
	// the caller can push the E_INT_SATURATED log marker.
	__device__ __forceinline__
	data_set::e_int_t float_to_e_int_saturating(const float energy, bool& saturated) {
		saturated = false;
		if (!(energy > 0.0f)) return 0u;   // NaN-safe: assert the positive predicate
		const float q = energy * ecfg::E_INT_INV_QUANTUM;
		if (q >= 4294967296.0f) { saturated = true; return 0xFFFFFFFFu; }
		return static_cast<data_set::e_int_t>(q);
	}
}
