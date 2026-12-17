#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/physics_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/lj_config.h"


namespace particle_craft::visual
{
	// ========================================================================
	// F4 velocity coloring — the ONE definition of the speed channel packing.
	// The snapshot type word (and RawParticle.packed after the Unity fill)
	// carries, in BOTH display modes:
	//   bits 0–14  type id (mode-interpreted: molecule type / lj type)
	//   bit  15    layer flag (front = 1; OR-ed at the Unity fill, not here)
	//   bits 16–31 speed, uint16: 0 = 0, 65535 = VELOCITY_LIMIT
	// The engine ships raw normalized speed — the client (v_min, v_max)
	// gradient window is a shader-side remap over speed01 = (packed >> 16) /
	// 65535.0; no constants cross the interop boundary.
	// ========================================================================

	static_assert(core::config::molecules::TYPES_LIMIT <= 0x8000,   // a COUNT: indices 0..0x7FFF
		"molecule type ids must fit bits 0-14 of the packed snapshot word");
	static_assert(core::config::lj::TYPES_LIMIT <= 0x8000,          // a COUNT: indices 0..0x7FFF
		"lj type ids must fit bits 0-14 of the packed snapshot word");

	__device__ __forceinline__ uint32_t encode_speed16(float2 v) {
		float s = sqrtf(v.x * v.x + v.y * v.y)
		        * (1.0f / core::config::physics::VELOCITY_LIMIT);
		if (!(s >= 0.0f)) s = 0.0f;          // NaN guard (F4-R3)
		s = fminf(s, 1.0f);                   // overflow clamp
		return static_cast<uint32_t>(s * 65535.0f + 0.5f) << 16;
	}
}
