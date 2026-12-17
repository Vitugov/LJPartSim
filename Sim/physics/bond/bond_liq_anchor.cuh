#pragma once

#include <cuda_runtime.h>
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/liq_bounds.h"

// ============================================================================
// The ONE liq-from-energy primitive (schema Б′; the primitive rule): every
// consumer that turns a stored e_int into a liq coordinate MUST use this
// function — the bake's front mark / segment store and the reaction product's
// birth anchor (bonds × reactions R4) compute the SAME f(e) bit-for-bit, so
// the stored (liq, e_int) pair is consistent on the integer grid no matter
// which path wrote it. Extracted from 1_liq_bake_operation.cuh verbatim.
// ============================================================================

namespace particle_craft::physics_engine::bond
{
	__device__ __forceinline__
	data_set::liq_t liq_from_e(const data_set::LiqBounds bounds, const data_set::e_int_t e_raw)
	{
		const float liq_f = (static_cast<float>(e_raw) - bounds.e_low_raw) * bounds.liq_scale;
		return static_cast<data_set::liq_t>(
			min(static_cast<int>(data_set::LIQ_FULL), max(0, __float2int_rz(liq_f))));
	}
}
