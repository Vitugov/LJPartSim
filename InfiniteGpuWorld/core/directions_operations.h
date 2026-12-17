#pragma once

#include <cuda_runtime.h>


namespace igw::directions
{
	// ============================================================================
	//  9-direction domain grid system
	//
	//  Indexing: 0..8 (3x3 matrix), SELF = 4 (center).
	//  Formula: idx = 3*sy + sx + 4,  where sx,sy ∈ {-1, 0, 1}
	//
	//  Constants and operations are inseparable — COUNT, SELF, SELF_VECTOR
	//  are mathematical invariants of the formulas below.
	// ============================================================================

	static constexpr int COUNT = 9;
	static constexpr uint8_t SELF = 4;
	constexpr char2 SELF_VECTOR = { 0, 0 };

	__host__ __device__ __forceinline__ static uint8_t idx_from_vec(const char2 s) {
		return static_cast<uint8_t>(3 * s.y + s.x + 4);
	}

	__host__ __device__ __forceinline__ static char2 vec_from_idx(const uint8_t idx) {
		char2 r;
		r.y = static_cast<signed char>((idx >= 6) - (idx < 3));
		r.x = static_cast<signed char>(idx - ((r.y + 1) * 3) - 1);
		return r;
	}

	__host__ __device__ __forceinline__ static uint8_t opposite_idx(const uint8_t idx) {
		return static_cast<uint8_t>(8 - idx);
	}

	__host__ __device__ __forceinline__ static char2 opposite_vector(const char2 s) {
		return make_char2(
			static_cast<signed char>(-s.x),
			static_cast<signed char>(-s.y)
		);
	}
}
