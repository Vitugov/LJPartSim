#pragma once

#include <cuda_runtime.h>
namespace particle_craft::core::operations::counting_policies {

	static constexpr bool DO_NOT_USE_BIT_LOGIC = false;
	static constexpr bool USE_BIT_LOGIC = true;

	template<int Columns, bool UseBitLogic>
	struct ChunkIndexCountingPolicy;

	template<int Columns>
	struct ChunkIndexCountingPolicy<Columns, DO_NOT_USE_BIT_LOGIC> {
		__host__ __device__ __forceinline__ static uint16_t coords_to_index(const char2 c) {
			return static_cast<uint16_t>(c.y * Columns + c.x);
		}
		__host__ __device__ __forceinline__ static char2 index_to_coords(const uint16_t id) {
			return make_char2(
				static_cast<int8_t>(id % Columns),
				static_cast<int8_t>(id / Columns)
			);
		}
	};

	template<int Columns>
	struct ChunkIndexCountingPolicy<Columns, USE_BIT_LOGIC> {
		static_assert((Columns& (Columns - 1)) == 0, "Columns must be power of two for bit policy");
		static constexpr int ct_log2(const unsigned n, const int a = 0)
		{
			return (n <= 1) ? a : ct_log2(n >> 1, a + 1);
		}
		static constexpr int SHIFT = ct_log2(Columns), MASK = Columns - 1;

		__host__ __device__ __forceinline__ static uint16_t coords_to_index(const char2 c) {
			return static_cast<uint16_t>(
				(static_cast<uint16_t>(c.y) << SHIFT) |
				(static_cast<uint16_t>(c.x) & MASK)
				);
		}
		__host__ __device__ __forceinline__ static char2 index_to_coords(const uint16_t id) {
			return make_char2(
				static_cast<int8_t>(id & MASK),
				static_cast<int8_t>(id >> SHIFT)
			);
		}
	};
}
