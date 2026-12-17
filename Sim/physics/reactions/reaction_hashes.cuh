#pragma once

#include <cuda_runtime.h>
#include <cstdint>

namespace particle_craft::physics_engine::reactions
{
	// ========================================================================
	// Deterministic hash helpers of the collision pass (F13-R9 identity
	// discipline): the symmetric pair draw and THE stable-identity formula —
	// consumed by the decision kernel and the tail executor.
	// ========================================================================

	__device__ __forceinline__
	uint32_t hash_u32(uint32_t x) {
		x ^= x >> 16; x *= 0x7FEB352Du;
		x ^= x >> 15; x *= 0x846CA68Bu;
		x ^= x >> 16;
		return x;
	}

	__device__ __forceinline__
	uint32_t hash_combine(uint32_t a, uint32_t b) {
		return hash_u32(a ^ (b + 0x9E3779B9u + (a << 6) + (a >> 2)));
	}

	__device__ __forceinline__
	float hash_to_unit_float(uint32_t h) {
		return static_cast<float>(h >> 8) * (1.0f / 16777216.0f);
	}

	// Symmetric per-pair draw: identical in every domain and for both
	// orderings of the pair.
	__device__ __forceinline__
	float pair_draw(uint32_t seed, uint32_t update, uint32_t id_a, uint32_t id_b) {
		const uint32_t lo = (id_a < id_b) ? id_a : id_b;
		const uint32_t hi = (id_a < id_b) ? id_b : id_a;
		return hash_to_unit_float(hash_combine(hash_combine(seed ^ update, lo), hi));
	}

	// Stable molecule identity: owner-domain grid position + the BIT PATTERN
	// of the owner-local canonical position + type index. Slot indices are NOT
	// part of it (chunk-sort order is not run-reproducible); the physical
	// state is what the deterministic simulation reproduces (F13-R9). THE
	// single home of the formula — staged win_id and the collision decision
	// must hash identically or the symmetric pair draw falls apart.
	__device__ __forceinline__
	uint32_t stable_identity(const int2 owner_grid, const float2 owner_local_pos,
		const uint16_t type_index)
	{
		return hash_combine(hash_combine(hash_combine(
			static_cast<uint32_t>(owner_grid.x) * 0x8DA6B343u,
			static_cast<uint32_t>(owner_grid.y) * 0xD8163841u),
			__float_as_uint(owner_local_pos.x)
				^ (__float_as_uint(owner_local_pos.y) << 1)),
			static_cast<uint32_t>(type_index));
	}
}
