#pragma once

#include <cuda_runtime.h>
#include "core/configs/domains_config.h"
#include "core/directions_operations.h"


namespace particle_craft::core::operations::offset
{
	// ============================================================================
	//  Domain offset operations
	//
	//  Converts a direction (char2 or uint8_t index) into a physical
	//  domain offset (float2) and provides positional arithmetic.
	// ============================================================================

	// --- By char2 direction_vector ---

	__forceinline__ __device__ __host__
	float2 get_domain_offset(const char2 direction_vector) {
		return make_float2(
			static_cast<float>(direction_vector.x) * config::domains::WIDTH_F,
			static_cast<float>(direction_vector.y) * config::domains::HEIGHT_F);
	}

	__forceinline__ __device__ __host__
	float2 offset_position(const float2 position, const char2 direction_vector) {
		const float2 domain_offset = get_domain_offset(direction_vector);
		return make_float2(position.x + domain_offset.x, position.y + domain_offset.y);
	}

	// --- Recompute a world coordinate into a domain-local coordinate ---
	//     domain_offset — integer domain index along the axis (int)
	//     world_coord   — world coordinate (double)
	//     Returns the local float coordinate inside the domain.

	__forceinline__ __device__ __host__
	float to_local_x(const int domain_offset_x, const double world_x) {
		return static_cast<float>(world_x - static_cast<double>(domain_offset_x) * config::domains::WIDTH);
	}

	__forceinline__ __device__ __host__
	float to_local_y(const int domain_offset_y, const double world_y) {
		return static_cast<float>(world_y - static_cast<double>(domain_offset_y) * config::domains::HEIGHT);
	}

	// --- By uint8_t direction_idx (delegate to the char2 versions) ---

	__forceinline__ __device__ __host__
	float2 get_domain_offset(const uint8_t direction_idx) {
		return get_domain_offset(igw::directions::vec_from_idx(direction_idx));
	}

	__forceinline__ __device__ __host__
	float2 offset_position(const float2 position, const uint8_t direction_idx) {
		return offset_position(position, igw::directions::vec_from_idx(direction_idx));
	}
}
