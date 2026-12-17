#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include <concepts>
#include "data_set/primitives/chunk.h"

namespace particle_craft::data_set
{
	// ============================================================================
	//  Layout types: AOS {start, length} pairs + total_elements
	// ============================================================================

	// Fixed: part_count is a compile-time constant, no runtime field
	template<int PartCount>
	struct FixedPartitionLayout {
		static constexpr int PART_COUNT = PartCount;

		Chunk chunks[PART_COUNT];
		int total_elements;

		__device__ __forceinline__
		static constexpr int total_groups() { return PART_COUNT; }
	};

	// Dynamic: part_count is a runtime value
	template<int MaxParts>
	struct DynamicPartitionLayout {
		static constexpr int MAX_PARTS = MaxParts;

		Chunk chunks[MAX_PARTS];
		int part_count;                // <= MAX_PARTS, set at runtime
		int total_elements;            // Sum of all lengths

		__device__ __forceinline__
		int total_groups() const { return part_count; }
	};

	// ============================================================================
	//  PartitionLayoutType concept
	// ============================================================================

	template<typename T>
	concept PartitionLayoutType = requires(T& l, int idx) {
		{ l.chunks[idx] } -> std::same_as<Chunk&>;
		{ l.total_elements } -> std::convertible_to<int>;
		{ l.total_groups() } -> std::convertible_to<int>;
	};
}
