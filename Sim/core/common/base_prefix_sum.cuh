#pragma once

#include <cuda_runtime.h>
#include "core/common/block_prefix_scan.cuh"


namespace particle_craft::physics_engine
{
	// ========================================================================
	// Exclusive prefix sum for AOS Chunk arrays
	// Reads chunks[i].length, writes chunks[i] = {start, length} as 4-byte word
	// Thin wrapper over block_exclusive_prefix_scan (block_prefix_scan.cuh) —
	// the scan core and its race/stale-total fixes live there; this wrapper
	// only adds the Chunk read/write layout and the LIMIT policy.
	// ========================================================================

	// LIMIT (compile-time): buffer capacity the layout's elements must fit into. Each chunk is truncated
	// so start + length <= LIMIT, and total_count is clamped to LIMIT — so a count that overflows the
	// buffer (high density / pile-up of multi-site molecules) cannot make a downstream consumer walk off
	// win_spatial/dom_spatial/molecular arrays. LIMIT == 0 disables the cap (whole `if constexpr` removed).
	template<int BLOCK_SIZE, int LIMIT, typename ChunkT>
	__forceinline__ __device__ void build_chunk_prefix_sum(
		ChunkT* chunks,             // Array of chunks {start, length} (in-place)
		int length,                 // Number of chunks
		int* total_count)           // Pointer to write the total count into
	{
		core::common::kernel_prefabs::block_exclusive_prefix_scan<BLOCK_SIZE>(
			[chunks](const int idx) {
				return static_cast<int>(chunks[idx].length);
			},
			[chunks](const int idx, const int value, const int prefix) {
				// Write the whole chunk (4 bytes = a single transaction; start
				// updated, length capped to LIMIT)
				ChunkT chunk;
				chunk.start = static_cast<uint16_t>(prefix);
				chunk.length = static_cast<uint16_t>(value);
				if constexpr (LIMIT > 0) {
					// Truncate so start + length <= LIMIT (excess elements are dropped). A chunk entirely
					// past the buffer gets length 0; a straddling chunk is cut to end exactly at LIMIT.
					if (prefix >= LIMIT) {
						chunk.length = 0;
					} else if (prefix + value > LIMIT) {
						chunk.length = static_cast<uint16_t>(LIMIT - prefix);
					}
				}
				chunks[idx] = chunk;
			},
			[total_count](const int total) {
				if constexpr (LIMIT > 0) {
					*total_count = (total > LIMIT) ? LIMIT : total;
				} else {
					*total_count = total;
				}
			},
			length);
	}
}
