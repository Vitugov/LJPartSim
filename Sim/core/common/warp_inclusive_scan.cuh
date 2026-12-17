#pragma once

#include <cuda_runtime.h>


namespace particle_craft::physics_engine
{
	// ========================================================================
	// Inclusive scan inside a single warp using shuffle primitives
	// ========================================================================
	__device__ __forceinline__ int warp_inclusive_scan(int value, int lane) {
		int scanned = value;
		#pragma unroll
		for (int offset = 1; offset < 32; offset *= 2) {
			int temp = __shfl_up_sync(0xFFFFFFFF, scanned, offset);
			if (lane >= offset) {
				scanned += temp;
			}
		}
		return scanned;
	}
}
