#pragma once

#include <cuda_runtime.h>
#include <cmath>
namespace particle_craft::core::operations::hdi_math {

	__host__ __device__ __forceinline__ static int floor_hdf(const float x) {
#ifdef __CUDA_ARCH__
		return __float2int_rd(x);
#else
		return static_cast<int>(std::floor(x));
#endif
	}
}
