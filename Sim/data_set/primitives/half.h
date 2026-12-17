#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>

namespace particle_craft::data_set::primitives {
    struct HalfPolicy {
        using code_t = __half;

        __host__ __device__ __forceinline__ static code_t make(float x) { return __float2half_rn(x); }

        __host__ __device__ __forceinline__ static float to_float(code_t v) { return __half2float(v); }
    };

    // Identity policy: full-precision float storage. The angular-velocity
    // production choice (owner decision 2026-07-16): ω stored in half was the
    // dominant rotor NVE noise source (its per-iteration re-store quantizes
    // at 2⁻¹¹ relative); ω is not cyclic, so no fixed-point wrap trick
    // applies and a fixed range would re-create the α-limit trap.
    struct FloatPolicy {
        using code_t = float;

        __host__ __device__ __forceinline__ static code_t make(float x) { return x; }

        __host__ __device__ __forceinline__ static float to_float(code_t v) { return v; }
    };
}