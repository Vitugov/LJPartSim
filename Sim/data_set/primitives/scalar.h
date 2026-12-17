#pragma once
#include <cuda_runtime.h>
#include "data_set/primitives/range.h"
#include "data_set/primitives/fixed_point.h"


namespace particle_craft::data_set::primitives {

    // ──────────── Universal scalar container ────────────
    template<class S>
    struct Scalar {
        using code_t = typename S::code_t;

        code_t v;

        __host__ __device__ __forceinline__
            Scalar();

        __host__ __device__ __forceinline__
            Scalar(float f) : v(S::make(f)) {}

        __host__ __device__ __forceinline__
            static code_t make(float f) {
            return S::make(f);
        }

        __host__ __device__ __forceinline__
            static float to_float(code_t s) {
            return S::to_float(s);
        }

        __host__ __device__ __forceinline__
            float to_float() const {
            return S::to_float(v);
        }

        __host__ __device__ __forceinline__
            operator float() const {
            return to_float();
        }
    };

    template<class S> __host__ __device__ __forceinline__ Scalar<S>::Scalar() = default;

    // ============================================================================
    // Convenience alias for Scalar with FixedPointPolicy + Range
    // ============================================================================

    template<float Min, float Max, typename StorageT>
    using ScalarFP = Scalar<FixedPointPolicy<Range<Min, Max>, StorageT>>;
}
