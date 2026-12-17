#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <type_traits>
#include "data_set/primitives/range.h"
#include "data_set/primitives/fixed_point.h"

namespace particle_craft::data_set::primitives {

    // Mapping of data types to the corresponding CUDA vectors
    template<typename T> struct CudaVectorType { using type = void; };
    template<> struct CudaVectorType<char> { using type = char2; };
    template<> struct CudaVectorType<signed char> { using type = char2; };
    template<> struct CudaVectorType<unsigned char> { using type = uchar2; };
    //template<> struct CudaVectorType<int8_t> { using type = char2; };
    //template<> struct CudaVectorType<uint8_t> { using type = uchar2; };
    template<> struct CudaVectorType<int16_t> { using type = short2; };
    template<> struct CudaVectorType<uint16_t> { using type = ushort2; };
    template<> struct CudaVectorType<int32_t> { using type = int2; };
    template<> struct CudaVectorType<uint32_t> { using type = uint2; };
    template<> struct CudaVectorType<__half> { using type = __half2; };
    template<> struct CudaVectorType<float> { using type = float2; };
    template<> struct CudaVectorType<double> { using type = double2; };

    // Pack/unpack operations for vectors (general case: .x/.y fields)
    template<typename Storage, class SX, class SY>
    struct VectorOperations {
        __host__ __device__ __forceinline__
            static Storage pack(float fx, float fy) {
            Storage s{};
            s.x = SX::make(fx);
            s.y = SY::make(fy);
            return s;
        }

        __host__ __device__ __forceinline__
            static float2 unpack(Storage s) {
            return make_float2(SX::to_float(s.x), SY::to_float(s.y));
        }
    };

    // Specialization for __half2 (uses intrinsics instead of .x/.y fields)
    template<class SX, class SY>
    struct VectorOperations<__half2, SX, SY> {
        __host__ __device__ __forceinline__
            static __half2 pack(float fx, float fy) {
            return __halves2half2(SX::make(fx), SY::make(fy));
        }

        __host__ __device__ __forceinline__
            static float2 unpack(__half2 h2) {
            return make_float2(SX::to_float(__low2half(h2)),
                SY::to_float(__high2half(h2)));
        }
    };

    // Universal Vec2 for coordinates with the same code type
    template<class SX, class SY>
    struct Vec2 {
        using code_t = typename SX::code_t;
        static_assert(std::is_same_v<code_t, typename SY::code_t>,
            "SX::code_t must equal SY::code_t");

        using storage_t = typename CudaVectorType<code_t>::type;
        static_assert(!std::is_same_v<storage_t, void>,
            "No CudaVectorType mapping for this code_t");

        using operations = VectorOperations<storage_t, SX, SY>;

        storage_t v;

        __host__ __device__ __forceinline__ Vec2() : v{} {}

        __host__ __device__ __forceinline__
            Vec2(float fx, float fy) : v(operations::pack(fx, fy)) {}

        __host__ __device__ __forceinline__
            Vec2(float2 f) : v(operations::pack(f.x, f.y)) {}

        __host__ __device__ __forceinline__
            static storage_t make(float fx, float fy) {
            return operations::pack(fx, fy);
        }

        __host__ __device__ __forceinline__
            static storage_t make(float2 f) {
            return operations::pack(f.x, f.y);
        }

        __host__ __device__ __forceinline__
            static float2 to_float2(storage_t s) {
            return operations::unpack(s);
        }

        __host__ __device__ __forceinline__
            float2 to_float2() const {
            return operations::unpack(v);
        }
    };

    // ============================================================================
    // Convenience aliases for Vec2 with FixedPointPolicy + Range
    // ============================================================================

    // Symmetric Vec2: same range for both axes
    template<float Min, float Max, typename StorageT>
    using SymVec2 = Vec2<
        FixedPointPolicy<Range<Min, Max>, StorageT>,
        FixedPointPolicy<Range<Min, Max>, StorageT>>;

    // Asymmetric Vec2: different range per axis
    template<float MinX, float MaxX, float MinY, float MaxY, typename StorageT>
    using AsymVec2 = Vec2<
        FixedPointPolicy<Range<MinX, MaxX>, StorageT>,
        FixedPointPolicy<Range<MinY, MaxY>, StorageT>>;
}