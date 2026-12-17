#pragma once

#include <cstdint>
#include <cstring>
#include <cmath>
#include <cuda_runtime.h>

namespace particle_craft::data_set::primitives
{
    // ---------------------------------------------------------------
    // Helper function for safe conversion of bits to float
    // ---------------------------------------------------------------
    __host__ __device__ __forceinline__ float bits_to_float(uint32_t bits) {
#ifdef __CUDA_ARCH__
        return __int_as_float(static_cast<int>(bits));   // PTX: mov.b32
#else
        float out;
        std::memcpy(&out, &bits, sizeof(out));           // well-defined bitcast
        return out;
#endif
    }

    // ---------------------------------------------------------------
    // Modes for computing k: Q16 (int-only) or FMA (float FMA + cast)
    // ---------------------------------------------------------------
    enum class CountingMode { Q16, FMA };

    // Trait for computing k = round(M * data / TOTAL_STEPS)
    // Specializations below.
    template<CountingMode Mode, int M, int TOTAL_STEPS>
    struct CountingPolicy;

    // Q16: k = ((round((M/TOTAL_STEPS)*2^16) * data) + 0x8000) >> 16
    template<int M, int TOTAL_STEPS>
    struct CountingPolicy<CountingMode::Q16, M, TOTAL_STEPS> {
        static_assert(TOTAL_STEPS > 0, "TOTAL_STEPS must be > 0");
        static constexpr int Q16_SCALE_FACTOR = ((M << 16) + (TOTAL_STEPS / 2)) / TOTAL_STEPS; // round((M/TOTAL_STEPS)*2^16)

        // Overflow check in Q16 arithmetic
        static_assert((int64_t(M) << 16) + 0x8000 <= INT32_MAX, "Q16 mul+bias fits in int32");

        __host__ __device__ __forceinline__ static int calculate(uint8_t data) {
            return ((Q16_SCALE_FACTOR * int(data)) + 0x8000) >> 16;
        }
    };

    // FMA: k = round_half_up( (M/TOTAL_STEPS) * data ) via FMA + 0.5
    template<int M, int TOTAL_STEPS>
    struct CountingPolicy<CountingMode::FMA, M, TOTAL_STEPS> {
        static_assert(TOTAL_STEPS > 0, "TOTAL_STEPS must be > 0");
        static constexpr float STEP_TO_EXPONENT_RATIO = float(M) / float(TOTAL_STEPS);
        static constexpr uint32_t ROUNDING_BIAS_BITS = 0x3F000001u; // nextafter(0.5f, +inf)

        __host__ __device__ __forceinline__ static int calculate(uint8_t data) {
            const float bias = bits_to_float(ROUNDING_BIAS_BITS);
#ifdef __CUDA_ARCH__
            return __float2int_rz(__fmaf_rn(float(data), STEP_TO_EXPONENT_RATIO, bias));
#else
            return int(std::fma(float(data), STEP_TO_EXPONENT_RATIO, bias));
#endif
        }
    };

    // ---------------------------------------------------------------
    // Main 1-byte logarithmic counter (variant A: 2^{-k})
    // Parameters:
    //   M      — minimum value = 2^{-M} (0..126)
    //   S_NUM/S_DEN — "steps per power" as a rational density
    //   Mode   — choice of k-computation trait (Q16 or FMA)
    // ---------------------------------------------------------------
    template<int M, int S_NUM, int S_DEN = 1, CountingMode Mode = CountingMode::Q16>
    struct ExpIndexCounter {
        static_assert(M >= 0 && M <= 126, "M in [0,126] to stay in normal float range");
        static_assert(S_NUM > 0 && S_DEN > 0, "S_NUM,S_DEN must be positive");

        // TOTAL_STEPS = round(M * (S_NUM / S_DEN))
        static constexpr int TOTAL_STEPS = (M * S_NUM + S_DEN / 2) / S_DEN;
        static_assert(TOTAL_STEPS >= 1 && TOTAL_STEPS <= 255, "TOTAL_STEPS must be in [1,255]");

        // Precomputed bits for the minimum value
        static constexpr uint32_t MIN_BITS = 0x3F800000u - (uint32_t(M) << 23);

        using k_eval = CountingPolicy<Mode, M, TOTAL_STEPS>;

        uint8_t data; // 0..TOTAL_STEPS  (0 -> 1.0f; TOTAL_STEPS -> 2^{-M})

        __host__ __device__ __forceinline__ ExpIndexCounter() : data(0) {}
        __host__ __device__ __forceinline__ explicit ExpIndexCounter(uint8_t v) : data(v) {}

        __host__ __device__ __forceinline__ void start_counter() { data = static_cast<uint8_t>(TOTAL_STEPS); }
        __host__ __device__ __forceinline__ void reset_counter() { data = 0; }
        __host__ __device__ __forceinline__ void decay() { if (data) --data; }
        __host__ __device__ __forceinline__ bool is_active() const { return data != 0; }
        __host__ __device__ __forceinline__ uint8_t get_current_step() const { return data; }

        __host__ __device__ __forceinline__ float get_index() const {

            // Fast path for zero
            if (data == 0) return 1.0f;
            // k = round(M * data / TOTAL_STEPS) per the chosen policy
            const int k = k_eval::calculate(data);
            // λ = 2^{-k} via manipulating the float exponent (1.0f = 0x3F800000)
            const uint32_t bits = 0x3F800000u - (uint32_t(k) << 23);
            return bits_to_float(bits);
        }

        // Metadata
        __host__ __device__ __forceinline__ static constexpr int get_total_steps() { return TOTAL_STEPS; }
        __host__ __device__ __forceinline__ static constexpr int get_start_exponent() { return M; }
        __host__ __device__ __forceinline__ static float get_start_value() { return bits_to_float(MIN_BITS); }
    };
}