#pragma once

#include <cstdint>
#include <cuda_runtime.h>
#include <cmath>


namespace particle_craft::data_set::primitives
{
    // AngleU16 (the original 2-byte orientation) was REMOVED 2026-07-16: its
    // 9.6e-5 rad step and the sub-half-step rotation stall were a first-class
    // rotor NVE noise source. The file keeps its historical name as the home
    // of the fixed-point angle primitives.

    // ========================================================================
    // AngleU32 — the production orientation type (owner decision 2026-07-16).
    // Fixed-point angle at 2π/2³² ≈ 1.5e-9 rad per step, uniform over the
    // circle; integer overflow IS the exact mod-2π wrap (no fmod, no range
    // growth). Chosen over float radians: the hot accumulation θ += ω·dt
    // rounds to ±half a step (~7e-10 rad) instead of float's ±ulp(2π)/2
    // (~2.4e-7) — the stored state never drifts from rounding; the read-side
    // float(value) conversion jitter (~1.9e-7 near 2π) is zero-mean and
    // NON-accumulating. Chosen over the old AngleU16: 65536× finer steps —
    // both u16 pathologies (coarse per-contact jitter and the Δθ < half-step
    // rotation STALL) scale away entirely. Together with float ω this
    // collapsed the rotor NVE drift to the single-site floor (energymeter
    // melt: Ethane +855 → +1.8 units/1000 updates tail rate).
    // ========================================================================
    struct AngleU32 {
        uint32_t value;  // 0..2^32-1 (0 == 2π); overflow = exact wrap

        static constexpr float TWO_PI = 6.283185307179586f;
        static constexpr float RADIANS_PER_STEP = TWO_PI / 4294967296.0f;
        static constexpr float STEPS_PER_RADIAN = 4294967296.0f / TWO_PI;

        // ── Constructors ────────────────────────────────────────
        __host__ __device__ __forceinline__ AngleU32() : value(0) {}
        __host__ __device__ __forceinline__ explicit AngleU32(const uint32_t raw) : value(raw) {}

        // Construct from radians (automatic wrap modulo 2π). The int64
        // intermediate keeps degenerate inputs (|θ| up to ~2¹² rad in float
        // precision) wrapping correctly instead of saturating an int32.
        __host__ __device__ __forceinline__ AngleU32(const float radians) {
#ifdef __CUDA_ARCH__
            const long long steps = __float2ll_rn(radians * STEPS_PER_RADIAN);
#else
            const long long steps = llrintf(radians * STEPS_PER_RADIAN);
#endif
            value = static_cast<uint32_t>(steps); // automatic mod 2^32
        }

        // ── Conversions ──────────────────────────────────────────
        __host__ __device__ __forceinline__ float radians() const {
            return float(value) * RADIANS_PER_STEP;
        }

        __host__ __device__ __forceinline__ explicit operator float() const {
            return radians();
        }

        __host__ __device__ __forceinline__ uint32_t raw() const { return value; }
        __host__ __device__ __forceinline__ void set_raw(const uint32_t raw) { value = raw; }

        // ── Trigonometric functions ──────────────────────────────
        __host__ __device__ __forceinline__ float sin() const {
#ifdef __CUDA_ARCH__
            return __sinf(radians());
#else
            return sinf(radians());
#endif
        }

        __host__ __device__ __forceinline__ float cos() const {
#ifdef __CUDA_ARCH__
            return __cosf(radians());
#else
            return cosf(radians());
#endif
        }

        __host__ __device__ __forceinline__ float2 cos_sin() const {
            const float rad = radians();
#ifdef __CUDA_ARCH__
            float s, c;
            __sincosf(rad, &s, &c);
            return make_float2(c, s);
#else
            return make_float2(cosf(rad), sinf(rad));
#endif
        }

        // ── Angle modification operations ────────────────────────
        // Rotate by the given angle in radians.
        __host__ __device__ __forceinline__ void rotate(const float delta_radians) {
#ifdef __CUDA_ARCH__
            const long long delta_steps = __float2ll_rn(delta_radians * STEPS_PER_RADIAN);
#else
            const long long delta_steps = llrintf(delta_radians * STEPS_PER_RADIAN);
#endif
            value = static_cast<uint32_t>(value + static_cast<uint32_t>(delta_steps));
        }

        // Integration: θ += ω * dt.
        __host__ __device__ __forceinline__ void rotate_by_velocity(const float omega, const float dt) {
            rotate(omega * dt);
        }

        // ── Comparison operators ─────────────────────────────────
        __host__ __device__ __forceinline__ bool operator==(const AngleU32& other) const {
            return value == other.value;
        }
        __host__ __device__ __forceinline__ bool operator!=(const AngleU32& other) const {
            return value != other.value;
        }
    };
}
