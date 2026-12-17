#pragma once

#include <cuda_runtime.h>
#include <cmath>
#include "core/configs/physics_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/gpu_log_config_flags.h"
#include "core/log/gpu_log_entry.h"

namespace particle_craft::physics_engine
{
    // ============================================================================
    // Acceleration clamping helpers
    // ============================================================================

    /**
     * Clamps the magnitude of the linear acceleration to MAX_ACCELERATION_PER_STEP.
     * If magnitude(acc) > MAX_ACCELERATION_PER_STEP, normalizes the vector and scales it to the maximum.
     * Uses a squared-magnitude optimization to avoid sqrt in most cases.
     *
     * NaN/Inf SANITIZATION: a non-finite acceleration (e.g. an Inf LJ force) must be killed HERE.
     * Otherwise it slips through every downstream clamp — the velocity/position guards use '>'
     * comparisons, and `NaN > LIMIT` is false — so a single NaN permanently poisons the molecule's
     * position. We drop it to zero and shout into the log (gated on PC_LOG_DATA_INCONSISTENCY).
     */
    template<typename LogT>
    __device__ __forceinline__ float2 clamp_acceleration(
        float2 acc, LogT& gpu_log, uint32_t domain_idx, uint32_t mol_idx)
    {
        using namespace core::config::physics;

        if (!isfinite(acc.x) || !isfinite(acc.y)) {
#if PC_LOG_DATA_INCONSISTENCY
            gpu_log.push_fields(core::log::NONFINITE_ACCELERATION,
                gpu_log.encode_dom(domain_idx), mol_idx,
                __float_as_uint(acc.x), __float_as_uint(acc.y));
#endif
            return make_float2(0.0f, 0.0f);
        }

        const float acc_sq = acc.x * acc.x + acc.y * acc.y;

        // Fast check via squared magnitude (no sqrt)
        if (acc_sq <= MAX_ACCELERATION_PER_STEP_SQ) {
            return acc;
        }

        // Exceeds the maximum - normalize and scale
        const float inv_magnitude = rsqrtf(acc_sq);
        return make_float2(
            acc.x * inv_magnitude * MAX_ACCELERATION_PER_STEP,
            acc.y * inv_magnitude * MAX_ACCELERATION_PER_STEP
        );
    }

    /**
     * Clamps the angular acceleration to the configured technical limit.
     */
    __device__ __forceinline__ float clamp_angular_acceleration(float ang_acc)
    {
        using namespace core::config::molecules;

        return fminf(fmaxf(ang_acc, -ANGULAR_ACCELERATION_LIMIT), ANGULAR_ACCELERATION_LIMIT);
    }

    // ============================================================================
    // Fixed-point acceleration accumulators (determinism D2)
    //
    // Every writer into the per-molecule acceleration accumulators encodes its
    // contribution through these helpers; integer addition is associative, so
    // the accumulated value no longer depends on the racy order of atomicAdds.
    //
    // SANCTIONED PHYSICS CHANGE (owner-approved 2026-07-07): the magnitude
    // clamp applies to each PARTIAL sum (per contribution / representative)
    // instead of only the full sum. Results differ from pre-D2 only when a
    // single molecule receives multiple individually saturated
    // (>MAX_ACCELERATION_PER_STEP) contributions — a regime the config itself
    // documents as "stable, but physically meaningless". The integrator's
    // full-sum clamp stays and absorbs the <=16-contribution overshoot.
    // A non-finite contribution encodes to zero (pre-D2 a NaN/Inf poisoned the
    // whole sum and the integrator sanitized it to zero — now only the broken
    // fragment is dropped).
    // ============================================================================

    // Clamp the contribution VECTOR by magnitude (preserves direction — the
    // owner-sanctioned invariant), then encode to fixed point, round-to-nearest.
    __device__ __forceinline__ int2 encode_accel(float2 a)
    {
        using namespace core::config::physics;
        if (!isfinite(a.x) || !isfinite(a.y)) return make_int2(0, 0);
        const float sq = a.x * a.x + a.y * a.y;
        if (sq > MAX_ACCELERATION_PER_STEP_SQ) {
            const float scale = rsqrtf(sq) * MAX_ACCELERATION_PER_STEP;
            a.x *= scale;
            a.y *= scale;
        }
        return make_int2(__float2int_rn(a.x * ACCEL_FIXED_SCALE),
                         __float2int_rn(a.y * ACCEL_FIXED_SCALE));
    }

    __device__ __forceinline__ int encode_ang_accel(float t)
    {
        if (!isfinite(t)) return 0;
        t = fminf(fmaxf(t, -core::config::molecules::ANGULAR_ACCELERATION_LIMIT),
                  core::config::molecules::ANGULAR_ACCELERATION_LIMIT);
        return __float2int_rn(t * core::config::physics::ANG_ACCEL_FIXED_SCALE);
    }

    __device__ __forceinline__ float2 decode_accel(int2 q)
    {
        using namespace core::config::physics;
        return make_float2(static_cast<float>(q.x) * ACCEL_FIXED_INV_SCALE,
                           static_cast<float>(q.y) * ACCEL_FIXED_INV_SCALE);
    }

    __device__ __forceinline__ float decode_ang_accel(int q)
    {
        using namespace core::config::physics;
        return static_cast<float>(q) * ANG_ACCEL_FIXED_INV_SCALE;
    }
}
