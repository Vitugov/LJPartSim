#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/helpers/acceleration_helpers.cuh"
#include "core/common/float2_operations.h"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::lj::forces {

    // ============================================================================
    // LJ force math shared by the force kernels: pair parameters and the
    // 12-6 force helper (compute_interaction). Device helpers only — the
    // operation itself lives in lj_interaction_operation.cuh. (The WCA wall
    // helper was removed: the frozen skin freezes molecules 3 chunks before a
    // no-neighbor edge, so no live site ever reached the wall's ~1.12*sigma
    // range; the open-boundary mode has no walls by definition.)
    // ============================================================================

    struct LjPairParameters {
        float sigma;
        float epsilon_24;
        float lambda;
    };

    __device__ __forceinline__ LjPairParameters get_pair_lj_parameters(
        data_set::LJPotential first_type_data, data_set::lambda_t first_lambda,
        data_set::LJPotential second_type_data, data_set::lambda_t second_lambda) {
        return {
            .sigma = first_type_data.get_sigma_half() + second_type_data.get_sigma_half(),
            .epsilon_24 = first_type_data.get_eps_24_sqrt() * second_type_data.get_eps_24_sqrt(),
            // λ-lifecycle (F13 §5, owner-sanctioned single touch of the fused
            // path): min(λᵢ, λⱼ) soft-intro pair combination. Mature pairs are
            // BIT-EXACT with the old hardcoded 1.0f — get_index()'s fast path
            // returns exactly 1.0f and fminf(1,1) == 1.0f (gates: fused-kernel
            // ncu Duration + self-variance on the standard scene).
            .lambda = fminf(first_lambda.get_index(), second_lambda.get_index())
        };
    }

    __device__ __forceinline__ bool compute_interaction(LjPairParameters parameters, const float2 lj_pos, const float2 neighbor_pos, float2* force) {
        {
            float2 delta = make_float2(lj_pos.x - neighbor_pos.x, lj_pos.y - neighbor_pos.y);
            float distance_sq = delta.x * delta.x + delta.y * delta.y;
            const float cutoff = parameters.sigma * core::config::lj::CUT_RADIUS_IN_SIGMA;
            const float tech_min_distance = 0.3f * parameters.sigma;
            *force = make_float2(0.0f, 0.0f);
            if (distance_sq > cutoff * cutoff) {
                return false;
            }

            distance_sq = fmaxf(distance_sq, 1e-10f);
            if (distance_sq < tech_min_distance * tech_min_distance)
            {
                delta *= tech_min_distance * rsqrtf(distance_sq);
                distance_sq = tech_min_distance * tech_min_distance;
            }
            const float sigma_sq = parameters.sigma * parameters.sigma;
            const float invDist = rsqrtf(distance_sq);
            const float invDist2 = invDist * invDist;
            const float sigma2DivR2 = sigma_sq * invDist2;
            const float sigma6DivR6 = sigma2DivR2 * sigma2DivR2 * sigma2DivR2;
            const float sigma12DivR12 = sigma6DivR6 * sigma6DivR6;

            *force = parameters.lambda * parameters.epsilon_24 * invDist2 *
                (2.0f * sigma12DivR12 - sigma6DivR6) * delta;

            return true;
        }
    }

    // ========================================================================
    // compute_pair_potential — the EXACT primitive of compute_interaction's
    // applied force (energymeter design §4.1). MIRROR CONTRACT: any change to
    // the force above MUST be mirrored here (that is why the pair lives in one
    // file); the meter's u_lj column is honest only while U' == -F holds.
    // Mirrored modifications:
    //   - truncated-SHIFTED book: u(r) = [U(r) − U(r_c)]·λ, 0 outside the cut
    //     (the shift is the primitive of the truncation — no phantom steps);
    //   - the 0.3σ distance floor: below it the applied force magnitude is
    //     CONSTANT, so the primitive continues LINEARLY (never the 1/r¹² book);
    //   - the pair-level λ multiplies the whole applied force -> multiplies u.
    // U(r) = (ε24/6)·((σ/r)¹² − (σ/r)⁶) — the primitive of the kernel's
    // F = λ·ε24·(2 s12 − s6)/r² · Δ⃗ with U(∞) = 0.
    // Meter-side bookkeeping (clip + ½ per side + quantization) stays in the
    // P-pass (energymeter_phase.cuh) — accounting, not pair physics.
    // ========================================================================
    __device__ __forceinline__ float compute_pair_potential(
        const LjPairParameters p,
        const float2 lj_pos, const float2 neighbor_pos)
    {
        const float2 delta = make_float2(
            lj_pos.x - neighbor_pos.x, lj_pos.y - neighbor_pos.y);
        float distance_sq = delta.x * delta.x + delta.y * delta.y;
        const float cutoff = p.sigma * core::config::lj::CUT_RADIUS_IN_SIGMA;
        if (distance_sq > cutoff * cutoff) return 0.0f;
        distance_sq = fmaxf(distance_sq, 1e-10f);

        const float sigma_sq = p.sigma * p.sigma;
        const float tech_min_distance = 0.3f * p.sigma;
        float linear_tail = 0.0f;
        if (distance_sq < tech_min_distance * tech_min_distance) {
            // Applied-force floor: |F| frozen at F(0.3σ) -> linear continuation.
            const float r = sqrtf(distance_sq);
            const float inv_floor_sq = 1.0f / (tech_min_distance * tech_min_distance);
            const float s2f = sigma_sq * inv_floor_sq;
            const float s6f = s2f * s2f * s2f;
            const float f_mag = p.epsilon_24 * (2.0f * s6f * s6f - s6f)
                / tech_min_distance;
            linear_tail = f_mag * (tech_min_distance - r);
            distance_sq = tech_min_distance * tech_min_distance;
        }

        const float inv_r2 = 1.0f / distance_sq;
        const float s2 = sigma_sq * inv_r2;
        const float s6 = s2 * s2 * s2;
        // The shift constant: U(r_c)·6/ε24 at s6c = (1/CUT)⁶ — compile-time.
        constexpr float INV_CUT2 = 1.0f
            / (core::config::lj::CUT_RADIUS_IN_SIGMA * core::config::lj::CUT_RADIUS_IN_SIGMA);
        constexpr float S6C = INV_CUT2 * INV_CUT2 * INV_CUT2;
        constexpr float SHIFT6 = S6C * S6C - S6C;   // (s12c − s6c)
        const float u_unshifted6 = s6 * s6 - s6;    // (s12 − s6)
        return p.lambda * ((p.epsilon_24 * (1.0f / 6.0f))
            * (u_unshifted6 - SHIFT6) + linear_tail);
    }
}
