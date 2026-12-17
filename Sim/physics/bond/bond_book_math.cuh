#pragma once

#include <cuda_runtime.h>
#include <cmath>
#include "data_set/structures/lj_bond_scalars.h"

namespace particle_craft::physics_engine::bond {

	// ========================================================================
	// The ONE book library (bond_physics_spec §7.1, variant Г): the exact
	// antiderivative forms of the bond-world potentials, shared by EVERY
	// consumer — the P2 thermal-verdict price/rate, the P3 event bookings,
	// the P3 fade booking, the energymeter u_bond/u_wall. The forces package
	// adds F = −dU/dr next to each form (the fieldcore host-mirror tripwire).
	//
	// Pair scalars are the П3 factorization (lj_bond_scalars_lookup.h):
	// every combiner below is a COMMUTATIVE single expression (sum/product) —
	// bit-identical from both sides of a bond (the c_sum seam discipline).
	//
	// Ladder multipliers (spec §8): r_e = 2^(1/6)·σ_AB, taper on
	// [2.1σ, 2.5σ] (package 2-minimal 2026-08-01: the window moved out from
	// [1.6σ, 2.0σ] with the 2.5σ cut — tail room for the ᾱ stretch),
	// smoothstep 1 − t²(3−2t).
	// ========================================================================

	struct BondPairScalars {
		float sigma_ab;     // σ_AB = sigma_half_i + sigma_half_j
		float eps_b;        // ε_B_AB = sqrt_eps_B_i · sqrt_eps_B_j
		float eps_wall;     // ε_wall_AB = sqrt_w_i · sqrt_w_j
		float alpha_abs;    // α_abs = alpha_abs_half_i + alpha_abs_half_j
	};

	__host__ __device__ __forceinline__
	BondPairScalars combine_bond_pair(const data_set::LJBondScalars& a,
	                                  const data_set::LJBondScalars& b,
	                                  const float sigma_half_a,
	                                  const float sigma_half_b)
	{
		BondPairScalars s;
		s.sigma_ab  = sigma_half_a + sigma_half_b;        // commutative sum
		s.eps_b     = a.sqrt_eps_B * b.sqrt_eps_B;        // commutative product
		s.eps_wall  = a.sqrt_w * b.sqrt_w;                // commutative product
		s.alpha_abs = a.alpha_abs_half + b.alpha_abs_half;// commutative sum
		return s;
	}

	__host__ __device__ __forceinline__
	float bond_r_e(const float sigma_ab) {
		return 1.122462048f * sigma_ab;   // 2^(1/6)·σ_AB — the σ-theorem anchor
	}

	// U_WCA(r; ε) — the shifted repulsive branch (§5.1): 0 at r_e and beyond,
	// continuous (no phantom steps in the book).
	__host__ __device__ __forceinline__
	float bond_u_wca(const float r, const float sigma_ab, const float eps)
	{
		if (r >= bond_r_e(sigma_ab)) return 0.0f;
		const float s = sigma_ab / r;
		const float s2 = s * s;
		const float s6 = s2 * s2 * s2;
		return 4.0f * eps * (s6 * s6 - s6) + eps;
	}

	// U_M(r) — the Morse well (§5.1): ε_B·[(1 − e^(−α(r − r_e)))² − 1];
	// −ε_B at r_e, → 0 as r grows.
	// (An expm1 form — g = −expm1(−αδ), killing the 1−exp cancellation at the
	// bottom — was TRIED AND REVERTED 2026-08-01, commits f999c0d/revert: the
	// bonddrift ladder moved ≤2%, so the ᾱ=2.5 diagonal excess is real
	// dynamics, not float noise, and the accuracy did not justify expm1f's
	// cost in the hot bond walk. Do not re-derive.)
	__host__ __device__ __forceinline__
	float bond_u_morse(const float r, const float sigma_ab,
	                   const float eps_b, const float alpha_abs)
	{
#ifdef __CUDA_ARCH__
		const float e = __expf(-alpha_abs * (r - bond_r_e(sigma_ab)));
#else
		const float e = std::exp(-alpha_abs * (r - bond_r_e(sigma_ab)));
#endif
		const float g = 1.0f - e;
		return eps_b * (g * g - 1.0f);
	}

	// The force taper T(r) (§5.1): 1 below 2.1σ, smoothstep down to an EXACT
	// 0 at 2.5σ (the clamp IS the geometric-cut freeness).
	__host__ __device__ __forceinline__
	float bond_taper(const float r, const float sigma_ab)
	{
		float t = (r - 2.1f * sigma_ab) / (0.4f * sigma_ab);
		t = fminf(fmaxf(t, 0.0f), 1.0f);
		return 1.0f - t * t * (3.0f - 2.0f * t);
	}

	// The unweighted bond core (Д1/Д6; wall retype 2026-08-01, see
	// docs/bond_wall_retype_plan.md): U_bond(r) = U_WCA(r; ε_wall) + U_M·T —
	// the wall is the WORLD's wall, a bond only ADDS the Morse well, so the
	// excluded volume of a pair is identical bonded/unbonded and the 57·ε_B
	// term leaves the frozen-oscillator budget (validator §3.1.4).
	__host__ __device__ __forceinline__
	float bond_u_bond(const float r, const BondPairScalars& s)
	{
		return bond_u_wca(r, s.sigma_ab, s.eps_wall)
			+ bond_u_morse(r, s.sigma_ab, s.eps_b, s.alpha_abs) * bond_taper(r, s.sigma_ab);
	}

	// ------------------------------------------------------------------------
	// FORCE FORMS (P3, spec §5.2) — the exact NEGATIVE DERIVATIVES of the
	// book forms above (the meter's carrying rule: the book U of every member
	// is the exact antiderivative of the APPLIED force; the fieldcore mirror
	// discipline — force and book live in ONE file so they cannot drift).
	// Convention: each helper returns the scalar s = f(r)/r with f = −dU/dr,
	// so the force vector on site i is s·delta (delta = pos_i − pos_j).
	// ------------------------------------------------------------------------

	// WCA wall force (§5.1): the full 12-6 force truncated at r_e — the exact
	// −dU/dr of bond_u_wca (the +ε shift has zero derivative). The 0.3σ tech
	// floor mirrors the LJ kernel: below it |F| freezes at F(0.3σ) — the U
	// form must gain the matching linear continuation IF a consumer ever
	// books that region (bonded pairs never reach it — the wall).
	__host__ __device__ __forceinline__
	float bond_wca_force_over_r(float r2, const float sigma_ab, const float eps)
	{
		const float r_e = bond_r_e(sigma_ab);
		if (r2 >= r_e * r_e) return 0.0f;
		r2 = fmaxf(r2, 1e-10f);
		const float tech = 0.3f * sigma_ab;
		float scale = 1.0f;
		if (r2 < tech * tech) {
			// frozen |F| along the true direction: F(tech)·(delta/|delta|)
			// = [24ε(2s12−s6)/tech]·delta·invDist — fold into the factor.
#ifdef __CUDA_ARCH__
			scale = tech * rsqrtf(r2);
#else
			scale = tech / std::sqrt(r2);
#endif
			r2 = tech * tech;
		}
		const float s2 = (sigma_ab * sigma_ab) / r2;
		const float s6 = s2 * s2 * s2;
		return scale * 24.0f * eps * (2.0f * s6 * s6 - s6) / r2;
	}

	// The tapered Morse force: the FULL derivative f = −d(U_M·T)/dr =
	// T·(−U_M') + (−U_M)·(−T') — the taper is part of the applied force, so
	// the book U_M·T stays its exact antiderivative (U' == −F by
	// construction; §5.2's «T·F_Морзе» shorthand implemented honestly).
	__host__ __device__ __forceinline__
	float bond_morse_tapered_force_over_r(const float r, const BondPairScalars& s)
	{
#ifdef __CUDA_ARCH__
		const float e = __expf(-s.alpha_abs * (r - bond_r_e(s.sigma_ab)));
		const float inv_r = __frcp_rn(fmaxf(r, 1e-5f));
#else
		const float e = std::exp(-s.alpha_abs * (r - bond_r_e(s.sigma_ab)));
		const float inv_r = 1.0f / std::fmax(r, 1e-5f);
#endif
		const float g = 1.0f - e;
		const float u_m = s.eps_b * (g * g - 1.0f);
		const float f_m = -2.0f * s.alpha_abs * s.eps_b * e * g;   // −U_M'
		// taper + its derivative (0 outside [2.1σ, 2.5σ])
		float t = (r - 2.1f * s.sigma_ab) / (0.4f * s.sigma_ab);
		float taper = 1.0f, dtaper = 0.0f;
		if (t >= 1.0f) { taper = 0.0f; }
		else if (t > 0.0f) {
			taper = 1.0f - t * t * (3.0f - 2.0f * t);
			dtaper = -6.0f * t * (1.0f - t) / (0.4f * s.sigma_ab);
		}
		return (f_m * taper - u_m * dtaper) * inv_r;
	}

	// The full unweighted bond-core force (Д1): WCA(ε_wall) + the tapered
	// Morse (the exact −dU/dr of bond_u_bond above — the mirror contract).
	__host__ __device__ __forceinline__
	float bond_core_force_over_r(const float r2, const BondPairScalars& s)
	{
#ifdef __CUDA_ARCH__
		const float r = r2 > 0.0f ? r2 * rsqrtf(r2) : 0.0f;
#else
		const float r = std::sqrt(r2);
#endif
		return bond_wca_force_over_r(r2, s.sigma_ab, s.eps_wall)
			+ bond_morse_tapered_force_over_r(r, s);
	}

	// The event library (Б′ §2.4, the blend form of Д4): a birth swaps the
	// COLD channel of the pair — (1−liq_pair)·U_W(ε_wall) out, (1−liq_pair)·B
	// in — so the transition pays/credits the weighted difference of the two
	// book forms at the event point. The liq·LJ member is continuous through
	// birth AND death and does not enter; λ = 1 by the maturity gate.
	//   δ = ½·(1−liq_pair)·(U_W(ε_wall) − B(r))
	//   δ < 0 → refuse (compressed birth, B > 0 — cut by SIGN);
	//   δ ≥ 0 → credit each side's own e_int.
	// At liq_pair = 1 (in/above the runway band) δ ≡ 0: births are free there
	// by construction — the band's energy neutrality is this line. The death
	// side needs no library call at all: at the 2.5σ cut both book forms are
	// identically 0 (U_W dies at r_e, the Morse term dies with the taper).
	// Wall retype 2026-08-01: both sides of the swap now carry the SAME
	// U_WCA(ε_wall) expression with identical arguments — the wall terms
	// cancel bit-exactly and δ ≡ −½(1−liq)·U_M·T at EVERY r (a birth never
	// swaps walls). The general form below is kept on purpose.
	__host__ __device__ __forceinline__
	float bond_event_delta_per_side(const float r, const BondPairScalars& s,
	                                const float liq_pair)
	{
		return 0.5f * (1.0f - liq_pair)
			* (bond_u_wca(r, s.sigma_ab, s.eps_wall) - bond_u_bond(r, s));
	}
}
