#pragma once

#include <cuda_runtime.h>
#include "physics/fields/fields_state.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/domain.h"
#include "core/configs/domains_config.h"
#include "core/domain_offset.h"

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// Far tier (§4, refined): QUARTER-domain COM blocks (37.5 Å) + all-pairs
	// with the radial complement of the grid taper: the grid tier covers
	// r < 75 Å with weight T(r) (ring-clipped, tapered), the far tier adds
	// every block pair with weight 1 − T(d_COM). The sum is a smooth
	// partition of unity — no coverage hole between the grid box and the far
	// tier (a whole-domain tier at Chebyshev >= 2 left the 75..150 Å ring
	// uncovered: measured 22% RMS force error; quarter blocks close it).
	// Block lumping error at the inner edge: (18.75/75)² ≈ 6% per pair.
	//
	// Coordinates are RECT-ORIGIN-RELATIVE floats. Cost: (4·N_dom)² pair
	// evaluations once per update — ~13M at the 900-domain reference, trivial.
	// ========================================================================

	static constexpr int COM_BLOCK_SIZE = 256;
	static constexpr int FAR_BLOCK_SIZE = 128;
	static constexpr int QUARTERS = 4;   // 2x2 sub-blocks per domain

	// Same shape as the host table's outer taper (field_kernel_table.h);
	// float here — the complement mismatch vs the double-built table is
	// second-order in the taper band.
	__device__ __forceinline__
	float far_taper(const float r) {
		constexpr float cutoff = core::config::fields::GRID_CUT_RADIUS;
		constexpr float t0 = cutoff * core::config::fields::TAPER_START_FRACTION;
		if (r <= t0) return 1.0f;
		if (r >= cutoff) return 0.0f;
		const float t = (r - t0) / (cutoff - t0);
		return 1.0f - t * t * (3.0f - 2.0f * t);
	}

	__device__ __forceinline__
	int quarter_of(const float2 local_pos) {
		const int qx = (local_pos.x >= 0.5f * core::config::domains::WIDTH_F) ? 1 : 0;
		const int qy = (local_pos.y >= 0.5f * core::config::domains::HEIGHT_F) ? 1 : 0;
		return qy * 2 + qx;
	}

	// Per-quarter (Σm, Σm·x, Σm·y) reduction; x/y rect-origin-relative.
	static __global__ void quarter_com_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		const float* mass_table,
		float4* quarter_com,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;

		__shared__ float sh_acc[QUARTERS][3];
		if (threadIdx.x < QUARTERS) {
			sh_acc[threadIdx.x][0] = 0.0f;
			sh_acc[threadIdx.x][1] = 0.0f;
			sh_acc[threadIdx.x][2] = 0.0f;
		}
		__syncthreads();

		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain != nullptr) {
			const int2 dom = offsets[domain_idx]->domain_offset;
			const float base_x = (dom.x - grid.origin.x) * core::config::domains::WIDTH_F;
			const float base_y = (dom.y - grid.origin.y) * core::config::domains::HEIGHT_F;
			const int n = static_cast<int>(domain->molecules_count);
			for (int i = threadIdx.x; i < n; i += blockDim.x) {
				const float2 pos = domain->molecules.position[i];
				const float mass = mass_table[domain->molecules.molecule_type_id[i].index()];
				const int q = quarter_of(pos);
				atomicAdd(&sh_acc[q][0], mass);
				atomicAdd(&sh_acc[q][1], mass * (base_x + pos.x));
				atomicAdd(&sh_acc[q][2], mass * (base_y + pos.y));
			}
		}
		__syncthreads();

		if (threadIdx.x < QUARTERS) {
			quarter_com[domain_idx * QUARTERS + threadIdx.x] = make_float4(
				sh_acc[threadIdx.x][0], sh_acc[threadIdx.x][1],
				sh_acc[threadIdx.x][2], 0.0f);
		}
	}

	// Far field at each target quarter's COM, per unit G:
	//   Σ_blocks m_b · Δ / (|Δ|² + ε²)^((p+1)/2) · (1 − T(|Δ|)).
	// One BLOCK per target quarter, threads stride the source blocks with a
	// shared-memory reduction (a thread-per-quarter version left ~99% of the
	// GPU idle at the 900-domain reference: 883 µs -> block-parallel).
	static __global__ void quarter_far_kernel(
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		const float4* __restrict__ quarter_com,
		float2* quarter_far,
		const int domains_count,
		const int law_p,
		const float eps_soft)
	{
		const int tq = blockIdx.x;
		if (tq >= domains_count * QUARTERS) return;
		const int domain_idx = tq / QUARTERS;
		const int q = tq - domain_idx * QUARTERS;

		// Evaluation point: the quarter's own mass COM; an empty quarter
		// falls back to its geometric center.
		const float4 ct = quarter_com[tq];
		const int2 di = offsets[domain_idx]->domain_offset;
		float px, py;
		if (ct.x > 0.0f) {
			px = ct.y / ct.x;
			py = ct.z / ct.x;
		} else {
			const float half_w = 0.5f * core::config::domains::WIDTH_F;
			const float half_h = 0.5f * core::config::domains::HEIGHT_F;
			px = (di.x - grid.origin.x) * core::config::domains::WIDTH_F
			   + ((q & 1) ? 1.5f : 0.5f) * half_w;
			py = (di.y - grid.origin.y) * core::config::domains::HEIGHT_F
			   + ((q >> 1) ? 1.5f : 0.5f) * half_h;
		}

		const float eps_sq = eps_soft * eps_soft;
		float ex = 0.0f, ey = 0.0f;
		const int total = domains_count * QUARTERS;
		for (int j = threadIdx.x; j < total; j += blockDim.x) {
			const float4 cj = quarter_com[j];
			if (cj.x <= 0.0f) continue;
			const float rx = cj.y / cj.x - px;
			const float ry = cj.z / cj.x - py;
			const float r_sq = rx * rx + ry * ry;
			const float w = 1.0f - far_taper(sqrtf(r_sq));
			if (w <= 0.0f) continue;   // inside the grid tier's full-strength zone
			const float soft = r_sq + eps_sq;
			const float inv = (law_p == 1) ? __frcp_rn(soft)
			                               : __frcp_rn(soft) * rsqrtf(soft);
			ex += w * cj.x * rx * inv;
			ey += w * cj.x * ry * inv;
		}

		__shared__ float sh_ex[FAR_BLOCK_SIZE];
		__shared__ float sh_ey[FAR_BLOCK_SIZE];
		sh_ex[threadIdx.x] = ex;
		sh_ey[threadIdx.x] = ey;
		__syncthreads();
		for (int stride = FAR_BLOCK_SIZE / 2; stride > 0; stride >>= 1) {
			if (threadIdx.x < stride) {
				sh_ex[threadIdx.x] += sh_ex[threadIdx.x + stride];
				sh_ey[threadIdx.x] += sh_ey[threadIdx.x + stride];
			}
			__syncthreads();
		}
		if (threadIdx.x == 0) {
			quarter_far[tq] = make_float2(sh_ex[0], sh_ey[0]);
		}
	}
}
