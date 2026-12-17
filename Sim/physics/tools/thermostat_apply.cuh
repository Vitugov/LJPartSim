#pragma once

#include <cuda_runtime.h>
#include "physics/tools/tools_state.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/lookup_tables.h"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/tools/tool_anchor.cuh"
// The energymeter ledger door + the flow gate (v2, owner-sanctioned single
// touch of the tools module — see rescale_and_book below).
#include "data_set/structures/measurement_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "core/configs/physics_config.h"
#include "core/configs/molecules_config.h"


namespace particle_craft::physics_engine::tools
{
	// ========================================================================
	// Berendsen-style rescale toward target (F5). THERMAL COMPONENT ONLY
	// (F5-R4, hard requirement): v' = v̄ + λ·(v − v̄) with v̄ = Σmv/Σm — a
	// naive rescale would damp bulk flow and kill the convection currents the
	// zones exist to drive. ω' = λ·ω (no bulk-rotation concept, R2). λ is
	// computed from the THERMAL temperature T_th = (Σm|v−v̄|² + ΣIω²)/Σm
	// (identity: Σm|v−v̄|² = Σm|v|² − |Σmv|²/Σm — no second pass), so a
	// uniform stream's thermal variance converges to target while its mean
	// velocity is untouched. Guards: N == 0 / Σm ≈ 0 / T_th ≈ 0 -> no-op,
	// never NaN; λ clamped to a sane per-update band (belt-and-suspenders
	// against tiny-N spikes). Post-apply speeds respect the existing
	// VELOCITY / ANGULAR_VELOCITY caps (F5-R6). Skin molecules are never
	// touched (F5-R7).
	// ========================================================================

	static constexpr int APPLY_BLOCK_SIZE = 256;
	static constexpr float LAMBDA_MIN = 0.5f;
	static constexpr float LAMBDA_MAX = 2.0f;
	static constexpr float TEMP_KIN_EPS = 1e-10f;

	// λ + v̄ from the accumulators. False = no-op (guards tripped).
	__device__ __forceinline__
	bool compute_thermostat_scale(const DomainTempAccum& a, float target_kin,
	                              float coupling, float2& vbar_out, float& lambda_out)
	{
		if (a.count <= 0 || a.m_sum <= TEMP_MASS_EPS) return false;
		const float inv_m = 1.0f / a.m_sum;
		const float2 vbar = make_float2(a.mv_x * inv_m, a.mv_y * inv_m);
		const float thermal2 = a.e2_sum - (a.mv_x * a.mv_x + a.mv_y * a.mv_y) * inv_m;
		const float t_th = (fmaxf(thermal2, 0.0f) + a.rot_sum) * inv_m;
		if (t_th <= TEMP_KIN_EPS) return false;   // rescaling cannot create motion from rest

		float lambda = sqrtf(fmaxf(1.0f + coupling * (target_kin / t_th - 1.0f), 0.0f));
		lambda = fminf(fmaxf(lambda, LAMBDA_MIN), LAMBDA_MAX);
		vbar_out = vbar;
		lambda_out = lambda;
		return true;
	}

	// v' = v̄ + λ(v − v̄), ω' = λω + the existing stability caps.
	__device__ __forceinline__
	void rescale_molecule(data_set::Domain* domain, int i, float2 vbar, float lambda)
	{
		float2 v = domain->molecules.velocity[i];
		v.x = vbar.x + lambda * (v.x - vbar.x);
		v.y = vbar.y + lambda * (v.y - vbar.y);

		const float v2 = v.x * v.x + v.y * v.y;
		if (v2 > core::config::physics::VELOCITY_LIMIT_SQ) {
			const float scale = core::config::physics::VELOCITY_LIMIT * rsqrtf(v2);
			v.x *= scale;
			v.y *= scale;
		}

		float w = lambda * domain->molecules.angular_velocity[i].to_float();
		w = fminf(fabsf(w), core::config::molecules::ANGULAR_VELOCITY_LIMIT)
		  * copysignf(1.0f, w);

		domain->molecules.velocity[i] = v;
		domain->molecules.angular_velocity[i] = data_set::ang_vel_t(w);
	}

	// Energymeter v2 hook (owner-sanctioned single touch, 2026-07-16): rescale
	// the molecule and book the EXACT kinetic-energy change into the domain's
	// thermostat-work flow slot. The delta is measured on the STORED values —
	// the velocity cap included, so the meter mirrors what was applied, not
	// the λ formula. Per-contribution quantization happens inside the ledger
	// door BEFORE the int64 atomic (order-free, the D2 rule). flow_on == 0
	// (no meter session) = the plain rescale, zero extra writes — dormant
	// bit-exactness is untouched.
	__device__ __forceinline__ void rescale_and_book(
		data_set::Domain* domain, int i, float2 vbar, float lambda,
		const data_set::LookupTables& lookups, const uint32_t flow_on)
	{
		if (flow_on == 0u) {
			rescale_molecule(domain, i, vbar, lambda);
			return;
		}
		const float2 v0 = domain->molecules.velocity[i];
		const float  w0 = domain->molecules.angular_velocity[i].to_float();
		rescale_molecule(domain, i, vbar, lambda);
		const float2 v1 = domain->molecules.velocity[i];
		const float  w1 = domain->molecules.angular_velocity[i].to_float();
		const uint16_t type = domain->molecules.molecule_type_id[i].index();
		const float inv_m = lookups.catalog.inv_mass_of(type);
		const float m = (inv_m > 0.0f) ? 1.0f / inv_m : 0.0f;
		const float inv_moi = lookups.catalog.inv_moi_of(type);
		const float moi = (inv_moi > 0.0f) ? 1.0f / inv_moi : 0.0f;
		const float de = 0.5f * m * ((v1.x * v1.x + v1.y * v1.y)
		                           - (v0.x * v0.x + v0.y * v0.y))
		               + 0.5f * moi * (w1 * w1 - w0 * w0);
		data_set::meter_book_flow(&domain->meter_w_thermostat, de);
	}

	// --- zones: capacity-sized grid over the compact stamp list, early exit
	//     on the DEVICE count (ToolsLookup, §2.6); thread 0 computes λ from
	//     the domain's accumulators (preamble, no separate finalize launch),
	//     the block applies. ---
	__global__ void zone_apply_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainNeighbors* neighbors,
		data_set::LookupTables lookups,
		const int layer,
		const ZoneStampEntry* stamps,
		const DomainTempAccum* accum,
		data_set::DomainWorkspaceAccessor workspaces,
		const int open_boundary)
	{
		const int s = blockIdx.x;
		if (s >= lookups.tools.ptr->stamp_count[layer]) return;
		const ZoneStampEntry stamp = stamps[s];
		data_set::Domain* domain = accessor.get_domain(stamp.domain_idx);
		if (domain == nullptr) return;
		// v2 flow gate — a field read, not an argument (owner rule); uniform
		// across slots, hoisted out of the loop.
		const uint32_t flow_on = workspaces.workspace(stamp.domain_idx)->measurement.flow_on;

		__shared__ float2 sh_vbar;
		__shared__ float  sh_lambda;
		__shared__ int    sh_apply;
		if (threadIdx.x == 0) {
			float2 vbar; float lambda;
			sh_apply = compute_thermostat_scale(accum[stamp.domain_idx],
				stamp.target_kin, stamp.coupling, vbar, lambda) ? 1 : 0;
			if (sh_apply != 0) { sh_vbar = vbar; sh_lambda = lambda; }
		}
		__syncthreads();
		if (sh_apply == 0) return;

		const uint32_t skin = frozen_skin::build_side_mask(neighbors[stamp.domain_idx], open_boundary);
		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			if (skin != 0u && frozen_skin::is_frozen(skin,
				DomOps::Grid::pos_to_chunk_coords_raw(domain->molecules.position[i]))) {
				continue;
			}
			rescale_and_book(domain, i, sh_vbar, sh_lambda, lookups, flow_on);
		}
	}

	// --- brush: 9 fixed anchor blocks (§2.6), per-molecule disk test,
	//     ONE shared accumulator across the coverage (block-reduce +
	//     thread-0 atomics into the device scratch). Runs AFTER ZoneApply —
	//     the manual tool wins on overlap with a scenario boundary condition. ---
	__global__ void brush_measure_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainNeighbors* neighbors,
		data_set::LookupTables lookups,
		const int layer,
		DomainTempAccum* brush_accum,
		const int open_boundary)
	{
		const data_set::ToolsBrushParams brush = lookups.tools.ptr->brush[layer];
		int domain_idx; float2 center;
		if (!tool_block_domain(brush.anchor, neighbors, blockIdx.x, domain_idx, center)) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const float r2 = brush.radius * brush.radius;

		__shared__ float sh_m  [APPLY_BLOCK_SIZE];
		__shared__ float sh_mvx[APPLY_BLOCK_SIZE];
		__shared__ float sh_mvy[APPLY_BLOCK_SIZE];
		__shared__ float sh_e2 [APPLY_BLOCK_SIZE];
		__shared__ float sh_rot[APPLY_BLOCK_SIZE];
		__shared__ int   sh_n  [APPLY_BLOCK_SIZE];

		const uint32_t skin = frozen_skin::build_side_mask(neighbors[domain_idx], open_boundary);
		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		float m_sum = 0.0f, mv_x = 0.0f, mv_y = 0.0f, e2 = 0.0f, rot = 0.0f;
		int n = 0;
		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			const float dx = pos.x - center.x, dy = pos.y - center.y;
			if (dx * dx + dy * dy >= r2) continue;
			if (skin != 0u && frozen_skin::is_frozen(skin,
				DomOps::Grid::pos_to_chunk_coords_raw(pos))) {
				continue;
			}
			const uint16_t type = domain->molecules.molecule_type_id[i].index();
			const float inv_m = lookups.catalog.inv_mass_of(type);
			const float m = (inv_m > 0.0f) ? (1.0f / inv_m) : 0.0f;
			const float2 v = domain->molecules.velocity[i];
			const float w = domain->molecules.angular_velocity[i].to_float();
			const float inv_moi = lookups.catalog.inv_moi_of(type);
			const float moi = (inv_moi > 0.0f) ? (1.0f / inv_moi) : 0.0f;
			m_sum += m; mv_x += m * v.x; mv_y += m * v.y;
			e2 += m * (v.x * v.x + v.y * v.y);
			rot += moi * w * w;
			++n;
		}

		sh_m[threadIdx.x] = m_sum;   sh_mvx[threadIdx.x] = mv_x;
		sh_mvy[threadIdx.x] = mv_y;  sh_e2[threadIdx.x] = e2;
		sh_rot[threadIdx.x] = rot;   sh_n[threadIdx.x] = n;
		__syncthreads();
		for (int s = blockDim.x / 2; s > 0; s >>= 1) {
			if (threadIdx.x < s) {
				sh_m  [threadIdx.x] += sh_m  [threadIdx.x + s];
				sh_mvx[threadIdx.x] += sh_mvx[threadIdx.x + s];
				sh_mvy[threadIdx.x] += sh_mvy[threadIdx.x + s];
				sh_e2 [threadIdx.x] += sh_e2 [threadIdx.x + s];
				sh_rot[threadIdx.x] += sh_rot[threadIdx.x + s];
				sh_n  [threadIdx.x] += sh_n  [threadIdx.x + s];
			}
			__syncthreads();
		}
		if (threadIdx.x == 0 && sh_n[0] > 0) {
			atomicAdd(&brush_accum->m_sum,   sh_m[0]);
			atomicAdd(&brush_accum->mv_x,    sh_mvx[0]);
			atomicAdd(&brush_accum->mv_y,    sh_mvy[0]);
			atomicAdd(&brush_accum->e2_sum,  sh_e2[0]);
			atomicAdd(&brush_accum->rot_sum, sh_rot[0]);
			atomicAdd(&brush_accum->count,   sh_n[0]);
		}
	}

	__global__ void brush_apply_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainNeighbors* neighbors,
		data_set::LookupTables lookups,
		const int layer,
		const DomainTempAccum* brush_accum,
		data_set::DomainWorkspaceAccessor workspaces,
		const int open_boundary)
	{
		const data_set::ToolsBrushParams brush = lookups.tools.ptr->brush[layer];
		int domain_idx; float2 center;
		if (!tool_block_domain(brush.anchor, neighbors, blockIdx.x, domain_idx, center)) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const uint32_t flow_on = workspaces.workspace(domain_idx)->measurement.flow_on;
		const float r2 = brush.radius * brush.radius;

		__shared__ float2 sh_vbar;
		__shared__ float  sh_lambda;
		__shared__ int    sh_apply;
		if (threadIdx.x == 0) {
			float2 vbar; float lambda;
			sh_apply = compute_thermostat_scale(*brush_accum,
				brush.target_kin, brush.coupling, vbar, lambda) ? 1 : 0;
			if (sh_apply != 0) { sh_vbar = vbar; sh_lambda = lambda; }
		}
		__syncthreads();
		if (sh_apply == 0) return;

		const uint32_t skin = frozen_skin::build_side_mask(neighbors[domain_idx], open_boundary);
		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			const float dx = pos.x - center.x, dy = pos.y - center.y;
			if (dx * dx + dy * dy >= r2) continue;
			if (skin != 0u && frozen_skin::is_frozen(skin,
				DomOps::Grid::pos_to_chunk_coords_raw(pos))) {
				continue;
			}
			rescale_and_book(domain, i, sh_vbar, sh_lambda, lookups, flow_on);
		}
	}
}
