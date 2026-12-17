#pragma once

#include <cuda_runtime.h>
#include "physics/fields/fields_state.h"
#include "physics/fields/gravity/gravity_domain_com.cuh"   // quarter_of
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/gravity_workspace.h"
#include "data_set/structures/domain.h"
#include "core/domain_offset.h"

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// Gravity sampling (G7): ONE bilinear sample of the E grid at each
	// molecule's COM (per-site sampling would only inject interpolation
	// noise into ΔL) + the domain's far-tier vector -> the per-molecule
	// cache. Cached once per update (G5: displacement per update makes the
	// grid safely stale-tolerant); the narrow-loop apply adds g · cache each
	// iteration. Frozen-skin molecules get a cache entry too — harmless, the
	// integrator never consumes their acceleration (F11-R1).
	// ========================================================================

	static constexpr int SAMPLE_BLOCK_SIZE = 256;

	// Shared bilinear helper (gravity COM sampling now; Coulomb per-site later).
	__device__ __forceinline__
	float2 sample_field_bilinear(const FieldGridDesc& grid,
		const float2* __restrict__ field, const int2 dom, const float2 local_pos)
	{
		const float2 cc = grid.cell_coord(dom, local_pos);
		const float gx = cc.x - 0.5f;
		const float gy = cc.y - 0.5f;
		int cx = static_cast<int>(floorf(gx));
		int cy = static_cast<int>(floorf(gy));
		const float fx = gx - cx;
		const float fy = gy - cy;
		// Clamp the 2×2 patch to the grid (rect-edge molecules).
		const int x0 = max(0, min(cx, grid.cells_x - 1));
		const int x1 = max(0, min(cx + 1, grid.cells_x - 1));
		const int y0 = max(0, min(cy, grid.cells_y - 1));
		const int y1 = max(0, min(cy + 1, grid.cells_y - 1));

		const float2 e00 = field[y0 * grid.cells_x + x0];
		const float2 e10 = field[y0 * grid.cells_x + x1];
		const float2 e01 = field[y1 * grid.cells_x + x0];
		const float2 e11 = field[y1 * grid.cells_x + x1];
		const float w00 = (1.0f - fx) * (1.0f - fy);
		const float w10 = fx * (1.0f - fy);
		const float w01 = (1.0f - fx) * fy;
		const float w11 = fx * fy;
		return make_float2(
			e00.x * w00 + e10.x * w10 + e01.x * w01 + e11.x * w11,
			e00.y * w00 + e10.y * w10 + e01.y * w01 + e11.y * w11);
	}

	static __global__ void sample_gravity_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		const float2* __restrict__ grid_field,
		const float2* __restrict__ quarter_far,
		data_set::DomainWorkspaceAccessor workspaces,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;   // outside the rect: no field (G13)

		// D4b: the per-molecule cache is this slot's GravityWorkspace section
		// (slot-indexed by domain_idx, no longer a flat tile-indexed array).
		float2* cache = workspaces.gravity(domain_idx)->mol_cache;
		const float2* far_q = &quarter_far[domain_idx * 4];

		const int n = static_cast<int>(domain->molecules_count);
		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			const float2 e = sample_field_bilinear(grid, grid_field, dom, pos);
			// NB: not named "far" — that identifier is a legacy Windows macro.
			const float2 far_e = far_q[quarter_of(pos)];
			cache[i] = make_float2(e.x + far_e.x, e.y + far_e.y);
		}
	}
}
