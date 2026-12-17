#pragma once

#include <cuda_runtime.h>
#include "physics/fields/fields_state.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/domain.h"
#include "core/domain_offset.h"

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// Source deposition (splat): CIC (bilinear) mass deposition of every
	// molecule's COM into the dense source grid. One block per active domain;
	// domains outside the constant-active rect contribute nothing (G13
	// scenario-contract boundary). Frozen-skin molecules DO contribute mass
	// (sources, never accelerated — F11-R1). Sites near a domain border
	// legally deposit into the neighbor's tile: the grid is one global rect
	// array, so there are no seams.
	//
	// Cell-center convention: cell c covers [c*h, (c+1)*h), its center is at
	// (c + 0.5)*h — the CIC weights below are relative to cell centers, so a
	// point exactly at a cell center deposits fully into that cell.
	// ========================================================================

	static constexpr int SPLAT_BLOCK_SIZE = 256;

	static __global__ void splat_mass_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		const float* mass_table,
		float* grid_source,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		const int n = static_cast<int>(domain->molecules_count);
		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			const float mass = mass_table[domain->molecules.molecule_type_id[i].index()];

			const float2 cc = grid.cell_coord(dom, pos);
			const float gx = cc.x - 0.5f;   // center-relative continuous coord
			const float gy = cc.y - 0.5f;
			const int cx = static_cast<int>(floorf(gx));
			const int cy = static_cast<int>(floorf(gy));
			const float fx = gx - cx;
			const float fy = gy - cy;

			const float w00 = (1.0f - fx) * (1.0f - fy);
			const float w10 = fx * (1.0f - fy);
			const float w01 = (1.0f - fx) * fy;
			const float w11 = fx * fy;

			// Per-corner bounds clamp: a deposit past the rect edge is dropped
			// (outside the simulated zone by the G13 contract).
			#pragma unroll
			for (int corner = 0; corner < 4; ++corner) {
				const int ox = corner & 1;
				const int oy = corner >> 1;
				const int x = cx + ox;
				const int y = cy + oy;
				if (x < 0 || x >= grid.cells_x || y < 0 || y >= grid.cells_y) continue;
				const float w = (corner == 0) ? w00 : (corner == 1) ? w10
				              : (corner == 2) ? w01 : w11;
				if (w != 0.0f) {
					atomicAdd(&grid_source[y * grid.cells_x + x], mass * w);
				}
			}
		}
	}

	// Signed charge splat (F12 grid tier): identical CIC, source = q per
	// charge site instance. Lives here so both splats share the convention.
	// (Launched by the Coulomb consumer once site instances exist.)
}
