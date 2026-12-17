#pragma once

#include <cuda_runtime.h>
#include "physics/fields/fields_state.h"
#include "data_set/structures/domain_accessor.cuh"
#include "core/domain_offset.h"

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// Grid convolution (G2): per output cell, gather source cells within the
	// ±K window (K = cells_per_domain -> exactly one domain = 75 Å), multiply
	// by the precomputed kernel table, accumulate (Ex, Ey).
	//
	// One block per active domain INSIDE the rect = one K×K output tile.
	// blockDim = (K/2)·K: each thread produces TWO x-adjacent output cells —
	// one shared-memory row read feeds both accumulators (adjacent windows
	// overlap in all but one column), halving the LDS traffic that dominates
	// this kernel. The 3×3-domain source neighborhood (3K × 3K floats) is
	// staged through dynamic shared memory (~20.7 KB at K = 24) plus a
	// per-row occupancy sum: empty staged rows are skipped and a fully empty
	// neighborhood exits after writing zeros (collapse scenes concentrate
	// mass into a few tiles). Cells outside the rect read as 0.
	//
	// Table indexing: field[t] += table[t − s] · ρ[s]; for a source column
	// offset s (relative to the LEFT output cell) the weights are
	// table[(K−oy)·span + (K−s)] for the left cell and [... + (K−s+1)] for
	// the right one. Ring-clipped entries are ZERO in the table, so the
	// column loop only guards the physical index range.
	// ========================================================================

	static __global__ void convolve_field_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		const float2* __restrict__ kernel_table,
		const float* __restrict__ grid_source,
		float2* __restrict__ grid_field,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		if (accessor.get_domain(domain_idx) == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		const int k = grid.cells_per_domain;
		const int half = k / 2;                    // paired-column lanes
		const int span = 2 * k + 1;
		const int staged = 3 * k;                  // staged square side
		const int tile_x = (dom.x - grid.origin.x) * k;
		const int tile_y = (dom.y - grid.origin.y) * k;

		extern __shared__ float sh_src[];          // [staged*staged] + rowsum[staged]
		float* sh_rowsum = sh_src + staged * staged;

		for (int idx = threadIdx.x; idx < staged * staged; idx += blockDim.x) {
			const int sy = idx / staged;
			const int sx = idx - sy * staged;
			const int gx = tile_x - k + sx;
			const int gy = tile_y - k + sy;
			float v = 0.0f;
			if (gx >= 0 && gx < grid.cells_x && gy >= 0 && gy < grid.cells_y) {
				v = grid_source[gy * grid.cells_x + gx];
			}
			sh_src[idx] = v;
		}
		// Per-row occupancy (absolute sums; one thread per staged row).
		__syncthreads();
		for (int row = threadIdx.x; row < staged; row += blockDim.x) {
			float s = 0.0f;
			const float* r = &sh_src[row * staged];
			for (int x = 0; x < staged; ++x) s += fabsf(r[x]);
			sh_rowsum[row] = s;
		}
		__syncthreads();

		// Whole-neighborhood early-out (frequent in collapsed scenes).
		__shared__ int sh_any;
		if (threadIdx.x == 0) {
			float total = 0.0f;
			for (int row = 0; row < staged; ++row) total += sh_rowsum[row];
			sh_any = (total != 0.0f) ? 1 : 0;
		}
		__syncthreads();

		// Two x-adjacent output cells per thread.
		const int pair = threadIdx.x % half;
		const int ly = threadIdx.x / half;
		if (ly >= k) return;
		const int lxa = pair * 2;

		if (sh_any == 0) {
			const int out = (tile_y + ly) * grid.cells_x + (tile_x + lxa);
			grid_field[out] = make_float2(0.0f, 0.0f);
			grid_field[out + 1] = make_float2(0.0f, 0.0f);
			return;
		}

		float exa = 0.0f, eya = 0.0f, exb = 0.0f, eyb = 0.0f;
		for (int oy = -k; oy <= k; ++oy) {
			const int row = k + ly + oy;
			if (sh_rowsum[row] == 0.0f) continue;
			// Ring clip of the LEFT cell's window; the right cell's extra
			// trailing column rides the s <= ext+1 bound (its out-of-ring
			// weights are zero in the table).
			const int ext = __float2int_rd(sqrtf(static_cast<float>(k * k - oy * oy)));
			const float* src_row = &sh_src[row * staged + (lxa + k)];
			const float2* trow = &kernel_table[(k - oy) * span];
			for (int s = -ext; s <= ext + 1; ++s) {
				const float rho = src_row[s];
				if (rho == 0.0f) continue;
				const int idx_a = k - s;             // left-cell weight index
				if (s <= ext) {                       // idx_a in [k-ext, k+ext]
					const float2 w = __ldg(&trow[idx_a]);
					exa += rho * w.x;
					eya += rho * w.y;
				}
				const int idx_b = idx_a + 1;          // right-cell weight index
				if (idx_b <= 2 * k) {
					const float2 w = __ldg(&trow[idx_b]);
					exb += rho * w.x;
					eyb += rho * w.y;
				}
			}
		}
		const int out = (tile_y + ly) * grid.cells_x + (tile_x + lxa);
		grid_field[out] = make_float2(exa, eya);
		grid_field[out + 1] = make_float2(exb, eyb);
	}
}
