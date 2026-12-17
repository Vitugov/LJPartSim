#pragma once

#include <cuda_runtime.h>
#include "physics/fields/fields_state.h"
#include "physics/fields/gravity/gravity_sample.cuh"   // sample_field_bilinear
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "core/domain_offset.h"

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// Coulomb grid tier (§3.2/§5): signed charge splat (CIC over the OWN-
	// domain site list — each site deposits exactly once world-wide) ->
	// convolution with the Coulomb table (shared convolve kernel) -> per-
	// site sampling with force + torque accumulation into the per-molecule
	// cache (ax, ay, ang). No far tier: screened by design beyond 75 Å.
	// ========================================================================

	static __global__ void splat_charge_kernel(
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		data_set::DomainWorkspaceAccessor workspaces,
		float* grid_source,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		const data_set::CoulombWorkspace& ws = *workspaces.coulomb(domain_idx);
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		for (int t = threadIdx.x; t < ws.dom_count; t += blockDim.x) {
			const uint16_t win_idx = ws.dom_to_win[t];
			const float2 pos = ws.win_spatial.position[win_idx].to_float2();
			// The grid tier splats the RAW charge (λ stays a PAIR-zone rule for
			// now, mirroring where LJ applies it — owner call 2026-07-16).
			const float q = __half2float(ws.win_spatial.charge_lambda[win_idx].charge);

			const float2 cc = grid.cell_coord(dom, pos);
			const float gx = cc.x - 0.5f;
			const float gy = cc.y - 0.5f;
			const int cx = static_cast<int>(floorf(gx));
			const int cy = static_cast<int>(floorf(gy));
			const float fx = gx - cx;
			const float fy = gy - cy;
			const float w00 = (1.0f - fx) * (1.0f - fy);
			const float w10 = fx * (1.0f - fy);
			const float w01 = (1.0f - fx) * fy;
			const float w11 = fx * fy;
			#pragma unroll
			for (int corner = 0; corner < 4; ++corner) {
				const int x = cx + (corner & 1);
				const int y = cy + (corner >> 1);
				if (x < 0 || x >= grid.cells_x || y < 0 || y >= grid.cells_y) continue;
				const float w = (corner == 0) ? w00 : (corner == 1) ? w10
				              : (corner == 2) ? w01 : w11;
				if (w != 0.0f) {
					atomicAdd(&grid_source[y * grid.cells_x + x], q * w);
				}
			}
		}
	}

	// Per-molecule grid-tier cache: iterate OWN molecules, sample E at each
	// charge site, Σ q·E -> force, Σ r×(q·E) -> torque (G7: Coulomb samples
	// per site — dipole/orientation physics emerges, no dipole approximation).
	static __global__ void sample_coulomb_kernel(
		KernelDataSet data,
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		const float2* __restrict__ grid_field,
		const float2* __restrict__ charge_rel_pos,
		const __half* __restrict__ charge_q,
		const uint8_t* __restrict__ charge_count,
		const float*  __restrict__ inv_mass,
		const float*  __restrict__ inv_moi,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		// D4b: cache = this slot's CoulombWorkspace section (slot-indexed).
		data_set::CoulombWorkspace* ws = data.workspaces.coulomb(domain_idx);
		float2* cache_lin = ws->mol_cache_lin;
		float*  cache_ang = ws->mol_cache_ang;

		const int n = static_cast<int>(domain->molecules_count);
		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			const uint16_t mol_type = domain->molecules.molecule_type_id[i].index();
			const int n_charges = charge_count[mol_type];
			if (n_charges == 0) {
				cache_lin[i] = make_float2(0.0f, 0.0f);
				cache_ang[i] = 0.0f;
				continue;
			}
			const float2 mol_pos = domain->molecules.position[i];
			const float2 cs = domain->molecules.orientation[i].cos_sin();
			float2 force = make_float2(0.0f, 0.0f);
			float torque = 0.0f;
			for (int r = 0; r < n_charges; ++r) {
				const float2 rel = charge_rel_pos[
					mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT + r];
				const float rx = rel.x * cs.x - rel.y * cs.y;
				const float ry = rel.x * cs.y + rel.y * cs.x;
				const float2 site = make_float2(mol_pos.x + rx, mol_pos.y + ry);
				const float2 e = sample_field_bilinear(grid, grid_field, dom, site);
				const float q = __half2float(charge_q[
					mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT + r]);
				const float fx = q * e.x;
				const float fy = q * e.y;
				force.x += fx;
				force.y += fy;
				torque += rx * fy - ry * fx;
			}
			const float im = inv_mass[mol_type];
			const float imoi = inv_moi[mol_type];
			cache_lin[i] = make_float2(force.x * im, force.y * im);
			cache_ang[i] = torque * imoi;
		}
	}

	// (The narrow-loop cache apply is FUSED into coulomb_interaction_kernel —
	// one launch per iteration carries apply + the fused position recompute
	// into shared + pair forces with per-molecule warp aggregation.)
}
