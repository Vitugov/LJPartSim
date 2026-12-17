#pragma once

#include <cuda_runtime.h>
#include "physics/fields/fields_state.h"
#include "physics/fields/coulomb/coulomb_charge_sites.cuh"
#include "physics/fields/coulomb/coulomb_pair.cuh"
#include "physics/fields/coulomb/coulomb_grid.cuh"
#include "physics/kernel_data_set.h"
#include "physics/helpers/acceleration_helpers.cuh"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/gravity_workspace.h"
#include "data_set/structures/domain.h"
#include "core/domain_offset.h"
#include "gcore/cuda_error_check.h"

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// FieldsApplyPhase (§3.2) — every narrow iteration, between LJInteraction
	// and the integrator:
	//  - add the cached gravity acceleration (G multiplies HERE — the G
	//    slider never touches the grid);
	//  - add the cached Coulomb grid-tier acceleration (force + torque);
	//  - refresh charge-site positions and run the exact pair kernel (the
	//    contact-scale ion forces must track the integrator, G5).
	// Plain += for the caches (the stream serializes the launches); the pair
	// kernel scatters via atomicAdd (the LJ output convention). The
	// integrator zeroes accelerations each iteration, hence the re-adds.
	// ========================================================================

	static constexpr int APPLY_FIELD_BLOCK_SIZE = 256;

	static __global__ void apply_gravity_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainOffsets** offsets,
		const FieldGridDesc grid,
		data_set::DomainWorkspaceAccessor workspaces,
		const float g,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		// D4b: per-molecule cache = this slot's GravityWorkspace section.
		const float2* cache = workspaces.gravity(domain_idx)->mol_cache;

		const int n = static_cast<int>(domain->molecules_count);
		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			const float2 e = cache[i];
			// D2: mechanical fixed-point conversion (same contribution values;
			// the gravity module's own determinization is Phase F).
			const int2 q = encode_accel(make_float2(g * e.x, g * e.y));
			domain->molecules.acceleration_x[i] += q.x;
			domain->molecules.acceleration_y[i] += q.y;
		}
	}

	struct FieldsApplyPhase {
		static void execute(const FieldsTickInput& in,
			KernelDataSet& data,
			igw::DomainOffsets** offsets,
			int domains_count,
			cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			if (in.gravity.active) {
				apply_gravity_kernel<<<domains_count, APPLY_FIELD_BLOCK_SIZE, 0, stream>>>(
					data.domain_accessor, offsets, in.grid, data.workspaces,
					in.gravity.g, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());
			}
			if (in.coulomb.active) {
				const CoulombTickInput& coulomb = in.coulomb;
				// ONE launch per iteration: grid-cache apply + fused window
				// position recompute into shared + the exact pair forces with
				// per-molecule warp aggregation (the LJInteraction image;
				// workspace + caches reached via data.workspaces.coulomb(i)).
				coulomb_interaction_kernel<<<domains_count, COULOMB_PAIR_BLOCK_SIZE,
					COULOMB_PAIR_SHMEM_BYTES, stream>>>(
					data, coulomb.charge_rel_pos,
					coulomb.inv_mass, coulomb.inv_moi, coulomb.r_pair,
					in.grid, offsets, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());
			}
		}
	};
}
