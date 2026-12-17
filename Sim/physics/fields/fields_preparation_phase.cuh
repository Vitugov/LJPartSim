#pragma once

#include <cuda_runtime.h>
#include "core/domain_offset.h"
#include "physics/fields/fields_state.h"
#include "physics/fields/grid/field_splat.cuh"
#include "physics/fields/grid/field_convolve.cuh"
#include "physics/fields/gravity/gravity_domain_com.cuh"
#include "physics/fields/gravity/gravity_sample.cuh"
#include "physics/fields/coulomb/coulomb_charge_sites.cuh"
#include "physics/fields/coulomb/coulomb_grid.cuh"
#include "physics/kernel_data_set.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// FieldsPreparationPhase (F11/F12 §3.2) — once per update, from the HEAD
	// the Stage transition of the update ring (4A step 2,
	// TZ §2.7a). Requires a SETTLED world: canonical positions/layout
	// (molecules prep) + the H2 molecule window (IWBuild) — the charge window
	// builds from it. Consumes NOTHING that lj prep produces (the old
	// "after lj prep" call order was history, not a data dependency —
	// docs/phase_contracts.md, E2); reads only positions, so it commutes
	// with the thermostat inside the Stage-head group.
	//  Gravity: clear grids -> mass splat (CIC) -> tiled convolution ->
	//           quarter-COM reduction -> far all-pairs -> COM sampling into
	//           the per-molecule cache.
	//  Coulomb: charge window build (from the H2 molecule window) -> charge
	//           ChargePairList -> signed splat -> convolution (Coulomb table) ->
	//           per-site sampling with torque into the cache.
	// Every launch is host-gated: a dormant module (both active flags off
	// in the runtime block) means not a single kernel here (F11-R11/G10,
	// mirrors the F5 thermostat pattern).
	// ========================================================================
	struct FieldsPreparationPhase {
		static void execute(const FieldsTickInput& in,
			KernelDataSet& data,
			igw::DomainOffsets** offsets,
			int domains_count,
			cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			if (!in.gravity.active && !in.coulomb.active) return;
			nvtx3::scoped_range _nvtx{ "fields.prep" };

			const FieldGridDesc& grid = in.grid;
			const size_t cells = static_cast<size_t>(grid.total_cells());
			// Paired-column convolution: (K/2)·K threads, staged sources +
			// the per-row occupancy sums in dynamic shared memory.
			const int conv_block = (grid.cells_per_domain / 2) * grid.cells_per_domain;
			const int staged = 3 * grid.cells_per_domain;
			const size_t conv_shmem =
				(static_cast<size_t>(staged) * staged + staged) * sizeof(float);

			if (in.gravity.active) {
				const GravityTickInput& gravity = in.gravity;
				// Both grids are cleared every update: the source accumulates
				// via atomics, and a stale field tile of a domain that left the
				// active set must never be sampled through a bilinear edge read.
				CHECK_CUDA_ERROR(cudaMemsetAsync(gravity.grid_source, 0,
					cells * sizeof(float), stream));
				CHECK_CUDA_ERROR(cudaMemsetAsync(gravity.grid_field, 0,
					cells * sizeof(float2), stream));

				splat_mass_kernel<<<domains_count, SPLAT_BLOCK_SIZE, 0, stream>>>(
					data.domain_accessor, offsets, grid, gravity.mass_table,
					gravity.grid_source, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				convolve_field_kernel<<<domains_count, conv_block, conv_shmem, stream>>>(
					data.domain_accessor, offsets, grid, gravity.kernel_table,
					gravity.grid_source, gravity.grid_field, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				quarter_com_kernel<<<domains_count, COM_BLOCK_SIZE, 0, stream>>>(
					data.domain_accessor, offsets, grid, gravity.mass_table,
					gravity.domain_com, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				// One block per target quarter (block-parallel source sweep).
				quarter_far_kernel<<<domains_count * QUARTERS, FAR_BLOCK_SIZE, 0, stream>>>(
					offsets, grid, gravity.domain_com, gravity.domain_far,
					domains_count, gravity.law_p, gravity.eps_soft);
				CHECK_CUDA_ERROR(cudaGetLastError());

				sample_gravity_kernel<<<domains_count, SAMPLE_BLOCK_SIZE, 0, stream>>>(
					data.domain_accessor, offsets, grid, gravity.grid_field,
					gravity.domain_far, data.workspaces, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());
			}

			if (in.coulomb.active) {
				const CoulombTickInput& coulomb = in.coulomb;
				CHECK_CUDA_ERROR(cudaMemsetAsync(coulomb.grid_source, 0,
					cells * sizeof(float), stream));
				CHECK_CUDA_ERROR(cudaMemsetAsync(coulomb.grid_field, 0,
					cells * sizeof(float2), stream));

				// v2 near-tier prep (the LJ-prep image): canonical window build
				// -> position refresh (the 4_update analog; consumed by the
				// pairlist build below and the splat) -> packed ChargePairList.
				build_charge_window_kernel<<<domains_count, CHARGE_BUILD_BLOCK_SIZE,
					CHARGE_BUILD_SHMEM_BYTES, stream>>>(
					data, coulomb.charge_rel_pos,
					coulomb.charge_q, coulomb.charge_count, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				update_charge_positions_kernel<<<domains_count, CHARGE_BUILD_BLOCK_SIZE, 0, stream>>>(
					data, coulomb.charge_rel_pos, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				build_charge_pairlist_kernel<<<domains_count, CHARGE_BUILD_BLOCK_SIZE,
					CHARGE_PAIRLIST_SHMEM_BYTES, stream>>>(
					data, coulomb.r_pair, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				splat_charge_kernel<<<domains_count, SPLAT_BLOCK_SIZE, 0, stream>>>(
					offsets, grid, data.workspaces,
					coulomb.grid_source, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				convolve_field_kernel<<<domains_count, conv_block, conv_shmem, stream>>>(
					data.domain_accessor, offsets, grid, coulomb.kernel_table,
					coulomb.grid_source, coulomb.grid_field, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());

				sample_coulomb_kernel<<<domains_count, SAMPLE_BLOCK_SIZE, 0, stream>>>(
					data, offsets, grid, coulomb.grid_field,
					coulomb.charge_rel_pos, coulomb.charge_q, coulomb.charge_count,
					coulomb.inv_mass, coulomb.inv_moi, domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());
			}
		}
	};
}
