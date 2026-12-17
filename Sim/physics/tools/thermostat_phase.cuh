#pragma once

#include <cuda_runtime.h>
#include "core/domain_offset.h"
#include "physics/tools/tools_state.h"
#include "physics/tools/temperature_field.cuh"
#include "physics/tools/thermostat_apply.cuh"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::tools
{
	// ========================================================================
	// ThermostatPhase (F5) — the thermostat window, called from the HEAD of
	// the Stage transition of the update ring (4A step 2,
	// TZ §2.7a). Runs on canonical positions before any kick, ONCE per
	// update — deliberately NOT inside PreparationPhase, which runs twice
	// per update and would double-apply the coupling. It precedes the
	// PairList chain and the decisions, so K2/X1 see post-thermostat
	// velocities (the declared Stage edge).
	//
	// Every launch is host-gated (F5-R10): nothing active means not a single
	// extra kernel launch — dormant bit-exactness is structural.
	// Order: measure -> zones -> brush (the brush wins on overlap: a manual
	// tool beats a scenario boundary condition).
	// ========================================================================
	struct ThermostatPhase {
		static void execute(const ThermostatTickInput& in,
			data_set::DomainAccessor accessor,
			igw::DomainNeighbors* neighbors,
			igw::DomainOffsets** offsets,
			const data_set::LookupTables& lookups,
			data_set::DomainWorkspaceAccessor workspaces,
			int layer,
			int domains_count,
			int open_boundary,
			cudaStream_t stream)
		{
			if (domains_count <= 0 || !in.measure) return;
			nvtx3::scoped_range _nvtx{ "tools.thermostat" };

			measure_domains_kernel<<<domains_count, MEASURE_BLOCK_SIZE, 0, stream>>>(
				accessor, neighbors, offsets, lookups,
				in.accum, in.records, domains_count, open_boundary);
			CHECK_CUDA_ERROR(cudaGetLastError());

			// 4A step 5 (§2.6): parameters come from ToolsLookup; the zone
			// grid is capacity-sized with a device-count early exit, the
			// brush spans the fixed 9 anchor blocks.
			if (in.zones && in.stamp_capacity > 0) {
				zone_apply_kernel<<<in.stamp_capacity, APPLY_BLOCK_SIZE, 0, stream>>>(
					accessor, neighbors, lookups, layer,
					in.stamps, in.accum, workspaces, open_boundary);
				CHECK_CUDA_ERROR(cudaGetLastError());
			}

			if (in.brush) {
				CHECK_CUDA_ERROR(cudaMemsetAsync(in.brush_accum, 0,
					sizeof(DomainTempAccum), stream));
				brush_measure_kernel<<<igw::directions::COUNT, APPLY_BLOCK_SIZE, 0, stream>>>(
					accessor, neighbors, lookups, layer, in.brush_accum, open_boundary);
				CHECK_CUDA_ERROR(cudaGetLastError());
				brush_apply_kernel<<<igw::directions::COUNT, APPLY_BLOCK_SIZE, 0, stream>>>(
					accessor, neighbors, lookups, layer, in.brush_accum,
					workspaces, open_boundary);
				CHECK_CUDA_ERROR(cudaGetLastError());
			}
		}
	};
}
