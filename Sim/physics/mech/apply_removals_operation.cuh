#pragma once

#include <cuda_runtime.h>
#include "physics/mech/mech_state.h"
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/domain_accessor.cuh"
#include "physics/bond/bond_degree.cuh"
#include "physics/bond/bond_obituary.cuh"
#include "core/log/gpu_log_desc.cuh"
#include "gcore/cuda_error_check.h"

namespace particle_craft::physics_engine::mech
{
	// ========================================================================
	// ApplyRemovals (T3 / M5) — consume a (domain_idx, mol_slot) removal
	// buffer by setting leave_flags inside a molecules prep, AFTER the
	// Transfer pipeline and BEFORE the chunk sort:
	//   - the Cleaning zeroed the whole leave_flags array, and CollectLeaving
	//     REASSIGNS every molecule's flag (verified: a pre-prep or
	//     pre-collect flag write would be erased) — so this is the earliest
	//     point a flag survives to the histogram/scatter;
	//   - flagged molecules are not in the leave list, so no receiver pulls
	//     them: the chunk sort silently compacts them out — a pure removal.
	// The buffer SELF-CLEARS after the apply, so a launch with an already-
	// consumed buffer is a no-op. SINGLE block: the reset barrier is local.
	// ========================================================================

	__global__ void mech_apply_removals_kernel(
		const int2* entries,
		int* count,
		const data_set::DomainWorkspaceAccessor workspaces,
		const data_set::DomainAccessor accessor,
		const int domains_count,
		const core::log::GpuLogBufferDesc gpu_log)
	{
		const int n = *count;
		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			const int2 e = entries[i];
			if (e.x < 0 || e.x >= domains_count) continue;
			workspaces.workspace(e.x)->molecules_data
				.transfer_helper.leave_flags[e.y] = true;
			// The О9-lift marker: a WELDED molecule leaving the world takes
			// its wells' energy with it, unpaid (see the header). S3: the
			// death also publishes its OBITUARY — the partners' half-records
			// drop at the next prune instead of sleeping forever.
			if (bond::molecule_is_bonded(accessor, e.x, e.y)) {
				gpu_log.push_fields(core::log::MECH_BONDED_REMOVAL,
					gpu_log.encode_dom(static_cast<uint32_t>(e.x)),
					static_cast<uint32_t>(e.y), 0u, 0u);
				bond::publish_obituaries(workspaces, accessor, e.x, e.y, gpu_log);
			}
		}
		__syncthreads();
		if (threadIdx.x == 0) *count = 0;
	}

	struct ApplyRemovalsLaunch {
		static void execute(const int2* entries, int* count,
		                    const data_set::DomainWorkspaceAccessor& workspaces,
		                    const data_set::DomainAccessor& accessor,
		                    const int domains_count,
		                    const core::log::GpuLogBufferDesc& gpu_log,
		                    cudaStream_t stream)
		{
			if (entries == nullptr || count == nullptr) return;
			mech_apply_removals_kernel<<<1, 256, 0, stream>>>(
				entries, count, workspaces, accessor, domains_count, gpu_log);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
