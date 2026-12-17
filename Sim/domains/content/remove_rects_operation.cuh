#pragma once

#include <cuda_runtime.h>
#include "core/domain_offset.h"
#include "domains/content/content_import.h"
#include "domains/content/content_removals.h"
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/bond/bond_obituary.cuh"
#include "core/log/gpu_log_desc.cuh"
#include "gcore/cuda_error_check.h"


namespace particle_craft::domains_management::content
{
	// ========================================================================
	// RemoveRects (solid authoring S3) — the RemoveMolecules leg of the
	// UNIFIED DEATH CHANNEL. Supersedes the owner-thread swap-with-last
	// kernel, which was bond-blind: it permuted molecules without their
	// catalog planes (instant tag/row desync) and left the partners' halves
	// sleeping forever (a dictionary miss never dropped).
	//
	// One block = one domain; rides the SAME prep hook as mech ApplyRemovals
	// (after the Transfer pipeline, before the chunk sort — CollectLeaving
	// reassigns every flag, so this is the earliest surviving write):
	//   - COM inside any pending rect -> leave_flags = true: the chunk sort
	//     compacts the molecule out and the consolidation scatter drops its
	//     bond rows and carries the catalog planes CORRECTLY (the single
	//     death channel);
	//   - the killer publishes the OBITUARY (partner tags) — the partners'
	//     half-records drop at this update's prune instead of sleeping;
	//   - frozen-skin molecules are never removed (storage consistency, 7b);
	//   - TRACKED molecules (mech payloads included) are removable — exactly
	//     as under the old kernel: the tracked table's staleness IS the loss
	//     detector (a removed mech payload = a DYING body, the universal
	//     loss path; the tracked smoke asserts the stale entry);
	//   - a molecule already leaving (transfer) is SKIPPED: its copy already
	//     rides to the receiver — killing the stale source would be a no-op,
	//     and the arrived copy is out of this rect's jurisdiction (semantics:
	//     the removal covers molecules RESIDENT at this prep).
	//
	// Consequence of the channel move: the removal takes effect at the NEXT
	// update's prep (+1 update vs the old between-ticks kernel) — including a
	// paused refresh (the pause invariant runs the Settle).
	// ========================================================================

	__global__ void remove_rects_kernel(
		const double4_16a* rects,
		const int rect_count,
		const data_set::DomainWorkspaceAccessor workspaces,
		data_set::DomainAccessor accessor,
		igw::DomainOffsets** offsets,
		const igw::DomainNeighbors* domains_neighbors,
		const int domains_count,
		const int open_boundary,
		const core::log::GpuLogBufferDesc gpu_log)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;

		Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int mol_count = domain->molecules_count;
		if (mol_count <= 0) return;

		// Local-frame rects (thread 0) + the AABB union early-exit.
		constexpr int MAX_RECTS = ContentRemovalsRuntime::CAPACITY;
		__shared__ float sh_rect[MAX_RECTS][4];
		__shared__ int sh_hits;
		if (threadIdx.x == 0) {
			sh_hits = 0;
			const int2 dom_ofs = offsets[domain_idx]->domain_offset;
			for (int r = 0; r < rect_count && r < MAX_RECTS; ++r) {
				const float l = offset::to_local_x(dom_ofs.x, rects[r].x);
				const float b = offset::to_local_y(dom_ofs.y, rects[r].y);
				const float rr = offset::to_local_x(dom_ofs.x, rects[r].z);
				const float t = offset::to_local_y(dom_ofs.y, rects[r].w);
				sh_rect[r][0] = l; sh_rect[r][1] = b; sh_rect[r][2] = rr; sh_rect[r][3] = t;
				if (DomOps::Bounds::intersects_rect(l, b, rr, t)) ++sh_hits;
			}
		}
		__syncthreads();
		if (sh_hits == 0) return;

		namespace fs = physics_engine::frozen_skin;
		const uint32_t skin = fs::build_side_mask(domains_neighbors[domain_idx], open_boundary);
		bool* leave_flags = workspaces.workspace(domain_idx)
			->molecules_data.transfer_helper.leave_flags;

		const int n_rects = min(rect_count, MAX_RECTS);
		for (int i = threadIdx.x; i < mol_count; i += blockDim.x) {
			if (leave_flags[i]) continue;   // already leaving (transfer)
			const float2 pos = domain->molecules.position[i];
			bool inside = false;
			for (int r = 0; r < n_rects && !inside; ++r) {
				inside = pos.x >= sh_rect[r][0] && pos.x < sh_rect[r][2] &&
				         pos.y >= sh_rect[r][1] && pos.y < sh_rect[r][3];
			}
			if (!inside || fs::is_frozen_position(skin, pos)) continue;
			leave_flags[i] = true;
			physics_engine::bond::publish_obituaries(
				workspaces, accessor, domain_idx, i, gpu_log);
		}
	}

	struct RemoveRectsLaunch {
		static void execute(const double4_16a* d_rects, const int rect_count,
		                    const data_set::DomainWorkspaceAccessor& workspaces,
		                    const data_set::DomainAccessor& accessor,
		                    igw::DomainOffsets** offsets,
		                    const igw::DomainNeighbors* neighbors,
		                    const int domains_count,
		                    const bool open_boundary,
		                    const core::log::GpuLogBufferDesc& gpu_log,
		                    cudaStream_t stream)
		{
			if (d_rects == nullptr || rect_count <= 0 || domains_count <= 0) return;
			remove_rects_kernel<<<domains_count, 256, 0, stream>>>(
				d_rects, rect_count, workspaces, accessor, offsets, neighbors,
				domains_count, open_boundary ? 1 : 0, gpu_log);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
