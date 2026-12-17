#pragma once

#include <cuda_runtime.h>
#include "core/domain_offset.h"
#include "physics/collisions/collision_pairing.cuh"
#include "physics/collisions/collision_decide.cuh"
#include "physics/reactions/reactions_state.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::collisions
{
	// ========================================================================
	// Collision passes (plan §3/§4a) — split at the E2 seam:
	//
	//   SystemsPairListBuildPhase  — K0 (sentinel init) + K1 (notes, atomicMin):
	//     the SHARED pairing substrate, chemistry-blind. Runs when EITHER
	//     consumer is live (non-empty catalog OR energy exchange on) — the
	//     host sequences that; a world with both off launches nothing
	//     (bit-exact dormancy).
	//   ReactionsDecisionPhase — K2 (mutuality + gates -> verdict slot-array):
	//     chemistry only, host-gated on the catalog. Runs AFTER the X1/X2
	//     exchange (energy design §5.1) — the decision sees the post-
	//     exchange world; its rel-KE gate is buffer-inclusive, so it is
	//     exchange-invariant by construction.
	//
	// All on the fresh BasePairLists, right after pairlist build, BEFORE the
	// first narrow iteration; kernel boundaries on the stream are the
	// barriers. Two-layer worlds run one sequence per layer on the layer's
	// own workspaces.
	// ========================================================================
	struct SystemsPairListBuildPhase {
		static void execute(KernelDataSet& data,
			int domains_count,
			cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			nvtx3::scoped_range _nvtx{ "systems_pairlist.build" };

			collision_notes_init_kernel<<<domains_count, 256, 0, stream>>>(
				data, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());

			collision_pairing_kernel<<<domains_count, PAIRING_BLOCK_SIZE,
				CollisionPairingShmem::BYTES, stream>>>(data, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};

	struct ReactionsDecisionPhase {
		static void execute(const reactions::ReactionsTickInput& in,
			KernelDataSet& data,
			igw::DomainOffsets** offsets,
			int domains_count,
			cudaStream_t stream)
		{
			if (domains_count <= 0 || !in.active) return;
			nvtx3::scoped_range _nvtx{ "reactions.decision" };

			collision_decide_kernel<<<domains_count, DECIDE_BLOCK_SIZE, 0, stream>>>(
				data, in, offsets, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
