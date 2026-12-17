#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "gcore/cuda_error_check.h"

namespace particle_craft::physics_engine::molecules
{
	// ========================================================================
	// λ tick (F13 §5 item 3): advance every non-mature λ counter by ONE step
	// per UPDATE. Lives outside PreparationPhase deliberately — prep runs
	// 2× per update (leading / trailing) and would multi-tick the ramp;
	// WorldSimulationManager launches this once, in the completion TAIL
	// (4A step 3, TZ §2.7b): after the reactions executor (newborn products
	// get exactly one tick before their first force exposure — same as the
	// old head position), before the trailing prep (λ staging in lj prep
	// must see the ticked value; the begin part may not tick — pause).
	// Mature molecules (data == 0) are never written — a mature world
	// stays bit-identical.
	// Ramp length = lambda_t::TOTAL_STEPS updates (the ExpIndexCounter
	// parameterization; the chain-reaction pacing knob, R10).
	// ========================================================================

	static constexpr int LAMBDA_TICK_BLOCK_SIZE = 256;

	static __global__ void lambda_tick_kernel(
		data_set::DomainAccessor accessor,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;

		const int n = static_cast<int>(domain->molecules_count);
		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			data_set::lambda_t lambda = domain->molecules.lambda[i];
			if (lambda.is_active()) {
				lambda.decay();
				domain->molecules.lambda[i] = lambda;
			}
		}
	}

	struct LambdaTickLaunch {
		static void execute(data_set::DomainAccessor accessor,
			int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			lambda_tick_kernel<<<domains_count, LAMBDA_TICK_BLOCK_SIZE, 0, stream>>>(
				accessor, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
