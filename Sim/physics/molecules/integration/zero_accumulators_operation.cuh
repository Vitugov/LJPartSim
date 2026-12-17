#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "gcore/cuda_error_check.h"


namespace particle_craft::physics_engine::molecules::integration {

	// ========================================================================
	// Zero the acceleration accumulators at the START of every narrow
	// iteration — BEFORE any force writer (tracked-molecules design §6.1).
	//
	// This replaces the integrator's zero-at-end (3 stores per molecule per
	// iteration saved there) and the prep Cleaning's blanket wipe (decision
	// 5m, superseded): within the loop zero-at-start ≡ zero-at-end (every
	// reader sees the same values), and ACROSS the update boundary the LAST
	// iteration's accelerations now deliberately SURVIVE — the head tunnel
	// weigh (§6.2, step 7) consumes them; sort/transfer carry them and saves
	// persist them (§2.4).
	//
	// UNCONDITIONAL over the live range — frozen-skin molecules included:
	// external writers (LJ of unfrozen neighbors, fields, hand) atomicAdd
	// into them every iteration, and the old integrator reset them without
	// branching (the accumulation would explode on thaw otherwise).
	// ========================================================================

	struct ZeroAccumulatorsOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal>;

		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;
		static constexpr int BLOCK_SIZE = 512;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::Domain* domain = data.get_domain(domain_idx);
			if (domain == nullptr) return;

			int count = static_cast<int>(domain->molecules_count);
			if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

			const int stride = GridMap::block_size();
			for (int i = GridMap::thread_in_block_idx(); i < count; i += stride) {
				domain->molecules.acceleration_x[i] = 0;
				domain->molecules.acceleration_y[i] = 0;
				domain->molecules.angular_acceleration[i] = 0;
			}
		}
	};

	struct ZeroAccumulatorsPhase {
		static void execute(KernelDataSet& data, const int domains_count,
			cudaStream_t stream = nullptr)
		{
			launch<ZeroAccumulatorsOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};
}
