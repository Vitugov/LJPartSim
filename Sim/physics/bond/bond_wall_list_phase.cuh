#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include "physics/bond/lists/0_build_wall_list_operation.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::bond {

	// The WallList build (bond dynamics plan §A4): the r-half of the
	// splitter — one pass over the fresh base_pairlist, keep
	// r < WALL_COVERAGE_RADIUS(σ_AB); bonds included, liq-blind. Rides the
	// Stage right after the meter group, BEFORE K0/K1 (the §4 final chain:
	// chemistry migrates onto this list in the forces package). HOST-GATED
	// by the world's bond mode (m_bond_off != 0): bond-free worlds launch
	// NOTHING (bit-exact dormancy); the product is force-dormant.
	struct BondWallListPhase {
		static void execute(KernelDataSet& data,
			const int domains_count,
			cudaStream_t stream = nullptr)
		{
			nvtx3::scoped_range _nvtx{ "bond_wall_list" };

			launch<lists::BuildWallListOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};
}
