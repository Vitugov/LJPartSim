#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include "physics/bond/prep/0_bond_transfer_export_operation.cuh"
#include "physics/bond/prep/1_bond_row_scatter_operation.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::bond {

	// Bond consolidation (bond_storage_plan §3): the bond catalog follows the
	// molecule prep — export the leavers' bond packages (OLD layout), then
	// permute the rows/tags into the NEW layout and rebuild the mappings.
	// Runs immediately after molecules::PreparationPhase in BOTH ring
	// transitions (Settle + TrailingSettle), HOST-GATED by the world's bond
	// mode (m_bond_off != 0): a bond-free world launches NOTHING (bit-exact
	// dormancy). The separate launches are the global barrier the arrival
	// peer-reads rely on (all exports finish before any scatter).
	struct BondConsolidationPhase {
		static void execute(KernelDataSet& data,
			const int domains_count,
			cudaStream_t stream = nullptr)
		{
			using namespace preparation;

			nvtx3::scoped_range _nvtx{ "bond_consolidation" };

			launch<BondTransferExportOperation>(data, domains_count, stream);
			DEBUG_SYNC();
			launch<BondRowScatterOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};
}
