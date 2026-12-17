#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include "physics/bond/lists/1_liq_bake_operation.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::bond {

	// The liq bake, schema Б′ (plan §2.6): four launches — front mark (the
	// deadband decision on the persistent liq anchor) -> S accumulation
	// (area-owner price sums S_i = ∂U/∂liq for the front molecules; the bond
	// leg walks THIS update's packs) -> home bake = the LATCH (integer-first
	// booking, the stall door) -> distribution into the window plane. Rides
	// the Stage AFTER the resolve block (order (б), owner 2026-07-27): the
	// packs must exist for the S_i bond leg, and the latch must see e_int
	// after the exchange AND after this update's birth credits. HOST-GATED
	// by the world's bond mode (m_bond_off != 0): a bond-free world launches
	// NOTHING (bit-exact dormancy). Launch boundaries are the barriers
	// between the four stages.
	struct BondLiqBakePhase {
		static void execute(KernelDataSet& data,
			const int domains_count,
			cudaStream_t stream = nullptr)
		{
			nvtx3::scoped_range _nvtx{ "bond_liq_bake" };

			launch<lists::LiqFrontMarkOperation>(data, domains_count, stream);
			DEBUG_SYNC();
			launch<lists::LiqSAccumOperation>(data, domains_count, stream);
			DEBUG_SYNC();
			launch<lists::LiqHomeBakeOperation>(data, domains_count, stream);
			DEBUG_SYNC();
			launch<lists::LiqDistributeOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};

	// The DEBUG-CHAIN variant (dump paths): ONLY the distributor — a dump
	// must never mutate state, and the home bake WRITES liq and BOOKS
	// e_int. The persistent value is already canonical from the live update;
	// re-distributing it into the window plane is idempotent and read-only
	// on the domain.
	struct BondLiqDistributePhase {
		static void execute(KernelDataSet& data,
			const int domains_count,
			cudaStream_t stream = nullptr)
		{
			nvtx3::scoped_range _nvtx{ "bond_liq_distribute" };
			launch<lists::LiqDistributeOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};
}
