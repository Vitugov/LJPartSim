#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include "physics/bond/resolve/0_bond_dictionary_build_operation.cuh"
#include "physics/bond/resolve/1_bond_formation_notes_operation.cuh"
#include "physics/bond/resolve/2_bond_mutual_prune_operation.cuh"
#include "physics/bond/resolve/3_bond_resolve_fused_operation.cuh"
#include "physics/bond/lists/2_build_wca_list_operation.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::bond {

	// Bond preparation (resolve, bond_preparation_plan §4): converts the
	// persistent BondCatalog into the transient window-space structures the
	// force-side consumers read — the per-window tag dictionary, then the
	// per-site partner packs (BondPairList). Composition EVENTS (the 2.5σ cut,
	// formation confirm/append + the birth δ credit) live in the fused
	// kernel and book AT THE OLD liq — the pre-bake persistent values,
	// peer-read straight from the home catalogs (order (б), owner
	// 2026-07-27: events book the composition change at the old liq; the
	// bake, riding AFTER this block, books the liq change on the new
	// composition — an exact path decomposition). Rides the Stage after the
	// exchange (final chain: Verlet -> meter -> WallList -> K0/K1 -> X1/X2
	// -> resolve -> liq bake+WCA -> measure.bond -> K2), HOST-GATED by the
	// world's bond mode (m_bond_off != 0): a bond-free world launches
	// NOTHING (bit-exact dormancy). A paused refresh never runs the Stage —
	// resolve products stay unbuilt and have no paused-state consumers. The
	// separate launches are the global barrier between the dictionary write
	// and the pack reads.
	struct BondPreparationPhase {
		static void execute(KernelDataSet& data,
			const int domains_count,
			cudaStream_t stream = nullptr)
		{
			using namespace resolve;

			nvtx3::scoped_range _nvtx{ "bond_preparation" };

			launch<BondDictionaryBuildOperation>(data, domains_count, stream);
			DEBUG_SYNC();
			// The MUTUALITY PRUNE (Ф5, the sleep-vs-cut seam): mark on
			// STABLE rows, then apply behind a launch barrier — see the op
			// header for why a fused check would tear. Cut-class mutation:
			// the dump path (bond_cut = 0) skips it entirely.
			if (data.bond_cut != 0) {
				launch<BondMutualMarkOperation>(data, domains_count, stream);
				DEBUG_SYNC();
				launch<BondMutualApplyOperation>(data, domains_count, stream);
				DEBUG_SYNC();
				// (The S3 obituary clear rider RETIRED — вариант 1: the
				// lists are consumed AND cleared by the BondDeathDropPhase
				// right after each ring consolidation; the prune never
				// touches them anymore.)
			}
			// Formation notes (§C3) — the bond-block order fixed at the
			// execution Q&A В1: dictionary(+notes-init rider) -> notes ->
			// fused; each launch boundary is the barrier the next stage's
			// peer reads stand on. Host-gated: formation off = zero launches.
			// S4: live BondZones FORCE the machinery even with formation off —
			// the notes op itself keeps natural formation gated per pair.
			if (data.bond_formation != 0 || data.bond_zone_count > 0) {
				launch<BondFormationNotesOperation>(data, domains_count, stream);
				DEBUG_SYNC();
			}
			// The FUSED kernel (§B2/§C4): resolve + the UNCONDITIONAL 2.5σ cut +
			// formation confirm/append (gated by data.bond_formation) + sorted
			// emission + dirty-row write-back.
			launch<BondResolveFusedOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};

	// WCAList = WallList − bonded − saturated pairs (dynamics plan §A6): a
	// SEPARATE phase because its liq input must be the APPLIED weight of
	// this update — it runs AFTER the bake (live chain) / after the
	// distributor (dump chain), while the packs come from the resolve block
	// above. Membership and force weights read the SAME plane: a pair the
	// filter drops as saturated is exactly a pair the force kernel would
	// weight at zero.
	struct BondWcaListPhase {
		static void execute(KernelDataSet& data,
			const int domains_count,
			cudaStream_t stream = nullptr)
		{
			nvtx3::scoped_range _nvtx{ "bond_wca_list" };
			launch<lists::BuildWcaListOperation>(data, domains_count, stream);
			DEBUG_SYNC();
		}
	};
}
