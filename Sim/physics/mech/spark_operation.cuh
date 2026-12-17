#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/mech/mech_state.h"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "data_set/structures/measurement_workspace.h"
#include "core/configs/mech_config.h"
#include "core/configs/lj_config.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::mech
{
	// ========================================================================
	// Spark (docs/spark_plug_plan.md §2) — the spark plug as a Stage record:
	// for every live body with a spark on, every pair-list partner of its
	// payload (the ELECTRODE) in this layer gets its energy buffer topped up
	// to the body's level: e_int = max(e_int, E). One launch per layer per
	// update, one block per domain; the block exits at once unless an
	// electrode's sites live in its LJ partition.
	//
	// Position in the Stage: after the BasePairList build (the lists are the
	// reach — 2.5·σ_ij + GUARD, the electrode's OWN lists, walked whole),
	// before the measurement group (the M-pass of the same record sees the
	// deposited stock) and before the exchange / K2 (the deposit is live
	// this update). NOT in the pause table (StageView) — a writer of
	// persistent state.
	//
	// Partner filters = the exchange's three (exchange_phase.cuh X1):
	//   * frozen skin (the neighbour's own side mask, per-molecule COM);
	//   * tracked (mech payloads are buffer-inert ALWAYS: a deposit there
	//     would be frozen forever and sit in the K2 gate) — this also skips
	//     the electrode itself and any other electrode;
	//   * immature λ (intro-λ ghosts are not exchange partners either).
	// Bonded molecules are NOT skipped (housing heating = a stand question).
	//
	// Determinism: atomicMax is idempotent and order-free; the meter booking
	// of (E − old) per successful raise sums along any chain of raises to
	// (max level − initial), so the flow column is exact and order-free. No
	// float enters the state; the booking goes through the EXACT quanta door
	// (e_int quanta << 17 = meter quanta).
	//
	// Cross-domain writes: a partner from the window may belong to a
	// neighbour domain — the write goes to that domain's e_int / flow slot
	// (the K1 cross-domain note precedent; both are int atomics).
	// ========================================================================

	static constexpr int SPARK_BLOCK_SIZE = 256;

	// An electrode resident in the 3x3 of the block's domain, addressed in
	// the block's frame: (direction, slot) exactly as dom_spatial.to_molecule
	// spells its owners — a site of a boundary-straddling electrode lives in
	// THIS partition while the molecule is owned by a neighbour.
	struct SparkElectrode {
		uint8_t  dir;
		uint16_t slot;
		uint32_t energy_q;
	};

	__global__ void mech_spark_kernel(
		KernelDataSet data,
		const MechTickInput in,
		const int layer,
		const uint32_t anchor_epoch,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		__shared__ data_set::Domain* sh_domains[igw::directions::COUNT];
		__shared__ uint32_t sh_masks[igw::directions::COUNT];
		__shared__ int sh_neighbor_idx[igw::directions::COUNT];
		__shared__ SparkElectrode sh_electrodes[core::config::mech::MAX_BODIES];
		__shared__ int sh_electrode_count;

		if (threadIdx.x == 0) sh_electrode_count = 0;
		if (threadIdx.x < igw::directions::COUNT) {
			const bool has = neighbors.has_neighbor[threadIdx.x];
			const int n_idx = neighbors.neighbor_indices[threadIdx.x];
			sh_domains[threadIdx.x] = has ? data.get_domain(n_idx) : nullptr;
			sh_neighbor_idx[threadIdx.x] = has ? n_idx : -1;
			sh_masks[threadIdx.x] = has
				? frozen_skin::build_side_mask(data.domains_neighbors[n_idx],
					data.open_boundary)
				: 0u;
		}
		__syncthreads();

		// ---- prologue: the electrodes of the 3x3 (early exit when none) ----
		// One thread per registry body: ALIVE + spark on + payload in this
		// layer + a FRESH tracked entry whose domain is one of the 3x3. The
		// shared list's order is arrival-dependent, but it is only ever
		// SEARCHED (slot match) — nothing reads it positionally.
		if (threadIdx.x < core::config::mech::MAX_BODIES) {
			const MechBodyGpu& body = in.registry[threadIdx.x];
			if (body.state == MECH_BODY_ALIVE && body.spark_energy_q != 0u
				&& body.tracked_id != 0u && mech_has_payload(body, layer)) {
				const tracking::TrackedEntry e = in.entries[layer][body.tracked_id];
				if (e.epoch == anchor_epoch) {
					for (int d = 0; d < igw::directions::COUNT; ++d) {
						if (sh_neighbor_idx[d] != static_cast<int>(e.domain_idx)) continue;
						const int k = atomicAdd(&sh_electrode_count, 1);
						sh_electrodes[k] = SparkElectrode{
							static_cast<uint8_t>(d), e.slot, body.spark_energy_q };
						break;
					}
				}
			}
		}
		__syncthreads();
		const int electrode_count = sh_electrode_count;
		if (electrode_count == 0) return;   // the 99% block: nothing here

		data_set::LJWorkspace& lj_data = data.workspaces.workspace(domain_idx)->lj_data;
		const uint32_t flow_on = data.workspaces.workspace(domain_idx)->measurement.flow_on;

		// Same clamps as the force / pairing kernels (which already log the
		// overflows — no second log here).
		int n_win_lj = lj_data.win_spatial.layout.total_elements;
		if (n_win_lj > WinH1Ops::Cfg::LJ_LIMIT) n_win_lj = WinH1Ops::Cfg::LJ_LIMIT;
		int dom_lj_count = lj_data.dom_spatial.layout.total_elements;
		if (dom_lj_count > core::config::lj::PER_DOMAIN_LIMIT)
			dom_lj_count = core::config::lj::PER_DOMAIN_LIMIT;

		// ---- the electrode sites of this partition walk their own lists ----
		for (int dom_idx = threadIdx.x; dom_idx < dom_lj_count; dom_idx += blockDim.x)
		{
			const data_set::mol_ref my_ref = lj_data.dom_spatial.to_molecule[dom_idx].get_mol_ref();
			const uint8_t my_dir = my_ref.get_domain_dir();
			const uint16_t my_slot = my_ref.get_mol_idx();
			// Cheap pre-filter: an electrode is a mech payload, hence tracked.
			const data_set::Domain* owner = sh_domains[my_dir];
			if (owner == nullptr || owner->molecules.tracked_id[my_slot] == 0u) continue;
			uint32_t level = 0u;
			for (int k = 0; k < electrode_count; ++k) {
				if (sh_electrodes[k].dir == my_dir && sh_electrodes[k].slot == my_slot) {
					level = sh_electrodes[k].energy_q;
					break;
				}
			}
			if (level == 0u) continue;

			const uint16_t win_idx = lj_data.dom_spatial.to_win_spatial[dom_idx];
			auto packed_neighbors = lj_data.base_pairlist.partners[0][dom_idx];

			lj::pairlist::walk_pairlist(lj_data.base_pairlist, dom_idx,
				packed_neighbors, win_idx, n_win_lj,
				[&](const uint16_t nwin)
				{
					const data_set::mol_lj_ref pref = lj_data.win_spatial.molecule_ref[nwin];
					const uint8_t dir = pref.get_domain_dir();
					const uint16_t slot = pref.get_mol_idx();
					data_set::Domain* nd = sh_domains[dir];
					if (nd == nullptr) return;
					// The exchange's partner filters, in its order.
					if (frozen_skin::is_frozen_position(sh_masks[dir],
						nd->molecules.position[slot])) return;
					if (nd->molecules.tracked_id[slot] != 0u) return;
					if (nd->molecules.lambda[slot].is_active()) return;

					const uint32_t old = atomicMax(
						reinterpret_cast<unsigned int*>(&nd->molecules.e_int[slot]), level);
					if (old < level && flow_on != 0u) {
						// e_int quanta (2^-7) -> meter quanta (2^-24): exact.
						data_set::meter_book_flow_quanta(&nd->meter_w_thermostat,
							static_cast<long long>(level - old) << 17);
					}
				},
				[](const uint16_t) {});
		}
	}

	struct SparkLaunch {
		static void execute(const MechTickInput& in,
			KernelDataSet& data,
			const int layer,
			const uint32_t anchor_epoch,
			const int domains_count,
			cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			nvtx3::scoped_range _nvtx{ "mech.spark" };
			mech_spark_kernel<<<domains_count, SPARK_BLOCK_SIZE, 0, stream>>>(
				data, in, layer, anchor_epoch, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
