#pragma once

#include "data_set/structures/domain.h"
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/domain_accessor.cuh"
#include "active/domain_neighbors.h"
#include "data_set/structures/lookup_tables.h"
#include "core/log/gpu_log_desc.cuh"
#include "data_set/structures/spawn_buffer.h"
#include "physics/bond/bond_zone_state.h"
#include "physics/tracking/tracked_table.cuh"


namespace particle_craft::physics_engine
{
	struct KernelDataSet {

		data_set::DomainAccessor domain_accessor;

		__device__ __forceinline__ data_set::Domain* get_domain(int idx) const {
			return domain_accessor.get_domain(idx);
		}
        data_set::DomainWorkspaceAccessor workspaces;
        igw::DomainNeighbors* domains_neighbors;
        data_set::LookupTables lookup_tables;  // By value - CUDA copies it to the device automatically
        core::log::GpuLogBufferDesc gpu_log;
		data_set::SpawnBuffer spawn_buffer;
		// Open-boundary mode (generalSettings.openBoundary): 1 = no frozen skin,
		// molecules leaving the active zone outward vanish. Consumed via
		// frozen_skin::build_side_mask and the transfer collect/build kernels.
		int open_boundary;
		// The 2.5σ cut — DUMP-HYGIENE SWITCH ONLY (schema Б′): 1 in every real
		// update, 0 ONLY on the debug-dump path (a dump must never mutate the
		// catalog, and the cut is the one mutation the resolve chain performs).
		// It is NOT a catalog knob and NOT a settings field: the user-facing
		// BondSettings.rupture died with the thermal channel — the geometric cut
		// is the ONLY reaper and is always on, which is what keeps a 10-bit pack
		// delta encodable (see 3_bond_resolve_fused_operation.cuh).
		int bond_cut;
		// Bond formation mode (BondSettings.formation, init-time; dynamics
		// plan §C1): 1 = the notes pass launches (host gate inside
		// BondPreparationPhase) and the fused kernel's confirm/append branch
		// is live; 0 = zero formation launches, the branch is dead.
		int bond_formation;
		// BondZones (solid authoring S4): this layer's active forced-formation
		// zones, stamped per update by the WSM from the tools wiring. A
		// nonzero count forces the formation machinery even when
		// bond_formation == 0 — but only zone pairs bypass the liq gates;
		// out-of-zone pairs still obey bond_formation.
		int bond_zone_count;
		const bond::BondZoneEntry* bond_zone_entries;
		// (bond_thermal / bond_thermal_presample died with the thermal-rupture
		// channel — schema Б′, plan §5.)
		// Tracked table (docs/tracked_molecules_design.md §3): THIS layer's
		// entry array + the epoch of the prep launch being built (WSM bumps it
		// via TrackedTable::begin_prep before every PreparationPhase call).
		// Maintained by the chunk-sort scatter for molecules with
		// tracked_id != 0; nullptr/0 where the table is absent (debug paths).
		tracking::TrackedEntry* tracked_entries;
		uint32_t tracked_epoch;
	};
}
