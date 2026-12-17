#pragma once

namespace particle_craft::orchestration
{
	// Result of the tracked-table debug query (tripwire seam, see
	// SimulationController::debug_query_tracked). Entry data is returned
	// always; the deref fields are filled only for a FRESH entry whose
	// address is inside the current active set.
	struct TrackedDebugQuery {
		int domain_idx = -1;
		int slot = -1;
		unsigned epoch = 0;
		unsigned anchor = 0;      // layer's last-prep epoch; fresh ⇔ epoch == anchor
		double mol_x = 0.0, mol_y = 0.0;   // world coords at the entry address
		unsigned mol_tracked_id = 0;       // tracked_id column at the entry address
	};
}
