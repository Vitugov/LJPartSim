#pragma once
#include "data_set/structures/molecules_workspace.h"
#include "data_set/structures/lj_workspace.h"
#include "data_set/structures/measurement_workspace.h"

// Auxiliary data for a domain
namespace particle_craft::data_set {
	struct DomainWorkspace {
		MoleculesWorkspace	molecules_data;
		LJWorkspace			lj_data;
		// Energymeter per-domain accumulators (always present — the meter
		// kernels read only always-existing fields, design §2.4).
		MeasurementWorkspace	measurement;
	};
}
