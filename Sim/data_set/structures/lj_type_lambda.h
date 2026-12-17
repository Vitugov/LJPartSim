#pragma once

#include "data_set/structures/base_types_declaration.h"

namespace particle_craft::data_set
{
	// Per-site force-kernel byte payload (staged to shared by every window
	// stager). Deliberately KEPT at 2 B (owner decision 2026-07-17, the A1
	// ncu gate): widening to carry the bond liq byte cost a measured +4.3%
	// on LJInteraction (pure staging traffic) — paid by EVERY world for a
	// dormant byte. The liq byte lives in a SEPARATE per-window-site plane
	// in BondWorkspace instead (allocated and consumed only in bond-enabled
	// worlds; bond_workspace.h) — plain worlds stay at the baseline
	// bit-exactly AND cycle-exactly.
	struct LjTypeLambda {
		lj_type_t lj_type;
		lambda_t lambda;
	};

	static_assert(sizeof(LjTypeLambda) == 2,
		"LjTypeLambda stays 2 B — the bond liq byte rides BondWorkspace.liq, "
		"not this struct (owner decision 2026-07-17, the A1 ncu gate)");
}
