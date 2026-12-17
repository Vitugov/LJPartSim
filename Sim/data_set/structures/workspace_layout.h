#pragma once

#include <cstdint>
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/gravity_workspace.h"
#include "data_set/structures/coulomb_workspace.h"
#include "data_set/structures/bond_workspace.h"

// The igw AUX slot-block layout (D1/D4b). One contiguous block per slot:
//     [ DomainWorkspace | GravityWorkspace? | CoulombWorkspace? | BondWorkspace? ]
// DomainWorkspace sits at offset 0; each enabled feature section starts at a
// 256-byte-aligned offset and the whole block (stride) is 256-aligned. A
// disabled feature contributes nothing and its offset stays 0 (never read — its
// kernels are host-gated off). Bond sits LAST so the field offsets never
// depend on it (FieldsController owns only its own sections). Computed once at
// init from the settings enabled flags: the value feeds
// WorldDesc.aux_block_size (stride) and the accessor's section offsets
// (bridge). Host-only.
namespace particle_craft::data_set
{
	struct WorkspaceLayout {
		uint32_t stride = 0;
		uint32_t gravity_off = 0;
		uint32_t coulomb_off = 0;
		uint32_t bond_off = 0;
	};

	inline constexpr uint32_t workspace_align_256(const uint32_t x) {
		return (x + 255u) & ~255u;
	}

	inline WorkspaceLayout compute_workspace_layout(const bool gravity_enabled,
	                                                const bool coulomb_enabled,
	                                                const bool bond_enabled = false) {
		WorkspaceLayout layout;
		uint32_t cursor = workspace_align_256(static_cast<uint32_t>(sizeof(DomainWorkspace)));
		if (gravity_enabled) {
			layout.gravity_off = cursor;
			cursor = workspace_align_256(cursor + static_cast<uint32_t>(sizeof(GravityWorkspace)));
		}
		if (coulomb_enabled) {
			layout.coulomb_off = cursor;
			cursor = workspace_align_256(cursor + static_cast<uint32_t>(sizeof(CoulombWorkspace)));
		}
		if (bond_enabled) {
			layout.bond_off = cursor;
			cursor = workspace_align_256(cursor + static_cast<uint32_t>(sizeof(BondWorkspace)));
		}
		layout.stride = cursor;
		return layout;
	}
}
