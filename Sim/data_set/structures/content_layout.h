#pragma once

#include <cstdint>
#include "data_set/structures/domain.h"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/workspace_layout.h"

// The igw CONTENT slot-block layout (the workspace_layout.h twin for the
// PERSISTENT side): one content block per domain slot:
//     [ Domain | BondCatalog? ]
// Domain sits at offset 0; the bond section (when enabled at init) starts at a
// 256-byte-aligned offset and the whole block is 256-aligned. A disabled bond
// system contributes NOTHING: block_size == sizeof(Domain) EXACTLY — byte-
// compatible with every pre-bond world (saves, goldens). Enabling bonds grows
// domain_block_size, so cross-mode loads are rejected by the existing PageIO
// block-size guard. The content block is paged/saved/transferred as opaque
// bytes — the bond section rides with the domain for free; new domains stamp
// from a ZEROED template (all-zero bond section = "no bonds", the BondCatalog
// invariant). Computed once at init from BondSettings.enabled: feeds
// WorldDesc.content_block_size and DomainAccessor.m_bond_off. Host-only.
namespace particle_craft::data_set
{
	struct ContentLayout {
		uint32_t block_size = 0;
		uint32_t bond_off = 0;
	};

	inline ContentLayout compute_content_layout(const bool bond_enabled) {
		ContentLayout layout;
		layout.block_size = static_cast<uint32_t>(sizeof(Domain));
		if (bond_enabled) {
			layout.bond_off = workspace_align_256(layout.block_size);
			layout.block_size = workspace_align_256(
				layout.bond_off + static_cast<uint32_t>(sizeof(BondCatalog)));
		}
		return layout;
	}

	// Domain is __align__(128); the block must keep every slot's Domain aligned.
	static_assert(sizeof(Domain) % 128 == 0, "content block must preserve Domain alignment");
}
