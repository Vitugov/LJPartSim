#pragma once

#include <cuda_runtime.h>
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/domain_accessor.cuh"

namespace particle_craft::physics_engine::bond
{
	// ========================================================================
	// The published per-molecule BOND DEGREE predicate (bond_links_design
	// §4b/§4d): "does this molecule hold live bond records right now".
	//
	// Reads the catalog directly — it is ROOT data living in the content
	// block next to the Domain (it survives paging), so ANY kernel holding a
	// domain accessor can ask, with no extra wiring and no workspace
	// dependency. The record row discipline is the authority: live records of
	// a site row are the prefix [0, partner_count[row]), and a molecule owns
	// the rows mol_to_sites[mol] = {start, site count}.
	//
	// First consumer: the aperture jump gate (§4d stage 0 — bonded matter
	// does not tunnel). Designed second consumer: cluster tunnelling, which
	// needs the same question asked of a candidate.
	// ========================================================================
	__device__ __forceinline__
	bool molecule_is_bonded(const data_set::DomainAccessor& accessor,
	                        const int domain_idx, const int mol_idx)
	{
		if (accessor.m_bond_off == 0u) return false;   // not a bond world — free
		const data_set::BondCatalog* catalog = accessor.bond_catalog(domain_idx);
		const data_set::Chunk span = catalog->mol_to_sites[mol_idx];
		const int end = static_cast<int>(span.start) + static_cast<int>(span.length);
		for (int r = static_cast<int>(span.start); r < end; ++r) {
			if (r >= data_set::BondCatalog::SITE_ROWS) break;   // defensive
			if (catalog->partner_count[r] != 0) return true;
		}
		return false;
	}
}
