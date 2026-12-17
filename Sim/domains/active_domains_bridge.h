#pragma once

#include "infinite_gpu_world.h"
#include "data_set/structures/current_domains_data.h"
#include "data_set/structures/domain_workspace.h"


namespace particle_craft::data_set
{
	// Block-4 typed seam: the library publishes a RAW device surface (void*
	// slot tables + byte AUX scratch); this bridge types it into the
	// physics-typed CurrentDomainsData (Domain accessors + DomainWorkspace
	// scratch).
	inline CurrentDomainsData make_current_domains_data(const igw::RawActiveView& v,
		const uint32_t gravity_off = 0, const uint32_t coulomb_off = 0,
		const uint32_t bond_ws_off = 0, const uint32_t bond_catalog_off = 0)
	{
		const auto stride = static_cast<uint32_t>(v.aux_stride);
		return CurrentDomainsData(
			DomainAccessor{ v.back_slots, bond_catalog_off },
			DomainAccessor{ v.front_slots, bond_catalog_off },
			// base + stride + the feature-section offsets (D4b + bond; 0 when a
			// feature is disabled or for callers that only touch molecules/LJ).
			DomainWorkspaceAccessor{ static_cast<char*>(v.back_aux), stride, gravity_off, coulomb_off, bond_ws_off },
			DomainWorkspaceAccessor{ static_cast<char*>(v.front_aux), stride, gravity_off, coulomb_off, bond_ws_off },
			v.neighbors,
			v.count);
	}
}
