#pragma once

#include <cstdint>

/**********************************************************************
*  Save-format constants — the ONE place the domain content schema
*  version is bumped. The value is stamped into every .spp page
*  (igw WorldDesc.content_version) and validated on SimAPI_Load: a
*  save carrying a different value is rejected loudly, no migration
*  (owner decision — the product has no users besides the owner).
*
*  History:
*    1 — tracked-molecules package step 3 (2026-07): Molecules gains
*        tracked_id[] + e_int[] columns; MolType word (15-bit
*        index + bit A). Pre-versioned saves are rejected by the .spp
*        file-format version bump that introduced this field.
**********************************************************************/
namespace particle_craft::core::config::save
{
	static constexpr uint32_t DOMAIN_CONTENT_VERSION = 1;
}
