#pragma once

#include <cuda_runtime.h>
#include "core/configs/molecules_config.h"

// F11 self-gravity per-slot workspace (D4/D5). A slot-neighbour of LJWorkspace:
// one per-unit-G field-acceleration slot per possible molecule of a domain.
// Lives in data_set (its natural home alongside the other slot workspaces); the
// per-tick assembly and the kernel tables stay in physics/fields. Wired into the
// aux slot-block by the section step (D4b) — until then the gravity mol_cache is
// still a flat controller array.
namespace particle_craft::data_set
{
	struct GravityWorkspace {
		// Per-unit-G (Ex, Ey) accel, one slot per molecule of the domain.
		float2 mol_cache[core::config::molecules::PER_DOMAIN_LIMIT];
	};
}
