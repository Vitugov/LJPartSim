#pragma once

#include "core/configs/domains_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/lj_config.h"
#include "core/configs/physics_config.h"
#include "data_set/structures/spatial_grid.h"

// The data_set layer's alias header (the ONE allowed per layer, see
// content_import.h for the pattern): config namespace shorthands + the
// spatial-grid types the type vocabulary is built on. Constants are spelled
// through the namespace aliases at the call site
// (molecules_config::RADIUS_LIMIT etc.) — no constant re-exports.
namespace particle_craft::data_set
{
	namespace molecules_config = core::config::molecules;
	namespace physics_config = core::config::physics;
	namespace base_config = core::config::base;
	namespace lj_config = core::config::lj;

	using Dom   = core::operations::Dom;
	using WinH1 = core::operations::WinH1;
	using WinH2 = core::operations::WinH2;
}
