#pragma once

#include "data_set/structures/spatial_ops.h"
#include "core/configs/spatial_config.h"

// The physics layer's alias header (the ONE allowed per layer, see
// content_import.h for the pattern): spatial-ops shorthands used by virtually
// every physics kernel — window/domain grid geometry for the base grid (H0)
// and the two halo windows (H1/H2). Everything else is spelled with its honest
// qualified name at the call site.
namespace particle_craft::physics_engine
{
	using DomOps   = core::operations::MakeSpatialOps<core::config::spatial::WinGridConfigH0>;
	using WinH1Ops = core::operations::MakeSpatialOps<core::config::spatial::WinGridConfigH1>;
	using WinH2Ops = core::operations::MakeSpatialOps<core::config::spatial::WinGridConfigH2>;
}
