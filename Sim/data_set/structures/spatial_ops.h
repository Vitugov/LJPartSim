#pragma once

#include "data_set/structures/spatial_grid.h"
#include "data_set/structures/bounds_ops.h"
#include "core/common/grid_ops.h"
#include "data_set/structures/window_ops.h"

namespace particle_craft::core::operations
{
	// ============================================================================
	//  SpatialOps<Columns, Rows, AdditionalLayers>
	//
	//  Stateless facade: 4 using-aliases for the component parts.
	//  Has no methods of its own — everything is delegated.
	//  Parameterized the same way as SpatialGrid, BoundsOps, GridOps, WindowOps.
	//
	//  Cfg     — SpatialGrid<C, R, AL> (all constants: COLUMNS, ROWS, CHUNKS_COUNT, LJ_LIMIT, ...)
	//  Bounds  — BoundsOps<C, R, AL>   (is_outside, get_direction, apply_reflections, slight_inner_move)
	//  Grid    — GridOps<C, R, AL>     (chunk coords ↔ index, pos → chunk, validation)
	//  Window  — WindowOps<C, R, AL>   (domain↔window chunk, neighbor bounds; empty at AL=0)
	//
	//  All parts are visible in the IDE via Type::Cfg::, Type::Bounds::, Type::Grid::, Type::Window::
	//
	//  Replaces: GridOperations<GridConfig> + InteractionWindowOperations<WinConfig>
	//  + parts of pos_ops.
	//
	//  Does NOT contain data (layout). Data structures hold the layout as a field.
	// ============================================================================

	template<int Columns, int Rows, int AdditionalLayers = 0>
	struct SpatialOps {
		using Cfg    = SpatialGrid<Columns, Rows, AdditionalLayers>;
		using Bounds = BoundsOps<Columns, Rows, AdditionalLayers>;
		using Grid   = GridOps<Columns, Rows, AdditionalLayers>;
		using Window = WindowOps<Columns, Rows, AdditionalLayers>;
	};

	// ============================================================================
	//  MakeSpatialOps<WinGridConfig> — wrapper for creating SpatialOps from a config
	// ============================================================================

	template<typename Config>
	using MakeSpatialOps = SpatialOps<
		Config::DomGrid::COLUMNS,
		Config::DomGrid::ROWS,
		Config::ADDITIONAL_LAYERS
	>;
}
