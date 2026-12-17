#pragma once

#include <cuda_runtime.h>
#include "data_set/structures/spatial_grid.h"
#include "data_set/structures/neighbor_chunk_bounds.h"

namespace particle_craft::core::operations
{
	// ============================================================================
	//  WindowOps<Columns, Rows, AdditionalLayers>
	//
	//  Window-specific methods. Empty when AL = 0.
	//  When AL > 0 it provides:
	//    domain ↔ window chunk conversions,
	//    neighbor bounds iteration.
	//
	//  Accessible via the SpatialOps::Window using-alias.
	//  The IDE shows window methods when typing Type::Window::
	// ============================================================================

	template<int Columns, int Rows, int AdditionalLayers = 0>
	struct WindowOps {};

	template<int Columns, int Rows, int AdditionalLayers>
		requires (AdditionalLayers > 0)
	struct WindowOps<Columns, Rows, AdditionalLayers> {
		using Grid = SpatialGrid<Columns, Rows, AdditionalLayers>;

		// ================================================================
		//  Conversions between domain ↔ window chunk coords
		// ================================================================

		// Domain chunk → Window chunk (shifted by ADDITIONAL_LAYERS)
		__host__ __device__ __forceinline__
		static char2 domain_to_window_chunk(const char2 dc) {
			return make_char2(
				dc.x + Grid::ADDITIONAL_LAYERS,
				dc.y + Grid::ADDITIONAL_LAYERS
			);
		}

		// Window chunk → Domain chunk (with wrap for chunks outside the domain)
		__host__ __device__ __forceinline__
		static char2 window_to_domain_chunk(const char2 wc) {
			const int dx = wc.x - Grid::ADDITIONAL_LAYERS;
			const int dy = wc.y - Grid::ADDITIONAL_LAYERS;
			const int sx = dx + (dx < 0 ? Grid::DomainGrid::COLUMNS : 0) - (dx >= Grid::DomainGrid::COLUMNS ? Grid::DomainGrid::COLUMNS : 0);
			const int sy = dy + (dy < 0 ? Grid::DomainGrid::ROWS    : 0) - (dy >= Grid::DomainGrid::ROWS    ? Grid::DomainGrid::ROWS    : 0);
			return make_char2(static_cast<int8_t>(sx), static_cast<int8_t>(sy));
		}

		// Determines the domain direction from the window chunk coordinates
		// {-1,0,+1} per axis, {0,0} if the chunk is inside the domain
		__host__ __device__ __forceinline__
		static char2 get_chunk_domain_direction(const char2 coords) {
			const int sx = static_cast<int>(coords.x >= Grid::DomainGrid::COLUMNS + Grid::ADDITIONAL_LAYERS)
			             - static_cast<int>(coords.x < Grid::ADDITIONAL_LAYERS);
			const int sy = static_cast<int>(coords.y >= Grid::DomainGrid::ROWS + Grid::ADDITIONAL_LAYERS)
			             - static_cast<int>(coords.y < Grid::ADDITIONAL_LAYERS);
			return make_char2(static_cast<signed char>(sx), static_cast<signed char>(sy));
		}

		// Checks whether the chunk is an outer one (belongs to a neighboring domain)
		__host__ __device__ __forceinline__
		static bool is_outer_chunk(const char2 coords) {
			return coords.x < Grid::ADDITIONAL_LAYERS
				|| coords.x >= Grid::DomainGrid::COLUMNS + Grid::ADDITIONAL_LAYERS
				|| coords.y < Grid::ADDITIONAL_LAYERS
				|| coords.y >= Grid::DomainGrid::ROWS + Grid::ADDITIONAL_LAYERS;
		}

		// ================================================================
		//  Neighbor bounds: range of neighboring chunks to iterate over
		// ================================================================

		// Safe version: clamp to the window bounds
		__host__ __device__ __forceinline__
		static NeighborChunkBounds neighbor_bounds_safe(const char2 chunk) {
			const signed char min_x = __max(0, chunk.x + Grid::NEIGHBOR_RANGE_MIN);
			const signed char min_y = __max(0, chunk.y + Grid::NEIGHBOR_RANGE_MIN);
			const signed char max_x = __min(Grid::COLUMNS - 1, chunk.x + Grid::NEIGHBOR_RANGE_MAX);
			const signed char max_y = __min(Grid::ROWS    - 1, chunk.y + Grid::NEIGHBOR_RANGE_MAX);
			return NeighborChunkBounds(
				make_char2(min_x, min_y), make_char2(max_x, max_y));
		}

		// Without bounds checking: for chunks inside the domain
		__host__ __device__ __forceinline__
		static NeighborChunkBounds neighbor_bounds_unsafe(const char2 chunk) {
			const signed char min_x = chunk.x + Grid::NEIGHBOR_RANGE_MIN;
			const signed char min_y = chunk.y + Grid::NEIGHBOR_RANGE_MIN;
			const signed char max_x = chunk.x + Grid::NEIGHBOR_RANGE_MAX;
			const signed char max_y = chunk.y + Grid::NEIGHBOR_RANGE_MAX;
			return NeighborChunkBounds(
				make_char2(min_x, min_y), make_char2(max_x, max_y));
		}
	};

	// ============================================================================
	//  MakeWindowOps<WinGridConfig> — wrapper for creating WindowOps from a config
	// ============================================================================

	template<typename Config>
	using MakeWindowOps = WindowOps<
		Config::DomGrid::COLUMNS,
		Config::DomGrid::ROWS,
		Config::ADDITIONAL_LAYERS
	>;
}
