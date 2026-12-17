#pragma once

#include <cuda_runtime.h>
#include "data_set/structures/spatial_grid.h"
#include "data_set/structures/bounds_ops.h"
#include "core/common/floor.h"

namespace particle_craft::core::operations
{
	// ============================================================================
	//  GridOps<Columns, Rows, AdditionalLayers>
	//
	//  Chunk operations: coordinates ↔ index, position → chunk, validation.
	//  Parameterized the same way as SpatialGrid and BoundsOps.
	//  Stateless, all methods static.
	//
	//  Accessible via the SpatialOps::Grid using-alias.
	//  The IDE shows chunk methods while typing Type::Grid::
	// ============================================================================

	template<int Columns, int Rows, int AdditionalLayers = 0>
	struct GridOps {
		using Grid   = SpatialGrid<Columns, Rows, AdditionalLayers>;
		using Bounds = BoundsOps<Columns, Rows, AdditionalLayers>;

		// ================================================================
		//  Chunk coordinates ↔ linear index
		// ================================================================

		__host__ __device__ __forceinline__
		static uint16_t chunk_coords_to_index(const char2 c) {
			return c.y * Grid::COLUMNS + c.x;
		}

		__host__ __device__ __forceinline__
		static char2 chunk_index_to_coords(const uint16_t id) {
			return make_char2(
				id % Grid::COLUMNS,
				id / Grid::COLUMNS
			);
		}

		// ================================================================
		//  Position → chunk coordinates
		// ================================================================

		// Raw coordinates (without clamp), to determine the exit direction
		__host__ __device__ __forceinline__
		static char2 pos_to_chunk_coords_raw(const float2 pos) {
			const float fx = (pos.x - Bounds::LEFT) * Grid::CHUNK_WIDTH_INV;
			const float fy = (pos.y - Bounds::BOTTOM) * Grid::CHUNK_HEIGHT_INV;
			return make_char2(
				static_cast<int8_t>(hdi_math::floor_hdf(fx)),
				static_cast<int8_t>(hdi_math::floor_hdf(fy))
			);
		}

		// Clamp coordinates to [0, COLUMNS-1] x [0, ROWS-1]
		__host__ __device__ __forceinline__
		static char2 clamp_chunk_coords(const char2 raw) {
			const int cx = raw.x < 0 ? 0 : (raw.x >= Grid::COLUMNS ? Grid::COLUMNS - 1 : raw.x);
			const int cy = raw.y < 0 ? 0 : (raw.y >= Grid::ROWS    ? Grid::ROWS    - 1 : raw.y);
			return make_char2(static_cast<int8_t>(cx), static_cast<int8_t>(cy));
		}

		// Position → chunk coordinates (with clamp)
		__host__ __device__ __forceinline__
		static char2 pos_to_chunk_coords(const float2 pos) {
			return clamp_chunk_coords(pos_to_chunk_coords_raw(pos));
		}

		// Position → linear chunk index (with clamp)
		__host__ __device__ __forceinline__
		static uint16_t pos_to_chunk_index(const float2 pos) {
			return chunk_coords_to_index(pos_to_chunk_coords(pos));
		}

		// Validity check for chunk coordinates
		__host__ __device__ __forceinline__
		static bool is_valid_chunk(const char2 coords) {
			return static_cast<unsigned char>(coords.x) < Grid::COLUMNS
				&& static_cast<unsigned char>(coords.y) < Grid::ROWS;
		}

		// Validity check for a linear chunk index
		__host__ __device__ __forceinline__
		static bool is_valid_chunk_index(const uint16_t chunk_idx) {
			return chunk_idx < Grid::CHUNKS_COUNT;
		}
	};

	// ============================================================================
	//  MakeGridOps<WinGridConfig> — wrapper for creating GridOps from a config
	// ============================================================================

	template<typename Config>
	using MakeGridOps = GridOps<
		Config::DomGrid::COLUMNS,
		Config::DomGrid::ROWS,
		Config::ADDITIONAL_LAYERS
	>;
}
