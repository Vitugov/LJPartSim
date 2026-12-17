#pragma once

#include "core/configs/domains_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/lj_config.h"
#include "core/configs/spatial_config.h"

namespace particle_craft::core::operations
{
	namespace domain_dims = config::domains;

	// ============================================================================
	//  SpatialGrid<Columns, Rows, AdditionalLayers>
	//
	//  Computed geometry of the spatial grid: sizes, areas,
	//  limits, Grid alias, NEIGHBOR_RANGE.
	//
	//  All constants are always available for any AL (LSP):
	//    DomainGrid     — SpatialGrid<C, R, 0> (at AL=0: reference to itself)
	//    NEIGHBOR_RANGE — 0 at AL=0, ±AL at AL>0
	//    WIDTH/HEIGHT/AREA, MOLECULES_LIMIT, LJ_LIMIT — always computed
	//
	//  Particle limits:
	//    AL=0 (domain): taken from the global PER_DOMAIN_LIMIT
	//    AL>0 (window): computed via limit_for_area(AREA)
	//
	//  COLUMNS/ROWS       — full grid (accounting for additional layers).
	//  CHUNK_WIDTH/HEIGHT — chunk size (determined by the source grid).
	// ============================================================================

	template<int Columns, int Rows, int AdditionalLayers = 0>
	struct SpatialGrid {
		// Expansion (halo layers); 0 for a domain, > 0 for a window
		static constexpr int ADDITIONAL_LAYERS = AdditionalLayers;

		// Reference to the base domain grid (without expansion)
		// At AL=0: identical type (DomainGrid::COLUMNS == COLUMNS)
		using DomainGrid = SpatialGrid<Columns, Rows, 0>;

		// Full grid (with expansion)
		static constexpr int COLUMNS = Columns + 2 * AdditionalLayers;
		static constexpr int ROWS    = Rows + 2 * AdditionalLayers;
		static constexpr int CHUNKS_COUNT = COLUMNS * ROWS;

		// Chunk size (determined by the source grid, not the expanded one)
		static constexpr float CHUNK_WIDTH  = domain_dims::WIDTH_F / Columns;
		static constexpr float CHUNK_HEIGHT = domain_dims::HEIGHT_F / Rows;

		static constexpr float CHUNK_WIDTH_INV  = 1.0f / CHUNK_WIDTH;
		static constexpr float CHUNK_HEIGHT_INV = 1.0f / CHUNK_HEIGHT;

		// Full grid sizes (domain at AL=0, window at AL>0)
		static constexpr float WIDTH  = COLUMNS * CHUNK_WIDTH;
		static constexpr float HEIGHT = ROWS * CHUNK_HEIGHT;
		static constexpr float AREA   = WIDTH * HEIGHT;

		// Particle count limits
		// AL=0 (domain): taken from the global PER_DOMAIN_LIMIT
		//   (molecules includes the transfer buffer, lj = direct value)
		// AL>0 (window): both = limit_for_area of the window area
		static constexpr int MOLECULES_LIMIT = (AdditionalLayers > 0)
			? config::molecules::limit_for_area(AREA)
			: config::molecules::PER_DOMAIN_LIMIT;

		static constexpr int LJ_LIMIT = (AdditionalLayers > 0)
			? config::lj::limit_for_area(AREA)
			: config::lj::PER_DOMAIN_LIMIT;

		// Ranges for iterating over neighboring chunks
		// At AL=0: both = 0 (no neighbors beyond the domain)
		static constexpr int NEIGHBOR_RANGE_MIN = -AdditionalLayers;
		static constexpr int NEIGHBOR_RANGE_MAX = +AdditionalLayers;

		static_assert(Columns > 0 && Rows > 0, "Grid must be non-empty");
		static_assert(CHUNKS_COUNT <= 65535, "Linear index must fit into uint16_t");
		static_assert(COLUMNS <= 128 && ROWS <= 128, "Coords must fit into int8_t");
		static_assert(AdditionalLayers >= 0, "Additional layers must be non-negative");
		static_assert(MOLECULES_LIMIT <= 65535 && LJ_LIMIT <= 65535,
			"data_set::Chunk packs {start, length} into uint16_t — raising a limit "
			"past 65535 silently truncates chunk partitions");
	};

	// ============================================================================
	//  MakeSpatialGrid<WinGridConfig> — wrapper for creating a SpatialGrid from a config
	//
	//  Converts WinGridConfig<AL> → SpatialGrid<Columns, Rows, AL>,
	//  extracting Columns/Rows from Config::DomGrid.
	// ============================================================================

	template<typename Config>
	using MakeSpatialGrid = SpatialGrid<
		Config::DomGrid::COLUMNS,
		Config::DomGrid::ROWS,
		Config::ADDITIONAL_LAYERS
	>;

	// ============================================================================
	//  Concrete instances of spatial grids
	//
	//  Dom   — domain (6x6, 36 chunks, no halo)
	//  WinH1 — window with 1 halo layer (8x8, 64 chunks)
	//  WinH2 — window with 2 halo layers (10x10, 100 chunks)
	// ============================================================================

	using Dom   = MakeSpatialGrid<config::spatial::WinGridConfigH0>;
	using WinH1 = MakeSpatialGrid<config::spatial::WinGridConfigH1>;
	using WinH2 = MakeSpatialGrid<config::spatial::WinGridConfigH2>;
}
