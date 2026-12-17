#pragma once

#include "data_set/structures/base_types_declaration.h"

namespace particle_craft::data_set
{
	// Information for loading a chunk from the source into shared memory
	struct ChunkLoadingInfo {
		uint16_t source_start_index;    // Index of the chunk's first particle in the domain
		uint16_t domain_direction;      // Which domain it comes from
	};

	// Interaction window data: chunk layout + mapping to source domains
	template<typename SpatialGrid>
	struct SpatialData {
		using Grid = SpatialGrid;
		using Layout = FixedPartitionLayout<Grid::CHUNKS_COUNT>;

		Layout layout;
		ChunkLoadingInfo chunks_loading_info[Grid::CHUNKS_COUNT];
	};

	using DomData   = SpatialData<Dom>;
	using WinDataH1 = SpatialData<WinH1>;
	using WinDataH2 = SpatialData<WinH2>;
}
