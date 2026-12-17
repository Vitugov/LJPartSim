#pragma once

#include <cstdint>

namespace particle_craft::data_set
{
	// AOS pair {start, length} for a single partition chunk
	// 4 bytes = one GPU transaction
	struct Chunk {
		uint16_t start;
		uint16_t length;
	};
}
