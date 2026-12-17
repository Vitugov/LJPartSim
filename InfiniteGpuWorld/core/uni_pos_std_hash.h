#pragma once

#include "uni_pos.h"
#include "gcore/int2_hash.h"

namespace igw
{
	struct UniPosHash {
		size_t operator()(const UniPos& pos) const noexcept {
			// Composes the shared int2 hash with a prime-multiplied world id.
			return static_cast<size_t>(pos.world_id) * 83492791 ^
				::gcore::Int2Hash{}(pos.position);
		}
	};

	struct UniPosEqual {
		bool operator()(const UniPos& a, const UniPos& b) const noexcept {
			return a == b;  // Uses operator== from the UniPos struct
		}
	};
}