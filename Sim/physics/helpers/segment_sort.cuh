#pragma once

#include <cuda_runtime.h>

namespace particle_craft::physics_engine::helpers
{
	// ============================================================================
	// Canonical segment ranking (determinism D1; reusable — Phase F canonical
	// compactions instantiate the same primitive).
	//
	// The canonical-layout kernels need the elements of a chunk segment laid out
	// in an order that is a pure function of element STATE (no dependence on
	// thread timing or arrival order). Instead of physically sorting the segment
	// (a comparison network serializes into O(n) synchronized phases per segment
	// — measured 2-5x over the D1 NCU budget), each element independently
	// computes its RANK = the number of elements that precede it under a strict
	// total order. Ranks form a permutation of [0, n), so the caller scatters
	// directly to `segment_start + rank`. O(n^2) total compares, but massively
	// parallel, no synchronization, and the segment stays untouched in place.
	//
	// less(j, i) MUST be a strict TOTAL order over the segment (break full ties
	// with a unique id — e.g. the pre-compaction index; elements tying through
	// their whole state are bit-identical and physically interchangeable, so
	// which id wins does not affect the resulting bytes). A mere weak order
	// would duplicate ranks and lose elements on the scatter.
	// ============================================================================

	// Rank of the element at segment position `me` within [0, n).
	template<typename Less>
	__device__ __forceinline__ int segment_rank(const int n, const int me, Less&& less)
	{
		int rank = 0;
		for (int j = 0; j < n; ++j) {
			if (j != me && less(j, me)) ++rank;
		}
		return rank;
	}
}
