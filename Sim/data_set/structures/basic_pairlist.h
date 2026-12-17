#pragma once

#include <cstdint>
#include <cuda_runtime.h>
#include "data_set/primitives/pairlist_partners_6.h"

namespace particle_craft::data_set {

	// ========================================================================
	// BasicPairList — the packed partner-list container family (BasePairList /
	// ChargePairList): per-site columns of PairListPartners6 packs (6 partners
	// per 64-bit word, 10-bit window-index deltas), column-major
	// ([pack][site] -> coalesced reads across sites). PARTNERS_CAPACITY is the
	// per-site partner budget (the LJ list carries lj_config::PARTNERS_LIMIT,
	// the Coulomb list its own smaller limit); SITES is the per-domain site
	// capacity. Traversal: lj::pairlist::walk_pairlist; production writer:
	// lj::pairlist_build::PairListWriter (tic-tac double buffering).
	// ========================================================================
	template<int PARTNERS_CAPACITY, int SITES>
	struct BasicPairList {
		static constexpr int PARTNERS_STRUCT_LIMIT =
			(PARTNERS_CAPACITY + PairListPartners6::MAX_PARTNERS - 1)
			/ PairListPartners6::MAX_PARTNERS;
		PairListPartners6 partners[PARTNERS_STRUCT_LIMIT][SITES];

		// Write a raw uint64_t block (without clearing — the caller zeroes it
		// out itself). Overflow-safe: past-limit blocks are dropped, the
		// counter keeps counting so the caller can log the overflow.
		__device__ __forceinline__
		void write_block_raw(uint64_t block_data, int& block_counter, const int site_idx)
		{
			if (block_counter < PARTNERS_STRUCT_LIMIT) {
				partners[block_counter][site_idx].data = block_data;
			}
			block_counter++;
		}
	};
}
