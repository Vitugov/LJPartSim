#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "data_set/primitives/pairlist_partners_6.h"

namespace particle_craft::physics_engine::lj::pairlist {

	// ========================================================================
	// PairListWriter — THE single definition of the packed partner-list WRITE
	// pattern (the read twin is walk_pairlist in pairlist_walk.cuh): tic-tac
	// double buffering of PairListPartners6 packs in registers, with an
	// explicit warp-uniform flush point. Callers: BuildBasePairListOperation
	// (LJ) and build_charge_pairlist_kernel (Coulomb).
	//
	// Protocol (the LJ builder's original discipline):
	//   - push(delta) for every accepted partner. The caller guards
	//     delta_in_range BEFORE pushing (and logs its own OOR event) — an
	//     out-of-range delta would wrap into a valid-looking WRONG partner.
	//   - flush_pending(list, site) must be called at a WARP-UNIFORM spot at
	//     least every MAX_PARTNERS candidates (before any divergent
	//     continue): a span of MAX_PARTNERS candidates fills at most ONE of
	//     the two accumulators, so the single `pending` slot is always
	//     consumed before the other accumulator could fill and overwrite it.
	//     The LJ builder keys it to idx_in_chunk % MAX_PARTNERS == 0.
	//   - finish(list, site) once after the traversal: writes the pending
	//     pack (if any) and the current partial pack.
	//   - blocks() reports how many packs were emitted INCLUDING dropped
	//     overflow blocks — compare with PARTNERS_STRUCT_LIMIT to log a
	//     capacity overflow (write_block_raw itself drops safely).
	// ========================================================================
	struct PairListWriter {
		uint64_t tic = 0;
		uint64_t tac = 0;
		uint64_t pending = 0;
		bool use_tic = true;
		bool has_pending = false;
		int counter = 0;

		template<typename PairListT>
		__device__ __forceinline__
		void flush_pending(PairListT& list, const int site_idx)
		{
			if (has_pending) {
				list.write_block_raw(pending, counter, site_idx);
				has_pending = false;
			}
		}

		__device__ __forceinline__
		void push(const int16_t delta)
		{
			const uint64_t encoded = data_set::PairListPartners6::encode_partner(delta);
			if (use_tic) {
				tic = data_set::PairListPartners6::push_raw(tic, encoded);
				if (data_set::PairListPartners6::is_full_raw(tic)) {
					pending = tic; tic = 0; has_pending = true; use_tic = false;
				}
			} else {
				tac = data_set::PairListPartners6::push_raw(tac, encoded);
				if (data_set::PairListPartners6::is_full_raw(tac)) {
					pending = tac; tac = 0; has_pending = true; use_tic = true;
				}
			}
		}

		template<typename PairListT>
		__device__ __forceinline__
		void finish(PairListT& list, const int site_idx)
		{
			flush_pending(list, site_idx);
			const uint64_t current = use_tic ? tic : tac;
			list.write_block_raw(current, counter, site_idx);
		}

		__device__ __forceinline__
		int blocks() const { return counter; }
	};
}
