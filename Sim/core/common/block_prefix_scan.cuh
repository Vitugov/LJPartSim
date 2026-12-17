#pragma once

#include <cuda_runtime.h>
#include "core/common/warp_inclusive_scan.cuh"


namespace particle_craft::core::common::kernel_prefabs
{
	// ========================================================================
	// Block-cooperative exclusive prefix scan: stride loop + warp-shuffle scan.
	// THE single scan core — build_chunk_prefix_sum (base_prefix_sum.cuh) and
	// prefix_sum_kernel (mini_prefixsum_kernel.cuh) are thin wrappers, so every
	// hard-won ordering fix lives in exactly one place:
	//   - n <= 0 still reports a total of 0: a skipped loop used to leave the
	//     consumer reading a STALE total from a reused workspace — the historic
	//     stale-chunk-range OOB crash class;
	//   - the intra-iteration __syncthreads: all reads of sh_running_total must
	//     finish before the last thread overwrites it (Ampere independent
	//     thread scheduling lets warps overtake each other);
	//   - the iteration-boundary __syncthreads: warp B of iter+1 must not
	//     overwrite warp_sums[] while warp A still reads them (racecheck-visible
	//     hazard; downstream symptom was garbage prefix sums -> OOB indexing).
	//
	// Contract: must be entered by ALL threads of the block (contains
	// __syncthreads). For each element index idx in [0, n):
	//   value_of(idx) -> int                      reads the input value;
	//   write_out(idx, value, exclusive_prefix)   writes the result.
	// write_total(inclusive_total) is called by exactly one thread: the one
	// holding the last element — or thread 0 with a total of 0 when n <= 0.
	// The single-block ceiling is int32 overflow of the running total.
	// ========================================================================
	template<int BLOCK_SIZE, typename ValueOf, typename WriteOut, typename WriteTotal>
	__forceinline__ __device__ void block_exclusive_prefix_scan(
		ValueOf&& value_of, WriteOut&& write_out, WriteTotal&& write_total, const int n)
	{
		using ::particle_craft::physics_engine::warp_inclusive_scan;

		constexpr int NUM_WARPS = BLOCK_SIZE / 32;
		__shared__ int warp_sums[NUM_WARPS];
		__shared__ int sh_running_total;
		// The NEXT iteration's running total, parked by the last thread right
		// after STEP 4 — so its `inclusive` does not have to stay live in a
		// register across the caller's write_out (a heavy write_out spilled it:
		// the bond render gather, SASS-confirmed 2026-10-23). Thread 0 copies
		// it into sh_running_total at STEP 7, after the intra-iteration sync.
		__shared__ int sh_next_total;

		const int thread_idx = threadIdx.x;
		const int lane = thread_idx & 31;
		const int warp_id = thread_idx / 32;

		// n <= 0 — a valid empty input (an empty layer, a window emptied out).
		// The loop below would not run and would not report the total -> the
		// consumer would keep a stale value. Report 0 explicitly.
		if (n <= 0) {
			if (thread_idx == 0) {
				write_total(0);
			}
			return;
		}

		if (thread_idx == 0) {
			sh_running_total = 0;
		}
		__syncthreads();

		const int iterations = (n + BLOCK_SIZE - 1) / BLOCK_SIZE;

		for (int iter = 0; iter < iterations; iter++) {
			const int idx = iter * BLOCK_SIZE + thread_idx;

			// STEP 1: Read the value (0 out of bounds) and scan within the warp
			const int value = (idx < n) ? value_of(idx) : 0;
			int inclusive = warp_inclusive_scan(value, lane);

			// STEP 2: Collect the warp sums
			if (lane == 31) {
				warp_sums[warp_id] = inclusive;
			}
			__syncthreads();

			// STEP 3: Scan over the warp sums
			if (warp_id == 0) {
				int warp_sum = (lane < NUM_WARPS) ? warp_sums[lane] : 0;
				int scanned_warp = warp_inclusive_scan(warp_sum, lane);
				if (lane < NUM_WARPS) {
					warp_sums[lane] = scanned_warp;
				}
			}
			__syncthreads();

			// STEP 4: Add running_total and the warp offsets
			const int running_total = sh_running_total;
			const int warp_offset = (warp_id > 0) ? warp_sums[warp_id - 1] : 0;
			inclusive += warp_offset + running_total;

			// The thread holding the last element reports the total sum
			if (idx == n - 1) {
				write_total(inclusive);
			}
			// The last thread parks the next running total NOW (STEP 7 copies it).
			if (thread_idx == BLOCK_SIZE - 1 && idx < n) {
				sh_next_total = inclusive;
			}

			// STEP 5: Convert inclusive to exclusive via shuffle
			int exclusive_value = __shfl_up_sync(0xFFFFFFFFu, inclusive, 1);
			if (lane == 0) {
				const int warp_base = (warp_id > 0) ? warp_sums[warp_id - 1] : 0;
				exclusive_value = running_total + warp_base;
			}

			// STEP 6: Write the result
			if (idx < n) {
				write_out(idx, value, exclusive_value);
			}

			// Sync WITHIN the iteration: guarantee that all STEP 4 reads of
			// sh_running_total are complete before thread BLOCK_SIZE-1
			// overwrites it in STEP 7 (Ampere ITS allows warp B to outrun warp A).
			__syncthreads();

			// STEP 7: Update sh_running_total for the next iteration (from the
			// parked value — no register lives across write_out for it). The
			// park is conditional exactly as the old write was, so an iteration
			// whose last thread is past n leaves the total unchanged.
			if (thread_idx == 0 && (iter + 1) * BLOCK_SIZE - 1 < n) {
				sh_running_total = sh_next_total;
			}

			// STEP 8: Sync at the iteration boundary. On Ampere+ (independent
			// thread scheduling) warp B may race ahead into iter+1 STEP 2 and
			// overwrite warp_sums[X] while warp A is still in iter STEP 4
			// reading warp_sums[X]. compute-sanitizer --tool racecheck detects
			// this hazard; the downstream effect in the LJ preparation builders
			// was broken per-domain offsets/scatters -> the LJ kernel reading
			// bad indices -> OOB writes into the acceleration arrays.
			__syncthreads();
		}
	}
}
