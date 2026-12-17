#pragma once
#include <cuda_runtime.h>
#include "core/common/block_prefix_scan.cuh"
#include "gcore/cuda_error_check.h"

namespace particle_craft::core::common::kernel_prefabs {
	// Block size. With the stride core this is not an upper bound on n, merely
	// the number of threads processing one iteration of the stride loop.
	constexpr int DEFAULT_BLOCK_SIZE = 1024;

	// ============================================================================
	// prefix_sum_kernel — single-block exclusive prefix sum with a functor API.
	// Thin __global__ wrapper over block_exclusive_prefix_scan
	// (block_prefix_scan.cuh) — the scan core and its ordering fixes live there.
	//
	// Values are obtained through ValueExtractor(idx) and results written through
	// FinalOp(idx, value, prefix) — this allows scanning fields of scattered
	// structures (e.g. per-domain counters reachable through pointers) without an
	// intermediate buffer. Single block; the ceiling is int32 overflow of the
	// running total. n <= 0 writes 0 into d_total_sum (never a stale total).
	// ============================================================================
	template <int BLOCK_SIZE, typename ValueExtractor, typename FinalOp>
	__global__ void prefix_sum_kernel(ValueExtractor value_extractor, FinalOp final_op, int n, int* d_total_sum = nullptr) {
		block_exclusive_prefix_scan<BLOCK_SIZE>(
			value_extractor,
			final_op,
			[d_total_sum](const int total) {
				if (d_total_sum) {
					*d_total_sum = total;
				}
			},
			n);
	}

	// Prefix sum writer - writes prefix sums into the output array
	struct PrefixSumWriter {
		int* d_output;

		PrefixSumWriter(int* output) : d_output(output) {}

		__device__ void operator()(int idx, int value, int prefix) const {
			d_output[idx] = prefix;
		}
	};

	// Minimal class for launching the kernel without overhead
	struct PrefixSumKernel {
		// Launch the single-block prefix sum kernel
		template <typename ValueExtractor, typename FinalOp>
		static void launch(ValueExtractor extractor, FinalOp finalOp, int n,
			int* d_total_sum = nullptr, cudaStream_t stream = 0) {
			constexpr int BLOCK_SIZE = DEFAULT_BLOCK_SIZE;
			const dim3 block(BLOCK_SIZE);
			const dim3 grid(1);

			prefix_sum_kernel<BLOCK_SIZE> << <grid, block, 0, stream >> > (extractor, finalOp, n, d_total_sum);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
