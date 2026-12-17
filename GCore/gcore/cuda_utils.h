#pragma once
#include <cuda_runtime.h>
#include "cuda_error_check.h"
#include "device_memory_ledger.h"

namespace gcore::cuda_utils {

	// Safe release of a CUDA pointer (teardown path: never throws)
	template <typename T>
	inline void freeCudaPointer(T** ptr) {
		if (*ptr) {
			device_ledger::on_free(*ptr);
			CHECK_CUDA_ERROR_NOTHROW(cudaFree(*ptr));
			*ptr = nullptr;
		}
	}

	// Allocate memory for an array on the device
	template <typename T>
	inline void allocMemory(T** dst, const int count = 1) {
		CHECK_CUDA_ERROR(cudaMalloc(reinterpret_cast<void**>(dst), count * sizeof(T)));
		device_ledger::on_alloc(*dst, static_cast<size_t>(count) * sizeof(T));
	}

	inline void allocRawMemory(void** dst, const size_t bytes) {
		CHECK_CUDA_ERROR(cudaMalloc(dst, bytes));
		device_ledger::on_alloc(*dst, bytes);
	}

	inline void initRawMemoryZero(void* dst, const size_t bytes) {
		CHECK_CUDA_ERROR(cudaMemset(dst, 0, bytes));
	}

	// Initialize memory to zero
	template <typename T>
	inline void initMemoryZero(T* dst, const int count = 1) {
		CHECK_CUDA_ERROR(cudaMemset(dst, 0, count * sizeof(T)));
	}

	// Allocate memory and initialize it to zero (combination of allocMemory and initMemoryZero)
	template <typename T>
	inline void allocAndInit(T** dst, int count = 1) {
		allocMemory(dst, count);
		initMemoryZero(*dst, count);
	}

	inline void copyHostToDevice(void* dst, const void* src, const size_t bytes) {
		CHECK_CUDA_ERROR(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
	}

	template <typename T>
	inline void copyHostToDevice(T* dst, const T* src, const int count = 1) {
		CHECK_CUDA_ERROR(cudaMemcpy(dst, src, sizeof(T) * count, cudaMemcpyHostToDevice));
	}

	template <typename T>
	inline void copyDeviceToHost(T* dst, const T* src, const int count = 1) {
		CHECK_CUDA_ERROR(cudaMemcpy(dst, src, sizeof(T) * count, cudaMemcpyDeviceToHost));
	}

	template <typename T>
	inline void copyDeviceToDevice(T* dst, const T* src, const int count = 1) {
		CHECK_CUDA_ERROR(cudaMemcpy(dst, src, sizeof(T) * count, cudaMemcpyDeviceToDevice));
	}

	// Copy data from host to device at the specified index
	template <typename T>
	inline void copyHostToDeviceAtIndex(T* dst_array, int dst_index, const T* src) {
		CHECK_CUDA_ERROR(cudaMemcpy(&dst_array[dst_index], src, sizeof(T), cudaMemcpyHostToDevice));
	}

	// Copy data between arrays on the device
	template <typename T>
	inline void copyDeviceToDeviceAtIndex(T* dst, int dst_idx, T* src, int src_idx) {
		CHECK_CUDA_ERROR(cudaMemcpy(&dst[dst_idx], &src[src_idx], sizeof(T), cudaMemcpyDeviceToDevice));
	}

	// ============================================================================
	// Async operations (stream-based)
	// ============================================================================

	inline void allocRawMemoryAsync(void** dst, const size_t bytes, cudaStream_t stream) {
		CHECK_CUDA_ERROR(cudaMallocAsync(dst, bytes, stream));
		device_ledger::on_alloc(*dst, bytes);
	}

	inline void memsetAsync(void* dst, int value, const size_t bytes, cudaStream_t stream) {
		CHECK_CUDA_ERROR(cudaMemsetAsync(dst, value, bytes, stream));
	}

	inline void copyHostToDeviceAsync(void* dst, const void* src, size_t bytes, cudaStream_t stream) {
		CHECK_CUDA_ERROR(cudaMemcpyAsync(dst, src, bytes, cudaMemcpyHostToDevice, stream));
	}

	inline void copyDeviceToHostAsync(void* dst, const void* src, size_t bytes, cudaStream_t stream) {
		CHECK_CUDA_ERROR(cudaMemcpyAsync(dst, src, bytes, cudaMemcpyDeviceToHost, stream));
	}

	inline void allocAndInitRawAsync(void** dst, const size_t bytes, cudaStream_t stream) {
		CHECK_CUDA_ERROR(cudaMallocAsync(dst, bytes, stream));
		device_ledger::on_alloc(*dst, bytes);
		CHECK_CUDA_ERROR(cudaMemsetAsync(*dst, 0, bytes, stream));
	}

	inline void streamSync(cudaStream_t stream) {
		CHECK_CUDA_ERROR(cudaStreamSynchronize(stream));
	}

	inline void streamCreate(cudaStream_t* stream) {
		CHECK_CUDA_ERROR(cudaStreamCreate(stream));
	}

	// Teardown path: never throws
	inline void streamDestroy(cudaStream_t stream) {
		CHECK_CUDA_ERROR_NOTHROW(cudaStreamDestroy(stream));
	}

	// ============================================================================
	// Events
	// ============================================================================

	inline void eventCreate(cudaEvent_t* event) {
		CHECK_CUDA_ERROR(cudaEventCreateWithFlags(event, cudaEventDisableTiming));
	}

	inline void eventRecord(cudaEvent_t event, cudaStream_t stream) {
		CHECK_CUDA_ERROR(cudaEventRecord(event, stream));
	}

	inline void eventSync(cudaEvent_t event) {
		CHECK_CUDA_ERROR(cudaEventSynchronize(event));
	}

	// Teardown path: never throws
	inline void eventDestroy(cudaEvent_t event) {
		CHECK_CUDA_ERROR_NOTHROW(cudaEventDestroy(event));
	}

	// ============================================================================
	// Pinned host memory
	// ============================================================================

	inline void allocPinnedMemory(void** ptr, size_t bytes) {
		CHECK_CUDA_ERROR(cudaMallocHost(ptr, bytes));
	}

	// Teardown path: never throws
	inline void freePinnedMemory(void* ptr) {
		CHECK_CUDA_ERROR_NOTHROW(cudaFreeHost(ptr));
	}

	// ============================================================================
	// Host callbacks
	// ============================================================================

	inline void launchHostFunc(cudaStream_t stream, cudaHostFn_t fn, void* userData) {
		CHECK_CUDA_ERROR(cudaLaunchHostFunc(stream, fn, userData));
	}
}
