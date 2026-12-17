#pragma once

#include <cuda_runtime.h>
#include <stdexcept>
#include <string>
#include "log_macro.h"


namespace gcore
{
	// A CUDA failure surfaced as an exception. Thrown by CHECK_CUDA_ERROR; caught
	// at the DLL boundary (sim_api guard) and at worker-thread roots, where it
	// becomes a sticky last-error + an error return code. Replaces the old
	// exit(EXIT_FAILURE), which killed the host process (the Unity Editor).
	class CudaError : public std::runtime_error {
	public:
		CudaError(cudaError_t code, const std::string& what)
			: std::runtime_error(what), m_code(code) {}
		cudaError_t code() const { return m_code; }
	private:
		cudaError_t m_code;
	};
}

// Throwing check — use on every path that propagates to a guard (API entries,
// the owner loop, load/save thread roots). NOT for destructors or shutdown
// paths: throwing from a dtor terminates the process — use the NOTHROW variant.
#define CHECK_CUDA_ERROR(call) \
    do { \
        cudaError_t pc_cuda_err_ = (call); \
        if (pc_cuda_err_ != cudaSuccess) { \
            LOG_ERROR("CUDA Error: {} ({}) in {}:{} [{}]", \
                          cudaGetErrorString(pc_cuda_err_), \
                          static_cast<int>(pc_cuda_err_), \
                          __FILE__, \
                          __LINE__, \
                          __FUNCTION__); \
            throw ::gcore::CudaError(pc_cuda_err_, \
                std::string("CUDA error: ") + cudaGetErrorString(pc_cuda_err_) + \
                " at " + __FILE__ + ":" + std::to_string(__LINE__)); \
        } \
    } while (0)

// Log-only check for destructors and shutdown/teardown paths: a failure while
// releasing resources is not actionable, and must never throw.
#define CHECK_CUDA_ERROR_NOTHROW(call) \
    do { \
        cudaError_t pc_cuda_err_ = (call); \
        if (pc_cuda_err_ != cudaSuccess) { \
            LOG_ERROR("CUDA Error (teardown, ignored): {} ({}) in {}:{} [{}]", \
                          cudaGetErrorString(pc_cuda_err_), \
                          static_cast<int>(pc_cuda_err_), \
                          __FILE__, \
                          __LINE__, \
                          __FUNCTION__); \
        } \
    } while (0)

#ifndef NDEBUG
#define DEBUG_SYNC() CHECK_CUDA_ERROR(cudaDeviceSynchronize())
#else
#define DEBUG_SYNC() ((void)0)
#endif
