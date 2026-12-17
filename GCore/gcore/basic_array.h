#pragma once

#include <cuda_runtime.h> // For cudaMalloc/cudaMallocHost/cudaMemset/cudaFree/cudaFreeHost
#include <cstddef>        // For size_t
#include <cstring>        // For std::memset
#include <stdexcept>      // For std::runtime_error
#include <string>         // For std::string

#include "device_memory_ledger.h"


namespace gcore {

	// ========================================================================
	// basic_array<T, MemoryPolicy> — the ONE owning-array implementation behind
	// d_array (device memory) and h_array (pinned host memory). Move-only;
	// allocate() zero-fills; free() is idempotent. The policy supplies the raw
	// allocate/zero/deallocate trio, the diagnostics names, and whether the
	// memory is dereferenceable on the host (host_accessible -> operator[]).
	// ========================================================================

	struct device_memory {
		static constexpr bool host_accessible = false;
		static constexpr const char* alloc_name = "cudaMalloc";
		static constexpr const char* zero_name = "cudaMemset";

		// Every device allocation reports to the ledger (exact VRAM accounting).
		static cudaError_t allocate(void** ptr, size_t bytes) {
			const cudaError_t status = cudaMalloc(ptr, bytes);
			if (status == cudaSuccess) {
				device_ledger::on_alloc(*ptr, bytes);
			}
			return status;
		}
		static cudaError_t zero(void* ptr, size_t bytes) { return cudaMemset(ptr, 0, bytes); }
		static void deallocate(void* ptr) { device_ledger::on_free(ptr); cudaFree(ptr); }
	};

	// Pinned (page-locked) host memory: a valid async-D2H/H2D endpoint, DMA-fast.
	// A limited system resource — do not overuse.
	struct pinned_memory {
		static constexpr bool host_accessible = true;
		static constexpr const char* alloc_name = "cudaMallocHost";
		static constexpr const char* zero_name = "memset";

		static cudaError_t allocate(void** ptr, size_t bytes) { return cudaMallocHost(ptr, bytes); }
		static cudaError_t zero(void* ptr, size_t bytes) { std::memset(ptr, 0, bytes); return cudaSuccess; }
		static void deallocate(void* ptr) { cudaFreeHost(ptr); }
	};

	template <typename T, class MemoryPolicy>
	class basic_array {
	public:
		// Default constructor — allocates nothing, m_ptr=nullptr, m_size=0
		basic_array()
			: m_ptr(nullptr)
			, m_size(0)
		{
		}

		// Constructor that immediately allocates memory for count elements
		// and zeroes it
		explicit basic_array(size_t count)
			: m_ptr(nullptr)
			, m_size(0)
		{
			allocate(count);
		}

		// Destructor frees the memory (if it was allocated)
		~basic_array() {
			free();
		}

		// Forbid copying (to avoid double-freeing the same memory)
		basic_array(const basic_array&) = delete;
		basic_array& operator=(const basic_array&) = delete;

		// Allow moving
		basic_array(basic_array&& other) noexcept
			: m_ptr(other.m_ptr)
			, m_size(other.m_size)
		{
			other.m_ptr = nullptr;
			other.m_size = 0;
		}

		basic_array& operator=(basic_array&& other) noexcept {
			if (this != &other) {
				free();
				m_ptr = other.m_ptr;
				m_size = other.m_size;
				other.m_ptr = nullptr;
				other.m_size = 0;
			}
			return *this;
		}

		// Allocate (or re-allocate) memory for count elements of T and zero it
		void allocate(size_t count) {
			free();
			if (count == 0) {
				return;
			}

			const size_t bytes = count * sizeof(T);
			void* raw = nullptr;
			cudaError_t status = MemoryPolicy::allocate(&raw, bytes);
			if (status != cudaSuccess) {
				throw std::runtime_error(
					std::string(MemoryPolicy::alloc_name) + " failed: " + cudaGetErrorString(status)
				);
			}
			m_ptr = static_cast<T*>(raw);

			status = MemoryPolicy::zero(m_ptr, bytes);
			if (status != cudaSuccess) {
				// If zeroing failed — free
				MemoryPolicy::deallocate(m_ptr);
				m_ptr = nullptr;
				throw std::runtime_error(
					std::string(MemoryPolicy::zero_name) + " failed: " + cudaGetErrorString(status)
				);
			}

			m_size = count;
		}

		// Explicit memory release (the array is "empty" afterwards)
		void free() {
			if (m_ptr) {
				MemoryPolicy::deallocate(m_ptr);
				m_ptr = nullptr;
				m_size = 0;
			}
		}

		// Access to the raw pointer (device or pinned-host, per policy)
		T* data() noexcept {
			return m_ptr;
		}

		const T* data() const noexcept {
			return m_ptr;
		}

		// Element access — host-dereferenceable policies only (h_array).
		T& operator[](size_t idx) noexcept requires (MemoryPolicy::host_accessible) {
			return m_ptr[idx];
		}

		const T& operator[](size_t idx) const noexcept requires (MemoryPolicy::host_accessible) {
			return m_ptr[idx];
		}

		// Returns the number of elements
		size_t size() const noexcept {
			return m_size;
		}

	private:
		T* m_ptr;      // Pointer to the memory block (ownership per policy)
		size_t m_size; // Number of elements in the array (not bytes)
	};
}
