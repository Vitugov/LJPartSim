#pragma once

#include <cstddef>
#include <mutex>
#include <unordered_map>


namespace gcore::device_ledger {

	// ========================================================================
	// Exact accounting of the DEVICE memory this binary holds.
	//
	// Why: on Windows the driver does not fail an allocation past the physical
	// VRAM — it demotes pages to system RAM and the kernels degrade by orders
	// of magnitude with no CUDA error anywhere (the WDDM-demotion lesson,
	// 2026-07-16). cudaMemGetInfo reports the whole device (every process) and
	// is an OS estimate; this ledger is the library's OWN number, exact by
	// construction: every device allocation of the gcore wrappers
	// (d_array / d_pointer / cuda_utils::alloc*) reports here, and so does the
	// matching free.
	//
	// Scope: one instance per binary (Sim.dll and SimTests.exe each count
	// their own allocations). Allocations are init-time or page-granular, so
	// a mutex + map is cheap. Raw cudaMalloc calls that bypass the wrappers
	// are NOT counted — keep them to transient scratch.
	// ========================================================================

	struct Totals {
		size_t current = 0;   // bytes held right now
		size_t peak = 0;      // high-water mark since start / the last reset_peak()
	};

	namespace detail {
		struct State {
			std::mutex mutex;
			std::unordered_map<const void*, size_t> blocks;
			Totals totals;
		};

		// Leaked on purpose: device arrays with static storage duration may be
		// freed during process teardown, after a function-local static would
		// already be destroyed.
		inline State& state() {
			static State* s = new State();
			return *s;
		}
	}

	// Record a successful device allocation. Never throws (accounting must not
	// turn a good allocation into a failure).
	inline void on_alloc(const void* ptr, size_t bytes) noexcept {
		if (ptr == nullptr) {
			return;
		}
		try {
			auto& s = detail::state();
			std::lock_guard<std::mutex> lock(s.mutex);
			s.blocks[ptr] = bytes;
			s.totals.current += bytes;
			if (s.totals.current > s.totals.peak) {
				s.totals.peak = s.totals.current;
			}
		}
		catch (...) {
		}
	}

	// Record a device free. Call BEFORE cudaFree; unknown pointers are ignored
	// (memory that never went through on_alloc).
	inline void on_free(const void* ptr) noexcept {
		if (ptr == nullptr) {
			return;
		}
		try {
			auto& s = detail::state();
			std::lock_guard<std::mutex> lock(s.mutex);
			const auto it = s.blocks.find(ptr);
			if (it != s.blocks.end()) {
				s.totals.current -= it->second;
				s.blocks.erase(it);
			}
		}
		catch (...) {
		}
	}

	inline Totals totals() noexcept {
		try {
			auto& s = detail::state();
			std::lock_guard<std::mutex> lock(s.mutex);
			return s.totals;
		}
		catch (...) {
			return {};
		}
	}

	inline void reset_peak() noexcept {
		try {
			auto& s = detail::state();
			std::lock_guard<std::mutex> lock(s.mutex);
			s.totals.peak = s.totals.current;
		}
		catch (...) {
		}
	}
}
