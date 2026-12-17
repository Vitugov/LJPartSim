#pragma once

#include <utility>

namespace particle_craft::core::common
{
	// Scope-exit guard: run a callback on scope exit, whatever the exit path
	// (return / exception through CHECK_CUDA_ERROR). Used to release resources
	// whose leak would deadlock the caller — e.g. a D3D critical section or a
	// still-mapped interop resource in the render path. The callback must not
	// throw.
	template <typename F>
	struct ScopeExit {
		F fn;
		~ScopeExit() { fn(); }
		ScopeExit(F f) : fn(std::move(f)) {}
		ScopeExit(const ScopeExit&) = delete;
		ScopeExit& operator=(const ScopeExit&) = delete;
	};
}
