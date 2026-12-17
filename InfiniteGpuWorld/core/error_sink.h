#pragma once

#include <atomic>


namespace igw
{
	// ============================================================================
	// Error sink — the domain system's sticky-error reporting hook
	// ============================================================================

	// Background-thread failure barriers (load/save/export threads) report
	// errors here instead of referencing orchestration state (ApiErrorState) —
	// a Block-4 boundary: the future library must not know the host app's
	// error plumbing. The host installs a sink once at startup, BEFORE any
	// background work; with no sink installed, reporting is a no-op (the
	// barriers already LOG_ERROR the failure).
	//
	// Kept a plain capture-less function pointer: no std::function / host types
	// in the future library surface. code follows the ApiErrorState convention
	// (> 0 = cudaError_t, -1 = non-CUDA exception).
	using ErrorSink = void(*)(int code, const char* message);

	namespace detail
	{
		inline std::atomic<ErrorSink>& error_sink_slot()
		{
			static std::atomic<ErrorSink> slot{ nullptr };
			return slot;
		}
	}

	inline void set_error_sink(ErrorSink sink)
	{
		detail::error_sink_slot().store(sink, std::memory_order_release);
	}

	// Thread-safe; callable from any background thread.
	inline void report_error(int code, const char* message)
	{
		if (ErrorSink sink = detail::error_sink_slot().load(std::memory_order_acquire)) {
			sink(code, message);
		}
	}
}
