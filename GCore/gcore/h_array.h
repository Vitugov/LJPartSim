#pragma once

#include "basic_array.h"


namespace gcore {

	/**
	 * h_array<T> — owning PINNED HOST array (cudaMallocHost): move-only RAII,
	 * zero-filled on allocate, host-dereferenceable (operator[]). Pinned memory
	 * is locked in RAM (a valid async-copy endpoint, DMA-fast CPU<->GPU) and is
	 * a limited system resource — do not overuse. The implementation lives in
	 * basic_array.h.
	 */
	template <typename T>
	using h_array = basic_array<T, pinned_memory>;
}
