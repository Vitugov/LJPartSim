#pragma once

#include "basic_array.h"


namespace gcore {

	/**
	 * d_array<T> — owning DEVICE (GPU) array: move-only RAII, zero-filled on
	 * allocate. One of the owning triad: d_array (owning array) / d_pointer
	 * (owning box) / raw views. The implementation lives in basic_array.h.
	 */
	template <typename T>
	using d_array = basic_array<T, device_memory>;
}
