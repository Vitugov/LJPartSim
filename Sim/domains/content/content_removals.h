#pragma once

#include <cuda_runtime.h>

// Solid authoring S3: the pending-rect channel of the UNIFIED DEATH CHANNEL.
// The content editor (owner thread, inbox drain) fills the per-layer device
// rect buffers and bumps `pending`; the WSM's Settle hook launches the
// RemoveRects op (after Transfer, before the chunk sort) when pending > 0 and
// zeroes the count after consuming — drain and update share the owner thread,
// so plain ints suffice. pending == 0 => ZERO launches (bit-exact dormancy).
namespace particle_craft::domains_management::content
{
	struct ContentRemovalsRuntime {
		// Rects a single update consumes; overflow at the API = loud reject.
		static constexpr int CAPACITY = 16;
		const double4_16a* rects[2] = { nullptr, nullptr };   // device buffers
		int pending[2] = { 0, 0 };
	};
}
