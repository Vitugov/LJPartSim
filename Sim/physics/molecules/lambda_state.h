#pragma once

#include <atomic>

namespace particle_craft::physics_engine::lambda_state
{
	// λ-lifecycle host gate (F13 §5): true once ANY immature λ may exist in
	// the world — content-edit spawn happened (spawn writes intro-λ), a save
	// was loaded (its molecules may carry mid-ramp λ), or reactions are
	// enabled (products get intro-λ). While false the per-update λ-tick
	// kernel is not launched at all: a pristine worldgen world stays at
	// zero extra launches (dormancy is structural, not measured).
	// One-way latch per instance; reset on Initialize/Load by the setters.
	inline std::atomic<bool> ramp_possible{ false };
}
