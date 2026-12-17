#pragma once

#include "core/configs/simulation_core_config.h"
#include "core/configs/lj_config.h"
#include "core/configs/molecules_config.h"

namespace particle_craft::core::config::physics {
	/*******************************************************************
	*  PHYSICS CONSTANTS
	*
	*  Physical simulation parameters, including time integration,
	*  the Lennard-Jones potential, and limits on physical quantities.
	*******************************************************************/

	static constexpr float MAX_TRANSLATION_IN_SIGMA_PER_STEP = lj::GUARD_IN_SIGMA_MIN / (base::NARROW_PHASE_ITERATIONS * 2);
	static constexpr float MAX_TRANSLATION_PER_STEP = lj::GUARD / (base::NARROW_PHASE_ITERATIONS * 2);

	// Inverse time step to optimize computations
	static constexpr float INV_TIME_STEP = 1.0f / base::TIME_STEP;

	/*******************************************************************
	*  SIMULATION LIMITS
	*  Limits for simulation stability
	*******************************************************************/

	// Maximum particle velocity to prevent instability
	static constexpr float VELOCITY_LIMIT = MAX_TRANSLATION_PER_STEP * INV_TIME_STEP;

	// Maximum acceleration per time step
	static constexpr float MAX_ACCELERATION_PER_STEP = 61000;

	// Validation bound for the runtime gravity vector components (F6). Gravity
	// is an unclamped extra acceleration in the kick — the velocity caps keep
	// any value stable, so this only rejects absurd API inputs (the stress
	// scenarios use |g| = 1; 100 is two orders above them).
	static constexpr float GRAVITY_LIMIT = 100.0f;

	static constexpr float ABSOLUTE_FORCE_LIMIT = MAX_ACCELERATION_PER_STEP * molecules::MASS_LIMIT;

	/*******************************************************************
	*  FIXED-POINT ACCELERATION ACCUMULATORS (determinism D2,
	*  owner-approved 2026-07-07)
	*
	*  Per-molecule acceleration accumulators are int32 fixed point:
	*  integer atomicAdd is associative, so the accumulated value no
	*  longer depends on the racy order of contributions (float atomicAdd
	*  rounding is order-dependent). One clamped contribution spans
	*  ±2^27; an int32 therefore holds >= 16 saturated contributions
	*  before overflow — far above the real per-molecule fragment count.
	*  Encode/decode helpers live in physics/helpers/acceleration_helpers.cuh.
	*******************************************************************/

	static constexpr int   ACCEL_FIXED_BITS       = 27;
	static constexpr float ACCEL_FIXED_SCALE      = float(1 << ACCEL_FIXED_BITS) / MAX_ACCELERATION_PER_STEP;
	static constexpr float ACCEL_FIXED_INV_SCALE  = MAX_ACCELERATION_PER_STEP / float(1 << ACCEL_FIXED_BITS);
	static constexpr float ANG_ACCEL_FIXED_SCALE     = float(1 << ACCEL_FIXED_BITS) / molecules::ANGULAR_ACCELERATION_LIMIT;
	static constexpr float ANG_ACCEL_FIXED_INV_SCALE = molecules::ANGULAR_ACCELERATION_LIMIT / float(1 << ACCEL_FIXED_BITS);
	static_assert((1u << (31 - ACCEL_FIXED_BITS)) >= 16, ">=16 contributions must fit into the int32 accumulator");

	/*******************************************************************
	*  DERIVED OPTIMIZATION CONSTANTS
	*  Precomputed constants for optimization
	*******************************************************************/

	// Squared values to avoid computing sqrt in critical loops
	static constexpr float VELOCITY_LIMIT_SQ = VELOCITY_LIMIT * VELOCITY_LIMIT;
	static constexpr float MAX_ACCELERATION_PER_STEP_SQ = MAX_ACCELERATION_PER_STEP * MAX_ACCELERATION_PER_STEP;

	// Minimum distance to prevent division by zero
	static constexpr float MIN_DISTANCE_SQ = 1e-10f;

	/*******************************************************************
	*  COMPILE-TIME CONSISTENCY CHECKS
	*  Consistency checks at compile time
	*******************************************************************/

	static_assert(base::TIME_STEP > 0.0f, "Time step must be positive");
	static_assert(VELOCITY_LIMIT > 0.0f, "Max velocity must be positive");
}
