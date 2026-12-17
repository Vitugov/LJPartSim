#pragma once

namespace particle_craft::core::config::base {

	/*******************************************************************
	*  TIME INTEGRATION
	*  Time integration parameters
	*******************************************************************/

	// Time step for the physics integration
	static constexpr float TIME_STEP = 0.001f;

	// Number of broad-phase iterations per step
	static constexpr int BROAD_PHASE_ITERATIONS = 1;
	// Number of narrow-phase iterations per broad-phase iteration
	static constexpr int NARROW_PHASE_ITERATIONS = 10;

	/*******************************************************************
	*  FUNDAMENTAL PHYSICAL UNITS
	*  Fundamental units of measurement in the simulation
	*******************************************************************/

	static constexpr float SIGMA_MIN = 2.556f; // Minimum allowed value of σ
	static constexpr float SIGMA_MIN2 = SIGMA_MIN * SIGMA_MIN;

	//Math
	constexpr float PI          = 3.1415926536f;
	constexpr float SQRT2_F     = 1.4142135624f;
	constexpr float SQRT3_HALF  = 0.8660254038f;
	constexpr float TWO_POW_ONE_SIXTH = 1.122462048f;   // 2^(1/6): LJ r_min = 2^(1/6)·sigma
	constexpr float FLOAT_MAX   =  3.402823466e+38f;
	constexpr float FLOAT_LOWEST = -3.402823466e+38f;
}
