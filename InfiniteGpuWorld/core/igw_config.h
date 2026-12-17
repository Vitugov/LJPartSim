#pragma once

namespace igw::config {

	/*******************************************************************
	*  SYSTEM CAPACITY LIMITS
	*  Baseline performance and memory limits of the system
	*******************************************************************/

	// Maximum number of active domains in the simulation.
	// The upper bound is determined by prefix_sum_kernel in mini_prefixsum_kernel.cuh (Sim)
	// (single-block stride scan). The previous value of 1000 was due to
	// the 1024-thread limit of the Blelloch version of this kernel; after switching
	// to the stride variant the real ceiling is int32 overflow in running_total.
	// 8192: covers 4× distillation apparatus (1920 domains) at wide
	// Game window aspect ratios up to ~3:1 without tripping the capacity guard.
	static constexpr int ACTIVE_DOMAINS_MAX_COUNT = 8192;

	// Maximum number of domains to display
	static constexpr int VIEWED_DOMAINS_MAX_COUNT = 8192;

	/*******************************************************************
	*  SPATIAL PAGES
	*  Spatial pages for storing domains by region
	*******************************************************************/

	// Region size in domains (REGION_SIZE x REGION_SIZE)
	static constexpr int REGION_SIZE = 16;

	// Capacity of a single spatial page (slots)
	static constexpr int PAGE_CAPACITY = REGION_SIZE * REGION_SIZE;

	// Cross-container consistency validation of the storage bookkeeping
	// (SpatialPageManager::validate). Runs on the owner thread after each
	// mutating step of a rebuild — a handful of map lookups, NOT per-frame —
	// so it is kept ON in Release as production telemetry (LOG_ERROR on
	// violation; assert additionally fires in Debug).
	static constexpr bool STORAGE_VALIDATE = true;

}
