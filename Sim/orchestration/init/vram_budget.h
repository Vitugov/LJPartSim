#pragma once

// VRAM budget: the estimate of the device memory a world needs, the policy
// budget set by the client, and the init-time refusal.
//
// Why this exists (the WDDM-demotion lesson, 2026-07-16): on Windows an
// allocation past the physical VRAM does not fail — the driver demotes pages
// to system RAM and every kernel degrades by orders of magnitude with no CUDA
// error anywhere. The library therefore refuses to start a world that cannot
// fit, loudly and with numbers, instead of running it silently crippled.
//
// What a world costs — two different kinds of memory:
//   * PREALLOCATED at init, for the whole active capacity whatever the actual
//     world size: the per-slot workspace (aux) blocks — the single largest
//     line — plus the field grids and small per-slot tables.
//   * ON DEMAND at run time: domain CONTENT lives in spatial pages of
//     REGION_SIZE x REGION_SIZE slots, each allocated WHOLE the moment the
//     active area (plus the prefetch ring) touches its region. A page-aligned
//     rect therefore costs more content than its own area.
//
// The estimate takes the content at its worst case for a COMPACT active area
// (a square or a 2:1 rect of `capacity` domains, worst page alignment) and
// doubles it for the eviction overlap: evicted pages are not freed when their
// save completes but when the NEXT eviction batch is launched
// (SpatialPageManager::launch_eviction_save -> finish_saving_batch), so after
// a camera jump the previous set of pages lingers next to the new one
// (measured by the `vrambudget` test, 2026-12-08). Freeing evicted pages as
// soon as their save is joined would give that half back. The estimate is NOT
// a bound for arbitrarily thin active rects.
//
// The header is nvcc- and MSVC-safe (plain types only); the arithmetic lives
// in vram_budget.cu.

#include <cstdint>
#include <string>
#include "shared_structures.h"

namespace particle_craft::orchestration::vram
{
	using SimSettings = core::shared::SimSettings;
	using SimVisualSettings = core::shared::SimVisualSettings;

	// Page-prefetch ring (domains) kept resident beyond the active rect — the
	// igw::Config::prefetch_margin the initializer passes; the estimate must
	// use the same value.
	inline constexpr int PAGE_PREFETCH_MARGIN = 1;

	// Headroom kept below the device's reported free memory: the figure is an
	// OS estimate and other processes move it between the check and the
	// allocation. Provisional value (to be calibrated by experiment).
	inline constexpr uint64_t FREE_MEMORY_SAFETY_BYTES = 256ull * 1024 * 1024;

	struct Estimate {
		int      capacity = 0;        // activeDomainsMaxCount
		int      layers = 1;
		uint64_t aux_bytes = 0;       // per-slot workspace, preallocated (exact)
		uint64_t fields_bytes = 0;    // field grids + far tier, preallocated (exact for enabled features)
		uint64_t misc_bytes = 0;      // small tables / staging / lookups (allowance)
		uint64_t page_bytes = 0;      // one content page
		int      pages_worst = 0;     // compact active area, worst alignment
		uint64_t content_bytes = 0;   // pages_worst * page_bytes (allocated on demand)
		uint64_t eviction_bytes = 0;  // the lingering evicted batch (up to one more full set)
		uint64_t visual_bytes = 0;    // snapshot stack (0 = headless / not included)

		// Allocated during SimAPI_Initialize regardless of the world size.
		uint64_t preallocated() const { return aux_bytes + fields_bytes + misc_bytes; }
		uint64_t total() const { return preallocated() + content_bytes + eviction_bytes + visual_bytes; }
	};

	// Pure arithmetic (no device access). visual == nullptr -> the headless
	// part only (what SimAPI_Initialize is responsible for).
	Estimate estimate(const SimSettings& settings,
	                  const SimVisualSettings* visual, int bond_buffer_size);

	// Largest activeDomainsMaxCount whose estimate().total() fits limit_bytes
	// (0 when not even one slot fits). The other settings are taken as given.
	int max_active_domains(const SimSettings& settings,
	                       const SimVisualSettings* visual, int bond_buffer_size,
	                       uint64_t limit_bytes);

	// Policy budget (bytes) for everything this library allocates; 0 = none.
	// Process-wide and sticky across Initialize / Load / Shutdown — a client
	// preference, like the monitoring flag.
	void     set_budget(uint64_t bytes);
	uint64_t budget();

	std::string describe(const Estimate& e);

	// The init-time gates. Both log the report and THROW std::runtime_error
	// (numbers + the largest capacity that fits) when the world cannot start:
	//   * the policy budget is set and the full estimate exceeds it;
	//   * the memory this step is about to preallocate does not fit the
	//     device's free memory.
	// A worst-case content demand that exceeds the free memory with no budget
	// set is a loud WARNING only (it is a potential, not a certainty).
	void require_init_fits(const SimSettings& settings);
	void require_visual_fits(const SimSettings& settings,
	                         const SimVisualSettings& visual, int bond_buffer_size);
}
