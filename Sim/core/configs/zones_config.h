#pragma once

#include "core/configs/domains_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/lj_config.h"

namespace particle_craft::core::config::zones {
	/*******************************************************************
	*  FEED / SINK ZONES (docs/feed_sink_zones_plan.md) — port devices:
	*  rect zones that give birth to matter (feed) or remove it (sink)
	*  while the simulation runs. Registry capacities and the admission
	*  constants of the feed.
	*******************************************************************/

	// Registry capacities (owner decision 7): per LAYER.
	static constexpr int MAX_ZONES_PER_LAYER = 32;
	static constexpr int MAX_ENTRIES         = 8;

	// Candidate birth positions a feed zone draws per evaluation — the
	// upper bound of its births per evaluation (bounds the shock and every
	// per-evaluation buffer).
	static constexpr int FEED_CANDIDATES = 64;

	// Feed zones whose candidates one DOMAIN block stages for the clearance
	// test. A domain touched by more feed zones than this blocks the extra
	// zones' candidates near it (deterministic: ascending slot order).
	static constexpr int FEED_ZONES_PER_DOMAIN = 8;

	// Births admitted per layer per evaluation (the commit block's admitted
	// list; later candidates of the same evaluation wait for the next one).
	static constexpr int FEED_MAX_BIRTHS_PER_LAYER = 512;

	// Free slots a feed leaves in a domain pool: the transfer and the
	// reaction products need room too (a full pool LOSES arrivals).
	static constexpr int FEED_CAPACITY_HEADROOM = 128;

	// Birth clearance (lesson 2.1 of the brief): a newborn site must clear
	// every existing site by the pair's equilibrium distance R_EQ * sigma_ij.
	static constexpr float CLEARANCE_FACTOR = 1.122462048f;   // 2^(1/6)

	// How far outside a domain's bounds a candidate is still tested against
	// that domain's molecules. Must cover: the largest clearance + the largest
	// site offset from a COM + the drift of a COM past its domain bounds
	// during one narrow loop. One chunk is far above that sum.
	static constexpr float NEAR_MARGIN = domains::WIDTH_F / 6.0f;

	// Sink removals per layer per update (the removal list the trailing prep
	// consumes). Overflow = loud log, the rest is removed at the next
	// evaluation.
	static constexpr int SINK_MAX_REMOVALS = 8192;

	// Largest rect side (world units): bounds the host's domain walk and
	// keeps a port device a port device.
	static constexpr double MAX_EXTENT = 16.0 * domains::WIDTH;

	// Evaluation period bound (updates).
	static constexpr int MAX_PERIOD = 1000000;

	// Add-time density caps (owner decision 1): the summed target density of
	// the feed zones sharing an area must fit the engine's per-area limits.
	static constexpr float DENSITY_LIMIT_MOLECULES = molecules::DENSITY_LIMIT;
	static constexpr float DENSITY_LIMIT_LJ_SITES  = lj::DENSITY_LIMIT;

	static_assert(MAX_ZONES_PER_LAYER > 0 && MAX_ENTRIES > 0, "zone capacities must be positive");
	static_assert(FEED_CANDIDATES > 0 && FEED_CANDIDATES <= 256, "one thread per candidate in a 256 block");
	static_assert(FEED_ZONES_PER_DOMAIN > 0 && FEED_ZONES_PER_DOMAIN <= MAX_ZONES_PER_LAYER,
		"the per-domain staging cannot exceed the registry");
	static_assert(NEAR_MARGIN > 0.0f, "the clearance margin must be positive");
}
