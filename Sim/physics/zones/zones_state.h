#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/zones_config.h"

// ============================================================================
// Feed / sink zones (docs/feed_sink_zones_plan.md) — plain state PODs shared
// between the host side (ZonesController) and the zone kernels, following the
// mech_state.h / tools_state.h pattern (raw-launch phases, nullable tick
// input, host-gated dormancy).
//
// A zone is an axis-aligned WORLD rect on one layer with a kind and a list of
// entries (species + density):
//   feed — every `period` updates tops each listed species up to its target
//          density by giving birth to new molecules at admissible positions;
//   sink — every `period` updates removes each listed species down to its
//          floor density (0 = all of it); an empty list = every species.
// The registry is device-resident and event-updated; the clock is the only
// per-update input and travels by value.
// ============================================================================

namespace particle_craft::physics_engine::zones
{
	namespace zcfg = core::config::zones;

	enum ZoneKind : uint32_t {
		ZONE_EMPTY = 0,   // slot free
		ZONE_FEED  = 1,
		ZONE_SINK  = 2,
	};

	struct ZoneEntryGpu {
		int   type_id;    // molecule type (catalog id)
		float density;    // feed: target; sink: floor (molecules per world unit^2)
	};

	// Host registry entry (owner side, ZonesController; persisted as
	// zones.json). id == 0 = slot free. The totals are the last values the
	// stats mirror carried (or the loaded ones).
	struct ZoneHost {
		int      id = 0;
		uint32_t kind = ZONE_EMPTY;
		int      layer = 0;
		// Registry slot (persisted): the commit walks zones in ascending slot,
		// so a loaded world must put every zone back where it was.
		int      slot = 0;
		int      enabled = 1;
		int      period = 1;
		uint32_t phase = 0;
		double   x1 = 0.0, y1 = 0.0, x2 = 0.0, y2 = 0.0;
		float    velocity_x = 0.0f, velocity_y = 0.0f;
		float    thermal_speed = 0.0f;
		float    buffer_temperature = 0.0f;
		int      entry_count = 0;
		ZoneEntryGpu entries[zcfg::MAX_ENTRIES] = {};
		unsigned long long born_total = 0;
		unsigned long long removed_total = 0;
	};

	// Device registry entry (array [MAX_ZONES_PER_LAYER] per layer; slot index =
	// host slot index). Written by the host at event points only.
	struct ZoneGpu {
		uint32_t kind;          // ZoneKind
		// Host-resolved "has work": enabled AND covers at least one active
		// domain. The kernels still test every domain themselves.
		uint32_t live;
		int      period;        // evaluation period, updates (>= 1)
		uint32_t phase;         // due when (clock - phase) % period == 0
		uint32_t uid;           // zone id (hash salt + stats generation guard)
		int      entry_count;   // sink: 0 = every species
		float    velocity_x;    // feed: the directed part of a newborn's velocity
		float    velocity_y;
		float    thermal_speed; // feed: rms of the isotropic part (2D)
		float    buffer_temperature;   // feed: T_buf of a newborn (E_buf = T * c)
		// The part of the rect a birth may land in: rect ∩ active domains
		// minus the frozen skin (host-resolved at event points). Targets and
		// floors are density * active_area.
		float    active_area;
		uint32_t pad;
		double   x1, y1, x2, y2;   // world rect, x1 < x2, y1 < y2
		ZoneEntryGpu entries[zcfg::MAX_ENTRIES];
	};

	// Device statistics per zone slot (persistent; the host mirror serves
	// SimAPI_GetZones). The commit block is the only writer of the feed
	// fields; the sink counter is an integer atomic.
	struct ZoneStatsGpu {
		uint32_t uid;                       // generation guard for the async mirror
		uint32_t dropped_capacity;          // births refused by a full domain pool
		unsigned long long born_total;
		unsigned long long removed_total;
		int last_count[zcfg::MAX_ENTRIES];     // census of the last evaluation
		int last_deficit[zcfg::MAX_ENTRIES];   // feed: what the evaluation could not place
	};

	__host__ __device__ __forceinline__
	bool zone_due(const ZoneGpu& zone, const uint32_t clock) {
		return zone.kind != ZONE_EMPTY && zone.live != 0u
			&& ((clock - zone.phase) % static_cast<uint32_t>(zone.period)) == 0u;
	}

	// Target / floor molecule count of one entry.
	__host__ __device__ __forceinline__
	int zone_entry_target(const ZoneGpu& zone, const int entry) {
		return static_cast<int>(zone.entries[entry].density * zone.active_area + 0.5f);
	}

	// Per-layer evaluation scratch layout (ONE int buffer, zeroed per
	// evaluation): [counts | candidate owners | candidate blocked flags].
	static constexpr int SCRATCH_COUNTS  = zcfg::MAX_ZONES_PER_LAYER * zcfg::MAX_ENTRIES;
	static constexpr int SCRATCH_CANDS   = zcfg::MAX_ZONES_PER_LAYER * zcfg::FEED_CANDIDATES;
	static constexpr int SCRATCH_INTS    = SCRATCH_COUNTS + 2 * SCRATCH_CANDS;

	// The zones runtime block: stable device pointers, event-updated counts;
	// the clock advances once per SIMULATED update (host, after
	// finish_update). The WSM reads it at launch on the owner thread.
	struct ZonesTickInput {
		const ZoneGpu* zones[2] = { nullptr, nullptr };   // device [MAX_ZONES_PER_LAYER]
		ZoneStatsGpu*  stats[2] = { nullptr, nullptr };   // device [MAX_ZONES_PER_LAYER]
		int*  scratch[2]  = { nullptr, nullptr };         // device [SCRATCH_INTS]
		int2* removals[2] = { nullptr, nullptr };         // device [SINK_MAX_REMOVALS]
		int*  removal_counts = nullptr;                   // device [2]
		uint32_t clock = 0;

		__host__ __device__ __forceinline__ int* counts(const int layer) const {
			return scratch[layer];
		}
		__host__ __device__ __forceinline__ int* cand_owner(const int layer) const {
			return scratch[layer] + SCRATCH_COUNTS;
		}
		__host__ __device__ __forceinline__ int* cand_blocked(const int layer) const {
			return scratch[layer] + SCRATCH_COUNTS + SCRATCH_CANDS;
		}
	};

	// What ONE kernel launch reads: the layer's slice of the runtime block as
	// a FLAT POD. The kernels never take ZonesTickInput itself — indexing its
	// per-layer pointer arrays by a runtime `layer` would materialize the
	// struct on the thread stack (a stack frame per thread).
	struct ZonesLayerInput {
		const ZoneGpu* zones;      // device [MAX_ZONES_PER_LAYER]
		ZoneStatsGpu*  stats;      // device [MAX_ZONES_PER_LAYER]
		int*  scratch;             // device [SCRATCH_INTS]
		int2* removals;            // device [SINK_MAX_REMOVALS]
		int*  removal_count;       // device, this layer's counter
		uint32_t clock;

		__host__ __device__ __forceinline__ int* counts() const { return scratch; }
		__host__ __device__ __forceinline__ int* cand_owner() const {
			return scratch + SCRATCH_COUNTS;
		}
		__host__ __device__ __forceinline__ int* cand_blocked() const {
			return scratch + SCRATCH_COUNTS + SCRATCH_CANDS;
		}
	};

	inline ZonesLayerInput zones_layer_input(const ZonesTickInput& in, const int layer) {
		return ZonesLayerInput{ in.zones[layer], in.stats[layer], in.scratch[layer],
			in.removals[layer], in.removal_counts + layer, in.clock };
	}
}
