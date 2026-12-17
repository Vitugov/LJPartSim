#pragma once

#include <cstdint>
#include <filesystem>
#include <vector>
#include "physics/zones/zones_state.h"

namespace particle_craft::orchestration::zones_persistence
{
	// zones.json — the feed / sink zones save section
	// (docs/feed_sink_zones_plan.md), schema version 1:
	//   { "version": 1, "next_zone_id": N, "clock": C,
	//     "zones": [{ "id", "kind" (1 feed | 2 sink), "layer", "slot", "enabled",
	//                 "period", "phase", "x1", "y1", "x2", "y2",
	//                 "velocity_x", "velocity_y", "thermal_speed",
	//                 "buffer_temperature",
	//                 "entries": [{ "type", "density" }],
	//                 "born_total", "removed_total" }] }
	// `clock` is the zone controller's update counter: together with each
	// zone's `phase` it fixes the evaluation schedule AND seeds the candidate
	// hash, which is what makes a world saved mid-run continue bit-exactly.
	// Implemented in a .cpp — nlohmann must not enter nvcc translation units
	// (the mech_persistence precedent).

	bool write(const std::filesystem::path& file,
	           const std::vector<physics_engine::zones::ZoneHost>& zones,
	           int next_zone_id, uint32_t clock);

	// False on read/parse/version error. An ABSENT file is not an error: the
	// out params are left untouched (no zones) and true is returned.
	bool read(const std::filesystem::path& file,
	          std::vector<physics_engine::zones::ZoneHost>& zones,
	          int& next_zone_id, uint32_t& clock);
}
