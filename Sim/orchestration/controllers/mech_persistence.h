#pragma once

#include <filesystem>
#include <vector>
#include "physics/mech/mech_state.h"

namespace particle_craft::orchestration::mech_persistence
{
	// mech.json — the MechObjects save section (M9), schema version 4 (mech v2):
	//   { "version": 4, "next_object_id": N,
	//     "bodies": [{ "id", "anchor_mask", "type_front", "type_back",
	//                  "x", "y", "orientation_raw", "tracked_id",
	//                  "aperture_d": <circle diameter>,            // optional
	//                  "drive": { "dof", "target", "gain" },      // optional
	//                  "spark": { "energy_q", "remaining" } }],   // optional (2026-11-06)
	//     "tombstones": [pair_id, ...] }
	// v3 (mech v2 step 1): ONE body list — the separate "tunnels" array is gone
	// (a static tunnel is a full-anchor body with an aperture and no payloads);
	// `kind` became `anchor_mask`; `type_id` became a type PER LAYER
	// (-1 = MECH_NO_PAYLOAD). Identity is still the pair tracked_id (the
	// payload molecules carry it in domain content — NO position matching on
	// load); tombstones = quarantined pair ids whose disk ghosts await the
	// orphan scrub. v4 (mech v2 step 4) replaced the transitional aperture
	// rect with the CIRCLE diameter (design §7) and made theta0 real. Older
	// files are rejected loudly (no migration — owner decision, the v1
	// precedent).
	// Only LIVE entries travel. Implemented in a .cpp — nlohmann must not
	// enter nvcc translation units (strategy_factory precedent).

	bool write(const std::filesystem::path& file,
	           const std::vector<physics_engine::mech::MechBodyHost>& bodies,
	           const std::vector<uint16_t>& tombstones,
	           int next_object_id);

	// False on read/parse/version error. An ABSENT file is not an error: the
	// out params are left untouched (empty registry) and true is returned.
	bool read(const std::filesystem::path& file,
	          std::vector<physics_engine::mech::MechBodyHost>& bodies,
	          std::vector<uint16_t>& tombstones,
	          int& next_object_id);
}
