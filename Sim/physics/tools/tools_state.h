#pragma once

#include <cuda_runtime.h>

// ============================================================================
// F5 runtime region tools — plain state PODs shared between the host side
// (ToolsController / CommandInbox latches) and the tool kernels.
//
// Temperature convention (one product-wide scale): worldgen temperatureFactor
// IS the per-molecule speed magnitude. The engine-internal "kin" values are
// its square: a fresh fill at factor tF measures T_kin = tF² (ω = 0 at spawn).
// API temperatures (zone/brush targets, readback) are in temperatureFactor
// units: target_kin = target², readback = √T_kin.
// ============================================================================

namespace particle_craft::physics_engine::tools
{
	// Σm guard: a domain/disk whose (non-skin) mass sum is below this is
	// treated as empty by the measure/rescale math (never NaN).
	static constexpr float TEMP_MASS_EPS = 1e-12f;

	// Compact device stamp list entry (ACTIVE stamped domains only; rebuilt by
	// the owner on stamp-map change / active-set rebuild).
	struct ZoneStampEntry {
		int   domain_idx;
		float target_kin;
		float coupling;      // fraction of the gap to target closed per update, (0, 1]
	};

	// Thermo brush channel (single, latest-wins; world-space disk).
	struct BrushState {
		int   active = 0;
		float cx = 0.0f, cy = 0.0f;   // world coords
		float radius = 0.0f;          // <= domain size (75)
		float target_kin = 0.0f;
		float coupling = 0.0f;
	};

	// Force hand channel (single, latest-wins; strength: > 0 push, < 0 pull).
	struct HandState {
		int   active = 0;
		float cx = 0.0f, cy = 0.0f;   // world coords
		float radius = 0.0f;          // <= domain size (75)
		float strength = 0.0f;
	};

	// Per-domain measure accumulators (block-reduced by MeasureDomains;
	// consumed by ZoneApply preambles and the record finalize).
	struct DomainTempAccum {
		float m_sum;      // Σm            (non-skin molecules)
		float mv_x;       // Σm·vx
		float mv_y;       // Σm·vy
		float e2_sum;     // Σm|v|²
		float rot_sum;    // ΣI·ω²
		int   count;      // N
	};

	// Readback record: world grid coord + finalized temperature (√T_kin,
	// temperatureFactor units); t < 0 = unmeasured / inactive slot. The coord
	// rides along so the host readback needs NO host-side index→coord map.
	struct DomainTempRecord {
		int2  coord;
		float t;
	};

	// (ToolFootprint is GONE — 4A step 5, TZ §2.6: tool kernels span a fixed
	// 9 blocks from the ANCHOR in data_set::ToolsLookup — the anchor slot +
	// its 8 neighbors via DomainNeighbors, center re-based per direction.)

	// The thermostat window's launch GATES + stable device buffers (4A
	// step 5: the tool PARAMETERS live in data_set::ToolsLookup, written by
	// the controller's channel on events; this tick carries no per-update
	// assembled data — the WSM wiring points at this event-updated block).
	struct ThermostatTickInput {
		bool measure = false;              // monitoring || zones || brush
		bool zones = false;                // host mirror of stamp_count > 0
		bool brush = false;                // brush on AND its anchor resolved
		DomainTempAccum*  accum = nullptr;     // device [active capacity]
		DomainTempRecord* records = nullptr;   // device [active capacity]
		const ZoneStampEntry* stamps = nullptr;   // device compact list
		int stamp_capacity = 0;            // list capacity = the zone kernel grid
		DomainTempAccum* brush_accum = nullptr;   // device scratch [1]
	};

	// The narrow-loop hand launch GATE (latched once per update, F5-R12):
	// presence = hand on AND its anchor resolved; the parameters live in
	// data_set::ToolsLookup.
	struct HandTickInput {};
}
