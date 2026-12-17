#pragma once

#include <cuda_runtime.h>

// BondZone (solid authoring S4) — one-shot forced-formation zones: a rect
// where the formation notes pass IGNORES the liq gates for pairs whose BOTH
// molecules are inside (welding cold seams). Everything else stands: the
// distance window, maturity, capacity, bondable, dedup, mutual-argmin — and
// the STANDARD formation booking (the δ deposit: welding heats the seam, a
// feature). A zone lives BOND_ZONE_UPDATES simulated updates from its Add
// (owner decision: explicit K = 30; formation is one-bond-per-molecule-per-
// round, a seam needs several) and dies by countdown — paused worlds do not
// burn zone lifetime.
//
// Host side (ToolsController): world rects + remaining counters; resolved
// into per-covered-domain LOCAL rect entries (the mech tunnel footprint
// idiom) on every mutation and on active-set rebuilds. The WSM stamps the
// per-layer count/pointer into the KernelDataSet each update; count == 0 =>
// the formation pass is not forced and reads nothing.
namespace particle_craft::physics_engine::bond
{
	struct BondZoneEntry {
		int    domain_idx;   // active slot
		float4 rect;         // domain-local (x1, y1, x2, y2), x1 <= x2, y1 <= y2
	};

	struct BondZonesTickInput {
		int count[2] = { 0, 0 };
		const BondZoneEntry* entries[2] = { nullptr, nullptr };
	};
}
