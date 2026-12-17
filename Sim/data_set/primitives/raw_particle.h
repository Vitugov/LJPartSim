#pragma once

#include <cstdint>


namespace particle_craft::visual
{
	// One instance in the Unity particle GraphicsBuffer. The shader does the visual
	// lookup from `packed` (type id + layer flag). Layout is fixed by the Unity side
	// (SharedDefs / shader), identical for both display modes.
	struct RawParticle {
		float    x, y;
		uint32_t packed;
	};

	// One bond segment in the Unity bond GraphicsBuffer (docs/bond_render_plan.md
	// §3.2), 20 B: both ends camera-relative like RawParticle; packed =
	// class:15 | layer:1 (bit 15, 0 = front, 1 = back) | strain:16 (reserved, 0).
	struct RawBond {
		float    ax, ay;
		float    bx, by;
		uint32_t packed;
	};
	static_assert(sizeof(RawBond) == 20, "RawBond is a 20-byte interop record");
}
