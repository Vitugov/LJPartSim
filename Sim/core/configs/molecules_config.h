#pragma once

#include "core/common/align_up.h"
#include "core/configs/simulation_core_config.h"
#include "core/configs/domains_config.h"


namespace particle_craft::core::config::molecules {

	// Molecule types per WORLD (the catalog cap). Since the type palette
	// (docs/type_palette_plan.md, 2026-10-23) no table is sized by this at
	// compile time: the per-type data is a runtime-sized catalog in global
	// memory and the kernels read per-window palettes. The remaining bound is
	// the persistent/interop type word — MolType's 15-bit index (bit A is the
	// reaction flag) and the snapshot `packed` word (type:15 | layer:1 |
	// speed:16). Per-WINDOW limits (255 molecule types / 256 atom types /
	// WinH1 LJ_LIMIT site rows) live in TypePalette.
	static constexpr int TYPES_LIMIT = 32768;

	// Smallest spacing any molecule can have: a single LJ site at the center with
	// the minimum sigma (spacing = 2^(1/6)*sigma). No molecule packs tighter.
	static constexpr float MIN_MOLECULE_SPACING = base::TWO_POW_ONE_SIXTH * base::SIGMA_MIN;

	// Absolute fill ceiling = hex close-pack number-density at MIN_MOLECULE_SPACING
	// (~0.1403 /unit^2). Derived from packing geometry, not a tuned constant. It is a
	// pure safety net: every real molecule's close-pack is <= this, so a fill at
	// densityFactor = 1 reaches the substance's own close-pack and never trips it.
	static constexpr float FILL_DENSITY_LIMIT =
		1.0f / (MIN_MOLECULE_SPACING * MIN_MOLECULE_SPACING * base::SQRT3_HALF);

	// Technical ceiling of |ω| — the fp16 OVERFLOW GUARD, not a physics knob
	// (owner decision 2026-07-16): half tops out at 65504, and an Inf ω turns
	// into NaN in the integrator's combined clamp (scale = LIMIT/inf = 0,
	// inf·0 = NaN) and poisons the molecule forever. A degenerate catalog
	// (site one quantum from the center) may pump energy against this ceiling
	// — visible and local, unlike the NaN. The pair-list guard does NOT rest
	// on this limit: site speed (translation + rotation arc) is bounded by
	// the integrator's combined per-type clamp (v + |ω|·r_max ≤ VELOCITY_LIMIT).
	static constexpr float ANGULAR_VELOCITY_LIMIT = 60000.0f;
	static_assert(ANGULAR_VELOCITY_LIMIT < 65504.0f,
		"the omega ceiling must stay inside the half range");

	// Angular-acceleration technical range: the base of the int32 fixed-point
	// encoding (physics_config ANG_ACCEL_FIXED_SCALE) + the degenerate-input
	// clamp. DECOUPLED from the ω limit (owner decision 2026-07-16): the old
	// 2·ω-limit (= 20) clipped the contact torque of light rotors at EVERY
	// collision — the broken action-reaction budget pumped energy without
	// bound (the Ethane/Propane condensate runaway, suppressed ~5000× by
	// raising the cap; see the energymeter melt probe). Real contact torques
	// are ~10²: 2000 gives ×30 headroom while keeping the encode quantum at
	// 2000/2²⁷ ≈ 1.5e-5.
	static constexpr float ANGULAR_ACCELERATION_LIMIT = 2000.0f;

	// Maximum number of molecules per sigma^2 for a domain.
	// Raised 1.155 (hex close-pack) -> 1.437 (=0.22) -> 0.3*SIGMA_MIN2 so molecules::DENSITY_LIMIT = 0.3,
	// kept equal to lj::DENSITY_LIMIT. On the 6x6 grid this lets single-site molecules (e.g. Water) use the
	// full LJ buffer without touching the grid -> no halo / domain-count perf penalty. Expressed as
	// 0.3*SIGMA_MIN2 so DENSITY_LIMIT resolves to exactly 0.3 regardless of the SIGMA_MIN value.
	static constexpr float DENSITY_LIMIT_PER_MIN_SIGMA2 = 0.3f * base::SIGMA_MIN2;
	static constexpr float DENSITY_LIMIT = DENSITY_LIMIT_PER_MIN_SIGMA2 / base::SIGMA_MIN2;

	// Granularity for rounding the maximum number of molecules in a domain
	static constexpr int COUNT_ALIGNMENT = 256;

	// Maximum number of molecules that can leave a domain in a single step
	static constexpr int PER_DOMAIN_TRANSFER_LIMIT = 128;

	// Raw molecule limit for an arbitrary area (density × area, without alignment)
	static constexpr int raw_limit_for_area(float area) {
		return static_cast<int>(area * DENSITY_LIMIT);
	}

	// Aligned molecule limit for an arbitrary area
	static constexpr int limit_for_area(float area) {
		return ALIGN_UP(raw_limit_for_area(area), COUNT_ALIGNMENT);
	}

	static constexpr int PER_DOMAIN_LIMIT = ALIGN_UP(
		raw_limit_for_area(domains::AREA_F) + PER_DOMAIN_TRANSFER_LIMIT,
		COUNT_ALIGNMENT);

	// Maximum molecule radius.
	// WARNING: the value is tied to the base-grid chunk size (75.0 / 6 = 12.5).
	// If the domain size or chunk count changes — recompute manually.
	static constexpr float RADIUS_LIMIT = 12.5f;

	static constexpr float MASS_LIMIT = 500.0f;
}
