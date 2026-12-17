#pragma once

#include "core/configs/simulation_core_config.h"
#include "core/configs/domains_config.h"
#include "core/common/align_up.h"


namespace particle_craft::core::config::lj {

	// LJ (atom) types per WORLD (the catalog cap) — the snapshot Atoms-mode
	// type word (15 bits); no table is sized by it since the type palette
	// (docs/type_palette_plan.md). Per WINDOW the palette holds 256.
	static constexpr int TYPES_LIMIT = 32768;
	// Sites per molecule type: an init-time catalog cap (validator), the width
	// of the per-site ordinal fields (lj_id / partner_ord u8), the scatter's
	// per-molecule local arrays. No longer multiplies any shared table (the
	// palette site CSR is sized by the window's sites, not by types x sites).
	static constexpr int PER_MOLECULE_LIMIT = 16;
	static constexpr int COUNT_ALIGNMENT = 256;

	static constexpr float DENSITY_LIMIT = 0.3f;

	static constexpr float CUT_RADIUS_IN_SIGMA = 2.5f;

	/*******************************************************************
	*  EPSILON UNITS
	*
	*  From the force formula in lj_force_math.cuh:
	*    F = 24ε/r² · (2(σ/r)¹² − (σ/r)⁶) · Δr
	*    acceleration = F / mass
	*    Δx = acceleration · TIME_STEP²
	*
	*  For Δx to have units of [Å]:
	*    ε = [Å² · a.m.u. · TIME_STEP⁻²]
	*
	*  σ is given in angstroms (Å), mass in a.m.u.,
	*  TIME_STEP is defined in simulation_core_config.h.
	*
	*  IMPORTANT: ε is a simulation scaling parameter, not a direct
	*  analog of the real ε(kJ/mol). The absolute values determine
	*  the speed/energy of motion; the ε ratios between types
	*  determine the relative strength of interactions.
	*  Tune experimentally for a stable and visually
	*  correct simulation.
	*******************************************************************/

	static constexpr float GUARD_IN_SIGMA_MIN = 0.5f;
	static constexpr float GUARD = GUARD_IN_SIGMA_MIN * base::SIGMA_MIN;

	// Raw limit of LJ sites for an arbitrary area (density × area, without alignment)
	static constexpr int raw_limit_for_area(float area) {
		return static_cast<int>(area * DENSITY_LIMIT);
	}

	// Aligned limit of LJ sites for an arbitrary area
	static constexpr int limit_for_area(float area) {
		return ALIGN_UP(raw_limit_for_area(area), COUNT_ALIGNMENT);
	}

	static constexpr int PER_DOMAIN_LIMIT = limit_for_area(domains::AREA_F);

	// Maximum allowed value of σ.
	// Formula: (CHUNK_WIDTH - GUARD) / CUT_RADIUS_IN_SIGMA = (12.5 - 1.278) / 2.5
	// WARNING: the value is tied to the base-grid chunk size (75.0 / 6 = 12.5).
	// When changing the domain size or the number of chunks — recompute manually.
	static constexpr float SIGMA_MAX = 4.4888f;

	// For reference
	static constexpr float SIGMA_MAX_MIN_RATIO = SIGMA_MAX / base::SIGMA_MIN;

	// The maximum interaction distance (in angstroms) must equal the LJ chunk size
	static constexpr float MAX_DISTANCE = CUT_RADIUS_IN_SIGMA * SIGMA_MAX + GUARD;

	static constexpr int PARTNERS_LIMIT = 132;
}
