#pragma once

// ============================================================================
// Molecule packing — single source of truth for hexagonal close-packing math.
//
// Used by:
//   • Sim::get_molecule_spacing / get_max_fill_density  (-> SimAPI_* UI queries, on demand)
//   • the fill strategies (Uniform/Flow) to convert densityFactor -> lattice distance
//
// Pure host math, no JSON — safe to include from nvcc translation units.
// ============================================================================

#include <cmath>
#include "core/substances/substances_data.h"
#include "core/configs/simulation_core_config.h"   // core::config::base::SQRT3_HALF
#include "core/configs/molecules_config.h"         // core::config::molecules::FILL_DENSITY_LIMIT

namespace particle_craft::packing
{
    // Minimal safe center-to-center spacing for a molecule type, modeled as a
    // circumscribed sphere packed hexagonally:
    //   spacing = max over sites ( 2*dist_to_site + 2^(1/6)*sigma_site )
    // The offset `dist` counts twice (worst orientation: both molecules' worst
    // sites point inward along the center axis), while 2^(1/6)*sigma is the full
    // site-site contact distance (= 2 * effective half-radius) and counts once.
    inline float molecule_spacing(const substances::SubstancesData& data, int type)
    {
        if (type < 0 || type >= data.molecule_types_count) return 0.0f;

        const auto& mol_ljs = data.molecule_types[type].ljPotentials;
        float max_spacing = 0.0f;
        for (int i = 0; i < mol_ljs.count; ++i) {
            const float rx = mol_ljs.moleculeLj[i].relativePosX;
            const float ry = mol_ljs.moleculeLj[i].relativePosY;
            const float dist = std::sqrt(rx * rx + ry * ry);
            const float sigma = data.lj_types[mol_ljs.moleculeLj[i].ljType].sigma;
            const float s = 2.0f * dist + core::config::base::TWO_POW_ONE_SIXTH * sigma;
            if (s > max_spacing) max_spacing = s;
        }
        return max_spacing;
    }

    // Number density of a triangular (hex) lattice with nearest-neighbor distance d.
    //   n = 1 / (d^2 * sqrt(3)/2) = 2 / (sqrt(3) * d^2)
    inline float hex_number_density(float d)
    {
        if (d <= 0.0f) return 0.0f;
        return 1.0f / (d * d * core::config::base::SQRT3_HALF);
    }

    // Floor on the fill lattice distance: the smallest spacing any molecule can
    // have (single min-sigma site). Corresponds to FILL_DENSITY_LIMIT and, for
    // factor <= 1, is never binding (every spacing >= this) — a pure safety guard.
    inline float min_fill_distance()
    {
        return core::config::molecules::MIN_MOLECULE_SPACING;
    }

    // Effective maximum fill density for a molecule type: the substance's hex
    // close-pack density, capped by the absolute fill ceiling FILL_DENSITY_LIMIT.
    inline float fill_max_density(const substances::SubstancesData& data, int type)
    {
        const float spacing = molecule_spacing(data, type);
        if (spacing <= 0.0f) return 0.0f;
        return fminf(hex_number_density(spacing), core::config::molecules::FILL_DENSITY_LIMIT);
    }

    // Variant 1: `factor` in (0,1] is a fraction of the substance's close-pack
    // density. d = spacing / sqrt(factor); factor=1 -> d=spacing (exactly the
    // packing used by the manual draw tool). The result is then clamped so the
    // achieved density never exceeds FILL_DENSITY_LIMIT.
    inline float fill_distance_for_factor(float spacing, float factor)
    {
        if (spacing <= 0.0f || factor <= 0.0f) return 0.0f;
        if (factor > 1.0f) factor = 1.0f;
        const float d = spacing / std::sqrt(factor);
        return fmaxf(d, min_fill_distance());
    }
}
