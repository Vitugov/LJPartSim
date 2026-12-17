#pragma once

// ============================================================================
// Shared derivation of per-molecule scalar properties from schema-v2 defs.
// Single source of truth for mass summation and the MoI convention (F10 D6):
// both the catalog build (what the engine runs with) and the dry-run validator
// (what the editor is told) resolve through these helpers, so the two can
// never disagree.
// ============================================================================

#include <vector>
#include "core/substances/substance_types.h"

namespace particle_craft::substances {

	// Molecule mass = sum of its sites' atom masses (schema v2: mass lives on
	// the atom). Callers guarantee every site's atom_index is valid.
	inline float derive_molecule_mass(const MoleculeDef& mol, const std::vector<AtomDef>& atoms) {
		float mass = 0.0f;
		for (const auto& site : mol.sites) {
			mass += atoms[site.atom_index].mass;
		}
		return mass;
	}

	// Auto moment of inertia = sum of m_i * r_i^2 over LJ SITES ONLY
	// (charge sites are massless by definition).
	inline float derive_auto_moment_of_inertia(const MoleculeDef& mol, const std::vector<AtomDef>& atoms) {
		float moi = 0.0f;
		for (const auto& site : mol.sites) {
			const float r2 = site.relative_pos_x * site.relative_pos_x
			               + site.relative_pos_y * site.relative_pos_y;
			moi += atoms[site.atom_index].mass * r2;
		}
		return moi;
	}

	// D6 resolution: field absent = auto-computed; 0 = rotation disabled; > 0 = explicit.
	inline float derive_effective_moment_of_inertia(const MoleculeDef& mol, const std::vector<AtomDef>& atoms) {
		return mol.moment_of_inertia.has_value()
			? *mol.moment_of_inertia
			: derive_auto_moment_of_inertia(mol, atoms);
	}
}
