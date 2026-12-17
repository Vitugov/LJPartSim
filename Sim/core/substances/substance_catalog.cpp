#include "core/substances/substance_catalog.h"
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <format>
#include "gcore/log_macro.h"
#include "core/substances/substance_validator.h"
#include "core/substances/substance_derivation.h"

namespace particle_craft::substances {

void SubstanceCatalog::load_from_file(const std::string& path) {
	std::ifstream file(path);
	if (!file.is_open()) {
		throw std::runtime_error("SubstanceCatalog: failed to open " + path);
	}
	std::stringstream buffer;
	buffer << file.rdbuf();
	load_from_string(buffer.str());
	LOG_MESSAGE("SubstanceCatalog: loaded from {}", path);
}

void SubstanceCatalog::load_from_string(std::string_view json) {
	// Single parse path (F10 §6.1): the loader consumes the same pure validator
	// as the SimAPI_ValidateSubstances dry-run, so the two can never disagree.
	ValidationResult result = validate_catalog(json);

	if (!result.valid()) {
		// Atomic reject (F10-R8): the current catalog state stays untouched.
		std::string msg = "SubstanceCatalog: catalog rejected";
		int errors = 0;
		for (const auto& v : result.violations) {
			if (v.warning) continue;
			if (errors < 5) {
				msg += std::format("; [{}] {}", v.code, v.message);
			}
			++errors;
		}
		if (errors > 5) {
			msg += std::format("; (+{} more errors)", errors - 5);
		}
		throw std::runtime_error(msg);
	}

	for (const auto& v : result.violations) {
		// Only warnings can be present in a valid result.
		LOG_WARNING("SubstanceCatalog: [{}] {}", v.code, v.message);
	}

	m_atoms = std::move(result.atoms);
	m_molecules = std::move(result.molecules);
	m_json_string = std::move(result.canonical_json);

	build_flat_arrays();
	m_loaded = true;

	LOG_MESSAGE("SubstanceCatalog: loaded {} atoms, {} molecules",
		m_atoms.size(), m_molecules.size());
}

void SubstanceCatalog::build_flat_arrays() {
	m_lj_types.clear();
	m_lj_types.reserve(m_atoms.size());
	for (const auto& atom : m_atoms) {
		LJType lj{ atom.sigma, atom.epsilon };
		if (atom.bond.has_value()) {
			lj.has_bond = true;
			lj.eps_B = atom.bond->eps_B;
			lj.alpha_bar = atom.bond->alpha_bar;
		}
		m_lj_types.push_back(lj);
	}

	int total_ljs = 0;
	for (const auto& mol : m_molecules) {
		total_ljs += static_cast<int>(mol.sites.size());
	}

	m_molecule_ljs.clear();
	m_molecule_ljs.reserve(total_ljs);
	m_molecule_types.clear();
	m_molecule_types.reserve(m_molecules.size());

	for (const auto& mol : m_molecules) {
		const int offset = static_cast<int>(m_molecule_ljs.size());

		for (const auto& site : mol.sites) {
			m_molecule_ljs.push_back(MoleculeLJ{
				site.atom_index,
				site.relative_pos_x,
				site.relative_pos_y
			});
		}

		MoleculeType mt;
		mt.ljPotentials.count = static_cast<int>(mol.sites.size());
		mt.ljPotentials.moleculeLj = m_molecule_ljs.data() + offset;
		// Mass is derived from the atoms; MoI resolves per D6
		// (absent = auto Σ mᵢ·rᵢ², 0 = no rotation, > 0 = explicit).
		mt.mass = derive_molecule_mass(mol, m_atoms);
		mt.momentOfInertia = derive_effective_moment_of_inertia(mol, m_atoms);
		mt.chemicalEnergy = mol.chemical_energy;
		// Schema v3: participation + heat capacity + the absolute melt window
		// (validated present iff bondable; zeros otherwise — never read).
		mt.bondable = mol.bondable;
		mt.heatCapacity = mol.c;
		if (mol.melt_window.has_value()) {
			mt.meltTLo = mol.melt_window->t_lo;
			mt.meltTHi = mol.melt_window->t_hi;
		}
		m_molecule_types.push_back(mt);
	}
}

SubstancesData SubstanceCatalog::get_substances_data(float gravity_x, float gravity_y) const {
	SubstancesData data{};
	data.gravity_x = gravity_x;
	data.gravity_y = gravity_y;
	data.lj_types_count = static_cast<int>(m_lj_types.size());
	data.lj_types = m_lj_types.data();
	data.molecule_types_count = static_cast<int>(m_molecule_types.size());
	data.molecule_types = m_molecule_types.data();
	return data;
}

}
