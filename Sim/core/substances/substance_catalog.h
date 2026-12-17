#pragma once

#include "core/substances/substance_types.h"
#include "core/substances/substance_shared_types.h"
#include "core/substances/substances_data.h"
#include <string>
#include <string_view>
#include <vector>

namespace particle_craft::substances {

class SubstanceCatalog
{
public:
	SubstanceCatalog() = default;

	SubstanceCatalog(const SubstanceCatalog&) = delete;
	SubstanceCatalog& operator=(const SubstanceCatalog&) = delete;
	SubstanceCatalog(SubstanceCatalog&&) = default;
	SubstanceCatalog& operator=(SubstanceCatalog&&) = default;

	// Parse core (schema v3): runs the full validator; throws on any
	// error-severity violation WITHOUT touching the current state (atomic
	// accept/reject, F10-R8). Warnings are logged and accepted.
	void load_from_string(std::string_view json);

	// File variant: read + delegate to load_from_string. Not API surface —
	// used by SimAPI_Load to read a save folder's substances.json.
	void load_from_file(const std::string& path);
	bool is_loaded() const { return m_loaded; }

	const std::string& get_json_string() const { return m_json_string; }
	SubstancesData get_substances_data(float gravity_x, float gravity_y) const;

	int get_atom_count() const { return static_cast<int>(m_atoms.size()); }
	int get_molecule_count() const { return static_cast<int>(m_molecules.size()); }

	// Parsed defs (schema v3). The F12 charge lookups are built from the
	// per-molecule charge sites; index order == molecule type id order.
	const std::vector<MoleculeDef>& get_molecule_defs() const { return m_molecules; }

	// True when any molecule declares at least one charge site — the host
	// dormancy gate of the Coulomb consumer (F12/G10: an uncharged catalog
	// pays exactly zero).
	bool has_charged_molecules() const {
		for (const auto& mol : m_molecules) {
			if (!mol.charges.empty()) return true;
		}
		return false;
	}

private:
	void build_flat_arrays();

	bool m_loaded = false;
	std::string m_json_string;

	std::vector<AtomDef> m_atoms;
	std::vector<MoleculeDef> m_molecules;

	std::vector<LJType> m_lj_types;
	std::vector<MoleculeLJ> m_molecule_ljs;
	std::vector<MoleculeType> m_molecule_types;
};

}
