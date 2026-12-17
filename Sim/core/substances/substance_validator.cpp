#include "core/substances/substance_validator.h"

#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <format>
#include <unordered_map>
#include <unordered_set>

#include "core/substances/substance_derivation.h"
#include "core/substances/substances_data.h"
#include "data_set/primitives/molecule_packing.h"
#include "core/configs/simulation_core_config.h"
#include "core/configs/energy_config.h"
#include "core/configs/lj_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/physics_config.h"
#include "core/configs/validation_config.h"
#include "core/configs/bond_wca_config.h"

namespace particle_craft::substances {

using json = nlohmann::json;
namespace cfg = particle_craft::core::config;

namespace {

	// All range checks are written NaN/Inf-safe: the POSITIVE predicate is
	// asserted, so a NaN (which fails every comparison) lands in the violation,
	// and JSON "1e999" -> inf is caught by the MAX bounds.

	void add(std::vector<Violation>& out, std::string code, bool warning,
	         std::string atom, std::string molecule, int site,
	         std::optional<double> actual, std::optional<double> limit,
	         std::string message)
	{
		Violation v;
		v.code = std::move(code);
		v.warning = warning;
		v.atom = std::move(atom);
		v.molecule = std::move(molecule);
		v.site = site;
		v.actual = actual;
		v.limit = limit;
		v.message = std::move(message);
		out.push_back(std::move(v));
	}

	// Fetch a required field of the given JSON kind; on absence / kind mismatch
	// records MISSING_FIELD / WRONG_TYPE against the entity and returns nullptr.
	// `kind` is coarse: "number" accepts any JSON number, "string" a string,
	// "array" an array, "boolean" a bool.
	enum class FieldKind { Number, String, Array, Boolean };

	const json* require_field(std::vector<Violation>& out, const json& entity,
	                          const char* field, FieldKind kind,
	                          const std::string& atom, const std::string& molecule)
	{
		if (!entity.contains(field)) {
			add(out, "MISSING_FIELD", false, atom, molecule, -1, std::nullopt, std::nullopt,
				std::format("required field '{}' is missing", field));
			return nullptr;
		}
		const json& f = entity.at(field);
		const bool ok = (kind == FieldKind::Number) ? f.is_number()
		              : (kind == FieldKind::String) ? f.is_string()
		              : (kind == FieldKind::Array) ? f.is_array()
		              : f.is_boolean();
		if (!ok) {
			const char* expect = (kind == FieldKind::Number) ? "number"
			                   : (kind == FieldKind::String) ? "string"
			                   : (kind == FieldKind::Array) ? "array" : "boolean";
			add(out, "WRONG_TYPE", false, atom, molecule, -1, std::nullopt, std::nullopt,
				std::format("field '{}' must be a {}", field, expect));
			return nullptr;
		}
		return &f;
	}
}

ValidationResult validate_catalog(std::string_view json_text)
{
	ValidationResult result;
	auto& violations = result.violations;

	// ---- parse ----
	const json root = json::parse(json_text, /*cb=*/nullptr, /*allow_exceptions=*/false);
	if (root.is_discarded() || !root.is_object()) {
		add(violations, "MALFORMED_JSON", false, "", "", -1, std::nullopt, std::nullopt,
			"the document is not valid JSON");
		return result;
	}
	result.canonical_json = root.dump();

	// ---- version (v5 only; the Р1 hard reject — no migration path) ----
	// v5 (schema Б′, 2026-07-25): the v4 `rupture{K, P0}` block is GONE — the
	// thermal-rupture channel died with variant Г, and the geometric 2.5σ cut is
	// the only reaper (docs/bond_blend_latch_plan.md §2.5/§5). A v4 document is
	// rejected loudly so its author drops the dead block DELIBERATELY.
	if (!root.contains("version") || !root.at("version").is_number_integer()
		|| root.at("version").get<int>() != 5) {
		std::optional<double> actual;
		if (root.contains("version") && root.at("version").is_number()) {
			actual = root.at("version").get<double>();
		}
		add(violations, "UNSUPPORTED_VERSION", false, "", "", -1, actual, 5.0,
			"the catalog must declare \"version\": 5 (v5 removes the v4 "
			"rupture{K, P0} block — see docs/bond_blend_latch_plan.md §5; "
			"pre-v5 documents must be migrated by their author)");
		return result;
	}

	// ---- structural: top-level containers ----
	const json* atoms_json = require_field(violations, root, "atoms", FieldKind::Array, "", "");
	const json* molecules_json = require_field(violations, root, "molecules", FieldKind::Array, "", "");
	if (atoms_json == nullptr || molecules_json == nullptr) {
		return result;
	}
	if (atoms_json->empty() || molecules_json->empty()) {
		add(violations, "EMPTY_CATALOG", false, "", "", -1, std::nullopt, std::nullopt,
			"the catalog must declare at least one atom and one molecule");
	}

	// ---- atoms ----
	std::unordered_map<std::string, int> atom_index;  // name -> index in result.atoms (first wins)
	for (size_t i = 0; i < atoms_json->size(); ++i) {
		const json& a = (*atoms_json)[i];
		std::string display = std::format("atoms[{}]", i);
		if (!a.is_object()) {
			add(violations, "WRONG_TYPE", false, display, "", -1, std::nullopt, std::nullopt,
				"atom entry must be an object");
			continue;
		}
		const json* name_f = require_field(violations, a, "name", FieldKind::String, display, "");
		if (name_f != nullptr) display = name_f->get<std::string>();

		const json* mass_f    = require_field(violations, a, "mass",    FieldKind::Number, display, "");
		const json* sigma_f   = require_field(violations, a, "sigma",   FieldKind::Number, display, "");
		const json* epsilon_f = require_field(violations, a, "epsilon", FieldKind::Number, display, "");
		const json* color_f   = require_field(violations, a, "color",   FieldKind::String, display, "");
		const json* size_f    = require_field(violations, a, "size",    FieldKind::Number, display, "");
		if (!name_f || !mass_f || !sigma_f || !epsilon_f || !color_f || !size_f) {
			continue;   // entity not adopted; the field violations already reject the document
		}

		AtomDef def;
		def.name = display;
		def.mass = mass_f->get<float>();
		def.sigma = sigma_f->get<float>();
		def.epsilon = epsilon_f->get<float>();
		def.color = color_f->get<std::string>();
		def.size = size_f->get<float>();

		if (!(def.sigma >= cfg::base::SIGMA_MIN && def.sigma <= cfg::lj::SIGMA_MAX)) {
			add(violations, "SIGMA_RANGE", false, def.name, "", -1, def.sigma, cfg::lj::SIGMA_MAX,
				std::format("atom '{}' sigma {} is outside [{}, {}]",
					def.name, def.sigma, cfg::base::SIGMA_MIN, cfg::lj::SIGMA_MAX));
		}
		if (!(def.epsilon > 0.0f && def.epsilon <= cfg::validation::EPSILON_MAX)) {
			add(violations, "EPSILON_RANGE", false, def.name, "", -1, def.epsilon, cfg::validation::EPSILON_MAX,
				std::format("atom '{}' epsilon {} is outside (0, {}]",
					def.name, def.epsilon, cfg::validation::EPSILON_MAX));
		}
		if (!(def.mass > 0.0f && def.mass <= cfg::validation::MASS_MAX)) {
			add(violations, "MASS_RANGE", false, def.name, "", -1, def.mass, cfg::validation::MASS_MAX,
				std::format("atom '{}' mass {} is outside (0, {}]",
					def.name, def.mass, cfg::validation::MASS_MAX));
		}

		// bond{} (schema v3, OPTIONAL): the site's chemistry WHEN bonding.
		// Unused blocks (no bondable consumer) are legal and silent.
		if (a.contains("bond")) {
			const json& b = a.at("bond");
			if (!b.is_object()) {
				add(violations, "WRONG_TYPE", false, def.name, "", -1, std::nullopt, std::nullopt,
					"field 'bond' must be an object");
			} else {
				const json* eps_b_f = require_field(violations, b, "eps_B", FieldKind::Number, def.name, "");
				const json* alpha_f = require_field(violations, b, "alpha_bar", FieldKind::Number, def.name, "");
				if (eps_b_f && alpha_f) {
					AtomBondDef bond;
					bond.eps_B = eps_b_f->get<float>();
					bond.alpha_bar = alpha_f->get<float>();
					if (!(bond.eps_B > 0.0f && bond.eps_B <= cfg::validation::EPSILON_MAX)) {
						add(violations, "BOND_EPS_B_RANGE", false, def.name, "", -1,
							bond.eps_B, cfg::validation::EPSILON_MAX,
							std::format("atom '{}' bond.eps_B {} is outside (0, {}]",
								def.name, bond.eps_B, cfg::validation::EPSILON_MAX));
					}
					if (!(bond.alpha_bar > 0.0f && std::isfinite(bond.alpha_bar))) {
						add(violations, "BOND_ALPHA_RANGE", false, def.name, "", -1,
							bond.alpha_bar, std::nullopt,
							std::format("atom '{}' bond.alpha_bar {} must be finite and > 0",
								def.name, bond.alpha_bar));
					}
					def.bond = bond;
				}
			}
		}

		if (atom_index.contains(def.name)) {
			add(violations, "DUPLICATE_ATOM_NAME", false, def.name, "", -1, std::nullopt, std::nullopt,
				std::format("atom name '{}' is declared more than once", def.name));
		} else {
			atom_index[def.name] = static_cast<int>(result.atoms.size());
		}
		result.atoms.push_back(std::move(def));
	}
	if (static_cast<int>(atoms_json->size()) > cfg::lj::TYPES_LIMIT) {
		add(violations, "ATOM_TYPES_LIMIT", false, "", "", -1,
			static_cast<double>(atoms_json->size()), cfg::lj::TYPES_LIMIT,
			std::format("{} atoms exceed the limit of {}", atoms_json->size(), cfg::lj::TYPES_LIMIT));
	}

	// ---- molecules ----
	std::unordered_set<std::string> molecule_names;
	std::vector<bool> derivable;   // parallel to result.molecules
	for (size_t i = 0; i < molecules_json->size(); ++i) {
		const json& m = (*molecules_json)[i];
		std::string display = std::format("molecules[{}]", i);
		if (!m.is_object()) {
			add(violations, "WRONG_TYPE", false, "", display, -1, std::nullopt, std::nullopt,
				"molecule entry must be an object");
			continue;
		}
		const json* name_f = require_field(violations, m, "name", FieldKind::String, "", display);
		if (name_f != nullptr) display = name_f->get<std::string>();

		const json* color_f = require_field(violations, m, "color", FieldKind::String, "", display);
		const json* size_f  = require_field(violations, m, "size",  FieldKind::Number, "", display);
		const json* sites_f = require_field(violations, m, "sites", FieldKind::Array,  "", display);
		// Schema v3, the no-defaults policy (§1.2): both are REQUIRED.
		const json* bondable_f = require_field(violations, m, "bondable", FieldKind::Boolean, "", display);
		const json* c_f = require_field(violations, m, "c", FieldKind::Number, "", display);
		bool parse_ok = (name_f != nullptr) && (color_f != nullptr)
		             && (size_f != nullptr) && (sites_f != nullptr)
		             && (bondable_f != nullptr) && (c_f != nullptr);

		MoleculeDef def;
		def.name = display;
		if (color_f != nullptr) def.color = color_f->get<std::string>();
		if (size_f != nullptr) def.size = size_f->get<float>();
		if (bondable_f != nullptr) def.bondable = bondable_f->get<bool>();
		if (c_f != nullptr) {
			def.c = c_f->get<float>();
			if (!(def.c >= cfg::validation::HEAT_CAPACITY_MIN
				&& def.c <= cfg::validation::HEAT_CAPACITY_MAX)) {
				add(violations, "HEAT_CAPACITY_RANGE", false, "", display, -1,
					def.c, cfg::validation::HEAT_CAPACITY_MAX,
					std::format("molecule '{}' heat capacity c = {} is outside [{}, {}]",
						display, def.c, cfg::validation::HEAT_CAPACITY_MIN,
						cfg::validation::HEAT_CAPACITY_MAX));
			}
		}

		// melt_window: present iff bondable (contradictory declarations are
		// errors, not silent ignores — the §1.2 policy).
		if (m.contains("melt_window")) {
			if (def.bondable == false && bondable_f != nullptr) {
				add(violations, "MELT_WINDOW_FORBIDDEN", false, "", display, -1,
					std::nullopt, std::nullopt,
					std::format("molecule '{}' declares bondable: false AND a melt_window — "
						"a non-bondable substance has no melt (liq is a constant 1)", display));
			}
			const json& w = m.at("melt_window");
			if (!w.is_object()) {
				add(violations, "WRONG_TYPE", false, "", display, -1, std::nullopt, std::nullopt,
					"field 'melt_window' must be an object");
				parse_ok = false;
			} else {
				const json* lo_f = require_field(violations, w, "T_lo", FieldKind::Number, "", display);
				const json* hi_f = require_field(violations, w, "T_hi", FieldKind::Number, "", display);
				if (lo_f && hi_f) {
					MeltWindowDef win;
					win.t_lo = lo_f->get<float>();
					win.t_hi = hi_f->get<float>();
					if (!(win.t_lo >= 0.0f && win.t_lo < win.t_hi && std::isfinite(win.t_hi))) {
						add(violations, "MELT_WINDOW_RANGE", false, "", display, -1,
							win.t_lo, win.t_hi,
							std::format("molecule '{}' melt_window requires finite "
								"0 <= T_lo < T_hi (got T_lo = {}, T_hi = {})",
								display, win.t_lo, win.t_hi));
					}
					def.melt_window = win;
				} else {
					parse_ok = false;
				}
			}
		} else if (bondable_f != nullptr && def.bondable) {
			add(violations, "MELT_WINDOW_MISSING", false, "", display, -1,
				std::nullopt, std::nullopt,
				std::format("molecule '{}' declares bondable: true but no melt_window — "
					"the liq boundaries are the author's decision, not a default (§1.2)",
					display));
		}

		// rupture{K, P0} — REMOVED in schema v5 (Б′): the thermal-rupture
		// channel is gone, the geometric 2.5σ cut is the only reaper and needs no
		// catalog law. A leftover block is a MIGRATION TRIPWIRE, not a silently
		// ignored field (the §1.2 doctrine: contradictory declarations are
		// errors, never silent). The v4 RUPTURE_* family (MISSING / FORBIDDEN /
		// K_RANGE / P0_RANGE) is deleted with the law itself.
		if (m.contains("rupture")) {
			add(violations, "RUPTURE_REMOVED", false, "", display, -1,
				std::nullopt, std::nullopt,
				std::format("molecule '{}' declares a rupture{{}} block, removed in schema "
					"v5 — the thermal-rupture channel no longer exists (the geometric 2*sigma "
					"cut is the only reaper); delete the block", display));
		}

		// momentOfInertia: OPTIONAL (D6). Absent = auto; 0 = no rotation; > 0 = explicit.
		if (m.contains("momentOfInertia")) {
			if (!m.at("momentOfInertia").is_number()) {
				add(violations, "WRONG_TYPE", false, "", display, -1, std::nullopt, std::nullopt,
					"field 'momentOfInertia' must be a number");
				parse_ok = false;
			} else {
				const float moi = m.at("momentOfInertia").get<float>();
				def.moment_of_inertia = moi;
				if (!(moi >= 0.0f)) {
					add(violations, "MOI_NEGATIVE", false, "", display, -1, moi, 0.0,
						std::format("molecule '{}' declares a negative momentOfInertia {}", display, moi));
				}
			}
		}

		// chemicalEnergy: OPTIONAL (meter stock chemistry, default 0). Bounded
		// by the DELTA_E_LIMIT family — a rule's release is a difference of
		// these values.
		if (m.contains("chemicalEnergy")) {
			if (!m.at("chemicalEnergy").is_number()) {
				add(violations, "WRONG_TYPE", false, "", display, -1, std::nullopt, std::nullopt,
					"field 'chemicalEnergy' must be a number");
				parse_ok = false;
			} else {
				const float ce = m.at("chemicalEnergy").get<float>();
				def.chemical_energy = ce;
				constexpr float CE_LIMIT = core::config::energy::DELTA_E_LIMIT;
				if (!(std::isfinite(ce) && std::fabs(ce) <= CE_LIMIT)) {
					add(violations, "CHEM_ENERGY_LIMIT", false, "", display, -1, ce, CE_LIMIT,
						std::format("molecule '{}' declares chemicalEnergy {} outside |x| <= {}",
							display, ce, CE_LIMIT));
				}
			}
		}

		// LJ sites.
		if (sites_f != nullptr) {
			if (sites_f->empty()) {
				add(violations, "ZERO_SITES", false, "", display, -1, std::nullopt, std::nullopt,
					std::format("molecule '{}' has no LJ sites", display));
				parse_ok = false;
			}
			if (static_cast<int>(sites_f->size()) > cfg::lj::PER_MOLECULE_LIMIT) {
				add(violations, "SITES_LIMIT", false, "", display, -1,
					static_cast<double>(sites_f->size()), cfg::lj::PER_MOLECULE_LIMIT,
					std::format("molecule '{}' has {} sites, limit is {}",
						display, sites_f->size(), cfg::lj::PER_MOLECULE_LIMIT));
			}
			for (size_t s = 0; s < sites_f->size(); ++s) {
				const json& sj = (*sites_f)[s];
				const int site_idx = static_cast<int>(s);
				if (!sj.is_object()) {
					add(violations, "WRONG_TYPE", false, "", display, site_idx, std::nullopt, std::nullopt,
						"site entry must be an object");
					parse_ok = false;
					continue;
				}
				const json* atom_f = require_field(violations, sj, "atom", FieldKind::String, "", display);
				const json* x_f = require_field(violations, sj, "x", FieldKind::Number, "", display);
				const json* y_f = require_field(violations, sj, "y", FieldKind::Number, "", display);
				if (!atom_f || !x_f || !y_f) { parse_ok = false; continue; }

				const std::string atom_name = atom_f->get<std::string>();
				const float x = x_f->get<float>();
				const float y = y_f->get<float>();
				const float radius = std::sqrt(x * x + y * y);
				if (!(radius <= cfg::molecules::RADIUS_LIMIT)) {
					add(violations, "SITE_RADIUS", false, "", display, site_idx,
						radius, cfg::molecules::RADIUS_LIMIT,
						std::format("site {} of '{}' lies {:.4g} A from center, limit {}",
							site_idx, display, radius, cfg::molecules::RADIUS_LIMIT));
				}

				const auto it = atom_index.find(atom_name);
				if (it == atom_index.end()) {
					add(violations, "UNKNOWN_ATOM_REF", false, "", display, site_idx,
						std::nullopt, std::nullopt,
						std::format("site {} of '{}' references undeclared atom '{}'",
							site_idx, display, atom_name));
					parse_ok = false;
					continue;
				}
				// §1.2 cross-rule: a bondable molecule's EVERY site atom must
				// carry the bond{} chemistry block.
				if (def.bondable && !result.atoms[it->second].bond.has_value()) {
					add(violations, "BOND_BLOCK_MISSING", false, atom_name, display, site_idx,
						std::nullopt, std::nullopt,
						std::format("molecule '{}' is bondable but site {} atom '{}' has no "
							"bond{{}} block (eps_B/alpha_bar are the author's decision, §1.2)",
							display, site_idx, atom_name));
				}
				MoleculeSiteDef site;
				site.atom_index = it->second;
				site.relative_pos_x = x;
				site.relative_pos_y = y;
				def.sites.push_back(site);
			}
		}

		// Charge sites (OPTIONAL; consumed by F12 — parsed/validated/persisted here).
		if (m.contains("charges")) {
			const json& charges = m.at("charges");
			if (!charges.is_array()) {
				add(violations, "WRONG_TYPE", false, "", display, -1, std::nullopt, std::nullopt,
					"field 'charges' must be an array");
				parse_ok = false;
			} else {
				if (static_cast<int>(charges.size()) > cfg::validation::CHARGES_PER_MOLECULE_LIMIT) {
					add(violations, "CHARGES_LIMIT", false, "", display, -1,
						static_cast<double>(charges.size()), cfg::validation::CHARGES_PER_MOLECULE_LIMIT,
						std::format("molecule '{}' has {} charge sites, limit is {}",
							display, charges.size(), cfg::validation::CHARGES_PER_MOLECULE_LIMIT));
				}
				for (size_t s = 0; s < charges.size(); ++s) {
					const json& cj = charges[s];
					const int site_idx = static_cast<int>(s);
					if (!cj.is_object()) {
						add(violations, "WRONG_TYPE", false, "", display, site_idx, std::nullopt, std::nullopt,
							"charge entry must be an object");
						parse_ok = false;
						continue;
					}
					const json* q_f = require_field(violations, cj, "q", FieldKind::Number, "", display);
					const json* x_f = require_field(violations, cj, "x", FieldKind::Number, "", display);
					const json* y_f = require_field(violations, cj, "y", FieldKind::Number, "", display);
					if (!q_f || !x_f || !y_f) { parse_ok = false; continue; }

					ChargeSiteDef ch;
					ch.q = q_f->get<float>();
					ch.x = x_f->get<float>();
					ch.y = y_f->get<float>();

					if (!(std::fabs(ch.q) <= cfg::validation::CHARGE_LIMIT)) {
						add(violations, "CHARGE_RANGE", false, "", display, site_idx,
							ch.q, cfg::validation::CHARGE_LIMIT,
							std::format("charge site {} of '{}' has |q| = {:.4g}, limit {}",
								site_idx, display, std::fabs(ch.q), cfg::validation::CHARGE_LIMIT));
					}
					const float radius = std::sqrt(ch.x * ch.x + ch.y * ch.y);
					if (!(radius <= cfg::molecules::RADIUS_LIMIT)) {
						add(violations, "SITE_RADIUS", false, "", display, site_idx,
							radius, cfg::molecules::RADIUS_LIMIT,
							std::format("charge site {} of '{}' lies {:.4g} A from center, limit {}",
								site_idx, display, radius, cfg::molecules::RADIUS_LIMIT));
					}
					// NAKED_CHARGE (warning): no LJ core within NAKED_CHARGE_RADIUS
					// shields the Coulomb singularity.
					if (!def.sites.empty()) {
						float min_dist = core::config::base::FLOAT_MAX;
						for (const auto& lj_site : def.sites) {
							const float dx = ch.x - lj_site.relative_pos_x;
							const float dy = ch.y - lj_site.relative_pos_y;
							min_dist = std::fmin(min_dist, std::sqrt(dx * dx + dy * dy));
						}
						if (!(min_dist <= cfg::validation::NAKED_CHARGE_RADIUS)) {
							add(violations, "NAKED_CHARGE", true, "", display, site_idx,
								min_dist, cfg::validation::NAKED_CHARGE_RADIUS,
								std::format("charge site {} of '{}' is {:.4g} A from the nearest "
									"LJ site (unshielded beyond {:.4g})",
									site_idx, display, min_dist, cfg::validation::NAKED_CHARGE_RADIUS));
						}
					}
					def.charges.push_back(ch);
				}
			}
		}

		if (name_f != nullptr) {
			if (!molecule_names.insert(display).second) {
				add(violations, "DUPLICATE_MOLECULE_NAME", false, "", display, -1,
					std::nullopt, std::nullopt,
					std::format("molecule name '{}' is declared more than once", display));
			}
		}

		result.molecules.push_back(std::move(def));
		derivable.push_back(parse_ok);
	}
	if (static_cast<int>(molecules_json->size()) > cfg::molecules::TYPES_LIMIT) {
		add(violations, "MOLECULE_TYPES_LIMIT", false, "", "", -1,
			static_cast<double>(molecules_json->size()), cfg::molecules::TYPES_LIMIT,
			std::format("{} molecules exceed the limit of {}",
				molecules_json->size(), cfg::molecules::TYPES_LIMIT));
	}

	// ---- §3.1 pair planks (catalog v3): host pair loop over the atom types
	// used by bondable molecules. Pair values by the П3 factorized law:
	// σ_AB = (σ_A+σ_B)/2, ε_AB = √(ε_A·ε_B) (the engine's eps_24_sqrt
	// mixing), ε_B_AB = √(eps_B_A·eps_B_B), ᾱ_eff = (ᾱ_A/(2σ_A) +
	// ᾱ_B/(2σ_B))·σ_AB — the SAME law the runtime bake uses. Atoms without
	// bond{} in this set are already rejected by BOND_BLOCK_MISSING above;
	// the guard here just keeps one violation from cascading into NaNs.
	{
		std::vector<int> bondable_atoms;
		for (const auto& mol : result.molecules) {
			if (!mol.bondable) continue;
			for (const auto& site : mol.sites) {
				if (std::find(bondable_atoms.begin(), bondable_atoms.end(),
					site.atom_index) == bondable_atoms.end()) {
					bondable_atoms.push_back(site.atom_index);
				}
			}
		}
		for (size_t ai = 0; ai < bondable_atoms.size(); ++ai) {
			for (size_t bi = ai; bi < bondable_atoms.size(); ++bi) {
				const AtomDef& a = result.atoms[bondable_atoms[ai]];
				const AtomDef& b = result.atoms[bondable_atoms[bi]];
				if (!a.bond.has_value() || !b.bond.has_value()) continue;

				const float sigma_ab = 0.5f * (a.sigma + b.sigma);
				const float eps_ab = std::sqrt(a.epsilon * b.epsilon);
				const float eps_b_ab = std::sqrt(a.bond->eps_B * b.bond->eps_B);
				const float alpha_abs = a.bond->alpha_bar / (2.0f * a.sigma)
				                      + b.bond->alpha_bar / (2.0f * b.sigma);
				const float alpha_bar_eff = alpha_abs * sigma_ab;
				const std::string pair_name = std::format("{} x {}", a.name, b.name);

				// §3.1.2 — freezing exothermicity: the WCA wall is zero at the
				// well floor at ANY amplitude, so the bound-state depth is
				// eps_B and the unbound one eps_M; freezing releases heat
				// iff eps_B > eps_M.
				if (!(eps_b_ab > eps_ab)) {
					add(violations, "PAIR_EPS_B_NOT_ABOVE_EPS", false, pair_name, "", -1,
						eps_b_ab, eps_ab,
						std::format("pair {}: eps_B_AB = {:.4g} must exceed eps_AB = {:.4g} "
							"(freezing must be exothermic)", pair_name, eps_b_ab, eps_ab));
				}
				// §3.1.3 — the quality floor (2026-08-01: lowered 2.5 → 1.0,
				// owner ruling — see bond_wca_config.h: below ~2 the taper
				// ridge, not Morse, sets the rupture profile; fenced by
				// stands, not by the validator).
				if (!(alpha_bar_eff >= cfg::bondwca::ALPHA_BAR_MIN)) {
					add(violations, "PAIR_ALPHA_BELOW_MIN", false, pair_name, "", -1,
						alpha_bar_eff, cfg::bondwca::ALPHA_BAR_MIN,
						std::format("pair {}: effective alpha_bar {:.4g} is below the floor {} "
							"(the taper would eat the well's tail)",
							pair_name, alpha_bar_eff, cfg::bondwca::ALPHA_BAR_MIN));
				}
				// §3.1.4 — the frozen-oscillator dt budget on the stiff side.
				// Schema B-prime: the bonded pair's curvature is the CONVEX
				// COMBINATION liq·k_LJ + (1−liq)·k_bond (the blend weights, plan
				// §2.1), so the worst case over liq is the MAXIMUM, not the SUM.
				// The variant-Г additive (+57·eps_M, Д7) is GONE: under Г the
				// liq·λ·LJ leg rode ON TOP of the unweighted bond core, while the
				// blend REPLACES rather than stacks — this RELAXES the plank, so
				// every catalog that passed before passes now. μ from ATOM masses
				// stays conservative: real inertia along the bond is larger, so
				// the real ω is lower than computed.
				// Wall retype 2026-08-01 (docs/bond_wall_retype_plan.md): the
				// bond core's WCA runs on ε_wall = eps_M, so the 57-term rides
				// eps_M on both branches and the old max() collapses into the
				// additive bonded form — 57·eps_B leaves the budget (×1.79 of
				// eps_B headroom at the default alpha_bar = 6).
				const float mu = (a.mass * b.mass) / (a.mass + b.mass);
				const float dt = cfg::base::TIME_STEP;
				const float budget = (2.0f * alpha_bar_eff * alpha_bar_eff * eps_b_ab
					+ 57.0f * eps_ab) * dt * dt / (mu * sigma_ab * sigma_ab);
				if (!(budget <= cfg::bondwca::STIFFNESS_BUDGET)) {
					add(violations, "PAIR_STIFFNESS_BUDGET", false, pair_name, "", -1,
						budget, cfg::bondwca::STIFFNESS_BUDGET,
						std::format("pair {}: frozen-oscillator budget {:.4g} exceeds {} — "
							"(2*alpha^2*eps_B + 57*eps_M)*dt^2/(mu*sigma^2); lower "
							"eps_B or alpha_bar, or raise the masses", pair_name, budget,
							cfg::bondwca::STIFFNESS_BUDGET));
				}
				// (§3.1.5 the formation-CLAP validator is DELETED in Б′: a bond is
				// born with weight (1−liq_pair) = 0 at the top of the window, so
				// there is no drop to the well bottom to convert into pair kinetic
				// energy. It was also ESTIMATE-based — forbidden by the plan §4
				// boundary rule.)
			}
		}
	}

	// (§3.1.6 the corridor-feasibility validator is DELETED in Б′: it gated the
	// two-point sighting corridor of the THERMAL-rupture law (K, P0), and that
	// channel no longer exists — the geometric 2.5σ cut needs no catalog law. It
	// was also ESTIMATE-based (t_est = T_EST_MARGIN·TAU_EST·mean_eps_M), which
	// the plan §4 boundary rule forbids outright. The «mean eps_M of a molecule»
	// notion died with it — its only consumers were estimate-based (БР-4).)

	// ---- derived (§6.3): one entry per successfully parsed molecule ----
	// Temporary flat arrays over the derivable molecules so the EXACT
	// packing:: helpers the engine uses answer spacing / max fill density.
	std::vector<LJType> lj_types;
	lj_types.reserve(result.atoms.size());
	for (const auto& atom : result.atoms) {
		lj_types.push_back(LJType{ atom.sigma, atom.epsilon });
	}

	std::vector<int> derivable_indices;
	size_t total_sites = 0;
	for (size_t i = 0; i < result.molecules.size(); ++i) {
		if (derivable[i]) {
			derivable_indices.push_back(static_cast<int>(i));
			total_sites += result.molecules[i].sites.size();
		}
	}
	std::vector<MoleculeLJ> mol_ljs;
	mol_ljs.reserve(total_sites);
	std::vector<MoleculeType> mol_types;
	mol_types.reserve(derivable_indices.size());
	for (const int mi : derivable_indices) {
		const auto& mol = result.molecules[mi];
		const int offset = static_cast<int>(mol_ljs.size());
		for (const auto& site : mol.sites) {
			mol_ljs.push_back(MoleculeLJ{ site.atom_index, site.relative_pos_x, site.relative_pos_y });
		}
		MoleculeType mt;
		mt.ljPotentials.count = static_cast<int>(mol.sites.size());
		mt.ljPotentials.moleculeLj = mol_ljs.data() + offset;
		mt.mass = derive_molecule_mass(mol, result.atoms);
		mt.momentOfInertia = derive_effective_moment_of_inertia(mol, result.atoms);
		mt.chemicalEnergy = mol.chemical_energy;
		mol_types.push_back(mt);
	}
	SubstancesData data{};
	data.gravity_x = 0.0f;
	data.gravity_y = 0.0f;
	data.lj_types_count = static_cast<int>(lj_types.size());
	data.lj_types = lj_types.data();
	data.molecule_types_count = static_cast<int>(mol_types.size());
	data.molecule_types = mol_types.data();

	for (size_t d = 0; d < derivable_indices.size(); ++d) {
		const auto& mol = result.molecules[derivable_indices[d]];
		DerivedMolecule dm;
		dm.name = mol.name;
		dm.mass = mol_types[d].mass;
		dm.auto_moi = derive_auto_moment_of_inertia(mol, result.atoms);
		dm.effective_moi = mol_types[d].momentOfInertia;
		for (const auto& site : mol.sites) {
			const float r = std::sqrt(site.relative_pos_x * site.relative_pos_x
			                        + site.relative_pos_y * site.relative_pos_y);
			dm.bounding_radius = std::fmax(dm.bounding_radius, r);
		}
		dm.spacing = packing::molecule_spacing(data, static_cast<int>(d));
		dm.max_fill_density = packing::fill_max_density(data, static_cast<int>(d));
		float dipole_x = 0.0f, dipole_y = 0.0f;
		for (const auto& ch : mol.charges) {
			dm.net_charge += ch.q;
			dipole_x += ch.q * ch.x;
			dipole_y += ch.q * ch.y;
		}
		dm.dipole_moment = std::sqrt(dipole_x * dipole_x + dipole_y * dipole_y);
		result.derived.push_back(std::move(dm));
	}

	return result;
}

std::string serialize_validation_report(const ValidationResult& result)
{
	json rep;
	rep["valid"] = result.valid();

	json violations = json::array();
	for (const auto& v : result.violations) {
		json jv;
		jv["code"] = v.code;
		jv["severity"] = v.warning ? "warning" : "error";
		if (!v.atom.empty()) jv["atom"] = v.atom;
		if (!v.molecule.empty()) jv["molecule"] = v.molecule;
		if (v.site >= 0) jv["site"] = v.site;
		if (v.actual.has_value()) jv["actual"] = *v.actual;
		if (v.limit.has_value()) jv["limit"] = *v.limit;
		jv["message"] = v.message;
		violations.push_back(std::move(jv));
	}
	rep["violations"] = std::move(violations);

	json derived = json::array();
	for (const auto& d : result.derived) {
		json jd;
		jd["molecule"] = d.name;
		jd["mass"] = d.mass;
		jd["autoMoI"] = d.auto_moi;
		jd["effectiveMoI"] = d.effective_moi;
		jd["boundingRadius"] = d.bounding_radius;
		jd["spacing"] = d.spacing;
		jd["maxFillDensity"] = d.max_fill_density;
		jd["netCharge"] = d.net_charge;
		jd["dipoleMoment"] = d.dipole_moment;
		derived.push_back(std::move(jd));
	}
	rep["derived"] = std::move(derived);

	return rep.dump();
}

}
