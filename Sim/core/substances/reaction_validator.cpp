#include "core/substances/reaction_validator.h"

#include <nlohmann/json.hpp>
#include <cmath>
#include <format>
#include <set>
#include <unordered_map>

#include "core/configs/domains_config.h"
#include "core/configs/energy_config.h"
#include "core/configs/lj_config.h"

namespace particle_craft::substances {

using json = nlohmann::json;

namespace {

	// Reaction radius hard max = the LJ cut (collision plan §7.2): pairing
	// candidates come from the BasePairLists, so a reaction farther than the
	// LJ contact is inexpressible — chemistry IS contact. Global bound
	// (CUT_RADIUS_IN_SIGMA · σ_max ≈ 11.22 Å); rules between smaller-σ types
	// have an even shorter per-pair reach.
	constexpr double REACTION_RADIUS_MAX =
		static_cast<double>(particle_craft::core::config::lj::CUT_RADIUS_IN_SIGMA)
		* static_cast<double>(particle_craft::core::config::lj::SIGMA_MAX);

	// |deltaE| hard max (energy design §3.1, E1): one rule's release enters
	// the E_int deposit budget (E_EVENT_MAX_BOUND) — reject absurd inputs
	// the same way GRAVITY_LIMIT does for the gravity vector.
	constexpr double DELTA_E_MAX =
		static_cast<double>(particle_craft::core::config::energy::DELTA_E_LIMIT);

	void add(std::vector<Violation>& out, std::string code, bool warning,
	         const std::string& rule, std::optional<double> actual,
	         std::optional<double> limit, std::string message)
	{
		Violation v;
		v.code = std::move(code);
		v.warning = warning;
		v.molecule = rule;   // the rule name rides the molecule field
		v.actual = actual;
		v.limit = limit;
		v.message = std::move(message);
		out.push_back(std::move(v));
	}

	// Molecule name list + declared chemical energies from the substances
	// document. Intentionally light: full substance validation is F10's job
	// (SetReactions runs after SetSubstances accepted the catalog); the
	// energies feed the per-rule deltaE consistency check (stock chemistry).
	bool collect_substance_names(std::string_view substances_json,
	                             std::unordered_map<std::string, int>& out,
	                             std::vector<double>& chem_energy)
	{
		const json root = json::parse(substances_json, nullptr, false);
		if (root.is_discarded() || !root.is_object()
			|| !root.contains("molecules") || !root.at("molecules").is_array()) {
			return false;
		}
		const json& molecules = root.at("molecules");
		chem_energy.assign(molecules.size(), 0.0);
		for (size_t i = 0; i < molecules.size(); ++i) {
			const json& m = molecules[i];
			if (m.is_object() && m.contains("name") && m.at("name").is_string()) {
				out.emplace(m.at("name").get<std::string>(), static_cast<int>(i));
			}
			if (m.is_object() && m.contains("chemicalEnergy")
				&& m.at("chemicalEnergy").is_number()) {
				chem_energy[i] = m.at("chemicalEnergy").get<double>();
			}
		}
		return true;
	}

	// Resolve a substance name; UNKNOWN_SUBSTANCE on miss. Returns -1 on error.
	int resolve_name(std::vector<Violation>& out, const std::string& rule,
	                 const std::unordered_map<std::string, int>& names,
	                 const json& j, const char* field_for_message)
	{
		if (!j.is_string()) {
			add(out, "WRONG_TYPE", false, rule, std::nullopt, std::nullopt,
				std::format("'{}' must be a substance name string", field_for_message));
			return -1;
		}
		const std::string name = j.get<std::string>();
		const auto it = names.find(name);
		if (it == names.end()) {
			add(out, "UNKNOWN_SUBSTANCE", false, rule, std::nullopt, std::nullopt,
				std::format("'{}' names unknown substance \"{}\"", field_for_message, name));
			return -1;
		}
		return it->second;
	}

	// NaN/Inf-safe numeric fetch with a default (absent = default, F13 §3.1).
	bool fetch_number(std::vector<Violation>& out, const std::string& rule,
	                  const json& entity, const char* field, bool required,
	                  double def, double& value)
	{
		if (!entity.contains(field)) {
			if (required) {
				add(out, "MISSING_FIELD", false, rule, std::nullopt, std::nullopt,
					std::format("required field '{}' is missing", field));
				return false;
			}
			value = def;
			return true;
		}
		const json& f = entity.at(field);
		if (!f.is_number()) {
			add(out, "WRONG_TYPE", false, rule, std::nullopt, std::nullopt,
				std::format("field '{}' must be a number", field));
			return false;
		}
		value = f.get<double>();
		return true;
	}
}

ReactionValidationResult validate_reactions(std::string_view substances_json,
                                            std::string_view reactions_json)
{
	ReactionValidationResult result;
	auto& violations = result.violations;

	std::unordered_map<std::string, int> names;
	std::vector<double> chem_energy;
	if (!collect_substance_names(substances_json, names, chem_energy)) {
		add(violations, "MALFORMED_JSON", false, "", std::nullopt, std::nullopt,
			"the substances document (name context) is not a valid catalog");
		return result;
	}

	const json root = json::parse(reactions_json, nullptr, false);
	if (root.is_discarded() || !root.is_object()) {
		add(violations, "MALFORMED_JSON", false, "", std::nullopt, std::nullopt,
			"the reactions document is not valid JSON");
		return result;
	}
	result.canonical_json = root.dump();

	if (!root.contains("version") || !root.at("version").is_number_integer()
		|| root.at("version").get<int>() != 1) {
		add(violations, "UNSUPPORTED_VERSION", false, "", std::nullopt, 1.0,
			"the reactions catalog must declare \"version\": 1");
		return result;
	}
	if (!root.contains("reactions") || !root.at("reactions").is_array()) {
		add(violations, "MISSING_FIELD", false, "", std::nullopt, std::nullopt,
			"required top-level array 'reactions' is missing");
		return result;
	}

	// DUPLICATE_RULE bookkeeping: unordered {A,B} pairs and fission C's.
	std::set<std::pair<int, int>> fusion_pairs;
	std::set<int> fission_cs;

	const json& rules = root.at("reactions");
	for (size_t i = 0; i < rules.size(); ++i) {
		const json& r = rules[i];
		std::string rule = std::format("reactions[{}]", i);
		if (!r.is_object()) {
			add(violations, "WRONG_TYPE", false, rule, std::nullopt, std::nullopt,
				"rule entry must be an object");
			continue;
		}
		if (r.contains("name") && r.at("name").is_string()) {
			rule = r.at("name").get<std::string>();
		}

		const bool has_fusion = r.contains("fusion");
		const bool has_fission = r.contains("fission");
		if (has_fusion == has_fission) {
			add(violations, "MISSING_FIELD", false, rule, std::nullopt, std::nullopt,
				"a rule must declare exactly one of 'fusion' / 'fission'");
			continue;
		}

		ReactionDef def;
		def.name = rule;
		def.is_fusion = has_fusion;
		bool rule_ok = true;

		if (has_fusion) {
			const json& fu = r.at("fusion");
			if (!fu.is_object() || !fu.contains("a") || !fu.contains("b")
				|| !fu.contains("products") || !fu.at("products").is_array()) {
				add(violations, "MISSING_FIELD", false, rule, std::nullopt, std::nullopt,
					"'fusion' must be an object with 'a', 'b' and 'products' []");
				continue;
			}
			def.reactant_a = resolve_name(violations, rule, names, fu.at("a"), "fusion.a");
			def.reactant_b = resolve_name(violations, rule, names, fu.at("b"), "fusion.b");
			rule_ok = (def.reactant_a >= 0 && def.reactant_b >= 0);

			const json& products = fu.at("products");
			if (products.size() < 1 || products.size() > 2) {
				add(violations, "PRODUCTS_COUNT", false, rule,
					static_cast<double>(products.size()), 2.0,
					"fusion products must be [C] or [C, D] (R2)");
				rule_ok = false;
			}
			for (const auto& p : products) {
				const int id = resolve_name(violations, rule, names, p, "fusion.products[]");
				if (id < 0) rule_ok = false;
				def.products.push_back(id);
			}

			double radius = 0, ea = 0, prob = 0, de = 0;
			rule_ok &= fetch_number(violations, rule, r, "reactionRadius", true, 0, radius);
			rule_ok &= fetch_number(violations, rule, r, "activationEnergy", false, 0, ea);
			rule_ok &= fetch_number(violations, rule, r, "probability", false, 1.0, prob);
			rule_ok &= fetch_number(violations, rule, r, "deltaE", false, 0, de);
			// NaN-safe: assert the POSITIVE predicate.
			if (rule_ok && !(radius > 0.0 && radius <= REACTION_RADIUS_MAX)) {
				add(violations, "REACTION_RADIUS_RANGE", false, rule, radius,
					REACTION_RADIUS_MAX,
					std::format("reactionRadius must be in (0, {}]", REACTION_RADIUS_MAX));
				rule_ok = false;
			}
			if (rule_ok && !(ea >= 0.0 && std::isfinite(ea))) {
				add(violations, "ACTIVATION_NEGATIVE", false, rule, ea, 0.0,
					"activationEnergy must be finite and >= 0");
				rule_ok = false;
			}
			if (rule_ok && !(prob > 0.0 && prob <= 1.0)) {
				add(violations, "PROBABILITY_RANGE", false, rule, prob, 1.0,
					"probability must be in (0, 1]");
				rule_ok = false;
			}
			if (rule_ok && !(std::isfinite(de) && std::abs(de) <= DELTA_E_MAX)) {
				add(violations, "DELTAE_LIMIT", false, rule, de, DELTA_E_MAX,
					std::format("deltaE must be finite and |deltaE| <= {}", DELTA_E_MAX));
				rule_ok = false;
			}
			def.reaction_radius = static_cast<float>(radius);
			def.activation_energy = static_cast<float>(ea);
			def.probability = static_cast<float>(prob);
			def.delta_e = static_cast<float>(de);

			// Stock-chemistry consistency (owner 2026-07-15): the rule's
			// declared release must equal the formation-energy difference —
			// deltaE == E(a) + E(b) − Σ E(products). Otherwise the energy
			// books (the meter's Σ E_form stock vs the executor's deltaE
			// deposit) cannot both be right.
			if (rule_ok) {
				double lhs = chem_energy[def.reactant_a] + chem_energy[def.reactant_b];
				for (const int p : def.products) lhs -= chem_energy[p];
				constexpr double CHEM_TOL = 1e-3;
				if (std::abs(lhs - de) > CHEM_TOL) {
					add(violations, "CHEM_ENERGY_MISMATCH", false, rule, de, lhs,
						std::format("deltaE {} != chemicalEnergy(a)+chemicalEnergy(b)"
							"-sum(products) = {} (stock chemistry)", de, lhs));
					rule_ok = false;
				}
			}

			if (rule_ok) {
				const auto pair = std::minmax(def.reactant_a, def.reactant_b);
				if (!fusion_pairs.insert({ pair.first, pair.second }).second) {
					add(violations, "DUPLICATE_RULE", false, rule, std::nullopt, std::nullopt,
						"a second fusion rule for the same unordered pair {A, B}");
					rule_ok = false;
				}
			}
		} else {
			const json& fi = r.at("fission");
			if (!fi.is_object() || !fi.contains("c")
				|| !fi.contains("products") || !fi.at("products").is_array()) {
				add(violations, "MISSING_FIELD", false, rule, std::nullopt, std::nullopt,
					"'fission' must be an object with 'c' and 'products' []");
				continue;
			}
			def.reactant_c = resolve_name(violations, rule, names, fi.at("c"), "fission.c");
			rule_ok = (def.reactant_c >= 0);

			const json& products = fi.at("products");
			if (products.size() != 2) {
				add(violations, "PRODUCTS_COUNT", false, rule,
					static_cast<double>(products.size()), 2.0,
					"fission products must be exactly [A, B] (R2)");
				rule_ok = false;
			}
			for (const auto& p : products) {
				const int id = resolve_name(violations, rule, names, p, "fission.products[]");
				if (id < 0) rule_ok = false;
				def.products.push_back(id);
			}

			double ediss = 0, rate = 0, de = 0;
			rule_ok &= fetch_number(violations, rule, r, "dissociationEnergy", true, 0, ediss);
			rule_ok &= fetch_number(violations, rule, r, "ratePerStep", false, 0, rate);
			rule_ok &= fetch_number(violations, rule, r, "deltaE", false, 0, de);
			if (rule_ok && !(ediss > 0.0 && std::isfinite(ediss))) {
				add(violations, "DISSOCIATION_NONPOSITIVE", false, rule, ediss, std::nullopt,
					"dissociationEnergy must be finite and > 0");
				rule_ok = false;
			}
			if (rule_ok && !(rate >= 0.0 && rate <= 1.0)) {
				add(violations, "RATE_RANGE", false, rule, rate, 1.0,
					"ratePerStep must be in [0, 1]");
				rule_ok = false;
			}
			if (rule_ok && !(de >= 0.0 && std::isfinite(de))) {
				add(violations, "FISSION_DELTAE_NEGATIVE", false, rule, de, 0.0,
					"fission deltaE must be >= 0 in v1 (R6: the impactor pays "
					"nothing — endothermic breaking is expressed by the threshold)");
				rule_ok = false;
			}
			if (rule_ok && de > DELTA_E_MAX) {
				add(violations, "DELTAE_LIMIT", false, rule, de, DELTA_E_MAX,
					std::format("deltaE must be <= {}", DELTA_E_MAX));
				rule_ok = false;
			}
			def.dissociation_energy = static_cast<float>(ediss);
			def.rate_per_step = static_cast<float>(rate);
			def.delta_e = static_cast<float>(de);

			if (rule_ok && !fission_cs.insert(def.reactant_c).second) {
				add(violations, "DUPLICATE_RULE", false, rule, std::nullopt, std::nullopt,
					"a second fission rule for the same reactant C");
				rule_ok = false;
			}

			// Stock-chemistry consistency for FISSION (variant B, owner
			// 2026-07-15): in E1 every fission pays E_diss (thermal + the
			// rate trigger), so the unified rule balance is ΔE − E_diss and
			// E(c) − Σ E(products) must equal it. Emitted as a WARNING here —
			// the validator does not know the world's energy mode (legacy
			// catalogs stay valid; their balance is open by design); the
			// ReactionsController PROMOTES it to a hard reject when the
			// world initializes with energy enabled.
			if (rule_ok) {
				double lhs = chem_energy[def.reactant_c];
				for (const int p : def.products) lhs -= chem_energy[p];
				const double rhs = de - ediss;
				constexpr double CHEM_TOL = 1e-3;
				if (std::abs(lhs - rhs) > CHEM_TOL) {
					add(violations, "CHEM_ENERGY_MISMATCH", true, rule, rhs, lhs,
						std::format("fission energy books disagree: deltaE - "
							"dissociationEnergy = {} but chemicalEnergy(c)-sum(products)"
							" = {} (E1 rejects this catalog)", rhs, lhs));
				}
			}
		}

		if (rule_ok) {
			result.reactions.push_back(std::move(def));
		}
	}

	return result;
}

std::string serialize_reaction_report(const ReactionValidationResult& result)
{
	json rep;
	rep["valid"] = result.valid();
	json violations = json::array();
	for (const auto& v : result.violations) {
		json jv;
		jv["code"] = v.code;
		jv["severity"] = v.warning ? "warning" : "error";
		if (!v.molecule.empty()) jv["rule"] = v.molecule;
		if (v.actual.has_value()) jv["actual"] = *v.actual;
		if (v.limit.has_value()) jv["limit"] = *v.limit;
		jv["message"] = v.message;
		violations.push_back(std::move(jv));
	}
	rep["violations"] = std::move(violations);
	return rep.dump();
}

}
