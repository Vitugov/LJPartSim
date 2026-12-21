// ============================================================================
// `SimTests.exe substances` — F10 directed test matrix (see substances_test.h).
// ClCompile TU: uses nlohmann to parse the validation report; nvcc TUs cannot.
// ============================================================================

#include "substances_test.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <thread>
#include <vector>
#include <nlohmann/json.hpp>

#include "orchestration/api/sim_api.h"
#include "common/worldgen_json.h"

using json = nlohmann::json;
using namespace particle_craft::core::shared;

namespace {

int g_checks = 0;
int g_failures = 0;

void check(bool ok, const std::string& what) {
	++g_checks;
	if (!ok) {
		++g_failures;
		std::printf("  FAIL: %s\n", what.c_str());
	}
}

// Two-call buffer read of the stateless dry-run report.
std::string validate(const std::string& doc) {
	const int required = SimAPI_ValidateSubstances(doc.c_str(), nullptr, 0);
	if (required <= 0) return {};
	std::vector<char> buf(required);
	const int written = SimAPI_ValidateSubstances(doc.c_str(), buf.data(), required);
	if (written <= 0) return {};
	return std::string(buf.data(), written - 1);
}

// Assert the report rejects the document AND carries the expected error code.
void expect_error(const std::string& name, const std::string& doc, const char* code) {
	const std::string report_text = validate(doc);
	check(!report_text.empty(), name + ": report produced");
	if (report_text.empty()) return;
	const json rep = json::parse(report_text, nullptr, false);
	check(!rep.is_discarded(), name + ": report is valid JSON");
	if (rep.is_discarded()) return;
	check(rep.at("valid").get<bool>() == false, name + ": valid == false");
	bool found = false;
	for (const auto& v : rep.at("violations")) {
		if (v.at("code").get<std::string>() == code
			&& v.at("severity").get<std::string>() == "error") {
			found = true;
			break;
		}
	}
	check(found, name + ": error code '" + std::string(code) + "' present");
}

const char* MINIMAL_OK =
	R"({"version":5,
	    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
	    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,
	                  "sites":[{"atom":"A","x":0.0,"y":0.0}]}]})";

// Programmatic documents for the count-limit classes.
std::string doc_many_atoms(int n) {
	std::string atoms;
	for (int i = 0; i < n; ++i) {
		if (i) atoms += ",";
		atoms += R"({"name":"A)" + std::to_string(i)
		       + R"(","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0})";
	}
	return R"({"version":5,"atoms":[)" + atoms
	     + R"(],"molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A0","x":0.0,"y":0.0}]}]})";
}

std::string doc_many_molecules(int n) {
	std::string mols;
	for (int i = 0; i < n; ++i) {
		if (i) mols += ",";
		mols += R"({"name":"M)" + std::to_string(i)
		      + R"(","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]})";
	}
	return R"({"version":5,"atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],"molecules":[)"
	     + mols + "]}";
}

std::string doc_many_sites(int n) {
	std::string sites;
	for (int i = 0; i < n; ++i) {
		if (i) sites += ",";
		sites += R"({"atom":"A","x":)" + std::to_string(i * 0.5) + R"(,"y":0.0})";
	}
	return R"({"version":5,"atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],)"
	       R"("molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[)" + sites + "]}]}";
}

std::string doc_many_charges(int n) {
	std::string charges;
	for (int i = 0; i < n; ++i) {
		if (i) charges += ",";
		charges += R"({"q":0.1,"x":0.0,"y":0.0})";
	}
	return R"({"version":5,"atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],)"
	       R"("molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}],)"
	       R"("charges":[)" + charges + "]}]}";
}

void run_negative_matrix() {
	std::printf("--- negative matrix (one bad catalog per violation class) ---\n");

	expect_error("MALFORMED_JSON", "{ this is not json", "MALFORMED_JSON");

	expect_error("UNSUPPORTED_VERSION (v1)",
		R"({"version":1,"atoms":[],"molecules":[]})", "UNSUPPORTED_VERSION");

	// The Р1 hard reject: pre-v5 documents are rejected by version, no
	// migration path (catalog v3 package, owner 2026-07-20; v4 bump — variant Г
	// patch P1, 2026-07-22; v5 bump — schema Б′, 2026-07-25, the rupture{} law
	// removed with the thermal channel).
	expect_error("UNSUPPORTED_VERSION (v2)",
		R"({"version":2,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"UNSUPPORTED_VERSION");

	expect_error("UNSUPPORTED_VERSION (v3)",
		R"({"version":3,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"UNSUPPORTED_VERSION");

	// The NEAR MISS that matters after the Б′ bump: an otherwise-valid v4
	// document (no rupture block even) is still rejected on the version alone.
	expect_error("UNSUPPORTED_VERSION (v4)",
		R"({"version":4,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"UNSUPPORTED_VERSION");

	expect_error("MISSING_FIELD",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MISSING_FIELD");

	expect_error("WRONG_TYPE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":"3.0","epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"WRONG_TYPE");

	expect_error("DUPLICATE_ATOM_NAME",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0},
		             {"name":"A","mass":11.0,"sigma":3.1,"epsilon":51.0,"color":"FFFFFF","size":3.1}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"DUPLICATE_ATOM_NAME");

	expect_error("DUPLICATE_MOLECULE_NAME",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]},
		                 {"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"DUPLICATE_MOLECULE_NAME");

	expect_error("UNKNOWN_ATOM_REF",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"X","x":0.0,"y":0.0}]}]})",
		"UNKNOWN_ATOM_REF");

	// The caps are the 15-bit type-word bound since the type palette
	// (32768 each); the per-window limits are palette gates, not catalog ones.
	expect_error("ATOM_TYPES_LIMIT", doc_many_atoms(32769), "ATOM_TYPES_LIMIT");
	expect_error("MOLECULE_TYPES_LIMIT", doc_many_molecules(32769), "MOLECULE_TYPES_LIMIT");

	expect_error("EMPTY_CATALOG",
		R"({"version":5,"atoms":[],"molecules":[]})", "EMPTY_CATALOG");

	expect_error("ZERO_SITES",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[]}]})",
		"ZERO_SITES");

	expect_error("SITES_LIMIT", doc_many_sites(17), "SITES_LIMIT");
	expect_error("CHARGES_LIMIT", doc_many_charges(17), "CHARGES_LIMIT");

	expect_error("SITE_RADIUS",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":13.0,"y":0.0}]}]})",
		"SITE_RADIUS");

	expect_error("SIGMA_RANGE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":10.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"SIGMA_RANGE");

	expect_error("EPSILON_RANGE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":0.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"EPSILON_RANGE");

	expect_error("MASS_RANGE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":0.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MASS_RANGE");

	expect_error("MOI_NEGATIVE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","momentOfInertia":-1.0,"bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,
		                  "sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MOI_NEGATIVE");

	expect_error("CHARGE_RANGE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,
		                  "sites":[{"atom":"A","x":0.0,"y":0.0}],
		                  "charges":[{"q":100.0,"x":0.0,"y":0.0}]}]})",
		"CHARGE_RANGE");
}

// ---- schema v3 policy + pair-plank matrix (catalog v3 package) ----

void run_v3_matrix() {
	std::printf("--- v5 policy matrix (no-defaults + pair planks + rupture removal) ---\n");

	// A valid bondable skeleton the negative cases below are one edit away
	// from: atom with bond{}, molecule with window. Sanity: it must pass.
	const char* BONDABLE_OK =
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":150.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})";
	{
		const json rep = json::parse(validate(BONDABLE_OK), nullptr, false);
		check(!rep.is_discarded() && rep.at("valid").get<bool>() == true,
			"BONDABLE_OK: a complete bondable card validates");
	}

	expect_error("bondable missing",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MISSING_FIELD");

	expect_error("c missing",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MISSING_FIELD");

	expect_error("HEAT_CAPACITY_RANGE (low)",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":0.001,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"HEAT_CAPACITY_RANGE");

	expect_error("HEAT_CAPACITY_RANGE (high)",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":2001.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"HEAT_CAPACITY_RANGE");

	expect_error("MELT_WINDOW_MISSING",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":150.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,"rupture":{"K":4.0,"P0":0.02},"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MELT_WINDOW_MISSING");

	expect_error("MELT_WINDOW_FORBIDDEN",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,
		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MELT_WINDOW_FORBIDDEN");

	expect_error("MELT_WINDOW_RANGE (T_lo >= T_hi)",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":150.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":18.0,"T_hi":16.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"MELT_WINDOW_RANGE");

	expect_error("BOND_BLOCK_MISSING",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"BOND_BLOCK_MISSING");

	expect_error("BOND_EPS_B_RANGE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":0.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"BOND_EPS_B_RANGE");

	expect_error("BOND_ALPHA_RANGE",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":150.0,"alpha_bar":-1.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"BOND_ALPHA_RANGE");

	// §3.1.2 — eps_B must EXCEED eps_M (freezing exothermicity).
	expect_error("PAIR_EPS_B_NOT_ABOVE_EPS",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":40.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"PAIR_EPS_B_NOT_ABOVE_EPS");

	// §3.1.3 — alpha_bar below the 5.0 floor (well outlives the taper).
	expect_error("PAIR_ALPHA_BELOW_MIN",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":150.0,"alpha_bar":3.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"PAIR_ALPHA_BELOW_MIN");

	// §3.1.4 — the frozen-oscillator dt budget: mass 1.0, eps_B 50000,
	// alpha 6, sigma 3 -> max((57 + 72)*50000, 57*50)*1e-6/(0.5*9) = 1.43 > 0.04.
	// (Б′ takes the MAXIMUM of the two channels, not the sum — the blend weights
	// are a convex combination; the bond channel dominates here either way.)
	expect_error("PAIR_STIFFNESS_BUDGET",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":1.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":50000.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"PAIR_STIFFNESS_BUDGET");

	// ---- schema v5: the rupture{} block is REMOVED — a leftover block is a
	// LOUD migration tripwire, never a silently ignored field (the §1.2
	// doctrine). The v4 RUPTURE_MISSING / FORBIDDEN / K_RANGE / P0_RANGE tests
	// died with the law; PAIR_FORMATION_CLAP and PAIR_CORRIDOR_COLLAPSED died
	// with the thermal channel AND as estimate-based planks (plan §4). ----

	expect_error("RUPTURE_REMOVED",
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":150.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"M","bondable":true,"c":6.0,"rupture":{"K":9.0,"P0":0.5},
		                  "melt_window":{"T_lo":16.0,"T_hi":18.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		"RUPTURE_REMOVED");

	// Shareability (finding №3): an UNUSED bond{} block is legal and SILENT —
	// zero violations of any severity.
	{
		const std::string report_text = validate(
			R"({"version":5,
			    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0,
			              "bond":{"eps_B":150.0,"alpha_bar":6.0}}],
			    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,
			                  "sites":[{"atom":"A","x":0.0,"y":0.0}]}]})");
		const json rep = json::parse(report_text, nullptr, false);
		check(!rep.is_discarded() && rep.at("valid").get<bool>() == true,
			"unused bond{}: document validates");
		if (!rep.is_discarded()) {
			check(rep.at("violations").empty(), "unused bond{}: SILENT (no violations at all)");
		}
	}
}

void run_warning_case() {
	std::printf("--- NAKED_CHARGE warning (valid stays true) ---\n");
	const std::string report_text = validate(
		R"({"version":5,
		    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
		    "molecules":[{"name":"M","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,
		                  "sites":[{"atom":"A","x":0.0,"y":0.0}],
		                  "charges":[{"q":0.5,"x":5.0,"y":0.0}]}]})");
	const json rep = json::parse(report_text, nullptr, false);
	check(!rep.is_discarded(), "NAKED_CHARGE: report is valid JSON");
	if (rep.is_discarded()) return;
	check(rep.at("valid").get<bool>() == true, "NAKED_CHARGE: warnings do not reject");
	bool found = false;
	for (const auto& v : rep.at("violations")) {
		if (v.at("code").get<std::string>() == "NAKED_CHARGE"
			&& v.at("severity").get<std::string>() == "warning") {
			found = true;
		}
	}
	check(found, "NAKED_CHARGE: warning present");
}

// A valid doc with hand-computable derived values:
//   Mono:   1 site at origin                 -> mass 10, autoMoI 0
//   Dimer:  2 sites at x = +-1               -> mass 20, autoMoI 10*1 + 10*1 = 20
//   Rotless: explicit momentOfInertia 0      -> effectiveMoI 0 (rotation disabled)
const char* DERIVED_DOC =
	R"({"version":5,
	    "atoms":[{"name":"A","mass":10.0,"sigma":3.0,"epsilon":50.0,"color":"FFFFFF","size":3.0}],
	    "molecules":[
	      {"name":"Mono","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]},
	      {"name":"Dimer","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,
	       "sites":[{"atom":"A","x":-1.0,"y":0.0},{"atom":"A","x":1.0,"y":0.0}],
	       "charges":[{"q":-0.4,"x":-1.0,"y":0.0},{"q":0.4,"x":1.0,"y":0.0}]},
	      {"name":"Rotless","momentOfInertia":0.0,"bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,
	       "sites":[{"atom":"A","x":-1.0,"y":0.0},{"atom":"A","x":1.0,"y":0.0}]}
	    ]})";

bool near(double a, double b, double rel = 1e-5) {
	return std::fabs(a - b) <= rel * std::fmax(1.0, std::fmax(std::fabs(a), std::fabs(b)));
}

void run_derived_and_roundtrip() {
	std::printf("--- derived values + positive round-trip ---\n");

	// Derived block from the dry run.
	const json rep = json::parse(validate(DERIVED_DOC), nullptr, false);
	check(!rep.is_discarded() && rep.at("valid").get<bool>(), "derived doc validates");
	if (rep.is_discarded() || !rep.at("valid").get<bool>()) return;

	double dimer_spacing = -1.0;
	int derived_seen = 0;
	for (const auto& d : rep.at("derived")) {
		const std::string name = d.at("molecule").get<std::string>();
		if (name == "Mono") {
			++derived_seen;
			check(near(d.at("mass").get<double>(), 10.0), "Mono mass == 10");
			check(near(d.at("autoMoI").get<double>(), 0.0), "Mono autoMoI == 0");
			check(near(d.at("effectiveMoI").get<double>(), 0.0), "Mono effectiveMoI == 0");
		} else if (name == "Dimer") {
			++derived_seen;
			check(near(d.at("mass").get<double>(), 20.0), "Dimer mass == 20");
			check(near(d.at("autoMoI").get<double>(), 20.0), "Dimer autoMoI == 20 (2 x 10 x 1^2)");
			check(near(d.at("effectiveMoI").get<double>(), 20.0), "Dimer effectiveMoI == autoMoI (absent field)");
			check(near(d.at("boundingRadius").get<double>(), 1.0), "Dimer boundingRadius == 1");
			check(near(d.at("netCharge").get<double>(), 0.0), "Dimer netCharge == 0");
			check(near(d.at("dipoleMoment").get<double>(), 0.8), "Dimer dipoleMoment == 0.8");
			dimer_spacing = d.at("spacing").get<double>();
			check(dimer_spacing > 0.0, "Dimer spacing > 0");
		} else if (name == "Rotless") {
			++derived_seen;
			check(near(d.at("autoMoI").get<double>(), 20.0), "Rotless autoMoI still computed (20)");
			check(near(d.at("effectiveMoI").get<double>(), 0.0), "Rotless effectiveMoI == 0 (explicit)");
		}
	}
	check(derived_seen == 3, "derived block covers all 3 molecules");

	// SetSubstances must reject a bad doc and leave the API in a working state.
	check(SimAPI_SetSubstances("{ not json") == 0, "SetSubstances rejects malformed doc");
	char errbuf[512] = {};
	SimAPI_GetLastError(errbuf, sizeof(errbuf));
	check(errbuf[0] != '\0', "GetLastError carries the rejection report");
	SimAPI_ClearLastError();

	// Positive round-trip: canonical input -> Set -> Initialize -> GetSubstancesJson.
	const std::string canonical = json::parse(DERIVED_DOC).dump();
	check(SimAPI_SetSubstances(canonical.c_str()) == 1, "SetSubstances accepts the doc");

	SimPhysicsSettings phys{};
	phys.gravity = 0.0f;
	const auto gen = createWorldGenSettings(particle_craft::core::shared::EmptyStrategyParameters{});
	SimSettings settings{ phys, gen, { 0, 1, 8192 } };
	check(SimAPI_Initialize(settings), "Initialize on the test catalog");
	if (SimAPI_IsInitialized()) {
		// Substances are fixed for the instance lifetime.
		check(SimAPI_SetSubstances(canonical.c_str()) == 0,
			"SetSubstances rejected while a simulation instance exists");
		SimAPI_ClearLastError();

		const int size = SimAPI_GetSubstancesJson(nullptr, 0);
		check(size == static_cast<int>(canonical.size()) + 1, "GetSubstancesJson size == canonical size");
		std::vector<char> buf(size > 0 ? size : 1);
		const int written = SimAPI_GetSubstancesJson(buf.data(), size);
		check(written == size, "GetSubstancesJson fill == probe");
		check(std::string(buf.data()) == canonical, "round-trip: GetSubstancesJson == input");

		// The dry-run spacing must equal the engine's own answer (index 1 = Dimer).
		const float engine_spacing = SimAPI_GetMoleculeSpacing(1);
		check(near(engine_spacing, dimer_spacing, 1e-5),
			"derived spacing == SimAPI_GetMoleculeSpacing (Dimer)");
		const float mono_spacing = SimAPI_GetMoleculeSpacing(0);
		// Mono: single site at center -> spacing = 2^(1/6) * sigma = 1.12246 * 3.
		check(near(mono_spacing, 1.122462048 * 3.0, 1e-5), "Mono spacing == 2^(1/6)*sigma");

		SimAPI_Shutdown();
	}
}

// ---- bond ⇒ energy init reject (variant Г О10, owner 2026-07-22) ----------
// Both settings are init-time (an honest В7-class check): bond.enabled=1
// without energy.enabled=1 must fail SimAPI_Initialize loudly — in Г bonds
// live on the buffers. The positive control (bond + energy) must succeed.
void run_bond_energy_reject() {
	std::printf("--- bond => energy init reject (O10) ---\n");

	const std::string canonical = json::parse(DERIVED_DOC).dump();
	check(SimAPI_SetSubstances(canonical.c_str()) == 1,
		"O10: SetSubstances accepts the doc");

	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	{
		SimPhysicsSettings phys{};
		phys.bond.enabled = 1;      // energy stays 0
		SimSettings settings{ phys, gen, { 0, 1, 256 } };
		check(SimAPI_Initialize(settings) == 0,
			"O10: bond.enabled without energy.enabled is REJECTED at init");
		char errbuf[512] = {};
		SimAPI_GetLastError(errbuf, sizeof(errbuf));
		check(errbuf[0] != '\0', "O10: the reject is loud (sticky error set)");
		SimAPI_ClearLastError();
	}
	{
		SimPhysicsSettings phys{};
		phys.bond.enabled = 1;
		phys.energy.enabled = 1;
		phys.energy.exchangeBeta = 0.5f;
		SimSettings settings{ phys, gen, { 0, 1, 256 } };
		check(SimAPI_Initialize(settings) != 0,
			"O10: bond + energy initializes (positive control)");
		SimAPI_Shutdown();
	}
}

}

int RunSubstancesTest() {
	std::printf("\n=== SUBSTANCES API TEST (F10) ===\n");
	run_negative_matrix();
	run_v3_matrix();
	run_warning_case();
	run_derived_and_roundtrip();
	run_bond_energy_reject();
	std::printf("=== SUBSTANCES RESULT: %s (%d checks, %d failures) ===\n",
		g_failures == 0 ? "PASS" : "FAIL", g_checks, g_failures);
	return g_failures == 0 ? 0 : 1;
}

// ============================================================================
// F10 acceptance (§9.2 + §9.3): user shapes on the base catalog + timed
// recreate loop + 50k spawn + soak. See substances_test.h.
// ============================================================================

namespace {

constexpr double PI = 3.14159265358979;
constexpr int SPAWN_COUNT = 50000;

std::string read_file(const char* path) {
	std::ifstream file(path, std::ios::binary);
	if (!file.is_open()) return {};
	std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
	return text;
}

// Client-style composition: parse the base document, push the user's atoms and
// molecules into it, hand the engine ONE merged document (D1).
std::string compose_acceptance_catalog() {
	const std::string base_text = read_file("substances.json");
	json base = json::parse(base_text, nullptr, false);
	if (base.is_discarded()) return {};

	base["atoms"].push_back(json{
		{"name", "UserA"}, {"mass", 15.0}, {"sigma", 2.556},
		{"epsilon", 100.0}, {"color", "D05050"}, {"size", 2.556} });
	base["atoms"].push_back(json{
		{"name", "GrainA"}, {"mass", 900.0}, {"sigma", 3.0},
		{"epsilon", 200.0}, {"color", "707070"}, {"size", 3.0} });

	// 16-site ring, radius 7.3 (adjacent arc ~2.87 = min-sigma contact).
	// momentOfInertia ABSENT -> exercises the D6 auto path on a real shape.
	json ring{ {"name", "Ring16"}, {"bondable", false}, {"c", 1.0},
	           {"color", "D05050"}, {"size", 16.2},
	           {"sites", json::array()} };
	for (int i = 0; i < 16; ++i) {
		const double a = 2.0 * PI * i / 16.0;
		ring["sites"].push_back(json{ {"atom", "UserA"},
			{"x", 7.3 * std::cos(a)}, {"y", 7.3 * std::sin(a)} });
	}
	base["molecules"].push_back(std::move(ring));

	// 6-site star: center + 5 spokes at radius 5. MoI auto.
	json star{ {"name", "Star6"}, {"bondable", false}, {"c", 1.0},
	           {"color", "D05050"}, {"size", 12.9},
	           {"sites", json::array({ json{ {"atom", "UserA"}, {"x", 0.0}, {"y", 0.0} } })} };
	for (int i = 0; i < 5; ++i) {
		const double a = 2.0 * PI * i / 5.0;
		star["sites"].push_back(json{ {"atom", "UserA"},
			{"x", 5.0 * std::cos(a)}, {"y", 5.0 * std::sin(a)} });
	}
	base["molecules"].push_back(std::move(star));

	// 1-site heavy grain, rotation disabled explicitly.
	base["molecules"].push_back(json{
		{"name", "HeavyGrain"}, {"momentOfInertia", 0.0}, {"bondable", false}, {"c", 1.0},
		{"color", "707070"}, {"size", 3.4},
		{"sites", json::array({ json{ {"atom", "GrainA"}, {"x", 0.0}, {"y", 0.0} } })} });

	return base.dump();
}

bool last_error_clean(const char* stage) {
	char buf[1024] = {};
	const int code = SimAPI_GetLastError(buf, sizeof(buf));
	if (code != 0) {
		std::printf("  FAIL [%s]: sticky error code %d: %s\n", stage, code, buf);
		return false;
	}
	return true;
}

// One recreate iteration (§9.3): Shutdown -> SetSubstances -> Initialize ->
// spawn 50k, wall-clock timed. Returns seconds, or -1 on failure.
double recreate_and_spawn(const std::string& catalog, int type_id, const char* name) {
	const auto t0 = std::chrono::high_resolution_clock::now();

	SimAPI_Shutdown();
	if (SimAPI_SetSubstances(catalog.c_str()) != 1) {
		std::printf("  FAIL [%s]: SetSubstances rejected the merged catalog\n", name);
		return -1.0;
	}
	SimPhysicsSettings phys{};
	phys.gravity = 0.0f;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings settings{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(settings)) {
		std::printf("  FAIL [%s]: Initialize failed\n", name);
		return -1.0;
	}

	const float spacing = SimAPI_GetMoleculeSpacing(type_id);
	if (spacing <= 0.0f) {
		std::printf("  FAIL [%s]: bad spacing\n", name);
		return -1.0;
	}
	// Slightly tighter than equilibrium so the lattice actually moves.
	const double dx = spacing * 0.98;
	const double dy = dx * 0.8660254038;
	const int cols = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(SPAWN_COUNT))));
	const int rows = (SPAWN_COUNT + cols - 1) / cols;
	const double extent = std::fmax(cols * dx, rows * dy);
	const double vw = extent * 1.25;

	SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
	// The active-set rebuild is asynchronous (owner thread + load thread):
	// drive it with paused make_steps before spawning.
	for (int i = 0; i < 10; ++i) SimAPI_Update();

	std::vector<SpawnMoleculeRequest> reqs(SPAWN_COUNT);
	std::vector<SpawnResult> results(SPAWN_COUNT);
	for (int i = 0; i < SPAWN_COUNT; ++i) {
		const int r = i / cols;
		const int c = i % cols;
		SpawnMoleculeRequest& q = reqs[i];
		q.moleculeTypeId = type_id;
		q.worldX = (c - cols / 2) * dx + ((r & 1) ? dx * 0.5 : 0.0);
		q.worldY = (r - rows / 2) * dy;
		q.velocityX = 0.0f;
		q.velocityY = 0.0f;
		q.orientation = static_cast<float>((i % 7) * 0.83);
		q.angularVelocity = 0.0f;
	}
	int ok = SimAPI_SpawnMolecules(reqs.data(), SPAWN_COUNT, results.data(), 0);
	if (ok < SPAWN_COUNT) {
		// The rebuild may still be paging domains in; give it a few more ticks
		// and retry the rejected requests once.
		for (int i = 0; i < 20; ++i) SimAPI_Update();
		std::vector<SpawnMoleculeRequest> retry;
		for (int i = 0; i < SPAWN_COUNT; ++i) {
			if (results[i].status != 0) retry.push_back(reqs[i]);
		}
		std::vector<SpawnResult> retry_res(retry.size());
		ok += SimAPI_SpawnMolecules(retry.data(), static_cast<int>(retry.size()), retry_res.data(), 0);
	}
	SimAPI_Update();   // flush the enqueued content edit into the world

	const auto t1 = std::chrono::high_resolution_clock::now();
	const double seconds = std::chrono::duration<double>(t1 - t0).count();

	std::printf("  [%s] recreate loop: %.2f s, spawned %d/%d (spacing %.2f, viewport %.0f)\n",
		name, seconds, ok, SPAWN_COUNT, spacing, vw);
	if (ok < SPAWN_COUNT) {
		std::printf("  FAIL [%s]: spawned %d < %d\n", name, ok, SPAWN_COUNT);
		return -1.0;
	}
	return seconds;
}

bool soak(const char* name, int soak_seconds, int updates_cap) {
	if (updates_cap > 0) {
		std::printf("  [%s] soak: %d make_steps (sanitizer mode)\n", name, updates_cap);
		for (int i = 0; i < updates_cap; ++i) {
			SimAPI_Update();
			if (i % 100 == 99 && !last_error_clean(name)) return false;
		}
		return last_error_clean(name);
	}
	std::printf("  [%s] soak: %d s self-driven\n", name, soak_seconds);
	SimAPI_Play();
	const auto t0 = std::chrono::high_resolution_clock::now();
	while (std::chrono::duration<double>(
		std::chrono::high_resolution_clock::now() - t0).count() < soak_seconds) {
		std::this_thread::sleep_for(std::chrono::seconds(2));
		if (!last_error_clean(name)) { SimAPI_Pause(); return false; }
	}
	SimAPI_Pause();
	return last_error_clean(name);
}

}

int RunF10Acceptance(int soak_seconds, int updates_cap) {
	std::printf("\n=== F10 ACCEPTANCE (shapes + recreate loop + %d k spawn + soak) ===\n",
		SPAWN_COUNT / 1000);
	const std::string catalog = compose_acceptance_catalog();
	if (catalog.empty()) {
		std::printf("FAIL: cannot compose the merged catalog (substances.json readable?)\n");
		return 1;
	}
	// Base catalog has 8 molecules (7 stock + the Inert bondable:false sort,
	// catalog v3); the user shapes are appended after them.
	struct Shape { const char* name; int type_id; };
	const Shape shapes[] = { {"Ring16", 8}, {"Star6", 9}, {"HeavyGrain", 10} };

	bool all_ok = true;
	double worst = 0.0;
	SimAPI_ClearLastError();
	for (const auto& s : shapes) {
		const double seconds = recreate_and_spawn(catalog, s.type_id, s.name);
		if (seconds < 0.0) { all_ok = false; break; }
		worst = std::fmax(worst, seconds);
		if (seconds > 3.0) {
			std::printf("  WARN [%s]: recreate loop %.2f s exceeds the 3 s budget (F10-R6)\n",
				s.name, seconds);
		}
		if (!soak(s.name, soak_seconds, updates_cap)) { all_ok = false; break; }
	}
	SimAPI_Shutdown();

	std::printf("=== F10 ACCEPTANCE: %s (worst recreate %.2f s, budget 3 s) ===\n",
		all_ok ? "PASS" : "FAIL", worst);
	return all_ok ? 0 : 1;
}
