#pragma once

// ============================================================================
// Stateless catalog validation (F10 §6).
// `validate_catalog` is a pure function of the JSON text: parse -> structural
// checks -> per-entity checks -> derived computation. It touches no globals
// and takes no locks — safe to call at any time, including while a simulation
// runs (live editor feedback via SimAPI_ValidateSubstances).
// The catalog loader consumes the same function (single parse path), so the
// dry-run and the actual load can never disagree.
// ============================================================================

#include <optional>
#include <string>
#include <string_view>
#include <vector>
#include "core/substances/substance_types.h"

namespace particle_craft::substances {

	// One §6.2 violation. `warning == false` means error severity: any such
	// violation rejects the catalog atomically (F10-R8).
	struct Violation {
		std::string code;              // §6.2 class, e.g. "SITE_RADIUS"
		bool warning = false;
		std::string atom;              // set for atom-level violations
		std::string molecule;          // set for molecule-level violations
		int site = -1;                 // site index within the molecule, -1 = n/a
		std::optional<double> actual;  // measured value, when meaningful
		std::optional<double> limit;   // the bound it violated, when meaningful
		std::string message;           // human-readable summary
	};

	// §6.3 derived block — one entry per successfully parsed molecule (all
	// fields present, every atom ref resolved; range violations do NOT block
	// derivation — the editor wants the numbers to constrain its controls).
	struct DerivedMolecule {
		std::string name;
		float mass = 0.0f;             // Σ site atom masses
		float auto_moi = 0.0f;         // always computed; LJ sites only
		float effective_moi = 0.0f;    // what the engine will use (D6)
		float bounding_radius = 0.0f;  // max LJ-site distance from center
		float spacing = 0.0f;          // == SimAPI_GetMoleculeSpacing
		float max_fill_density = 0.0f; // == SimAPI_GetMaxFillDensity
		float net_charge = 0.0f;       // Σ q over charge sites
		float dipole_moment = 0.0f;    // |Σ q·r| over charge sites
	};

	struct ValidationResult {
		std::vector<Violation> violations;
		// Parsed defs. Complete and adoptable only when valid(); on a rejected
		// document they hold whatever parsed cleanly (context for the report).
		std::vector<AtomDef> atoms;
		std::vector<MoleculeDef> molecules;
		std::vector<DerivedMolecule> derived;
		// Canonical dump of the parsed document (empty when the JSON is
		// malformed). The catalog persists THIS text on save.
		std::string canonical_json;

		bool valid() const {
			for (const auto& v : violations) {
				if (!v.warning) return false;
			}
			return true;
		}
	};

	// The pure validation core (§6.1).
	ValidationResult validate_catalog(std::string_view json);

	// §6.3 machine-readable report for SimAPI_ValidateSubstances.
	std::string serialize_validation_report(const ValidationResult& result);
}
