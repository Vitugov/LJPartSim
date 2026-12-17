#pragma once

// ============================================================================
// Stateless reactions-catalog validation (F13 §3.3). Pure function of the TWO
// input documents — the substances json provides the name context (purity
// preserved: no globals, no locks; callable while a simulation runs). The
// catalog loader consumes the same function (single parse path), so the
// SimAPI_ValidateReactions dry-run and the actual load can never disagree.
// ============================================================================

#include <string>
#include <string_view>
#include <vector>
#include "core/substances/substance_validator.h"   // Violation
#include "core/substances/reaction_types.h"

namespace particle_craft::substances {

	struct ReactionValidationResult {
		std::vector<Violation> violations;   // molecule field carries the rule name
		// Parsed rules with resolved type ids. Complete and adoptable only
		// when valid(); on a rejected document they hold what parsed cleanly.
		std::vector<ReactionDef> reactions;
		// Canonical dump of the parsed document (empty when malformed).
		std::string canonical_json;

		bool valid() const {
			for (const auto& v : violations) {
				if (!v.warning) return false;
			}
			return true;
		}
	};

	// The pure validation core. substances_json supplies the molecule names
	// (a/b/c/products are validated against it, UNKNOWN_SUBSTANCE otherwise).
	ReactionValidationResult validate_reactions(std::string_view substances_json,
	                                            std::string_view reactions_json);

	// Machine-readable report for SimAPI_ValidateReactions (violations only —
	// no derived section in v1).
	std::string serialize_reaction_report(const ReactionValidationResult& result);
}
