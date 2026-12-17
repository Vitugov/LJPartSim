#pragma once

// ============================================================================
// ReactionCatalog (F13 §3) — mirrors the SubstanceCatalog contract: ONE JSON
// document, set pre-init, fixed for the instance lifetime, persisted with
// saves; absent/empty = feature fully dormant (F13-R14). Validation rides the
// same pure-function path as SimAPI_ValidateReactions (single parse path).
// ============================================================================

#include "core/substances/reaction_types.h"
#include <string>
#include <string_view>
#include <vector>

namespace particle_craft::substances {

class ReactionCatalog
{
public:
	ReactionCatalog() = default;

	ReactionCatalog(const ReactionCatalog&) = delete;
	ReactionCatalog& operator=(const ReactionCatalog&) = delete;
	ReactionCatalog(ReactionCatalog&&) = default;
	ReactionCatalog& operator=(ReactionCatalog&&) = default;

	// Parse + validate against the substances document (name resolution).
	// Throws on any error-severity violation WITHOUT touching the current
	// state (atomic accept/reject). An empty/blank document clears to dormant.
	void load_from_string(std::string_view substances_json, std::string_view reactions_json);

	// File variant (SimAPI_Load reads a save folder's reactions.json).
	void load_from_file(std::string_view substances_json, const std::string& path);

	// Back to the dormant empty catalog.
	void clear();

	bool is_loaded() const { return m_loaded; }
	bool empty() const { return m_reactions.empty(); }
	const std::string& get_json_string() const { return m_json_string; }
	const std::vector<ReactionDef>& get_reactions() const { return m_reactions; }

private:
	bool m_loaded = false;
	std::string m_json_string;
	std::vector<ReactionDef> m_reactions;
};

}
