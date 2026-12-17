#include "core/substances/reaction_catalog.h"
#include "core/substances/reaction_validator.h"
#include "gcore/log_macro.h"
#include <format>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace particle_craft::substances {

void ReactionCatalog::load_from_string(std::string_view substances_json,
                                       std::string_view reactions_json)
{
	// Blank input = explicit clear to the dormant empty catalog.
	if (reactions_json.find_first_not_of(" \t\r\n") == std::string_view::npos) {
		clear();
		return;
	}

	ReactionValidationResult result = validate_reactions(substances_json, reactions_json);
	if (!result.valid()) {
		std::string msg = "ReactionCatalog: catalog rejected";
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

	m_reactions = std::move(result.reactions);
	m_json_string = std::move(result.canonical_json);
	m_loaded = true;
	LOG_MESSAGE("ReactionCatalog: loaded {} rules", m_reactions.size());
}

void ReactionCatalog::load_from_file(std::string_view substances_json, const std::string& path)
{
	std::ifstream file(path);
	if (!file.is_open()) {
		throw std::runtime_error("ReactionCatalog: failed to open " + path);
	}
	std::stringstream buffer;
	buffer << file.rdbuf();
	load_from_string(substances_json, buffer.str());
	LOG_MESSAGE("ReactionCatalog: loaded from {}", path);
}

void ReactionCatalog::clear()
{
	m_reactions.clear();
	m_json_string.clear();
	m_loaded = false;
}

}
