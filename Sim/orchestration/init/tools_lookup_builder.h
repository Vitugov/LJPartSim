#pragma once

#include "data_set/structures/tools_lookup.h"
#include "core/substances/substances_data.h"

namespace particle_craft::lookup {

	// ToolsLookup slot in the lookup block (4A step 5): built EMPTY — every
	// runtime value arrives via the ToolsController's channel on events.
	struct ToolsLookupBuilder {
		using ValueType = data_set::ToolsLookup;
		using ArgType = substances::SubstancesData;

		static data_set::ToolsLookup build(const ArgType&) {
			return data_set::ToolsLookup{};
		}
	};
}
