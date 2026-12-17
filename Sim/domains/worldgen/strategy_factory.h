#pragma once

// Creates a world-generation strategy (igw DomainContentProvider) from the
// world-generation JSON:
//     {"strategy":"<name>","params":{...}}
// — the same text settings.json stores under "worldGeneration" and the Unity
// client sends in WorldGenerationSettings.json (composed by WorldGenHelper).
//
// Strategy keys are the C# parameter-struct names (typeof(T).Name on the
// Unity side, Strategy::NAME here) — the exact strings existing saves carry.
//
// All JSON work lives in strategy_factory.cpp (cl.exe TU): this header stays
// nvcc-safe (no nlohmann). Registering a new strategy = one make-function +
// one table row in the .cpp, nothing else.

#include <memory>
#include <cstdint>
#include "storage/domain_content_provider.h"
#include "core/substances/substances_data.h"

namespace particle_craft::domains_management::storage
{
	class StrategyFactory
	{
	public:
		// Parses the wrapper, dispatches on "strategy", parses "params" with
		// strict field lookup (a field-name mismatch with the client fails the
		// init loudly, never silently). Throws std::invalid_argument /
		// nlohmann errors on malformed input or an unknown strategy — caught
		// by the API guard, so a bad client JSON fails SimAPI_Initialize.
		// bond_catalog_off = the BondCatalog offset inside the content block
		// (0 = bonds disabled): bond-stamping strategies REQUIRE it and reject
		// a bond-free world loudly (the fill scenario must know the mode).
		static std::unique_ptr<igw::storage::DomainContentProvider> create(
			const char* worldgen_json,
			const substances::SubstancesData& substances,
			uint32_t bond_catalog_off = 0);

		// True when the JSON selects the Empty strategy (open-boundary init
		// info line). Never throws: null/malformed input returns true — create()
		// fails the init loudly for those, no second report needed here.
		static bool is_empty_strategy(const char* worldgen_json) noexcept;
	};
}
