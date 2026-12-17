#include "domains/worldgen/strategy_factory.h"
#include "domains/worldgen/empty_world_strategy.h"
#include "domains/worldgen/uniform_fill_strategy.h"
#include "domains/worldgen/flow_fill_strategy.h"
#include "domains/worldgen/bond_lattice_fill_strategy.h"
#include "gcore/log_macro.h"

#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace particle_craft::domains_management::storage
{
	namespace
	{
		using StrategyPtr = std::unique_ptr<igw::storage::DomainContentProvider>;
		using CreateFn = StrategyPtr(*)(const nlohmann::json& params,
		                                const substances::SubstancesData& subs,
		                                uint32_t bond_catalog_off);

		// Per-strategy params parsing. Field names are the .sdef field names —
		// the Unity client serializes them from the generated structs
		// (JsonUtility), so a mismatch fails at init via json::at, never
		// silently. Optional fields use json::value with the documented default.

		StrategyPtr makeEmpty(const nlohmann::json&, const substances::SubstancesData& subs, uint32_t)
		{
			core::shared::EmptyStrategyParameters p{};   // "dummy" ignored by design
			return std::make_unique<EmptyWorldStrategy>(p, subs);
		}

		StrategyPtr makeUniform(const nlohmann::json& j, const substances::SubstancesData& subs, uint32_t)
		{
			core::shared::UniformFillStrategyParameters p{};
			p.particleType      = j.at("particleType").get<int>();
			p.densityFactor     = j.at("densityFactor").get<float>();
			p.temperatureFactor = j.at("temperatureFactor").get<float>();
			p.seed              = j.value("seed", 0u);   // 0 (or absent) = engine-randomized
			return std::make_unique<UniformFillStrategy>(p, subs);
		}

		StrategyPtr makeFlow(const nlohmann::json& j, const substances::SubstancesData& subs, uint32_t)
		{
			core::shared::FlowFillStrategyParameters p{};
			p.particleType  = j.at("particleType").get<int>();
			p.densityFactor = j.at("densityFactor").get<float>();
			p.flowSpeed     = j.at("flowSpeed").get<float>();
			p.direction     = j.at("direction").get<float>();
			p.seed          = j.value("seed", 0u);   // unused by FlowFill (deterministic), kept for symmetry
			return std::make_unique<FlowFillStrategy>(p, subs);
		}

		StrategyPtr makeBondLattice(const nlohmann::json& j, const substances::SubstancesData& subs,
		                            uint32_t bond_catalog_off)
		{
			core::shared::BondLatticeFillStrategyParameters p{};
			p.particleType      = j.at("particleType").get<int>();
			p.densityFactor     = j.at("densityFactor").get<float>();
			p.temperatureFactor = j.at("temperatureFactor").get<float>();
			p.seed              = j.value("seed", 0u);
			p.latticeBonds      = j.value("latticeBonds", 1);   // absent = the lattice (§C5)
			// The ctor rejects bond_catalog_off == 0 loudly (bond-free world).
			return std::make_unique<BondLatticeFillStrategy>(p, subs, bond_catalog_off);
		}

		const std::unordered_map<std::string, CreateFn>& table()
		{
			static const std::unordered_map<std::string, CreateFn> tbl = {
				{ EmptyWorldStrategy::NAME,     &makeEmpty       },
				{ UniformFillStrategy::NAME,    &makeUniform     },
				{ FlowFillStrategy::NAME,       &makeFlow        },
				{ BondLatticeFillStrategy::NAME, &makeBondLattice },
			};
			return tbl;
		}
	}

	std::unique_ptr<igw::storage::DomainContentProvider> StrategyFactory::create(
		const char* worldgen_json, const substances::SubstancesData& substances,
		const uint32_t bond_catalog_off)
	{
		if (!worldgen_json) {
			throw std::invalid_argument("StrategyFactory::create: null world-generation JSON");
		}

		const nlohmann::json wg = nlohmann::json::parse(worldgen_json);
		const std::string strategy = wg.at("strategy").get<std::string>();
		const nlohmann::json& params = wg.at("params");
		if (!params.is_object()) {
			throw std::invalid_argument("StrategyFactory::create: \"params\" must be an object");
		}

		auto it = table().find(strategy);
		if (it == table().end()) {
			std::string known;
			for (const auto& entry : table()) { known += entry.first; known += ' '; }
			LOG_ERROR("StrategyFactory: unknown strategy '{}'; known: {}", strategy, known);
			throw std::invalid_argument("StrategyFactory: unknown strategy '" + strategy + '\'');
		}

		LOG_MESSAGE("StrategyFactory: creating '{}'", strategy);
		return it->second(params, substances, bond_catalog_off);
	}

	bool StrategyFactory::is_empty_strategy(const char* worldgen_json) noexcept
	{
		if (!worldgen_json) return true;
		try {
			const nlohmann::json wg = nlohmann::json::parse(worldgen_json);
			return wg.at("strategy").get<std::string>() == EmptyWorldStrategy::NAME;
		} catch (...) {
			return true;   // malformed input fails create() loudly anyway
		}
	}
}
