#pragma once

// Test-side composer of the world-generation JSON:
//     {"strategy":"<params type name>","params":{...}}
// Mirrors what the Unity client builds (typeof(T).Name + JsonUtility). Field
// names must match the .sdef declarations — Sim parses them with json::at in
// strategy_factory.cpp. nvcc-safe: snprintf only, no JSON library. %.9g
// round-trips any float exactly.

#include <cstdio>
#include <string>
#include "shared_structures.h"

// Owns the composed JSON text; converts to the interop view wherever a
// WorldGenerationSettings is expected. The pointer stays valid only while
// this object is alive — keep it in scope across SimAPI_Initialize.
struct OwnedWorldGen {
	std::string json;
	operator particle_craft::core::shared::WorldGenerationSettings() const {
		return { json.c_str() };
	}
};

inline OwnedWorldGen createWorldGenSettings(const particle_craft::core::shared::UniformFillStrategyParameters& p)
{
	char buf[256];
	std::snprintf(buf, sizeof(buf),
		"{\"strategy\":\"UniformFillStrategyParameters\",\"params\":{"
		"\"particleType\":%d,\"densityFactor\":%.9g,\"temperatureFactor\":%.9g,\"seed\":%u}}",
		p.particleType, p.densityFactor, p.temperatureFactor, p.seed);
	return { buf };
}

inline OwnedWorldGen createWorldGenSettings(const particle_craft::core::shared::FlowFillStrategyParameters& p)
{
	char buf[256];
	std::snprintf(buf, sizeof(buf),
		"{\"strategy\":\"FlowFillStrategyParameters\",\"params\":{"
		"\"particleType\":%d,\"densityFactor\":%.9g,\"flowSpeed\":%.9g,\"direction\":%.9g,\"seed\":%u}}",
		p.particleType, p.densityFactor, p.flowSpeed, p.direction, p.seed);
	return { buf };
}

inline OwnedWorldGen createWorldGenSettings(const particle_craft::core::shared::EmptyStrategyParameters&)
{
	return { "{\"strategy\":\"EmptyStrategyParameters\",\"params\":{}}" };
}

inline OwnedWorldGen createWorldGenSettings(const particle_craft::core::shared::BondLatticeFillStrategyParameters& p)
{
	char buf[256];
	std::snprintf(buf, sizeof(buf),
		"{\"strategy\":\"BondLatticeFillStrategyParameters\",\"params\":{"
		"\"particleType\":%d,\"densityFactor\":%.9g,\"temperatureFactor\":%.9g,\"seed\":%u,"
		"\"latticeBonds\":%d}}",
		p.particleType, p.densityFactor, p.temperatureFactor, p.seed, p.latticeBonds);
	return { buf };
}
