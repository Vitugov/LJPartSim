#pragma once


#pragma pack(push,1)
namespace particle_craft::core::shared
{
// Alias so .sdef files can use the single-token type `uint` (FIELD(uint, ...)).
// A single token is required because the Unity C# codegen maps the field type
// verbatim, and `unsigned int` is not a valid C# type token.
using uint = unsigned int;

// Wire values of SpawnResult.status. Documented HERE because the .sdef codegen
// carries only struct fields — the C# side mirrors these by value.
enum SpawnStatus : int {
	SPAWN_OK            = 0,   // optimistic: enqueued (may still be dropped GPU-side)
	SPAWN_OUT_OF_BOUNDS = 1,   // target domain is not in the active set
	SPAWN_INVALID_LAYER = 2,   // layer out of {0,1}, or layer 1 in a one-layer world
	SPAWN_INVALID_TYPE  = 3,   // unknown molecule type id
	SPAWN_INVALID_BOND  = 4,   // bad bond list (S2) — the WHOLE call was rejected
};
#define STRUCT(N, BODY) struct N { BODY };
#define FIELD(t,n)      t n;
#include "LibraryConstants.sdef"
#include "SimSettingsStructures.sdef"
#include "FillStrategyParameters.sdef"
#include "UnityRenderSettings.sdef"
#include "SpawnStructures.sdef"
#include "MechStructures.sdef"
#include "ZoneStructures.sdef"
#undef STRUCT
#undef FIELD
}


#pragma pack(pop)