// ============================================================================
// layerdisplay_test.cu — layer display modes (docs/layer_display_plan.md).
// The render fill writes only the visible layers; the draw count the client
// receives (SimAPI_UpdateCamera) is the Σ of the visible layers' landed
// totals. Headless with a snapshot-only render: the counts are exact, the
// fill kernel is not exercised (null interop buffers).
// ============================================================================

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "scenarios/layerdisplay_test.h"

using namespace particle_craft::core::shared;

namespace layerdisplay_test {

constexpr double VIEW = 300.0;
constexpr int FRONT_GAS = 100;   // 10 x 10
constexpr int BACK_GAS  = 36;    // 6 x 6

const char* SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0 }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

static bool register_snapshot_only()
{
	UnityRenderSettings render{};
	SimVisualSettings vis{ 2.0f, 8192, 1 };
	return SimAPI_RegisterUnityRender(render, vis);
}

// The empty world becomes resident asynchronously (the paused owner applies
// the camera rebuild) — poll a dump until the active set exists.
static bool wait_resident()
{
	const std::string path = harness::out_path("layerdisplay_poll.bin");
	for (int i = 0; i < 200; ++i) {
		SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(path.c_str(), 0) == 1 && load_lmol_dump(path.c_str(), d)
			&& !d.domains.empty()) {
			return true;
		}
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	return false;
}

static int spawn_grid(int layer, int cols, int rows, double x0, double y0, double step)
{
	std::vector<SpawnMoleculeRequest> reqs;
	for (int r = 0; r < rows; ++r)
		for (int c = 0; c < cols; ++c) {
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = 0;
			q.worldX = x0 + c * step;
			q.worldY = y0 + r * step;
			reqs.push_back(q);
		}
	std::vector<SpawnResult> res(reqs.size());
	return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), res.data(),
		layer, nullptr, 0, 0);
}

// The returned count trails the GPU by >= 1 publish (count contract L14):
// step a few times, settle the device, then read.
static int settled_count()
{
	for (int i = 0; i < 4; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	SimAPI_Update();
	cudaDeviceSynchronize();
	return SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
}

static bool init_world(bool two_layers)
{
	if (SimAPI_SetSubstances(SUBSTANCES) == 0) return false;
	SimPhysicsSettings phys{};
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, two_layers ? 1 : 0, 512, 0 } };
	return SimAPI_Initialize(s);
}

}   // namespace layerdisplay_test

int RunLayerDisplay()
{
	using namespace layerdisplay_test;
	std::printf("\n=== Layer display modes (layerdisplay) ===\n");

	// --- two layers: distinct counts per layer ---------------------------------
	SECTION("two-layer world");
	if (!init_world(true)) { CHECK(false, "two-layer init"); return harness::summary(); }
	// Set BEFORE the graphics step: the value must be cached and applied.
	CHECK(SimAPI_SetLayerDisplay(0) == 1, "SetLayerDisplay before RegisterUnityRender accepted");
	if (!register_snapshot_only()) { CHECK(false, "RegisterUnityRender"); SimAPI_Shutdown(); return harness::summary(); }
	if (!wait_resident()) { CHECK(false, "active set resident"); SimAPI_Shutdown(); return harness::summary(); }
	CHECK(spawn_grid(0, 10, 10, 12.0, 12.0, 4.0) == FRONT_GAS, "front gas spawned");
	CHECK(spawn_grid(1, 6, 6, 20.0, 20.0, 4.0) == BACK_GAS, "back gas spawned");

	const int cached = settled_count();
	std::printf("  mode 0 (set before the graphics step): count = %d (expected %d)\n", cached, FRONT_GAS);
	CHECK(cached == FRONT_GAS, "cached pre-registration mode applied (front only)");

	const int expected[3] = { FRONT_GAS, BACK_GAS, FRONT_GAS + BACK_GAS };
	for (int mode = 0; mode < 3; ++mode) {
		CHECK(SimAPI_SetLayerDisplay(mode) == 1, "SetLayerDisplay accepted");
		const int c = SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
		std::printf("  mode %d: count = %d (expected %d)\n", mode, c, expected[mode]);
		CHECK(c == expected[mode], "count == sum of the visible layers");
	}
	// Rejects leave the mode unchanged (still 2 = front over back).
	CHECK(SimAPI_SetLayerDisplay(3) == 0, "mode 3 rejected");
	CHECK(SimAPI_SetLayerDisplay(-1) == 0, "mode -1 rejected");
	CHECK(SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW) == FRONT_GAS + BACK_GAS,
		"a rejected mode leaves the previous one in place");
	SimAPI_Shutdown();

	// --- default: a fresh instance shows front over back -----------------------
	SECTION("default mode");
	if (!init_world(true)) { CHECK(false, "two-layer init (default)"); return harness::summary(); }
	if (!register_snapshot_only() || !wait_resident()) {
		CHECK(false, "default scene setup");
		SimAPI_Shutdown();
		return harness::summary();
	}
	spawn_grid(0, 10, 10, 12.0, 12.0, 4.0);
	spawn_grid(1, 6, 6, 20.0, 20.0, 4.0);
	const int def = settled_count();
	std::printf("  default: count = %d (expected %d)\n", def, FRONT_GAS + BACK_GAS);
	CHECK(def == FRONT_GAS + BACK_GAS, "default = front over back (both layers in the buffer)");
	SimAPI_Shutdown();

	// --- one layer: no special casing ------------------------------------------
	SECTION("one-layer world");
	if (!init_world(false)) { CHECK(false, "one-layer init"); return harness::summary(); }
	if (!register_snapshot_only() || !wait_resident()) {
		CHECK(false, "one-layer scene setup");
		SimAPI_Shutdown();
		return harness::summary();
	}
	CHECK(spawn_grid(0, 10, 10, 12.0, 12.0, 4.0) == FRONT_GAS, "one-layer gas spawned");
	settled_count();
	const int one_expected[3] = { FRONT_GAS, 0, FRONT_GAS };
	for (int mode = 0; mode < 3; ++mode) {
		CHECK(SimAPI_SetLayerDisplay(mode) == 1, "SetLayerDisplay accepted (one layer)");
		const int c = SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
		std::printf("  one layer, mode %d: count = %d (expected %d)\n", mode, c, one_expected[mode]);
		CHECK(c == one_expected[mode], "one-layer count (back only shows nothing)");
	}
	SimAPI_Shutdown();

	return harness::summary();
}
