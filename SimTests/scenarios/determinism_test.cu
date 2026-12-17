#include "scenarios/determinism_test.h"
#include "harness.h"

#include <cstdio>
#include <cstring>
#include <string>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/lmol_compare.h"
#include "common/scenario_utils.h"

using namespace particle_craft::core::shared;

namespace {

// ============================================================================
// The determinism scene (D0). Everything below is FIXED — the whole point is a
// reproducible command schedule: same catalog, same worldgen seed, same camera,
// same zone, same number of stepped make_steps, then one LMOL dump.
//
// The catalog carries a single-site and a FIVE-SITE substance; the fill uses
// the 5-site star so (a) the torque paths (orientation, angular velocity) are
// exercised and (b) one molecule's sites regularly land in >= 3 window chunks
// -> >= 3 per-molecule accumulation fragments in the fused force kernel. That
// last property is what gives the FULL mode its detection power for the D2
// float-atomic race: with <= 2 fragments per molecule, float addition is
// commutative and the racy ORDER of atomicAdds cannot change the sum (a
// 2-site fill sailed through `determinism full` bit-exact even PRE-D2).
// Gated features (thermostat/fields/coulomb/reactions) stay DORMANT — the
// determinism guarantee initially covers the plain pipeline.
// ============================================================================

static const char* DET_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "DetCore",  "mass": 12.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF8800", "size": 3.0 },
    { "name": "DetLight", "mass":  8.0, "sigma": 2.6, "epsilon": 30.0, "color": "0088FF", "size": 2.6 }
  ],
  "molecules": [
    { "name": "DetMono", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF8800", "size": 3.0,
      "sites": [ { "atom": "DetCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "DetStar", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "00FF88", "size": 11.4,
      "sites": [ { "atom": "DetCore",  "x":  0.0, "y":  0.0 },
                 { "atom": "DetLight", "x": -4.2, "y":  0.0 },
                 { "atom": "DetLight", "x":  4.2, "y":  0.0 },
                 { "atom": "DetLight", "x":  0.0, "y": -4.2 },
                 { "atom": "DetLight", "x":  0.0, "y":  4.2 } ] }
  ]
})json";

constexpr int    DET_FILL_TYPE   = 1;           // DetStar (5 sites -> torque + >=3 accel fragments)
constexpr float  DET_DENSITY     = 0.85f;       // dense: real LJ work + boundary traffic
constexpr float  DET_TEMPERATURE = 2.0f;        // thermal motion for the full mode
constexpr unsigned DET_SEED      = 20260707u;   // fixed fill seed
constexpr double DET_VIEWPORT    = 450.0;       // 6x6 camera domains at the origin
constexpr int    DET_ZONE_MIN    = 20;          // zone away from the camera (grid domains)
constexpr int    DET_ZONE_SIZE   = 4;           // 4x4 const-active zone
constexpr int    DET_WANT_DOMAINS = 36 + DET_ZONE_SIZE * DET_ZONE_SIZE;

// One full scene run: init -> fixed activation (poll WITHOUT ticking — the
// make_step count before the world is valid must not be timing-dependent) ->
// `updates` stepped make_steps -> LMOL dump -> shutdown.
//
// layout mode (updates == 0): a freshly generated world has never been through
// the molecules-prep chunk sort, so a plain dump would compare the (trivially
// deterministic) worldgen output and prove nothing. Run the preparation ONCE
// via SimAPI_DebugPrepareLJ — molecule prep (incl. the chunk-sort scatter, the
// D1 target) + LJ prep, ZERO integration steps — and dump that layout.
static bool run_scene_and_dump(const char* dump_path, int updates) {
	if (!SetupDeterminismScene()) return false;
	if (updates == 0) {
		SimAPI_DebugPrepareLJ();                          // preps only, no integration
	} else {
		for (int i = 0; i < updates; ++i) SimAPI_Update();   // stepped, paused loop
	}
	cudaDeviceSynchronize();
	const bool dumped = SimAPI_DebugDumpMolecules(dump_path) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!dumped) std::fprintf(stderr, "determinism: dump failed\n");
	return dumped;
}

static int compare_dump_files(const char* path_a, const char* path_b) {
	LmolDump a, b;
	if (!load_lmol_dump(path_a, a) || !load_lmol_dump(path_b, b)) return 2;
	std::printf("determinism compare: A=%zu domains / %zu molecules, B=%zu domains / %zu molecules\n",
	            a.domains.size(), a.total_molecules(), b.domains.size(), b.total_molecules());
	const LmolCompareStats st = compare_lmol_dumps(a, b);
	std::printf("DETERMINISM %s\n", st.bit_exact() ? "BIT-EXACT/PASS" : "DIVERGED");
	return st.bit_exact() ? 0 : 1;
}

}

bool ActivateDeterminismScene() {
	SimAPI_UpdateCamera(0.0, 0.0, DET_VIEWPORT, DET_VIEWPORT);
	return activate_zone_no_tick(DET_ZONE_MIN, DET_ZONE_SIZE, DET_WANT_DOMAINS);
}

bool SetupDeterminismScene() {
	if (SimAPI_SetSubstances(DET_SUBSTANCES) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::fprintf(stderr, "determinism: SetSubstances failed: %s\n", buf);
		return false;
	}
	SimPhysicsSettings phys{}; phys.gravity = 0.0f;
	UniformFillStrategyParameters up{ DET_FILL_TYPE, DET_DENSITY, DET_TEMPERATURE, DET_SEED };
	const auto gen = createWorldGenSettings(up);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) {
		std::fprintf(stderr, "determinism: Initialize failed\n");
		return false;
	}
	if (!ActivateDeterminismScene()) {
		SimAPI_Shutdown();
		return false;
	}
	return true;
}

int RunDeterminismTest(int updates, bool layout_mode) {
	const int steps = layout_mode ? 0 : updates;   // layout = zero integration steps
	std::printf("\n=== Determinism %s (updates=%d, in-process re-init x2) ===\n",
	            layout_mode ? "LAYOUT" : "FULL", steps);
	const std::string dump_a = harness::out_path("determinism_a.bin");
	const std::string dump_b = harness::out_path("determinism_b.bin");
	if (!run_scene_and_dump(dump_a.c_str(), steps)) return 2;
	if (!run_scene_and_dump(dump_b.c_str(), steps)) return 2;
	return compare_dump_files(dump_a.c_str(), dump_b.c_str());
}

int RunDeterminismDump(const char* path, int updates) {
	std::printf("\n=== Determinism DUMP -> %s (updates=%d) ===\n", path, updates);
	return run_scene_and_dump(path, updates) ? 0 : 2;
}

int RunDeterminismCmp(const char* path_a, const char* path_b) {
	return compare_dump_files(path_a, path_b);
}
