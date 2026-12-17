#include "scenarios/golden_test.h"
#include "scenarios/determinism_test.h"
#include "harness.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <fstream>
#include <filesystem>
#include <string>
#include <thread>
#include <vector>
#include <lz4.h>
#include <cuda_runtime.h>

#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/lmol_compare.h"

namespace {

int run_mech_tunnel_dump(const char* dump_path, int updates);
int run_react_energy_dump(const char* dump_path, int updates);

// ============================================================================
// Golden registry: name -> (scene runner, update count). A golden is the raw
// LMOL dump bytes a runner leaves at `path` (mech_tunnel: TWO concatenated
// LMOL blobs, L0 then L1). Adding a scene is an OWNER decision — the step-0
// baseline of the 4A phase-restructure package ships three.
// ============================================================================
struct GoldenDef {
	const char* name;
	int updates;
	int (*dump)(const char* path, int updates);   // 0 = success
};

const GoldenDef GOLDENS[] = {
	// The D0 determinism scene (5-site star, density 0.85) — plain pipeline.
	{ "d0_star", 200, RunDeterminismDump },
	// 4A step-0 baselines (TZ §3 row 0): the only sanctioned regeneration is
	// mech_tunnel at ladder step 4 (tunnel moves to the tail — the weigh draw
	// hashes drifted position bits); react_energy and d0_star hold the whole
	// package without regeneration.
	{ "mech_tunnel", 320, run_mech_tunnel_dump },
	{ "react_energy", 260, run_react_energy_dump },
};

const GoldenDef* find_golden(const char* name) {
	for (const GoldenDef& g : GOLDENS) {
		if (std::strcmp(g.name, name) == 0) return &g;
	}
	std::fprintf(stderr, "golden: unknown name '%s'; known:", name);
	for (const GoldenDef& g : GOLDENS) std::fprintf(stderr, " %s", g.name);
	std::fprintf(stderr, "\n");
	return nullptr;
}

// Goldens live in the REPO (committed), not in test_out/: resolve
// <repo>/SimTests/goldens relative to the exe (x64\<Config>\SimTests.exe).
std::filesystem::path goldens_dir() {
	char exe[MAX_PATH];
	GetModuleFileNameA(nullptr, exe, MAX_PATH);
	return std::filesystem::path(exe).parent_path()   // x64\<Config>
		.parent_path()                                 // x64
		.parent_path()                                 // repo root
		/ "SimTests" / "goldens";
}

// Compressed container: [magic u32 "GLZ4"][orig_size u64][lz4 block].
constexpr uint32_t GOLDEN_MAGIC = 0x345A4C47u;

bool write_compressed(const std::filesystem::path& dst, const std::vector<char>& raw) {
	const int bound = LZ4_compressBound(static_cast<int>(raw.size()));
	std::vector<char> packed(static_cast<size_t>(bound));
	const int packed_size = LZ4_compress_default(
		raw.data(), packed.data(), static_cast<int>(raw.size()), bound);
	if (packed_size <= 0) { std::fprintf(stderr, "golden: lz4 compression failed\n"); return false; }
	std::ofstream f(dst, std::ios::binary);
	if (!f) { std::fprintf(stderr, "golden: cannot write %s\n", dst.string().c_str()); return false; }
	const uint64_t orig = raw.size();
	f.write(reinterpret_cast<const char*>(&GOLDEN_MAGIC), 4);
	f.write(reinterpret_cast<const char*>(&orig), 8);
	f.write(packed.data(), packed_size);
	return static_cast<bool>(f);
}

bool read_compressed(const std::filesystem::path& src, std::vector<char>& raw) {
	std::ifstream f(src, std::ios::binary);
	if (!f) { std::fprintf(stderr, "golden: cannot open %s\n", src.string().c_str()); return false; }
	uint32_t magic = 0;
	uint64_t orig = 0;
	f.read(reinterpret_cast<char*>(&magic), 4);
	f.read(reinterpret_cast<char*>(&orig), 8);
	if (!f || magic != GOLDEN_MAGIC) { std::fprintf(stderr, "golden: bad header in %s\n", src.string().c_str()); return false; }
	std::vector<char> packed((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	raw.resize(orig);
	const int n = LZ4_decompress_safe(packed.data(), raw.data(),
		static_cast<int>(packed.size()), static_cast<int>(raw.size()));
	if (n < 0 || static_cast<uint64_t>(n) != orig) {
		std::fprintf(stderr, "golden: lz4 decompression failed for %s\n", src.string().c_str());
		return false;
	}
	return true;
}

bool read_file(const std::string& path, std::vector<char>& out) {
	std::ifstream f(path, std::ios::binary);
	if (!f) return false;
	out.assign((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	return true;
}

// ============================================================================
// 4A step-0 baseline scenes. Both follow the fixed-command-schedule
// discipline of the determinism scene (F13-R9): activation is polled WITHOUT
// ticking (the make_step count before the world is valid must not be
// timing-dependent), and every mutation (mech adds, spawns) is enqueued
// BEFORE the first update — one FIFO inbox, so the schedule is reproducible.
// Each runner VALIDATES its scene on record AND check (the golden only
// proves what actually happened): a validation failure is exit 2, never a
// silent empty golden.
// ============================================================================

using namespace particle_craft::core::shared;

// The LMOL type word is the raw MolType: bit 15 = REACTION_BLOCKED ("bit A"),
// set on mech twins — type comparisons mask it.
constexpr uint16_t GOLDEN_TYPE_MASK = 0x7FFF;

// Poll the applied active set via the (non-ticking) molecule dump.
bool poll_active_domains(int min_domains) {
	const std::string p = harness::out_path("golden_poll.bin");
	for (int i = 0; i < 400; ++i) {
		std::this_thread::sleep_for(std::chrono::milliseconds(25));
		if (SimAPI_DebugDumpMolecules(p.c_str()) == 1) {
			LmolDump d;
			if (load_lmol_dump(p.c_str(), d) &&
			    static_cast<int>(d.domains.size()) >= min_domains) return true;
		}
	}
	std::fprintf(stderr, "golden: active set never reached %d domains\n", min_domains);
	return false;
}

int count_type(int layer, int type) {
	const std::string p = harness::out_path("golden_probe.bin");
	if (SimAPI_DebugDumpMolecules(p.c_str(), layer) != 1) return -1;
	LmolDump d;
	if (!load_lmol_dump(p.c_str(), d)) return -1;
	int n = 0;
	for (const auto& dom : d.domains)
		for (uint16_t t : dom.type)
			if (static_cast<int>(t & GOLDEN_TYPE_MASK) == type) ++n;
	return n;
}

// Molecules mid λ-ramp (lambda_raw != 0; 0 = mature).
int count_live_lambda(int layer) {
	const std::string p = harness::out_path("golden_probe.bin");
	if (SimAPI_DebugDumpMolecules(p.c_str(), layer) != 1) return -1;
	LmolDump d;
	if (!load_lmol_dump(p.c_str(), d)) return -1;
	int n = 0;
	for (const auto& dom : d.domains)
		for (uint8_t l : dom.lambda_raw)
			if (l != 0) ++n;
	return n;
}

// Grid of `type` molecules with deterministic pseudo-thermal velocities
// (the mech-test gas pattern).
int spawn_gas(int layer, int type, int cols, int rows, double x0, double y0,
              double step, float speed) {
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(static_cast<size_t>(cols) * rows);
	for (int r = 0; r < rows; ++r)
		for (int c = 0; c < cols; ++c) {
			const float ang = static_cast<float>(((r * 7 + c * 13) % 360) * 3.14159265 / 180.0);
			reqs.push_back(SpawnMoleculeRequest{ type,
				x0 + c * step, y0 + r * step,
				speed * std::cos(ang), speed * std::sin(ang), 0.0f, 0.0f });
		}
	std::vector<SpawnResult> res(reqs.size());
	return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
	                             res.data(), layer);
}

// ----------------------------------------------------------------------------
// (а) mech_tunnel — two layers, a tunnel with real jump traffic, axis + pin,
// both layers populated. Golden payload = LMOL(L0) + LMOL(L1) concatenated
// (jumps mutate both layers). NOTE: the mismatch diff report below parses
// only the FIRST blob (L0) — the byte compare covers everything.
// ----------------------------------------------------------------------------

constexpr int MT_TYPE_A = 0;   // gas
constexpr int MT_TYPE_B = 1;   // pin body
constexpr int MT_TYPE_R = 2;   // rotor (axis body)

const char* MT_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0 },
    { "name": "CoreB", "mass": 20.0, "sigma": 3.0, "epsilon": 40.0, "color": "00FF00", "size": 3.0 }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "B", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "00FF00", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "R", "momentOfInertia": 160.0, "bondable": false, "c": 1, "color": "FFFF00", "size": 8.0,
      "sites": [ { "atom": "CoreB", "x": -2.0, "y": 0.0 },
                 { "atom": "CoreB", "x":  2.0, "y": 0.0 } ] }
  ]
})json";

int run_mech_tunnel_dump(const char* dump_path, int updates) {
	if (SimAPI_SetSubstances(MT_SUBSTANCES) == 0) {
		std::fprintf(stderr, "golden mech_tunnel: SetSubstances failed\n");
		return 2;
	}
	SimPhysicsSettings phys{};
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) {
		std::fprintf(stderr, "golden mech_tunnel: Initialize failed\n");
		return 2;
	}
	SimAPI_UpdateCamera(0.0, 0.0, 300.0, 300.0);
	if (!poll_active_domains(16)) { SimAPI_Shutdown(); return 2; }

	// All mutations before the first update. Bodies sit inside the tunnel
	// rect but clear of the gas spawn grid (they get hit as the gas expands).
	// mech v2: one creation export. The aperture is the CIRCLE inscribed in
	// the old 8..67 rect (design §7 — the only aperture shape).
	const int tid = SimAPI_AddMechBody(37.5, 37.5, 0.0f, 1 | 2 | 4, -1, -1, 59.0f);
	const int aid = SimAPI_AddMechBody(58.0, 25.0, 0.0f, 1 | 2, MT_TYPE_R, MT_TYPE_R, 0.0f);
	const int pid = SimAPI_AddMechBody(58.0, 48.0, 0.0f, 0, MT_TYPE_B, MT_TYPE_B, 0.0f);
	if (tid <= 0 || aid <= 0 || pid <= 0) {
		std::fprintf(stderr, "golden mech_tunnel: mech adds failed (t=%d a=%d p=%d)\n",
		             tid, aid, pid);
		SimAPI_Shutdown();
		return 2;
	}
	// Dense front side vs sparse back side -> a clear net flux front->back.
	if (spawn_gas(0, MT_TYPE_A, 14, 14, 12.0, 12.0, 3.3, 2.5f) != 196 ||
	    spawn_gas(1, MT_TYPE_A, 6, 6, 20.0, 20.0, 4.0, 2.0f) != 36) {
		std::fprintf(stderr, "golden mech_tunnel: gas spawn failed\n");
		SimAPI_Shutdown();
		return 2;
	}

	for (int i = 0; i < updates; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	// Scene validity: nonzero jump traffic (net influx over the 36 spawned
	// in the back) + both twins alive in both layers.
	const int back_gas = count_type(1, MT_TYPE_A);
	const bool traffic = back_gas > 36;
	const bool twins =
		count_type(0, MT_TYPE_R) == 1 && count_type(1, MT_TYPE_R) == 1 &&
		count_type(0, MT_TYPE_B) == 1 && count_type(1, MT_TYPE_B) == 1;
	if (!traffic || !twins) {
		std::fprintf(stderr, "golden mech_tunnel: scene INVALID "
		             "(back gas %d, need > 36; twins %s)\n",
		             back_gas, twins ? "ok" : "MISSING");
		SimAPI_Shutdown();
		return 2;
	}
	std::printf("golden mech_tunnel: back gas %d/232 after %d updates, twins alive\n",
	            back_gas, updates);

	const std::string l1 = harness::out_path("golden_mech_tunnel_l1.bin");
	const bool ok0 = SimAPI_DebugDumpMolecules(dump_path, 0) == 1;
	const bool ok1 = SimAPI_DebugDumpMolecules(l1.c_str(), 1) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!ok0 || !ok1) {
		std::fprintf(stderr, "golden mech_tunnel: dump failed\n");
		return 2;
	}
	std::vector<char> extra;
	if (!read_file(l1, extra) || extra.empty()) return 2;
	std::ofstream f(dump_path, std::ios::binary | std::ios::app);
	f.write(extra.data(), static_cast<std::streamsize>(extra.size()));
	return f ? 0 : 2;
}

// ----------------------------------------------------------------------------
// (б) react_energy — single layer (complements mech_tunnel: that one covers
// the interleaved path, this one run_completion), uniform A fill, exothermic
// A+A->C catalog + energy buffers ON. Validity: committed events by mid-run
// AND live λ-ramps on the final dump (births within the last ramp-length
// updates) — the step-3 claim "products unchanged" is actually examined.
// ----------------------------------------------------------------------------

constexpr int RE_TYPE_A = 0;
constexpr int RE_TYPE_C = 1;

const char* RE_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0 },
    { "name": "CoreC", "mass": 20.0, "sigma": 3.4, "epsilon": 40.0, "color": "0000FF", "size": 3.4 }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "chemicalEnergy": 25.0, "bondable": false, "c": 10, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "C", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "0000FF", "size": 3.4,
      "sites": [ { "atom": "CoreC", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

const char* RE_RULES = R"json({
  "version": 1,
  "reactions": [
    { "name": "aa-fuse",
      "fusion": { "a": "A", "b": "A", "products": ["C"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 0.05, "deltaE": 50.0 }
  ]
})json";

int run_react_energy_dump(const char* dump_path, int updates) {
	if (SimAPI_SetSubstances(RE_SUBSTANCES) == 0 ||
	    SimAPI_SetReactions(RE_RULES) == 0) {
		std::fprintf(stderr, "golden react_energy: catalog setup failed\n");
		return 2;
	}
	SimPhysicsSettings phys{};
	phys.energy = EnergySettings{ 1, 0.5f };   // β=0.5; c=10 rides the catalog (v3)
	UniformFillStrategyParameters fill{ RE_TYPE_A, 0.5f, 1.0f, 20260714u };
	const auto gen = createWorldGenSettings(fill);
	SimSettings s{ phys, gen, { 0, 0, 8192 } };
	if (!SimAPI_Initialize(s)) {
		std::fprintf(stderr, "golden react_energy: Initialize failed\n");
		return 2;
	}
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	if (!poll_active_domains(36)) { SimAPI_Shutdown(); return 2; }

	const int half = updates / 2;
	for (int i = 0; i < half; ++i) SimAPI_Update();
	const int c_mid = count_type(0, RE_TYPE_C);
	for (int i = half; i < updates; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	const int c_end = count_type(0, RE_TYPE_C);
	const int ramps = count_live_lambda(0);
	if (c_mid <= 0 || ramps <= 0) {
		std::fprintf(stderr, "golden react_energy: scene INVALID "
		             "(C mid-run %d, need > 0; live ramps %d, need > 0)\n",
		             c_mid, ramps);
		SimAPI_Shutdown();
		return 2;
	}
	std::printf("golden react_energy: C mid %d / end %d, live λ-ramps %d\n",
	            c_mid, c_end, ramps);

	const bool ok = SimAPI_DebugDumpMolecules(dump_path, 0) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!ok) std::fprintf(stderr, "golden react_energy: dump failed\n");
	return ok ? 0 : 2;
}

}

// Bisection instrument (see golden_test.h): the react_energy scene verbatim,
// but with an LMOL dump every `every` updates. The dump is read-only and
// inserted IDENTICALLY on both sides of a cross-binary A/B — the fixed
// command schedule stays comparable.
int RunReactEnergySeries(const char* out_dir, int every) {
	namespace fs = std::filesystem;
	if (SimAPI_SetSubstances(RE_SUBSTANCES) == 0 ||
	    SimAPI_SetReactions(RE_RULES) == 0) {
		std::fprintf(stderr, "golden series: catalog setup failed\n");
		return 2;
	}
	SimPhysicsSettings phys{};
	phys.energy = EnergySettings{ 1, 0.5f };
	UniformFillStrategyParameters fill{ RE_TYPE_A, 0.5f, 1.0f, 20260714u };
	const auto gen = createWorldGenSettings(fill);
	SimSettings s{ phys, gen, { 0, 0, 8192 } };
	if (!SimAPI_Initialize(s)) {
		std::fprintf(stderr, "golden series: Initialize failed\n");
		return 2;
	}
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	if (!poll_active_domains(36)) { SimAPI_Shutdown(); return 2; }

	std::error_code ec;
	fs::create_directories(out_dir, ec);
	const int updates = 260;   // == the react_energy GoldenDef count
	for (int i = 0; i < updates; ++i) {
		SimAPI_Update();
		if ((i + 1) % every == 0) {
			cudaDeviceSynchronize();
			char p[512];
			std::snprintf(p, sizeof(p), "%s/upd_%04d.bin", out_dir, i + 1);
			if (SimAPI_DebugDumpMolecules(p, 0) != 1) {
				std::fprintf(stderr, "golden series: dump failed at %d\n", i + 1);
				SimAPI_Shutdown();
				return 2;
			}
		}
	}
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	std::printf("golden series: %d updates dumped every %d -> %s\n",
	            updates, every, out_dir);
	return 0;
}

namespace {

// Run the golden's scene and leave the raw dump bytes in `raw`.
bool run_scenario(const GoldenDef& def, std::vector<char>& raw) {
	const std::string dump = harness::out_path(std::string("golden_") + def.name + ".bin");
	if (def.dump(dump.c_str(), def.updates) != 0) return false;
	if (!read_file(dump, raw) || raw.empty()) {
		std::fprintf(stderr, "golden: dump read failed\n");
		return false;
	}
	return true;
}

}

int RunGoldenRecord(const char* name) {
	const GoldenDef* def = find_golden(name);
	if (def == nullptr) return 2;
	std::vector<char> raw;
	if (!run_scenario(*def, raw)) return 2;
	std::error_code ec;
	std::filesystem::create_directories(goldens_dir(), ec);
	const auto dst = goldens_dir() / (std::string(name) + ".bin.lz4");
	if (!write_compressed(dst, raw)) return 2;
	std::printf("GOLDEN RECORDED: %s (%zu bytes raw) -> %s\n",
	            name, raw.size(), dst.string().c_str());
	std::printf("Regeneration policy: commit this file only with a message that\n"
	            "explains WHY the physics changed.\n");
	return 0;
}

int RunGoldenCheck(const char* name) {
	const GoldenDef* def = find_golden(name);
	if (def == nullptr) return 2;
	std::vector<char> golden_raw;
	if (!read_compressed(goldens_dir() / (std::string(name) + ".bin.lz4"), golden_raw)) return 2;
	std::vector<char> current_raw;
	if (!run_scenario(*def, current_raw)) return 2;

	if (golden_raw.size() == current_raw.size() &&
	    std::memcmp(golden_raw.data(), current_raw.data(), golden_raw.size()) == 0) {
		std::printf("GOLDEN CHECK %s: BIT-EXACT/PASS\n", name);
		return 0;
	}

	// Mismatch: produce the per-array diff report via the LMOL comparator.
	std::printf("golden '%s': byte mismatch (golden %zu bytes, current %zu bytes) — diff report:\n",
	            name, golden_raw.size(), current_raw.size());
	const std::string tmp = harness::out_path(std::string("golden_") + name + "_ref.bin");
	{
		std::ofstream f(tmp, std::ios::binary);
		f.write(golden_raw.data(), static_cast<std::streamsize>(golden_raw.size()));
	}
	const std::string cur = harness::out_path(std::string("golden_") + name + ".bin");
	RunDeterminismCmp(tmp.c_str(), cur.c_str());
	std::printf("GOLDEN CHECK %s: FAIL — a failing check without a commit that\n"
	            "explains the physics change is a REGRESSION (see CLAUDE.md).\n", name);
	return 1;
}
