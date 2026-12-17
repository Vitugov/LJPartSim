#include "openworld_test.h"
#include "harness.h"

#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"

using namespace particle_craft::core::shared;

namespace {

constexpr double DOMAIN_EDGE = 75.0;
constexpr int    ZONE_MIN_DOM = 20;      // zone at [1500 .. 1800) — away from the camera island
constexpr int    ZONE_SIZE = 4;          // 4x4 domains
constexpr double ZONE_LO = ZONE_MIN_DOM * DOMAIN_EDGE;
constexpr double ZONE_HI = (ZONE_MIN_DOM + ZONE_SIZE) * DOMAIN_EDGE;
constexpr float  MOVER_SPEED = 30.0f;    // outward speed (< VELOCITY_LIMIT)
constexpr double MOVER_INSET = 45.0;     // spawn distance from the zone edge (> 37.5 skin band)
constexpr int    MOVERS_PER_SIDE = 35;
constexpr int    BLOB_SIDE = 20;         // 20x20 stationary center blob
// Near the LJ minimum for sigma 3.0 (2^(1/6)*3 = 3.37): a cold cohesive
// crystal, not an exploding one — the blob must not evaporate molecules
// toward the boundary and blur the count assertions.
constexpr double BLOB_SPACING = 3.4;
constexpr int    SKIN_SPAWNS = 12;       // directed skin-band spawn probe

// Single-site inert substance (the boundary test needs no chemistry).
static const char* OPEN_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "Core", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF8800", "size": 3.0 }
  ],
  "molecules": [
    { "name": "M", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF8800", "size": 3.0,
      "sites": [ { "atom": "Core", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

static bool g_ok = true;
static void expect(const char* what, bool cond) {
	std::printf("  %-52s : %s\n", what, cond ? "OK" : "FAIL");
	if (!cond) g_ok = false;
}

// ---- simulation.log scan (the GPU anomaly names are flushed verbatim) ----

static size_t log_size() {
	std::error_code ec;
	const auto sz = std::filesystem::file_size("simulation.log", ec);
	return ec ? 0 : static_cast<size_t>(sz);
}

static int count_in_log_from(size_t offset, const char* needle) {
	std::ifstream f("simulation.log", std::ios::binary);
	if (!f) return 0;
	f.seekg(0, std::ios::end);
	const size_t total = static_cast<size_t>(f.tellg());
	if (total < offset) offset = 0;   // rotation happened — scan everything we have
	f.seekg(static_cast<std::streamoff>(offset));
	std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	int n = 0;
	for (size_t p = text.find(needle); p != std::string::npos; p = text.find(needle, p + 1)) ++n;
	return n;
}

// ---- scene helpers ----

static bool init_world(int open_boundary) {
	if (SimAPI_SetSubstances(OPEN_SUBSTANCES) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::fprintf(stderr, "SetSubstances failed: %s\n", buf);
		return false;
	}
	SimPhysicsSettings phys{};
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 8192, open_boundary } };
	if (!SimAPI_Initialize(s)) return false;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	return true;
}

// Activate the zone and poll (non-ticking) until the active set covers
// camera + zone (same pattern as the reactions scenes).
static bool make_zone() {
	const double z1 = ZONE_LO + 0.5, z2 = ZONE_HI - 0.5;
	const int marked = SimAPI_SetDomainsConstantActive(z1, z1, z2, z2);
	if (marked != ZONE_SIZE * ZONE_SIZE) {
		std::fprintf(stderr, "make_zone: marked %d, expected %d\n", marked, ZONE_SIZE * ZONE_SIZE);
		return false;
	}
	const int want = 36 + ZONE_SIZE * ZONE_SIZE;   // 6x6 camera island + the zone
	for (int i = 0; i < 200; ++i) {
		std::this_thread::sleep_for(std::chrono::milliseconds(25));
		if (SimAPI_DebugDumpMolecules(harness::out_path("openworld_poll.bin").c_str()) == 1) {
			LmolDump d;
			if (load_lmol_dump(harness::out_path("openworld_poll.bin").c_str(), d)
				&& static_cast<int>(d.domains.size()) >= want) {
				return true;
			}
		}
	}
	std::fprintf(stderr, "make_zone: activation did not land\n");
	return false;
}

static long long total_count() {
	if (SimAPI_DebugDumpMolecules(harness::out_path("openworld_count.bin").c_str()) != 1) return -1;
	LmolDump d;
	if (!load_lmol_dump(harness::out_path("openworld_count.bin").c_str(), d)) return -1;
	return static_cast<long long>(d.total_molecules());
}

static void push_req(std::vector<SpawnMoleculeRequest>& v,
                     double x, double y, float vx, float vy) {
	SpawnMoleculeRequest r{};
	r.worldX = x; r.worldY = y;
	r.velocityX = vx; r.velocityY = vy;
	r.orientation = 0.0f; r.angularVelocity = 0.0f;
	r.moleculeTypeId = 0;
	v.push_back(r);
}

// Center blob (stationary) + one line of outward movers per side. EVERY spawn
// stays outside the 37.5-unit skin band (movers at inset 45, t clamped 40 from
// the perpendicular edges) so the closed control accepts the identical scene —
// the host spawn filter silently drops skin requests in the closed world
// (spawn statuses are optimistic enqueue-time values, NOT placement receipts).
static std::vector<SpawnMoleculeRequest> build_scene() {
	std::vector<SpawnMoleculeRequest> reqs;
	const double cx = (ZONE_LO + ZONE_HI) * 0.5;
	const double blob0 = cx - (BLOB_SIDE - 1) * BLOB_SPACING * 0.5;
	for (int iy = 0; iy < BLOB_SIDE; ++iy)
		for (int ix = 0; ix < BLOB_SIDE; ++ix)
			push_req(reqs, blob0 + ix * BLOB_SPACING, blob0 + iy * BLOB_SPACING, 0.0f, 0.0f);

	const double lo = ZONE_LO + 40.0, hi = ZONE_HI - 40.0;
	const double step = (hi - lo) / (MOVERS_PER_SIDE - 1);
	for (int i = 0; i < MOVERS_PER_SIDE; ++i) {
		const double t = lo + i * step;
		push_req(reqs, ZONE_LO + MOVER_INSET, t, -MOVER_SPEED, 0.0f);   // west
		push_req(reqs, ZONE_HI - MOVER_INSET, t, +MOVER_SPEED, 0.0f);   // east
		push_req(reqs, t, ZONE_LO + MOVER_INSET, 0.0f, -MOVER_SPEED);   // south
		push_req(reqs, t, ZONE_HI - MOVER_INSET, 0.0f, +MOVER_SPEED);   // north
	}
	return reqs;
}

static int spawn_scene() {
	auto reqs = build_scene();
	std::vector<SpawnResult> results(reqs.size());
	const int placed = SimAPI_SpawnMolecules(reqs.data(),
		static_cast<int>(reqs.size()), results.data(), 0);
	std::printf("  spawn enqueued %d/%zu\n", placed, reqs.size());
	return placed;
}

// Directed probe of the skin spawn filter: SKIN_SPAWNS stationary molecules
// INSIDE the west skin band. Open world places them; the closed world's
// host-side filter drops them (count delta 0).
static void spawn_skin_band() {
	std::vector<SpawnMoleculeRequest> reqs;
	for (int i = 0; i < SKIN_SPAWNS; ++i)
		push_req(reqs, ZONE_LO + 10.0, ZONE_LO + 60.0 + i * 6.0, 0.0f, 0.0f);
	std::vector<SpawnResult> results(reqs.size());
	SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), results.data(), 0);
}

struct Sample { double t_sec; long long count; };

// Drive make_step until the wall-clock budget (or the update cap) runs out,
// sampling the total count. Returns the samples (>= 2).
static std::vector<Sample> soak(int soak_secs, int updates_cap) {
	std::vector<Sample> samples;
	const auto t0 = std::chrono::steady_clock::now();
	int updates = 0;
	for (;;) {
		for (int i = 0; i < 25; ++i) { SimAPI_Update(); ++updates; }
		const double elapsed = std::chrono::duration<double>(
			std::chrono::steady_clock::now() - t0).count();
		samples.push_back({ elapsed, total_count() });
		if (updates_cap > 0) { if (updates >= updates_cap) break; }
		else if (elapsed >= soak_secs) break;
	}
	std::printf("  soak: %d updates, %.1f s, count %lld -> %lld\n",
		updates, samples.back().t_sec,
		samples.front().count, samples.back().count);
	return samples;
}

// Count must be stable over the trailing window (>= 5 s or >= 100 updates
// back); tolerance 2 — a straggler pair caught mid-exit is fine, a stream of
// leavers is not.
static bool stabilized(const std::vector<Sample>& s, bool capped) {
	if (s.size() < 2) return false;
	const Sample& last = s.back();
	for (size_t i = s.size() - 1; i-- > 0; ) {
		const bool far_enough = capped
			? (s.size() - 1 - i) >= 4                  // 4 samples = 100 updates
			: (last.t_sec - s[i].t_sec) >= 5.0;
		if (far_enough) {
			const long long d = s[i].count - last.count;
			return d >= -2 && d <= 2;
		}
	}
	return false;
}

static bool files_bit_equal(const char* a, const char* b) {
	std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
	if (!fa || !fb) return false;
	std::vector<char> da((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
	std::vector<char> db((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
	return !da.empty() && da == db;
}

static bool settings_json_has_open_flag(const std::string& dir) {
	std::ifstream f(dir + "/settings.json");
	if (!f) return false;
	std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	return text.find("\"openBoundary\": 1") != std::string::npos;
}

// Print every molecule of the zone's west-edge domain column (offset x == 20).
static void probe_dump(const char* tag) {
	if (SimAPI_DebugDumpMolecules(harness::out_path("openworld_probe.bin").c_str()) != 1) { std::printf("%s: dump failed\n", tag); return; }
	LmolDump d;
	if (!load_lmol_dump(harness::out_path("openworld_probe.bin").c_str(), d)) return;
	std::printf("%s: total=%lld |", tag, static_cast<long long>(d.total_molecules()));
	for (const auto& dom : d.domains) {
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			std::printf(" (%d,%d)[%.2f,%.2f]v(%.1f,%.1f)",
				dom.offset.x, dom.offset.y,
				dom.pos[i].x, dom.pos[i].y, dom.vel[i].x, dom.vel[i].y);
		}
	}
	std::printf("\n");
}

static void probe_phase(int open_boundary) {
	std::printf("--- probe: %s ---\n", open_boundary ? "OPEN" : "CLOSED");
	if (!init_world(open_boundary)) { std::printf("probe: init failed\n"); return; }
	if (!make_zone()) { SimAPI_Shutdown(); return; }

	// Three molecules in domain (20,21) [x 1500..1575, y 1575..1650 world]:
	//   A — stationary INSIDE the west skin band (local x 10);
	//   B — mover toward the west edge (local x 45.5);
	//   C — stationary control outside the skin (local x 60).
	std::vector<SpawnMoleculeRequest> reqs;
	push_req(reqs, 1510.0, 1600.0, 0.0f, 0.0f);
	push_req(reqs, 1545.5, 1610.0, -MOVER_SPEED, 0.0f);
	push_req(reqs, 1560.0, 1620.0, 0.0f, 0.0f);
	std::vector<SpawnResult> results(reqs.size());
	const int placed = SimAPI_SpawnMolecules(reqs.data(), 3, results.data(), 0);
	std::printf("probe: placed=%d statuses=%d,%d,%d\n", placed,
		results[0].status, results[1].status, results[2].status);

	probe_dump("after spawn, 0 updates");
	for (int u = 1; u <= 200; ++u) {
		SimAPI_Update();
		if (u <= 3 || u % 25 == 0) {
			char tag[32];
			std::snprintf(tag, sizeof(tag), "update %d", u);
			probe_dump(tag);
		}
	}
	SimAPI_Shutdown();
}

}  // namespace

int RunOpenWorldProbe() {
	probe_phase(1);
	probe_phase(0);
	return 0;
}

int RunOpenWorldTest(int soakSecs, int updatesCap) {
	std::printf("\n=== Open-Boundary World Test (soak %d s%s) ===\n", soakSecs,
		updatesCap > 0 ? ", update-capped" : "");
	g_ok = true;
	const int total_spawned = BLOB_SIDE * BLOB_SIDE + 4 * MOVERS_PER_SIDE;

	// ---------------- Phase A: OPEN world ----------------
	{
		std::printf("--- open world ---\n");
		const size_t log0 = log_size();
		if (!init_world(1)) { std::fprintf(stderr, "open: Initialize failed\n"); return 1; }
		if (!make_zone()) { SimAPI_Shutdown(); return 1; }

		expect("open: scene spawn enqueued", spawn_scene() == total_spawned);
		for (int i = 0; i < 3; ++i) SimAPI_Update();
		const long long initial = total_count();
		expect("open: initial count == spawned", initial == total_spawned);

		// No skin in the open world: skin-band spawns must LAND.
		spawn_skin_band();
		for (int i = 0; i < 3; ++i) SimAPI_Update();
		const long long with_skin = total_count();
		expect("open: skin-band spawns landed (no skin filter)",
			with_skin == initial + SKIN_SPAWNS);

		const auto samples = soak(soakSecs, updatesCap);
		const long long final_count = samples.back().count;
		expect("open: movers vanished (count decreased)", final_count < with_skin);
		expect("open: most movers gone",
			with_skin - final_count >= 4 * MOVERS_PER_SIDE - 20);
		expect("open: count stabilized", stabilized(samples, updatesCap > 0));

		// Save/Load round-trip of the mode flag + post-load vanish behavior.
		const std::string save_dir = harness::out_path("openworld_save");
		{
			std::error_code ec;
			std::filesystem::remove_all(save_dir, ec);
		}
		expect("open: Save accepted", SimAPI_Save(save_dir.c_str()) == 1);
		while (SimAPI_SaveInProgress()) std::this_thread::sleep_for(std::chrono::milliseconds(25));
		expect("open: settings.json carries openBoundary=1", settings_json_has_open_flag(save_dir));

		expect("open: Load succeeded", SimAPI_Load(save_dir.c_str()) == 1);
		SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
		if (!make_zone()) { SimAPI_Shutdown(); return 1; }
		const long long loaded = total_count();
		expect("open: loaded count == pre-save count", loaded == final_count);

		// Fresh movers on the loaded instance must still vanish.
		{
			std::vector<SpawnMoleculeRequest> reqs;
			for (int i = 0; i < 40; ++i)
				push_req(reqs, ZONE_LO + MOVER_INSET, ZONE_LO + 45.0 + i * 5.2, -MOVER_SPEED, 0.0f);
			std::vector<SpawnResult> results(reqs.size());
			SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), results.data(), 0);
			long long now = -1;
			const int budget = (updatesCap > 0) ? updatesCap : 2000;
			for (int u = 0; u < budget; u += 25) {
				for (int i = 0; i < 25; ++i) SimAPI_Update();
				now = total_count();
				if (now <= loaded) break;
			}
			expect("open: post-load movers vanished", now <= loaded);
		}

		SimAPI_Shutdown();
		expect("open: no MOL_LEAVE_NO_RECEIVER in log",
			count_in_log_from(log0, "MOL_LEAVE_NO_RECEIVER") == 0);
		expect("open: no CAP_OVERFLOW_LEAVE_LIST in log",
			count_in_log_from(log0, "CAP_OVERFLOW_LEAVE_LIST") == 0);
		cudaError_t err = cudaGetLastError();
		expect("open: no CUDA error", err == cudaSuccess);
	}

	// ---------------- Phase B: CLOSED control ----------------
	{
		std::printf("--- closed control (same scene) ---\n");
		const size_t log0 = log_size();
		if (!init_world(0)) { std::fprintf(stderr, "closed: Initialize failed\n"); return 1; }
		if (!make_zone()) { SimAPI_Shutdown(); return 1; }

		expect("closed: scene spawn enqueued", spawn_scene() == total_spawned);
		for (int i = 0; i < 3; ++i) SimAPI_Update();
		const long long initial = total_count();
		expect("closed: initial count == spawned (scene is outside the skin)",
			initial == total_spawned);

		// The host spawn filter must silently drop skin-band requests.
		spawn_skin_band();
		for (int i = 0; i < 3; ++i) SimAPI_Update();
		expect("closed: skin-band spawns rejected by the filter",
			total_count() == initial);

		const int closed_secs = (soakSecs < 30) ? soakSecs : 30;
		const int closed_cap = (updatesCap > 0) ? updatesCap / 2 : 0;
		const auto samples = soak(closed_secs, closed_cap);
		expect("closed: count constant (movers froze in the skin)",
			samples.back().count == initial);

		// In-process LJ self-variance gate (default mode unchanged + still
		// deterministic): one prep, two dumps, bit-exact.
		SimAPI_DebugPrepareLJ();
		expect("closed: self-variance dump A", SimAPI_DebugRunLJAndDump(harness::out_path("openworld_sv_a.bin").c_str()) == 1);
		expect("closed: self-variance dump B", SimAPI_DebugRunLJAndDump(harness::out_path("openworld_sv_b.bin").c_str()) == 1);
		expect("closed: LJ self-variance bit-exact",
			files_bit_equal(harness::out_path("openworld_sv_a.bin").c_str(), harness::out_path("openworld_sv_b.bin").c_str()));

		SimAPI_Shutdown();
		expect("closed: no MOL_LEAVE_NO_RECEIVER in log",
			count_in_log_from(log0, "MOL_LEAVE_NO_RECEIVER") == 0);
		expect("closed: no CAP_OVERFLOW_LEAVE_LIST in log",
			count_in_log_from(log0, "CAP_OVERFLOW_LEAVE_LIST") == 0);
		cudaError_t err = cudaGetLastError();
		expect("closed: no CUDA error", err == cudaSuccess);
	}

	std::printf("  RESULT: %s\n", g_ok ? "PASS" : "FAIL");
	return g_ok ? 0 : 1;
}
