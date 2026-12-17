// ============================================================================
// zones_test.cu — the feed / sink zones gates (docs/feed_sink_zones_plan.md).
//
// A feed zone tops listed species up to a target density by giving birth to
// molecules at admissible positions; a sink zone removes listed species down
// to a floor. Instrument first, load second:
//   A — the reject matrix (API surface + owner side) and the registry calls;
//   B — fill: the EXACT birth-clearance invariant (every newborn clears every
//       other site by R_EQ*sigma_ij, checked on the dump of the birth update
//       itself, for a sticky eps = 40 species at a dense setting), the target
//       is reached and the newborn gas is not heated by birth;
//   C — mixture: two species at 1:1 and 1:3 hold their ratio;
//   D — velocity: the newborns' mean velocity is the zone vector, the spread
//       is the thermal speed (the birth update's dump = the generator itself);
//   E — throughput of a directed stream: births per update inside the
//       kinematic bracket [n*v*h, 2*n*v*h], the position inside it reported
//       as a number (strip and deep zone feeding a FREE stream);
//   F — steady flow: feed + sink, the EXACT integer ledger
//       born - removed == N(end) - N(start), and stationary counts;
//   G — sink: species filter, "everything", the floor (statistical), a bonded
//       body crossing the rect survives while loose matter of the SAME
//       species is removed, no zombie half-records;
//   H — placement: a zone in the frozen skin feeds nothing, a zone astride it
//       feeds only outside, a layer-1 zone feeds layer 1 only, a sink never
//       removes a frozen-skin molecule, a full pool
//       drops births loudly (droppedCapacity) and nothing crashes;
//   I — bond + energy world: births carry tags, are unbonded, e_int == the
//       requested buffer temperature exactly and stays put (no phantom melt
//       credit from the computed anchor);
//   J — pause invariance, K — determinism x2, L — save/load mid-run,
//   M — dormancy: a world whose zones never work is byte-identical to a world
//       that never heard of zones.
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "common/scenario_utils.h"
#include "core/configs/domains_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/simulation_core_config.h"
#include "core/configs/zones_config.h"
#include "scenarios/zones_test.h"

using namespace particle_craft::core::shared;
namespace domcfg = particle_craft::core::config::domains;
namespace zcfg = particle_craft::core::config::zones;
namespace basecfg = particle_craft::core::config::base;

namespace zones_test {

// ---------------------------------------------------------------------------
// Catalog. Light gases A / B, a STICKY species (eps = 40 — the lesson-2.1
// tripwire), a two-site molecule (the multi-site feed reject) and a bondable
// brick with a melt window far above every temperature here (a solid).
// ---------------------------------------------------------------------------
constexpr int TYPE_A = 0;
constexpr int TYPE_B = 1;
constexpr int TYPE_STICKY = 2;
constexpr int TYPE_PAIR = 3;
constexpr int TYPE_BRICK = 4;
constexpr double SIGMA[5] = { 3.0, 3.4, 3.2, 3.0, 3.9 };
constexpr double MASS_STICKY = 16.0;
constexpr double EPS_STICKY = 40.0;

const char* SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "ACore", "mass": 4.0,  "sigma": 3.0, "epsilon": 20.0, "color": "8888FF", "size": 3.0 },
    { "name": "BCore", "mass": 8.0,  "sigma": 3.4, "epsilon": 20.0, "color": "88FF88", "size": 3.4 },
    { "name": "SCore", "mass": 16.0, "sigma": 3.2, "epsilon": 40.0, "color": "FF8888", "size": 3.2 },
    { "name": "KCore", "mass": 48.0, "sigma": 3.9, "epsilon": 40.0, "color": "FFFF00", "size": 3.9,
      "bond": { "eps_B": 16000.0, "alpha_bar": 6.0 } }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "8888FF", "size": 3.0,
      "sites": [ { "atom": "ACore", "x": 0.0, "y": 0.0 } ] },
    { "name": "B", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "88FF88", "size": 3.4,
      "sites": [ { "atom": "BCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "Sticky", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF8888", "size": 3.2,
      "sites": [ { "atom": "SCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "Pair", "momentOfInertia": 20.0, "bondable": false, "c": 1, "color": "FFFFFF", "size": 6.0,
      "sites": [ { "atom": "ACore", "x": -1.5, "y": 0.0 },
                 { "atom": "ACore", "x":  1.5, "y": 0.0 } ] },
    { "name": "Brick", "momentOfInertia": 0.0, "bondable": true, "c": 10, "color": "FFFF00", "size": 3.9,
      "melt_window": { "T_lo": 1000.0, "T_hi": 1500.0 },
      "sites": [ { "atom": "KCore", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

constexpr double R_EQ = 1.122462048;
// The camera (300 x 300 around (75, 75)) activates 4x4 domains, [-75, 225)^2;
// the frozen skin eats the outer 37.5 of the open sides, so the live world is
// [-37.5, 187.5)^2 and every scene around (75, 75) is far from the skin.
constexpr int    ACTIVE_DOMAINS = 16;
constexpr double LIVE_LO = -37.5;
constexpr double DT_UPDATE = static_cast<double>(basecfg::TIME_STEP) * basecfg::NARROW_PHASE_ITERATIONS;

// ---------------------------------------------------------------------------
// Plumbing
// ---------------------------------------------------------------------------

static void print_last_error(const char* what)
{
	char buf[512] = {};
	SimAPI_GetLastError(buf, sizeof(buf));
	std::printf("  %s failed: %s\n", what, buf);
}

static bool register_snapshot_only()
{
	UnityRenderSettings render{};
	SimVisualSettings vis{ 2.0f, 8192, 1 };
	return SimAPI_RegisterUnityRender(render, vis);
}

static void run_updates(int n)
{
	for (int i = 0; i < n; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
}

// One update with the device drained after it: the zone statistics copy the
// update enqueued is complete, so the next GetZones reads THIS update's
// exact totals (two of these in a row make it independent of what was in
// flight before).
static void run_updates_exact(int n)
{
	for (int i = 0; i < n; ++i) { SimAPI_Update(); cudaDeviceSynchronize(); }
}

struct WorldOpts {
	bool energy = false;
	float beta = 0.0f;
	bool bond = false;
	bool two_layers = true;
};

static bool init_world(const WorldOpts& o = WorldOpts{})
{
	if (SimAPI_SetSubstances(SUBSTANCES) == 0) { print_last_error("SetSubstances"); return false; }
	if (SimAPI_SetReactions(nullptr) == 0) { print_last_error("SetReactions"); return false; }
	SimPhysicsSettings phys{};
	phys.energy.enabled = o.energy ? 1 : 0;
	phys.energy.exchangeBeta = o.beta;
	phys.bond.enabled = o.bond ? 1 : 0;
	phys.bond.formation = 0;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, o.two_layers ? 1 : 0, 512, 0 } };
	if (!SimAPI_Initialize(s)) { std::printf("  Initialize failed\n"); return false; }
	if (!register_snapshot_only()) {
		std::printf("  RegisterUnityRender (snapshot-only) failed\n");
		SimAPI_Shutdown();
		return false;
	}
	return true;
}

// Activation WITHOUT ticks (the saveloadeq precedent): no update may run
// before the scene is built, or the zone clock would start race-dependent.
static bool activate_world()
{
	SimAPI_UpdateCamera(75.0, 75.0, 300.0, 300.0);
	if (!activate_zone_no_tick(0, 2, 4)) return false;
	// The whole camera set must be resident before the scene is built: the
	// zones' active areas and the frozen skin are functions of it.
	const std::string path = harness::out_path("zones_activate.bin");
	for (int i = 0; i < 400; ++i) {
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(path.c_str(), 0) == 1 && load_lmol_dump(path.c_str(), d)
			&& static_cast<int>(d.domains.size()) >= ACTIVE_DOMAINS) return true;
		SimAPI_UpdateCamera(75.0, 75.0, 300.0, 300.0);
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	std::printf("  the active set never reached %d domains\n", ACTIVE_DOMAINS);
	return false;
}

static bool start(const WorldOpts& o = WorldOpts{})
{
	if (!init_world(o)) return false;
	if (!activate_world()) { std::printf("  activation failed\n"); SimAPI_Shutdown(); return false; }
	return true;
}

// ---- molecule dumps --------------------------------------------------------

struct Mol {
	double x, y;
	float vx, vy;
	uint16_t type;
	uint16_t tracked;
	uint8_t  lambda;
	uint32_t e_int;
};

static bool dump_mols(const std::string& tag, std::vector<Mol>& out, int layer = 0)
{
	const std::string path = harness::out_path("zones_" + tag + ".bin");
	if (SimAPI_DebugDumpMolecules(path.c_str(), layer) != 1) {
		std::printf("  DebugDumpMolecules(%s) failed\n", tag.c_str());
		return false;
	}
	LmolDump d;
	if (!load_lmol_dump(path.c_str(), d)) return false;
	out.clear();
	for (const LmolDomain& dom : d.domains) {
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			out.push_back(Mol{
				dom.offset.x * static_cast<double>(domcfg::WIDTH) + dom.pos[i].x,
				dom.offset.y * static_cast<double>(domcfg::HEIGHT) + dom.pos[i].y,
				dom.vel[i].x, dom.vel[i].y,
				static_cast<uint16_t>(dom.type[i] & 0x7FFF),
				dom.tracked[i], dom.lambda_raw[i], dom.e_int[i] });
		}
	}
	return true;
}

struct Rect { double x1, y1, x2, y2; };

static bool inside(const Mol& m, const Rect& r)
{
	return m.x >= r.x1 && m.x < r.x2 && m.y >= r.y1 && m.y < r.y2;
}

static int count_in(const std::vector<Mol>& mols, const Rect& r, int type = -1)
{
	int n = 0;
	for (const Mol& m : mols) if (inside(m, r) && (type < 0 || m.type == type)) ++n;
	return n;
}

static int count_type(const std::vector<Mol>& mols, int type)
{
	int n = 0;
	for (const Mol& m : mols) if (m.type == type) ++n;
	return n;
}

// ---- zone helpers ----------------------------------------------------------

static int add_feed(const Rect& r, int layer, const std::vector<ZoneEntry>& e,
                    float vx, float vy, float thermal, float buffer_t, int period)
{
	return SimAPI_AddFeedZone(r.x1, r.y1, r.x2, r.y2, layer, e.data(), static_cast<int>(e.size()),
		vx, vy, thermal, buffer_t, period);
}

static int add_sink(const Rect& r, int layer, const std::vector<ZoneEntry>& e, int period)
{
	return SimAPI_AddSinkZone(r.x1, r.y1, r.x2, r.y2, layer,
		e.empty() ? nullptr : e.data(), static_cast<int>(e.size()), period);
}

static bool zone_info(int id, ZoneInfo& out)
{
	ZoneInfo buf[2 * zcfg::MAX_ZONES_PER_LAYER];
	const int n = SimAPI_GetZones(buf, 2 * zcfg::MAX_ZONES_PER_LAYER);
	for (int i = 0; i < n; ++i) if (buf[i].id == id) { out = buf[i]; return true; }
	return false;
}

// ---- file helpers ----------------------------------------------------------

static bool read_file(const std::string& path, std::vector<char>& out)
{
	std::ifstream f(path, std::ios::binary);
	if (!f) return false;
	out.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
	return true;
}

static bool files_identical(const std::string& a, const std::string& b, const char* what)
{
	std::vector<char> da, db;
	if (!read_file(a, da) || !read_file(b, db)) { std::printf("  %s: read failed\n", what); return false; }
	size_t diff = 0;
	const size_t n = std::min(da.size(), db.size());
	for (size_t i = 0; i < n; ++i) if (da[i] != db[i]) ++diff;
	diff += (da.size() > db.size() ? da.size() - db.size() : db.size() - da.size());
	std::printf("  %s: %zu B vs %zu B, %zu bytes differ -> %s\n", what, da.size(), db.size(),
		diff, diff == 0 ? "BIT-EXACT" : "DIVERGED");
	return diff == 0;
}

static bool dump_content(const std::string& tag, int layers = 2)
{
	for (int L = 0; L < layers; ++L) {
		const std::string path = harness::out_path("zones_" + tag + "_L" + std::to_string(L) + ".bin");
		if (SimAPI_DebugDumpContent(path.c_str(), L) != 1) {
			std::printf("  DebugDumpContent(%s, %d) failed\n", tag.c_str(), L);
			return false;
		}
	}
	return true;
}

static bool content_identical(const std::string& tag_a, const std::string& tag_b, const char* what,
                              int layers = 2)
{
	bool ok = true;
	for (int L = 0; L < layers; ++L) {
		const std::string a = harness::out_path("zones_" + tag_a + "_L" + std::to_string(L) + ".bin");
		const std::string b = harness::out_path("zones_" + tag_b + "_L" + std::to_string(L) + ".bin");
		const std::string w = std::string(what) + " L" + std::to_string(L);
		ok &= files_identical(a, b, w.c_str());
	}
	return ok;
}

// A static grid of `type` (zero velocity) covering `r` with `step` spacing.
static int spawn_grid(const Rect& r, double step, int type, int layer = 0, bool auto_bonds = false)
{
	std::vector<SpawnMoleculeRequest> reqs;
	for (double y = r.y1 + 0.5 * step; y < r.y2; y += step)
		for (double x = r.x1 + 0.5 * step; x < r.x2; x += step) {
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = type;
			q.worldX = x;
			q.worldY = y;
			reqs.push_back(q);
		}
	std::vector<SpawnResult> res(reqs.size());
	const int spawned = SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
		res.data(), layer, nullptr, 0, auto_bonds ? 1 : 0);
	return spawned == static_cast<int>(reqs.size()) ? spawned : -1;
}

// ---------------------------------------------------------------------------
// A — reject matrix + the registry calls
// ---------------------------------------------------------------------------
static bool leg_rejects()
{
	SECTION("A: reject matrix");
	bool ok = true;
	if (!CHECK(start(), "world started")) return false;
	const Rect r{ 50.0, 50.0, 70.0, 70.0 };
	const std::vector<ZoneEntry> a{ { TYPE_A, 0.01f } };
	const float nan = std::numeric_limits<float>::quiet_NaN();

	ok &= CHECK(add_feed(r, 5, a, 0, 0, 1, 0, 1) == 0, "A: bad layer rejected");
	ok &= CHECK(add_feed({ 70, 50, 50, 70 }, 0, a, 0, 0, 1, 0, 1) == 0, "A: inverted rect rejected");
	ok &= CHECK(add_feed({ 50, 50, 50, 70 }, 0, a, 0, 0, 1, 0, 1) == 0, "A: empty rect rejected");
	ok &= CHECK(add_feed({ 0, 0, 5000, 10 }, 0, a, 0, 0, 1, 0, 1) == 0, "A: oversized rect rejected");
	ok &= CHECK(add_feed({ 50, 50, static_cast<double>(nan), 70 }, 0, a, 0, 0, 1, 0, 1) == 0,
		"A: non-finite rect rejected");
	ok &= CHECK(add_feed(r, 0, a, 0, 0, 1, 0, 0) == 0, "A: period 0 rejected");
	ok &= CHECK(add_feed(r, 0, { { TYPE_A, -0.01f } }, 0, 0, 1, 0, 1) == 0, "A: negative density rejected");
	ok &= CHECK(add_feed(r, 0, { { TYPE_A, nan } }, 0, 0, 1, 0, 1) == 0, "A: NaN density rejected");
	ok &= CHECK(add_feed(r, 0, {}, 0, 0, 1, 0, 1) == 0, "A: a feed zone without entries rejected");
	ok &= CHECK(add_feed(r, 0, std::vector<ZoneEntry>(9, ZoneEntry{ TYPE_A, 0.001f }), 0, 0, 1, 0, 1) == 0,
		"A: 9 entries rejected");
	ok &= CHECK(add_feed(r, 0, { { 99, 0.01f } }, 0, 0, 1, 0, 1) == 0, "A: unknown type rejected");
	ok &= CHECK(add_feed(r, 0, { { TYPE_A, 0.01f }, { TYPE_A, 0.01f } }, 0, 0, 1, 0, 1) == 0,
		"A: duplicated type rejected");
	ok &= CHECK(add_feed(r, 0, { { TYPE_PAIR, 0.01f } }, 0, 0, 1, 0, 1) == 0,
		"A: a multi-site feed type rejected");
	ok &= CHECK(add_feed(r, 0, { { TYPE_A, 0.2f }, { TYPE_B, 0.2f } }, 0, 0, 1, 0, 1) == 0,
		"A: summed density above the per-area limit rejected");
	ok &= CHECK(add_feed(r, 0, a, nan, 0, 1, 0, 1) == 0, "A: non-finite velocity rejected");
	ok &= CHECK(add_feed(r, 0, a, 1.0e6f, 0, 1, 0, 1) == 0, "A: velocity above the engine limit rejected");
	ok &= CHECK(add_feed(r, 0, a, 0, 0, -1.0f, 0, 1) == 0, "A: negative thermal speed rejected");
	ok &= CHECK(add_feed(r, 0, a, 0, 0, 1, 5.0f, 1) == 0,
		"A: bufferTemperature != 0 without energy buffers rejected");
	ok &= CHECK(SimAPI_AddFeedZone(50, 50, 70, 70, 0, nullptr, 1, 0, 0, 1, 0, 1) == 0,
		"A: null entries rejected");
	ok &= CHECK(add_sink(r, 0, { { 99, 0.0f } }, 1) == 0, "A: sink with an unknown type rejected");
	ok &= CHECK(SimAPI_SetZoneEntries(12345, a.data(), 1) == 0, "A: SetZoneEntries on an unknown id rejected");
	ok &= CHECK(SimAPI_SetZoneEnabled(12345, 0) == 0, "A: SetZoneEnabled on an unknown id rejected");
	ok &= CHECK(SimAPI_RemoveZone(12345) == 0, "A: RemoveZone on an unknown id rejected");

	// The overlap rule: two feed zones sharing an area sum their densities.
	const int f1 = add_feed(r, 0, { { TYPE_A, 0.2f } }, 0, 0, 1, 0, 1);
	ok &= CHECK(f1 > 0, "A: a valid feed zone accepted");
	ok &= CHECK(add_feed({ 60, 60, 80, 80 }, 0, { { TYPE_B, 0.2f } }, 0, 0, 1, 0, 1) == 0,
		"A: an overlapping feed zone pushing the sum above the limit rejected");
	ok &= CHECK(add_feed({ 80, 80, 100, 100 }, 0, { { TYPE_B, 0.2f } }, 0, 0, 1, 0, 1) > 0,
		"A: the same zone on a disjoint area accepted");
	ok &= CHECK(SimAPI_SetZoneEntries(f1, std::vector<ZoneEntry>{ { TYPE_A, 0.5f } }.data(), 1) == 0,
		"A: retune above the limit rejected");
	ok &= CHECK(SimAPI_SetZoneEntries(f1, std::vector<ZoneEntry>{ { TYPE_A, 0.05f }, { TYPE_B, 0.01f } }.data(), 2) == 1,
		"A: a valid retune accepted");
	ZoneEntryInfo einfo[zcfg::MAX_ENTRIES];
	ok &= CHECK(SimAPI_GetZoneEntries(f1, einfo, zcfg::MAX_ENTRIES) == 2
		&& einfo[0].moleculeTypeId == TYPE_A && einfo[1].moleculeTypeId == TYPE_B,
		"A: GetZoneEntries returns the retuned list");
	ok &= CHECK(SimAPI_SetZoneEnabled(f1, 0) == 1 && SimAPI_SetZoneEnabled(f1, 1) == 1, "A: the valve accepted");
	ZoneInfo info{};
	ok &= CHECK(zone_info(f1, info) && info.kind == 1 && info.layer == 0 && info.entryCount == 2
		&& info.x1 == 50.0 && info.y2 == 70.0, "A: GetZones reports the zone");
	ok &= CHECK(SimAPI_RemoveZone(f1) == 1 && !zone_info(f1, info), "A: RemoveZone removes it");
	ok &= CHECK(SimAPI_ClearZones() == 1, "A: ClearZones removes the remaining zone");

	// The registry budget: 32 sink zones per layer, the 33rd is refused; the
	// other layer has its own budget.
	int accepted = 0;
	for (int i = 0; i < zcfg::MAX_ZONES_PER_LAYER; ++i) accepted += (add_sink(r, 0, {}, 1) > 0) ? 1 : 0;
	ok &= CHECK(accepted == zcfg::MAX_ZONES_PER_LAYER, "A: 32 zones on a layer accepted");
	ok &= CHECK(add_sink(r, 0, {}, 1) == 0, "A: the 33rd zone on the layer rejected");
	ok &= CHECK(add_sink(r, 1, {}, 1) > 0, "A: the other layer has its own budget");
	ok &= CHECK(SimAPI_ClearZones() == zcfg::MAX_ZONES_PER_LAYER + 1, "A: ClearZones reports the count");
	SimAPI_Shutdown();

	// One-layer world: layer 1 does not exist.
	WorldOpts one; one.two_layers = false;
	if (!CHECK(start(one), "world started")) return false;
	ok &= CHECK(add_feed(r, 1, a, 0, 0, 1, 0, 1) == 0, "A: layer 1 rejected in a one-layer world");
	ok &= CHECK(add_feed(r, 0, a, 0, 0, 1, 0, 1) > 0, "A: layer 0 accepted in a one-layer world");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// B — fill: the exact clearance invariant, the target, no birth heating
// ---------------------------------------------------------------------------
// B1 identifies the newborns of an update by their velocity: the zone has no
// thermal part, so a newborn's velocity in the dump of its birth update is
// EXACTLY the zone vector (nothing integrated it yet). An older molecule
// keeps those exact bits only while it has never felt a force — i.e. it has
// been farther than the cut radius from everything, so a mis-identified old
// molecule can neither produce a false failure nor hide a real one.
static bool leg_fill()
{
	SECTION("B: fill + birth clearance (sticky, eps = 40)");
	bool ok = true;
	const Rect zone{ 45.0, 45.0, 105.0, 105.0 };          // 3600 units^2
	const float density = 0.045f;                          // ~83% of the RSA jamming density for this clearance
	const int target = static_cast<int>(density * 3600.0f + 0.5f);
	std::vector<Mol> mols;

	// ---- B1: the exact invariant ------------------------------------------
	if (!CHECK(start(), "world started")) return false;
	const float bvx = 0.0625f, bvy = -0.03125f;
	int id = add_feed(zone, 0, { { TYPE_STICKY, density } }, bvx, bvy, 0.0f, 0.0f, 1);
	ok &= CHECK(id > 0, "B: feed zone accepted");
	const double lim = R_EQ * SIGMA[TYPE_STICKY];
	double worst = 1.0e30;
	int newborn_total = 0;
	for (int step = 0; step < 30; ++step) {
		run_updates(1);
		if (!dump_mols("fill", mols)) { SimAPI_Shutdown(); return false; }
		for (size_t i = 0; i < mols.size(); ++i) {
			if (mols[i].vx != bvx || mols[i].vy != bvy) continue;   // not born this update
			++newborn_total;
			for (size_t j = 0; j < mols.size(); ++j) {
				if (j == i) continue;
				const double dx = mols[i].x - mols[j].x, dy = mols[i].y - mols[j].y;
				worst = std::min(worst, std::sqrt(dx * dx + dy * dy));
			}
		}
	}
	run_updates_exact(2);
	ZoneInfo info{};
	ok &= CHECK(zone_info(id, info), "B: GetZones finds the zone");
	std::printf("  born %.0f (identified at birth: %d) over 32 evaluations; closest approach at birth %.5f (limit %.5f)\n",
		info.bornTotal, newborn_total, worst, lim);
	ok &= CHECK(newborn_total >= static_cast<int>(0.9 * target), "B: the newborns were identified");
	ok &= CHECK(worst >= lim * (1.0 - 1.0e-5),
		"B: EVERY newborn clears every other molecule by R_EQ*sigma at its birth update");
	if (!dump_mols("fill_total", mols)) { SimAPI_Shutdown(); return false; }
	ok &= CHECK(static_cast<long long>(info.bornTotal) == static_cast<long long>(mols.size()),
		"B: bornTotal == the molecules in the world (exact)");
	ok &= CHECK(std::fabs(info.activeArea - 3600.0f) < 0.5f, "B: activeArea == the rect area (all live)");
	SimAPI_Shutdown();

	// ---- B2: the target is reached and birth does not heat -----------------
	if (!CHECK(start(), "world started")) return false;
	const float thermal = 3.0f;                            // KE0 = m*v^2/2 = 72
	id = add_feed(zone, 0, { { TYPE_STICKY, density } }, 0.0f, 0.0f, thermal, 0.0f, 1);
	ok &= CHECK(id > 0, "B: thermal feed zone accepted");
	run_updates(30);
	if (!dump_mols("fill_hot", mols)) { SimAPI_Shutdown(); return false; }
	const int in_zone = count_in(mols, zone, TYPE_STICKY);
	std::printf("  target %d, in the rect after 30 updates %d\n", target, in_zone);
	ok &= CHECK(in_zone >= static_cast<int>(0.9 * target) && in_zone <= target + 1,
		"B: the target density is reached (within 10%)");
	// Mean KE per molecule vs the configured level. The failure this guards
	// against is the LJ wall (~265 per birth 0.9 sigma from an eps = 40
	// neighbour; the prototype reached KE ~ 4000, and THIS stand measured 292
	// when births still rode an intro-lambda ramp). A birth at >= r_eq can at
	// most fall into wells of depth eps per neighbour.
	run_updates(200);
	if (!dump_mols("fill_late", mols)) { SimAPI_Shutdown(); return false; }
	double ke = 0.0;
	for (const Mol& m : mols) ke += 0.5 * MASS_STICKY * (m.vx * m.vx + m.vy * m.vy);
	ke /= static_cast<double>(std::max<size_t>(mols.size(), 1));
	const double ke0 = 0.5 * MASS_STICKY * thermal * thermal;
	std::printf("  mean KE per molecule after 230 updates of feeding: %.1f (configured %.1f, eps %.0f)\n",
		ke, ke0, EPS_STICKY);
	ok &= CHECK(ke > 0.5 * ke0 && ke < ke0 + EPS_STICKY,
		"B: the newborn gas is not heated by birth (KE within one well depth of the configured level)");
	run_updates_exact(2);
	ok &= CHECK(zone_info(id, info), "B: telemetry read");
	std::printf("  telemetry: born %.0f, lastCount %d, lastDeficit %d\n",
		info.bornTotal, info.lastCount, info.lastDeficit);
	ok &= CHECK(info.lastCount >= static_cast<int>(0.9 * target), "B: the census reaches the host");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// C — mixture
// ---------------------------------------------------------------------------
static bool mixture_case(float dens_a, float dens_b, const char* name)
{
	bool ok = true;
	if (!CHECK(start(), "world started")) return false;
	const Rect zone{ 45.0, 45.0, 105.0, 105.0 };
	const int id = add_feed(zone, 0, { { TYPE_A, dens_a }, { TYPE_B, dens_b } }, 0, 0, 1.5f, 0, 1);
	ok &= CHECK(id > 0, "C: mixture zone accepted");
	run_updates(60);
	std::vector<Mol> mols;
	if (!dump_mols("mix", mols)) { SimAPI_Shutdown(); return false; }
	const int na = count_in(mols, zone, TYPE_A), nb = count_in(mols, zone, TYPE_B);
	const int ta = static_cast<int>(dens_a * 3600.0f + 0.5f), tb = static_cast<int>(dens_b * 3600.0f + 0.5f);
	std::printf("  %s: A %d (target %d), B %d (target %d)\n", name, na, ta, nb, tb);
	ok &= CHECK(na >= static_cast<int>(0.9 * ta) && na <= ta + 1, "C: species A at its target (within 10%)");
	ok &= CHECK(nb >= static_cast<int>(0.9 * tb) && nb <= tb + 1, "C: species B at its target (within 10%)");
	const double ratio = static_cast<double>(nb) / std::max(na, 1);
	const double want = static_cast<double>(dens_b) / dens_a;
	ok &= CHECK(std::fabs(ratio - want) < 0.15 * want, "C: the mixture holds its ratio (within 15%)");
	run_updates_exact(2);
	ZoneEntryInfo e[zcfg::MAX_ENTRIES];
	ok &= CHECK(SimAPI_GetZoneEntries(id, e, zcfg::MAX_ENTRIES) == 2
		&& e[0].lastCount >= static_cast<int>(0.9 * ta) && e[1].lastCount >= static_cast<int>(0.9 * tb),
		"C: the per-entry census reaches the host");
	SimAPI_Shutdown();
	return ok;
}

static bool leg_mixture()
{
	SECTION("C: mixture");
	bool ok = true;
	ok &= mixture_case(0.015f, 0.015f, "1:1");
	ok &= mixture_case(0.008f, 0.024f, "1:3");
	return ok;
}

// ---------------------------------------------------------------------------
// D — velocity: the dump of the birth update is the generator itself
// ---------------------------------------------------------------------------
static bool leg_velocity()
{
	SECTION("D: velocity");
	bool ok = true;
	if (!CHECK(start(), "world started")) return false;
	const float vx = 1.5f, vy = -0.75f, thermal = 0.5f;
	// Several disjoint zones = several independent 64-candidate draws.
	int ids = 0;
	for (int i = 0; i < 4; ++i) {
		const Rect zone{ 42.0 + 17.0 * i, 45.0, 57.0 + 17.0 * i, 105.0 };
		ids += (add_feed(zone, 0, { { TYPE_A, 0.05f } }, vx, vy, thermal, 0, 1) > 0) ? 1 : 0;
	}
	ok &= CHECK(ids == 4, "D: four zones accepted");
	run_updates(1);
	std::vector<Mol> mols;
	if (!dump_mols("vel", mols)) { SimAPI_Shutdown(); return false; }
	const int n = static_cast<int>(mols.size());
	double mx = 0.0, my = 0.0;
	for (const Mol& m : mols) { mx += m.vx; my += m.vy; }
	mx /= std::max(n, 1); my /= std::max(n, 1);
	double var = 0.0;
	for (const Mol& m : mols) var += (m.vx - vx) * (m.vx - vx) + (m.vy - vy) * (m.vy - vy);
	const double rms = std::sqrt(var / std::max(n, 1));
	// Per-component sigma of the thermal part = thermal / sqrt(2); the mean
	// of n draws is within 4 sigma / sqrt(n).
	const double tol = 4.0 * (thermal / std::sqrt(2.0)) / std::sqrt(static_cast<double>(std::max(n, 1)));
	std::printf("  %d newborns: mean velocity (%.4f, %.4f), want (%.2f, %.2f) +- %.3f; thermal rms %.4f, want %.2f\n",
		n, mx, my, vx, vy, tol, rms, thermal);
	ok &= CHECK(n >= 100, "D: enough newborns for the statistic");
	ok &= CHECK(std::fabs(mx - vx) < tol && std::fabs(my - vy) < tol,
		"D: the mean velocity of the newborns equals the zone vector");
	ok &= CHECK(std::fabs(rms - thermal) < 0.15 * thermal, "D: the spread equals the thermal speed (within 15%)");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// E — throughput of a directed stream
// ---------------------------------------------------------------------------
// A stream born with velocity +x, a sink far on the right. In steady state a
// zone gives birth to exactly what leaves its rect: R = N / tau, N = the count
// the zone holds, tau = the mean residence. Every molecule leaves through the
// right edge at speed v, so tau lies between w / (2 v) (births uniform over
// the width) and w / v (every birth at the entry edge), i.e.
//     n*v*h  <=  R  <=  2*n*v*h        for N = n*w*h.
// The kinetic estimate n*v*h of the brief is the LOWER bound: a uniformly fed
// strip has a density that rises towards its exit. Where R lands inside the
// bracket depends on the clearance rule (occupied sites push births towards
// the entry edge) - it is reported as a number, the bracket is the gate.
struct Throughput { double births_per_1000 = 0.0; double mean_count = 0.0; int target = 0; };

static bool throughput_case(double width, Throughput& out)
{
	if (!start()) return false;
	const double n = 0.04, v = 3.0, h = 60.0;
	const Rect zone{ 45.0, 45.0, 45.0 + width, 45.0 + h };
	const int id = add_feed(zone, 0, { { TYPE_A, static_cast<float>(n) } },
		static_cast<float>(v), 0.0f, 0.3f, 0.0f, 1);
	const int sink = add_sink({ 150.0, 30.0, 170.0, 120.0 }, 0, {}, 1);
	if (id <= 0 || sink <= 0) { SimAPI_Shutdown(); return false; }
	run_updates(1000);
	run_updates_exact(2);
	ZoneInfo a{}, b{};
	if (!zone_info(id, a)) { SimAPI_Shutdown(); return false; }
	std::vector<Mol> mols;
	double count_sum = 0.0;
	const int blocks = 30;
	for (int i = 0; i < blocks; ++i) {
		run_updates(100);
		if (!dump_mols("thr", mols)) { SimAPI_Shutdown(); return false; }
		count_sum += count_in(mols, zone, TYPE_A);
	}
	run_updates_exact(2);
	if (!zone_info(id, b)) { SimAPI_Shutdown(); return false; }
	out.births_per_1000 = (b.bornTotal - a.bornTotal) / (blocks * 100.0 + 2.0) * 1000.0;
	out.mean_count = count_sum / blocks;
	out.target = static_cast<int>(n * width * h + 0.5);
	SimAPI_Shutdown();
	return true;
}

static bool leg_throughput()
{
	SECTION("E: throughput");
	bool ok = true;
	const double n = 0.04, v = 3.0, h = 60.0;
	const double nvh = n * v * h * DT_UPDATE * 1000.0;   // births per 1000 updates
	Throughput strip, deep;
	ok &= CHECK(throughput_case(3.0, strip), "E: strip run");
	ok &= CHECK(throughput_case(30.0, deep), "E: deep run");
	// The zone holds round(n*w*h) molecules, not n*w*h: the bracket is stated
	// for the count it actually keeps.
	const double strip_nvh = nvh * strip.mean_count / (n * 3.0 * h);
	const double deep_nvh = nvh * deep.mean_count / (n * 30.0 * h);
	std::printf("  n*v*h = %.1f births per 1000 updates\n", nvh);
	std::printf("  strip (3 wide):  target %d, mean count %.2f -> %.1f per 1000 updates = %.2f x n*v*h\n",
		strip.target, strip.mean_count, strip.births_per_1000, strip.births_per_1000 / strip_nvh);
	std::printf("  deep (30 wide): target %d, mean count %.2f -> %.1f per 1000 updates = %.2f x n*v*h\n",
		deep.target, deep.mean_count, deep.births_per_1000, deep.births_per_1000 / deep_nvh);
	ok &= CHECK(std::fabs(strip.mean_count - strip.target) < 0.5, "E: the strip holds its target count");
	ok &= CHECK(strip.births_per_1000 >= 0.97 * strip_nvh && strip.births_per_1000 <= 2.03 * strip_nvh,
		"E: a thin strip delivers between n*v*h and 2*n*v*h (the kinematic bracket)");
	ok &= CHECK(deep.births_per_1000 >= 0.97 * deep_nvh && deep.births_per_1000 <= 2.03 * deep_nvh,
		"E: a deep zone feeding a FREE stream stays inside the same bracket");
	return ok;
}

// ---------------------------------------------------------------------------
// F — steady flow: the exact ledger + stationary counts
// ---------------------------------------------------------------------------
static bool leg_steady()
{
	SECTION("F: steady flow (feed = sink)");
	bool ok = true;
	if (!CHECK(start(), "world started")) return false;
	const int feed = add_feed({ 45.0, 45.0, 48.0, 105.0 }, 0, { { TYPE_A, 0.03f } }, 10.0f, 0.0f, 0.5f, 0.0f, 1);
	const int sink = add_sink({ 95.0, 38.0, 111.0, 112.0 }, 0, { { TYPE_A, 0.0f } }, 1);
	ok &= CHECK(feed > 0 && sink > 0, "F: zones accepted");
	std::vector<Mol> mols;
	std::vector<int> counts;
	for (int block = 0; block < 6; ++block) {
		run_updates(500);
		if (!dump_mols("steady", mols)) { SimAPI_Shutdown(); return false; }
		counts.push_back(static_cast<int>(mols.size()));
	}
	run_updates_exact(2);
	if (!dump_mols("steady_end", mols)) { SimAPI_Shutdown(); return false; }
	ZoneInfo fi{}, si{};
	ok &= CHECK(zone_info(feed, fi) && zone_info(sink, si), "F: telemetry read");
	std::printf("  world counts every 500 updates:");
	for (int c : counts) std::printf(" %d", c);
	std::printf("\n  born %.0f, removed %.0f, in the world %zu\n", fi.bornTotal, si.removedTotal, mols.size());
	ok &= CHECK(static_cast<long long>(fi.bornTotal) - static_cast<long long>(si.removedTotal)
		== static_cast<long long>(mols.size()),
		"F: born - removed == molecules in the world (exact integer ledger)");
	ok &= CHECK(si.removedTotal > 100.0, "F: the sink is actually working");
	const int lo = *std::min_element(counts.begin() + 2, counts.end());
	const int hi = *std::max_element(counts.begin() + 2, counts.end());
	ok &= CHECK(hi - lo <= std::max(8, hi / 4), "F: the count is stationary after the transit time (within 25%)");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// G — sink: filter, "everything", floor, the bonded body
// ---------------------------------------------------------------------------
struct BondStats { size_t mols = 0, tagged = 0, records = 0, halves_unpaired = 0; };

static bool bond_stats(const std::string& tag, BondStats& out)
{
	const std::string path = harness::out_path("zones_" + tag + ".lbnd");
	LbndDump d;
	if (!SimAPI_DebugDumpBonds(path.c_str(), 0) || !load_lbnd_dump(path.c_str(), d)) return false;
	out = BondStats{};
	std::map<std::pair<uint32_t, uint32_t>, int> halves;
	for (const auto& dom : d.domains) {
		out.mols += dom.mol_count;
		for (uint32_t t : dom.bond_tag) out.tagged += (t != 0u) ? 1 : 0;
		for (uint32_t r = 0; r < dom.total_rows; ++r) {
			const uint32_t own = dom.bond_tag[dom.site_to_mol[r].a];
			for (int s = 0; s < dom.partner_count[r] && s < LBND_ROW_SLOTS; ++s) {
				const uint32_t pt = dom.partner_tag[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
				halves[{ std::min(own, pt), std::max(own, pt) }]++;
				++out.records;
			}
		}
	}
	for (const auto& [k, n] : halves) if (n != 2) ++out.halves_unpaired;
	return true;
}

static bool leg_sink()
{
	SECTION("G: sink (filter, everything, floor, bonded body)");
	bool ok = true;
	std::vector<Mol> mols;

	// ---- species filter + "everything" (plain world, cold static grids) ----
	if (!CHECK(start(), "world started")) return false;
	const Rect left{ 45.0, 45.0, 70.0, 105.0 }, right{ 80.0, 45.0, 105.0, 105.0 };
	ok &= CHECK(spawn_grid(left, 4.5, TYPE_A) > 0 && spawn_grid(right, 4.5, TYPE_B) > 0, "G: grids spawned");
	run_updates(2);
	if (!dump_mols("sink0", mols)) { SimAPI_Shutdown(); return false; }
	const int a0 = count_type(mols, TYPE_A), b0 = count_type(mols, TYPE_B);
	const Rect all{ 40.0, 40.0, 110.0, 110.0 };
	const int only_a = add_sink(all, 0, { { TYPE_A, 0.0f } }, 1);
	ok &= CHECK(only_a > 0, "G: species sink accepted");
	run_updates(2);
	if (!dump_mols("sink1", mols)) { SimAPI_Shutdown(); return false; }
	std::printf("  filter: A %d -> %d, B %d -> %d\n", a0, count_type(mols, TYPE_A), b0, count_type(mols, TYPE_B));
	ok &= CHECK(a0 > 0 && count_type(mols, TYPE_A) == 0, "G: the listed species is removed");
	ok &= CHECK(count_type(mols, TYPE_B) == b0, "G: an unlisted species is not touched");
	ok &= CHECK(SimAPI_RemoveZone(only_a) == 1 && add_sink(all, 0, {}, 1) > 0, "G: 'everything' sink accepted");
	run_updates(2);
	if (!dump_mols("sink2", mols)) { SimAPI_Shutdown(); return false; }
	ok &= CHECK(mols.empty(), "G: an entry-less sink removes every species");
	SimAPI_Shutdown();

	// ---- floor (statistical): 0.02 over 3600 units^2 = 72 ------------------
	if (!CHECK(start(), "world started")) return false;
	const Rect zone{ 45.0, 45.0, 105.0, 105.0 };
	ok &= CHECK(spawn_grid(zone, 4.5, TYPE_A) > 0, "G: floor grid spawned");
	run_updates(2);
	if (!dump_mols("floor0", mols)) { SimAPI_Shutdown(); return false; }
	const int n0 = count_in(mols, zone, TYPE_A);
	const int floor_n = 72;
	ok &= CHECK(add_sink(zone, 0, { { TYPE_A, 0.02f } }, 1) > 0, "G: floor sink accepted");
	run_updates(1);
	if (!dump_mols("floor1", mols)) { SimAPI_Shutdown(); return false; }
	const int n1 = count_in(mols, zone, TYPE_A);
	// One evaluation removes each molecule with p = excess / count: the
	// survivors are Binomial(n0, floor / n0).
	const double p_keep = static_cast<double>(floor_n) / n0;
	const double sigma = std::sqrt(n0 * p_keep * (1.0 - p_keep));
	run_updates(20);
	if (!dump_mols("floor2", mols)) { SimAPI_Shutdown(); return false; }
	const int n2 = count_in(mols, zone, TYPE_A);
	std::printf("  floor: %d -> %d after one evaluation (floor %d, sigma %.1f) -> %d after 21\n",
		n0, n1, floor_n, sigma, n2);
	ok &= CHECK(n0 > 2 * floor_n, "G: the grid starts well above the floor");
	ok &= CHECK(std::fabs(n1 - floor_n) < 4.0 * sigma, "G: one evaluation lands on the floor (within 4 sigma)");
	ok &= CHECK(n2 <= n1 && n2 >= floor_n - static_cast<int>(4.0 * sigma) && n2 > 0,
		"G: the floor is left standing (repeated evaluations do not drain it)");
	SimAPI_Shutdown();

	// ---- a bonded body crossing a sink rect (bond world) -------------------
	WorldOpts bw; bw.bond = true; bw.energy = true; bw.beta = 0.0f;   // bond => energy (init rule)
	if (!CHECK(start(bw), "world started")) return false;
	const Rect body{ 60.0, 60.0, 82.0, 82.0 };
	const int body_n = spawn_grid(body, R_EQ * SIGMA[TYPE_BRICK], TYPE_BRICK, 0, /*auto_bonds*/true);
	ok &= CHECK(body_n > 0, "G: bonded brick body spawned");
	// Loose matter of the SAME species (plain spawn = tagged, unbonded) and gas.
	const int loose_n = spawn_grid({ 45.0, 90.0, 105.0, 100.0 }, 6.0, TYPE_BRICK);
	const int gas_n = spawn_grid({ 45.0, 45.0, 105.0, 55.0 }, 4.5, TYPE_A);
	ok &= CHECK(loose_n > 0 && gas_n > 0, "G: loose bricks + gas spawned");
	run_updates(2);
	BondStats before{}, after{};
	ok &= CHECK(bond_stats("sinkbond0", before), "G: bond dump before");
	ok &= CHECK(before.records > 0 && before.halves_unpaired == 0, "G: the body is bonded, halves paired");
	ok &= CHECK(add_sink({ 40.0, 40.0, 110.0, 110.0 }, 0, {}, 1) > 0, "G: 'everything' sink over the body accepted");
	run_updates(3);
	ok &= CHECK(bond_stats("sinkbond1", after), "G: bond dump after");
	if (!dump_mols("sinkbond", mols)) { SimAPI_Shutdown(); return false; }
	std::printf("  body %d, loose %d, gas %d -> world %zu; records %zu -> %zu, unpaired halves %zu\n",
		body_n, loose_n, gas_n, mols.size(), before.records, after.records, after.halves_unpaired);
	ok &= CHECK(static_cast<int>(mols.size()) == body_n && count_type(mols, TYPE_BRICK) == body_n,
		"G: the bonded body survives; loose bricks of the same species and the gas are removed");
	ok &= CHECK(after.records == before.records, "G: every bond record is intact");
	ok &= CHECK(after.halves_unpaired == 0, "G: no zombie half-records");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// H — placement: skin, layer, capacity
// ---------------------------------------------------------------------------
static bool leg_placement()
{
	SECTION("H: skin, layer, capacity");
	bool ok = true;
	std::vector<Mol> mols, back;

	if (!CHECK(start(), "world started")) return false;
	// A zone wholly inside the frozen skin (x < -37.5); a zone astride its edge.
	const int in_skin = add_feed({ -70.0, 50.0, -45.0, 100.0 }, 0, { { TYPE_A, 0.03f } }, 0, 0, 1, 0, 1);
	const int astride = add_feed({ -50.0, 50.0, -25.0, 100.0 }, 0, { { TYPE_B, 0.03f } }, 0, 0, 0.0f, 0, 1);
	// A layer-1 zone.
	const int on_back = add_feed({ 60.0, 60.0, 90.0, 90.0 }, 1, { { TYPE_A, 0.03f } }, 0, 0, 0.0f, 0, 1);
	ok &= CHECK(in_skin > 0 && astride > 0 && on_back > 0, "H: zones accepted");
	run_updates(1);
	if (!dump_mols("place_f", mols, 0) || !dump_mols("place_b", back, 1)) { SimAPI_Shutdown(); return false; }
	run_updates_exact(2);
	ZoneInfo is{}, as{};
	ok &= CHECK(zone_info(in_skin, is) && zone_info(astride, as), "H: telemetry read");
	std::printf("  skin zone: activeArea %.1f, born %.0f; astride: activeArea %.1f (live part 12.5 x 50 = 625)\n",
		is.activeArea, is.bornTotal, as.activeArea);
	ok &= CHECK(is.activeArea == 0.0f && count_type(mols, TYPE_A) == 0,
		"H: a zone in the frozen skin has no active area and feeds nothing");
	ok &= CHECK(std::fabs(as.activeArea - 625.0f) < 0.5f, "H: a zone astride the skin counts only its live part");
	bool outside_skin = count_type(mols, TYPE_B) > 0;
	for (const Mol& m : mols) if (m.type == TYPE_B && m.x < LIVE_LO) outside_skin = false;
	ok &= CHECK(outside_skin, "H: births of the astride zone land outside the skin only");
	const int target_astride = static_cast<int>(0.03f * 625.0f + 0.5f);
	ok &= CHECK(count_type(mols, TYPE_B) <= target_astride,
		"H: the astride zone asks only for what its live part holds");
	ok &= CHECK(!back.empty() && count_type(back, TYPE_A) == static_cast<int>(back.size()),
		"H: the layer-1 zone feeds layer 1");
	ok &= CHECK(count_type(mols, TYPE_A) == 0, "H: ... and nothing in layer 0");
	SimAPI_Shutdown();

	// A sink never removes a frozen-skin molecule: shoot a stream into the
	// skin, let all of it freeze there, then sink the whole strip.
	if (!CHECK(start(), "world started")) return false;
	const int gun = add_feed({ -36.0, 50.0, -30.0, 100.0 }, 0, { { TYPE_A, 0.03f } }, -6.0f, 0.0f, 0.0f, 0, 1);
	ok &= CHECK(gun > 0, "H: the stream zone accepted");
	run_updates(200);
	ok &= CHECK(SimAPI_SetZoneEnabled(gun, 0) == 1, "H: stream valve closed");
	run_updates(250);                        // the last newborn crosses 7.5 units at 0.06 per update
	if (!dump_mols("skin0", mols)) { SimAPI_Shutdown(); return false; }
	int frozen0 = 0;
	for (const Mol& m : mols) frozen0 += (m.x < LIVE_LO) ? 1 : 0;
	ok &= CHECK(spawn_grid({ -25.0, 60.0, -15.0, 70.0 }, 4.5, TYPE_A) > 0, "H: live witnesses spawned");
	ok &= CHECK(add_sink({ -75.0, 40.0, 0.0, 110.0 }, 0, {}, 1) > 0, "H: sink over the skin strip accepted");
	run_updates(3);
	if (!dump_mols("skin1", mols)) { SimAPI_Shutdown(); return false; }
	int frozen1 = 0, live1 = 0;
	for (const Mol& m : mols) { if (m.x < LIVE_LO) ++frozen1; else ++live1; }
	std::printf("  frozen-skin molecules before the sink %d, after %d; live after %d\n", frozen0, frozen1, live1);
	ok &= CHECK(frozen0 > 0, "H: the stream froze into the skin (the leg has something to test)");
	ok &= CHECK(frozen1 == frozen0, "H: the sink removed no frozen-skin molecule");
	ok &= CHECK(live1 == 0, "H: ... and every live molecule in its rect");
	SimAPI_Shutdown();

	// Capacity: a pool at its headroom line refuses births loudly. The crowd
	// is an unphysical overlap on purpose (one evaluation, the spawn's
	// intro-lambda softens it) — the leg is about the pool arithmetic.
	if (!CHECK(start(), "world started")) return false;
	const int limit = particle_craft::core::config::molecules::PER_DOMAIN_LIMIT;
	const int crowd_n = limit - zcfg::FEED_CAPACITY_HEADROOM + 20;
	{
		std::vector<SpawnMoleculeRequest> reqs;
		const int cols = 44;                           // x in [2, 62.2), y in [2, ~71) — domain (0, 0)
		for (int i = 0; i < crowd_n; ++i) {
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = TYPE_A;
			q.worldX = 2.0 + (i % cols) * 1.4;
			q.worldY = 2.0 + (i / cols) * 1.55;
			reqs.push_back(q);
		}
		std::vector<SpawnResult> res(reqs.size());
		ok &= CHECK(SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), res.data(), 0,
			nullptr, 0, 0) == crowd_n, "H: crowd spawned into one domain");
	}
	const int capped = add_feed({ 66.0, 4.0, 74.0, 70.0 }, 0, { { TYPE_B, 0.05f } }, 0, 0, 0.0f, 0, 1);
	ok &= CHECK(capped > 0, "H: feed zone in the crowded domain accepted");
	run_updates_exact(2);
	ZoneInfo ci{};
	ok &= CHECK(zone_info(capped, ci), "H: telemetry read");
	std::printf("  pool limit %d, crowd %d: born %.0f, droppedCapacity %u\n",
		limit, crowd_n, ci.bornTotal, ci.droppedCapacity);
	ok &= CHECK(ci.droppedCapacity > 0, "H: a full pool refuses births and counts them (droppedCapacity)");
	ok &= CHECK(ci.bornTotal == 0.0, "H: ... and none of them is born");
	run_updates(5);
	ok &= CHECK(dump_mols("cap", mols), "H: the world survives the overflow");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// I — bond + energy world: tags, no bonds, the exact buffer, a stable anchor
// ---------------------------------------------------------------------------
static bool leg_bond_energy()
{
	SECTION("I: bond + energy world births");
	bool ok = true;
	WorldOpts o; o.bond = true; o.energy = true; o.beta = 0.0f;   // beta = 0: nothing but a bug moves a buffer
	if (!CHECK(start(o), "world started")) return false;
	const float t_buf = 5.0f;                                     // c = 10 -> E = 50 -> 6400 quanta
	const uint32_t want_q = static_cast<uint32_t>(5.0f * 10.0f * 128.0f);
	// Sparse: no pair inside the formation window ever matters (formation off).
	const int id = add_feed({ 45.0, 45.0, 105.0, 105.0 }, 0, { { TYPE_BRICK, 0.005f } }, 0, 0, 0.5f, t_buf, 1);
	ok &= CHECK(id > 0, "I: feed zone with a buffer temperature accepted");
	run_updates(1);
	std::vector<Mol> mols;
	BondStats st{};
	if (!dump_mols("be0", mols) || !bond_stats("be0", st)) { SimAPI_Shutdown(); return false; }
	bool e_exact = !mols.empty();
	for (const Mol& m : mols) e_exact &= (m.e_int == want_q);
	std::printf("  %zu newborns, %zu tagged, %zu bond records; e_int %u quanta wanted\n",
		mols.size(), st.tagged, st.records, want_q);
	ok &= CHECK(e_exact, "I: every newborn carries e_int == T_buf * c exactly");
	ok &= CHECK(st.mols == mols.size() && st.tagged == st.mols, "I: every newborn carries a bond tag");
	ok &= CHECK(st.records == 0, "I: newborns are born unbonded");
	ok &= CHECK(SimAPI_SetZoneEnabled(id, 0) == 1, "I: valve closed");
	run_updates(10);
	if (!dump_mols("be1", mols)) { SimAPI_Shutdown(); return false; }
	bool e_kept = !mols.empty();
	for (const Mol& m : mols) e_kept &= (m.e_int == want_q);
	ok &= CHECK(e_kept, "I: the buffers stay put over 10 updates (the computed liq anchor mints no melt credit)");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// The common scene of J / K / L: a mixture feed with a directed stream, a
// floor sink and an 'everything' sink, period 2 on the feed.
// ---------------------------------------------------------------------------
static bool build_scene(int& feed, int& sink)
{
	feed = add_feed({ 45.0, 45.0, 51.0, 105.0 }, 0, { { TYPE_A, 0.03f }, { TYPE_B, 0.01f } },
		8.0f, 0.5f, 1.0f, 0.0f, 2);
	sink = add_sink({ 95.0, 38.0, 111.0, 112.0 }, 0, {}, 1);
	const int floor_sink = add_sink({ 60.0, 45.0, 80.0, 105.0 }, 0, { { TYPE_A, 0.004f } }, 3);
	const int back = add_feed({ 50.0, 50.0, 100.0, 100.0 }, 1, { { TYPE_STICKY, 0.02f } }, 0, 0, 2.0f, 0.0f, 5);
	return feed > 0 && sink > 0 && floor_sink > 0 && back > 0;
}

static bool run_scene(const std::string& tag, int updates)
{
	if (!CHECK(start(), "world started")) return false;
	int feed = 0, sink = 0;
	if (!build_scene(feed, sink)) { print_last_error("build_scene"); SimAPI_Shutdown(); return false; }
	run_updates(updates);
	const bool dumped = dump_content(tag);
	SimAPI_Shutdown();
	return dumped;
}

static bool leg_pause()
{
	SECTION("J: pause invariance");
	bool ok = true;
	if (!CHECK(start(), "world started")) return false;
	int feed = 0, sink = 0;
	ok &= CHECK(build_scene(feed, sink), "J: scene built");
	run_updates(300);
	ok &= CHECK(dump_content("pause_a"), "dump before the refreshes");
	ok &= CHECK(SimAPI_DebugRefresh(20) == 1, "20 paused refreshes");
	ok &= CHECK(dump_content("pause_b"), "dump after the refreshes");
	ok &= CHECK(content_identical("pause_a", "pause_b", "J"), "J: paused refreshes run no zone work");
	// ... and the pause did not consume the clock: the continuation equals a
	// run that never paused.
	run_updates(50);
	ok &= CHECK(dump_content("pause_c"), "dump of the continuation");
	SimAPI_Shutdown();
	ok &= CHECK(run_scene("pause_ref", 350), "reference run without the pause");
	ok &= CHECK(content_identical("pause_c", "pause_ref", "J cont"),
		"J: the continuation after the pause equals the unpaused run");
	return ok;
}

static bool leg_determinism()
{
	SECTION("K: determinism x2");
	bool ok = true;
	ok &= CHECK(run_scene("det_a", 400), "run 1");
	ok &= CHECK(run_scene("det_b", 400), "run 2");
	ok &= CHECK(content_identical("det_a", "det_b", "K"), "K: zone runs are byte-identical");
	return ok;
}

static bool leg_saveload()
{
	SECTION("L: save/load mid-run");
	bool ok = true;
	const std::string save_dir = harness::out_path("zones_save");
	if (!CHECK(start(), "world started")) return false;
	int feed = 0, sink = 0;
	ok &= CHECK(build_scene(feed, sink), "L: scene built");
	run_updates(203);                       // mid-period for every zone
	run_updates_exact(2);
	ZoneInfo before{};
	ok &= CHECK(zone_info(feed, before), "telemetry before the save");
	ok &= CHECK(SimAPI_Save(save_dir.c_str()) != 0, "save");
	while (SimAPI_SaveInProgress()) std::this_thread::sleep_for(std::chrono::milliseconds(20));
	run_updates(120);
	ok &= CHECK(dump_content("sl_a"), "dump A");
	SimAPI_Shutdown();

	ok &= CHECK(SimAPI_Load(save_dir.c_str()) != 0, "load");
	if (!register_snapshot_only()) { SimAPI_Shutdown(); return false; }
	ok &= CHECK(activate_world(), "re-activation after load");
	ZoneInfo loaded{};
	ok &= CHECK(zone_info(feed, loaded), "L: the zone is back under its id");
	ok &= CHECK(loaded.bornTotal == before.bornTotal && loaded.period == before.period
		&& loaded.entryCount == before.entryCount && loaded.velocityX == before.velocityX,
		"L: the zone's parameters and totals are restored");
	run_updates(120);
	ok &= CHECK(dump_content("sl_b"), "dump B");
	SimAPI_Shutdown();
	ok &= CHECK(content_identical("sl_a", "sl_b", "L"), "L: the loaded world continues bit-exactly");
	return ok;
}

// ---------------------------------------------------------------------------
// M — dormancy: zones that never work leave no trace
// ---------------------------------------------------------------------------
static bool dormancy_run(const std::string& tag, int variant)
{
	if (!CHECK(start(), "world started")) return false;
	if (spawn_grid({ 50.0, 50.0, 100.0, 100.0 }, 4.2, TYPE_A) < 0) { SimAPI_Shutdown(); return false; }
	if (variant == 1) {
		// Added and removed before any update.
		const int z = add_feed({ 45.0, 45.0, 105.0, 105.0 }, 0, { { TYPE_B, 0.02f } }, 0, 0, 1, 0, 1);
		if (z <= 0 || SimAPI_RemoveZone(z) != 1) { SimAPI_Shutdown(); return false; }
	} else if (variant == 2) {
		// Present for the whole run with the valve closed.
		const int f = add_feed({ 45.0, 45.0, 105.0, 105.0 }, 0, { { TYPE_B, 0.02f } }, 0, 0, 1, 0, 1);
		const int s = add_sink({ 40.0, 40.0, 110.0, 110.0 }, 0, {}, 1);
		if (f <= 0 || s <= 0 || SimAPI_SetZoneEnabled(f, 0) != 1 || SimAPI_SetZoneEnabled(s, 0) != 1) {
			SimAPI_Shutdown();
			return false;
		}
	}
	run_updates(60);
	const bool dumped = dump_content(tag);
	SimAPI_Shutdown();
	return dumped;
}

static bool leg_dormancy()
{
	SECTION("M: dormancy");
	bool ok = true;
	ok &= CHECK(dormancy_run("dorm_none", 0), "run without zones");
	ok &= CHECK(dormancy_run("dorm_removed", 1), "run with a zone added and removed");
	ok &= CHECK(dormancy_run("dorm_closed", 2), "run with closed zones");
	ok &= CHECK(content_identical("dorm_none", "dorm_removed", "M removed"),
		"M: a removed zone leaves no trace");
	ok &= CHECK(content_identical("dorm_none", "dorm_closed", "M closed"),
		"M: closed zones leave no trace");
	return ok;
}

}   // namespace zones_test

int RunZones()
{
	using namespace zones_test;
	std::printf("\n=== Feed / sink zones gates (zones) ===\n");
	leg_rejects();
	leg_fill();
	leg_mixture();
	leg_velocity();
	leg_throughput();
	leg_steady();
	leg_sink();
	leg_placement();
	leg_bond_energy();
	leg_pause();
	leg_determinism();
	leg_saveload();
	leg_dormancy();
	return harness::summary();
}
