// ============================================================================
// spark_test.cu — the spark plug gates (docs/spark_plug_plan.md §6).
//
// The spark is a runtime property of a mech body: while ON, every update the
// energy buffer of every pair-list partner of the body's payload (the
// electrode) is topped up to the level E (e_int = max(e_int, E)). Instrument
// first, load second:
//   A — the reject matrix (bad args, no payload, unknown id, no buffers);
//   B — deposit in an inert gas (β = 0, no reactions): after ONE sparking
//       update every mature, non-tracked partner inside the list reach has
//       e_int == E, everything outside is untouched (the reach is computed
//       from the pre-update positions — the lists are built on them);
//   C — the ledger: Δw_thermostat (meter) == Σ deposited quanta << 17 exactly,
//       and == Δe_buf << 17 (nothing else moves a buffer at β = 0);
//   D — the seam: an electrode 2 Å from a domain boundary heats partners on
//       BOTH sides (the cross-domain e_int write);
//   D2 — a two-site electrode astride the seam: each site's list lives in a
//       different domain partition, both are walked (the 3x3 prologue);
//   E — the pulse: `updates = 3` with β > 0 (buffers drain, the top-up
//       re-deposits): the flow grows for exactly 3 records, then stays flat;
//   F — ignition: a cold F/O premix with an Ea rule reacts ONLY with the spark;
//   G — determinism ×2 of the sparking scene (content blocks byte-identical);
//   H — save/load mid-pulse continues bit-exactly (the countdown persists);
//   I — pause invariance: K paused refreshes with a burning spark change no
//       content byte (mech.spark is absent from StageView).
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/meter_file.h"
#include "common/scenario_utils.h"
#include "core/configs/lj_config.h"
#include "core/configs/domains_config.h"
#include "scenarios/spark_test.h"

using namespace particle_craft::core::shared;
namespace ljcfg = particle_craft::core::config::lj;
namespace domcfg = particle_craft::core::config::domains;

namespace spark_test {

// ---------------------------------------------------------------------------
// Catalog: an inert gas, the electrode, and the F/O/P premix for leg F.
// Sigma half-sum electrode/gas = 3.45 -> list reach 2.5*3.45 + GUARD = 9.9 A.
// ---------------------------------------------------------------------------
constexpr int TYPE_GAS = 0;
constexpr int TYPE_ELECTRODE = 1;
constexpr int TYPE_F = 2;
constexpr int TYPE_O = 3;
// (type 4 = P, the fusion product — referenced by the rule only)
constexpr double SIGMA_GAS = 3.0;
constexpr double SIGMA_ELECTRODE = 3.9;

const char* SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "GasCore", "mass": 4.0, "sigma": 3.0, "epsilon": 20.0, "color": "8888FF", "size": 3.0 },
    { "name": "ElCore",  "mass": 48.0, "sigma": 3.9, "epsilon": 40.0, "color": "FFFF00", "size": 3.9 },
    { "name": "FCore",   "mass": 4.0, "sigma": 3.0, "epsilon": 20.0, "color": "FF0000", "size": 3.0 },
    { "name": "OCore",   "mass": 4.0, "sigma": 3.0, "epsilon": 20.0, "color": "00FF00", "size": 3.0 },
    { "name": "PCore",   "mass": 8.0, "sigma": 3.4, "epsilon": 20.0, "color": "FFFFFF", "size": 3.4 }
  ],
  "molecules": [
    { "name": "Gas", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "8888FF", "size": 3.0,
      "sites": [ { "atom": "GasCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "Electrode", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FFFF00", "size": 3.9,
      "sites": [ { "atom": "ElCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "F", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "FCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "O", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "00FF00", "size": 3.0,
      "sites": [ { "atom": "OCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "P", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FFFFFF", "size": 3.4,
      "sites": [ { "atom": "PCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "Electrode2", "momentOfInertia": 200.0, "bondable": false, "c": 1, "color": "FFFF00", "size": 8.0,
      "sites": [ { "atom": "ElCore", "x": -2.0, "y": 0.0 },
                 { "atom": "ElCore", "x":  2.0, "y": 0.0 } ] }
  ]
})json";
constexpr int    TYPE_ELECTRODE2 = 5;
constexpr double ELECTRODE2_HALF_SPAN = 2.0;   // site x offsets at theta = 0

// Ea = 200 >> the cold lattice's rel-KE; the spark level 250 per molecule
// makes a contact pair carry 500 >= 200 even after one β = 0.5 exchange step.
const char* RULES = R"json({
  "version": 1,
  "reactions": [
    { "name": "fo-fuse",
      "fusion": { "a": "F", "b": "O", "products": ["P"] },
      "reactionRadius": 4.0, "activationEnergy": 200.0, "probability": 1.0, "deltaE": 0.0 }
  ]
})json";

constexpr double GRID_STEP = 3.6;
constexpr int    MATURE_UPDATES = 40;     // intro-λ: immature partners are skipped
constexpr float  LEVEL = 250.0f;          // energy units
constexpr uint32_t LEVEL_Q = 250u * 128u; // e_int quanta (2^-7)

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

// Two-layer world, const-active 2x2 zone [0,150)^2, polled resident.
static bool init_world(bool buffers, float beta, bool reactions)
{
	if (SimAPI_SetSubstances(SUBSTANCES) == 0) { print_last_error("SetSubstances"); return false; }
	if (SimAPI_SetReactions(reactions ? RULES : nullptr) == 0) { print_last_error("SetReactions"); return false; }
	SimPhysicsSettings phys{};
	phys.energy.enabled      = buffers ? 1 : 0;
	phys.energy.exchangeBeta = beta;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 512, 0 } };
	if (!SimAPI_Initialize(s)) { std::printf("  Initialize failed\n"); return false; }
	if (!register_snapshot_only()) {
		std::printf("  RegisterUnityRender (snapshot-only) failed\n");
		SimAPI_Shutdown();
		return false;
	}
	return true;
}

// Activation WITHOUT ticks (the saveloadeq precedent): the loaded side of
// leg H must not burn spark updates while the zone lands.
static bool activate_world()
{
	SimAPI_UpdateCamera(75.0, 75.0, 300.0, 300.0);
	if (!activate_zone_no_tick(0, 2, 4)) return false;
	for (int i = 0; i < 100; ++i) {
		const int probe = SimAPI_AddMechBody(107.5, 107.5, 0.0f, 1 | 2 | 4, -1, -1, 30.0f);
		if (probe > 0) { SimAPI_RemoveMechObject(probe); return true; }
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	std::printf("  active set never became resident\n");
	return false;
}

// An n x n grid around (cx, cy) with the centre node (and `free_side` nodes
// on each side of it along the centre row) left free for the electrode.
// Even/odd types checkerboard; zero initial velocity.
static int spawn_grid(double cx, double cy, int n, int type_even, int type_odd, int free_side = 0)
{
	std::vector<SpawnMoleculeRequest> reqs;
	const double x0 = cx - 0.5 * (n - 1) * GRID_STEP;
	const double y0 = cy - 0.5 * (n - 1) * GRID_STEP;
	for (int r = 0; r < n; ++r)
		for (int c = 0; c < n; ++c) {
			if (r == n / 2 && std::abs(c - n / 2) <= free_side) continue;
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = ((r + c) % 2 == 0) ? type_even : type_odd;
			q.worldX = x0 + c * GRID_STEP;
			q.worldY = y0 + r * GRID_STEP;
			reqs.push_back(q);
		}
	std::vector<SpawnResult> res(reqs.size());
	const int spawned = SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
		res.data(), 0, nullptr, 0, 0);
	return spawned == static_cast<int>(reqs.size()) ? spawned : -1;
}

// An anchored electrode (mask 7) in layer 0 + an n x n gas grid around it.
// The two-site electrode frees one extra node per side on the centre row.
static int build_cell(double cx, double cy, int n, int type_even, int type_odd,
                      int electrode_type = TYPE_ELECTRODE)
{
	const int body = SimAPI_AddMechBody(cx, cy, 0.0f, 1 | 2 | 4, electrode_type, -1, 0.0f);
	if (body <= 0) { print_last_error("AddMechBody"); return 0; }
	const int free_side = (electrode_type == TYPE_ELECTRODE2) ? 1 : 0;
	if (spawn_grid(cx, cy, n, type_even, type_odd, free_side) < 0) { print_last_error("SpawnMolecules"); return 0; }
	run_updates(MATURE_UPDATES);
	return body;
}

// ---- LMOL helpers ----------------------------------------------------------

struct Mol {
	double x, y;
	uint16_t type;
	uint16_t tracked;
	uint8_t  lambda;
	uint32_t e_int;
};

static bool dump_mols(const std::string& tag, std::vector<Mol>& out)
{
	const std::string path = harness::out_path("spark_" + tag + ".bin");
	if (SimAPI_DebugDumpMolecules(path.c_str(), 0) != 1) {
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
				static_cast<uint16_t>(dom.type[i] & 0x7FFF),
				dom.tracked[i], dom.lambda_raw[i], dom.e_int[i] });
		}
	}
	return true;
}

static bool find_electrode(const std::vector<Mol>& mols, int electrode_type, Mol& out)
{
	for (const Mol& m : mols) {
		if (m.type == electrode_type && m.tracked != 0) { out = m; return true; }
	}
	return false;
}

// The electrode's site positions (anchored at theta = 0: the catalog offsets
// along x). The lists are per SITE — the reach is the union of the discs.
static int electrode_sites(const Mol& el, int electrode_type, double sx[2], double sy[2])
{
	if (electrode_type == TYPE_ELECTRODE2) {
		sx[0] = el.x - ELECTRODE2_HALF_SPAN; sy[0] = el.y;
		sx[1] = el.x + ELECTRODE2_HALF_SPAN; sy[1] = el.y;
		return 2;
	}
	sx[0] = el.x; sy[0] = el.y;
	return 1;
}

// Key a molecule by its position bits (slot order is not stable across
// updates; positions of an anchored/cold scene identify the molecule).
static const Mol* find_at(const std::vector<Mol>& mols, double x, double y)
{
	const Mol* best = nullptr;
	double best_d = 1e30;
	for (const Mol& m : mols) {
		const double d = (m.x - x) * (m.x - x) + (m.y - y) * (m.y - y);
		if (d < best_d) { best_d = d; best = &m; }
	}
	return (best != nullptr && best_d < 0.25) ? best : nullptr;   // < 0.5 A
}

static double list_reach()
{
	return ljcfg::CUT_RADIUS_IN_SIGMA * 0.5 * (SIGMA_GAS + SIGMA_ELECTRODE) + ljcfg::GUARD;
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

static bool dump_content(const std::string& tag)
{
	for (int L = 0; L < 2; ++L) {
		const std::string path = harness::out_path("spark_" + tag + "_L" + std::to_string(L) + ".bin");
		if (SimAPI_DebugDumpContent(path.c_str(), L) != 1) {
			std::printf("  DebugDumpContent(%s, %d) failed\n", tag.c_str(), L);
			return false;
		}
	}
	return true;
}

static bool content_identical(const std::string& tag_a, const std::string& tag_b, const char* what)
{
	bool ok = true;
	for (int L = 0; L < 2; ++L) {
		const std::string a = harness::out_path("spark_" + tag_a + "_L" + std::to_string(L) + ".bin");
		const std::string b = harness::out_path("spark_" + tag_b + "_L" + std::to_string(L) + ".bin");
		const std::string w = std::string(what) + " L" + std::to_string(L);
		ok &= files_identical(a, b, w.c_str());
	}
	return ok;
}

// ---------------------------------------------------------------------------
// A — reject matrix
// ---------------------------------------------------------------------------
static bool leg_rejects()
{
	SECTION("A: reject matrix");
	bool ok = true;
	if (!init_world(true, 0.0f, false) || !activate_world()) { SimAPI_Shutdown(); return false; }
	const int body = SimAPI_AddMechBody(56.0, 56.0, 0.0f, 7, TYPE_ELECTRODE, -1, 0.0f);
	const int aperture = SimAPI_AddMechBody(100.0, 100.0, 0.0f, 7, -1, -1, 20.0f);
	ok &= CHECK(body > 0 && aperture > 0, "A: bodies created");
	ok &= CHECK(SimAPI_SetMechSpark(body + 1000, LEVEL, 0) == 0, "A: unknown id rejected");
	ok &= CHECK(SimAPI_SetMechSpark(aperture, LEVEL, 0) == 0, "A: payload-less body rejected");
	ok &= CHECK(SimAPI_SetMechSpark(body, 0.0f, 0) == 0, "A: energy 0 rejected");
	ok &= CHECK(SimAPI_SetMechSpark(body, -5.0f, 0) == 0, "A: negative energy rejected");
	ok &= CHECK(SimAPI_SetMechSpark(body, 2.0e6f, 0) == 0, "A: energy above the bound rejected");
	ok &= CHECK(SimAPI_SetMechSpark(body, 0.001f, 0) == 0, "A: energy below one quantum rejected");
	ok &= CHECK(SimAPI_SetMechSpark(body, LEVEL, -1) == 0, "A: negative updates rejected");
	ok &= CHECK(SimAPI_ClearMechSpark(body + 1000) == 0, "A: clear of unknown id rejected");
	ok &= CHECK(SimAPI_SetMechSpark(body, LEVEL, 0) == 1, "A: valid set accepted");
	ok &= CHECK(SimAPI_ClearMechSpark(body) == 1, "A: clear accepted");
	SimAPI_Shutdown();

	// A world without buffers: the body loads, the spark is refused.
	if (!init_world(false, 0.0f, false) || !activate_world()) { SimAPI_Shutdown(); return false; }
	const int body2 = SimAPI_AddMechBody(56.0, 56.0, 0.0f, 7, TYPE_ELECTRODE, -1, 0.0f);
	ok &= CHECK(body2 > 0, "A: body in a bufferless world created");
	ok &= CHECK(SimAPI_SetMechSpark(body2, LEVEL, 0) == 0, "A: spark rejected without buffers");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// B + C + D — the deposit, the ledger, the seam (one scene each; β = 0)
// ---------------------------------------------------------------------------
// Builds the cell at (cx, cy), sparks ONE update with the meter on, and
// checks the heated set against the pre-update geometry. `expect_cross`
// requires heated partners on both sides of x = 75 (the seam leg). With the
// two-site electrode (leg D2) the reach is the UNION of the two site discs,
// and each site must have heated molecules only IT reaches — the proof that
// the sites' lists in BOTH domain partitions were walked.
static bool deposit_scene(const char* name, double cx, double cy, bool expect_cross,
                          int electrode_type = TYPE_ELECTRODE)
{
	SECTION(name);
	bool ok = true;
	const std::string meter = harness::out_path(std::string("spark_meter_") + name + ".txt");
	if (!init_world(true, 0.0f, false) || !activate_world()) { SimAPI_Shutdown(); return false; }
	const int body = build_cell(cx, cy, 9, TYPE_GAS, TYPE_GAS, electrode_type);
	if (body <= 0) { SimAPI_Shutdown(); return false; }

	std::vector<Mol> before, after;
	ok &= CHECK(dump_mols(std::string(name) + "_before", before), "pre-update dump");
	Mol el{};
	ok &= CHECK(find_electrode(before, electrode_type, el), "electrode found (tracked, type)");
	ok &= CHECK(SimAPI_SetEnergyMeter(1, 0, meter.c_str()) == 1, "meter on");
	// One record WITHOUT the spark (a baseline for the flow delta), then one with.
	run_updates(1);
	ok &= CHECK(SimAPI_SetMechSpark(body, LEVEL, 0) == 1, "spark set");
	// Re-read the geometry right before the sparking update (the lists are
	// built on it).
	ok &= CHECK(dump_mols(std::string(name) + "_pre", before), "pre-spark dump");
	ok &= CHECK(find_electrode(before, electrode_type, el), "electrode found again");
	run_updates(1);
	ok &= CHECK(dump_mols(std::string(name) + "_after", after), "post-update dump");
	SimAPI_SetEnergyMeter(0, 0, "");

	double sx[2], sy[2];
	const int sites = electrode_sites(el, electrode_type, sx, sy);
	const double reach = list_reach();
	const double margin = 0.15;
	int heated = 0, cold = 0, ambiguous = 0, wrong_hot = 0, wrong_cold = 0, cross = 0;
	int only_site[2] = { 0, 0 };   // heated molecules reached by ONE site only
	long long deposited_q = 0;
	for (const Mol& m : before) {
		if (m.tracked != 0) continue;          // the electrode (buffer-inert)
		const Mol* a = find_at(after, m.x, m.y);
		if (a == nullptr) { ++ambiguous; continue; }
		// The ledger sum covers EVERY molecule (margin band included).
		if (a->e_int > m.e_int) deposited_q += static_cast<long long>(a->e_int - m.e_int);
		int inside = 0, outside = 0;
		for (int s = 0; s < sites; ++s) {
			const double d = std::sqrt((m.x - sx[s]) * (m.x - sx[s]) + (m.y - sy[s]) * (m.y - sy[s]));
			if (d < reach - margin) inside |= 1 << s;
			else if (d > reach + margin) outside |= 1 << s;
		}
		if (inside != 0) {
			const bool mature = (m.lambda == 0);
			if (mature) {
				++heated;
				if (a->e_int != std::max(m.e_int, LEVEL_Q)) ++wrong_cold;
				if ((m.x < 75.0) != (el.x < 75.0)) ++cross;
				for (int s = 0; s < sites; ++s) {
					// Reached by site s and clearly OUTSIDE every other site.
					if (inside == (1 << s) && outside == (((1 << sites) - 1) & ~(1 << s))) ++only_site[s];
				}
			}
		} else if (outside == (1 << sites) - 1) {
			++cold;
			if (a->e_int != m.e_int) ++wrong_hot;
		} else {
			++ambiguous;
		}
	}
	std::printf("  reach %.3f A x %d site(s): %d inside (expected e_int == %u), %d outside, %d skipped near the edge; "
		"%d wrong inside, %d wrong outside; %d heated across the seam; only-site counts %d / %d\n",
		reach, sites, heated, LEVEL_Q, cold, ambiguous, wrong_cold, wrong_hot, cross,
		only_site[0], only_site[1]);
	ok &= CHECK(heated >= 8, "B: a meaningful heated set");
	ok &= CHECK(wrong_cold == 0, "B: every partner inside the reach sits at the level");
	ok &= CHECK(wrong_hot == 0, "B: nothing outside the reach was touched");
	if (expect_cross) ok &= CHECK(cross > 0, "D: partners across the domain seam heated");
	if (sites == 2) {
		ok &= CHECK(only_site[0] > 0 && only_site[1] > 0,
			"D2: each site of the straddling electrode walked its own list");
		ok &= CHECK(sx[0] < 75.0 && sx[1] > 75.0, "D2: the sites sit in different domains");
	}

	// C — the ledger: the flow column grew by exactly the deposited quanta
	// (<< 17), and so did the e_buf stock (native quanta).
	MeterFileData m;
	ok &= CHECK(load_meter_file(meter, m), "meter file readable");
	const auto recs = m.layer(0);
	ok &= CHECK(recs.size() == 2, "two meter records (baseline + spark)");
	if (recs.size() == 2) {
		const long long dflow = recs[1].v[MeterRecord::W_THERMOSTAT] - recs[0].v[MeterRecord::W_THERMOSTAT];
		const long long dbuf  = recs[1].v[MeterRecord::E_BUF] - recs[0].v[MeterRecord::E_BUF];
		std::printf("  ledger: deposited %lld quanta (<<17 = %lld), dflow %lld, dbuf %lld\n",
			deposited_q, deposited_q << 17, dflow, dbuf);
		ok &= CHECK(dflow == (deposited_q << 17), "C: w_thermostat flow == deposited quanta << 17");
		ok &= CHECK(dbuf == deposited_q, "C: e_buf stock == deposited quanta");
		ok &= CHECK(dflow > 0, "C: a non-zero deposit was booked");
	}
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// E — the pulse (β = 0.5: the buffers drain, the top-up re-deposits)
// ---------------------------------------------------------------------------
static bool leg_pulse()
{
	SECTION("E: pulse of 3 updates");
	bool ok = true;
	const std::string meter = harness::out_path("spark_meter_pulse.txt");
	if (!init_world(true, 0.5f, false) || !activate_world()) { SimAPI_Shutdown(); return false; }
	const int body = build_cell(56.0, 56.0, 9, TYPE_GAS, TYPE_GAS);
	if (body <= 0) { SimAPI_Shutdown(); return false; }
	ok &= CHECK(SimAPI_SetEnergyMeter(1, 0, meter.c_str()) == 1, "meter on");
	run_updates(1);                                        // record 0: baseline
	ok &= CHECK(SimAPI_SetMechSpark(body, LEVEL, 3) == 1, "spark set for 3 updates");
	run_updates(8);                                        // records 1..8
	SimAPI_SetEnergyMeter(0, 0, "");
	MeterFileData m;
	ok &= CHECK(load_meter_file(meter, m), "meter file readable");
	const auto recs = m.layer(0);
	ok &= CHECK(recs.size() == 9, "nine meter records");
	if (recs.size() == 9) {
		std::printf("  dflow per update:");
		for (size_t i = 1; i < recs.size(); ++i) {
			const long long d = recs[i].v[MeterRecord::W_THERMOSTAT] - recs[i - 1].v[MeterRecord::W_THERMOSTAT];
			std::printf(" %lld", d);
			if (i <= 3) ok &= CHECK(d > 0, "E: the spark deposits on each of its 3 updates");
			else        ok &= CHECK(d == 0, "E: no deposit after the pulse expired");
		}
		std::printf("\n");
	}
	// Set again, clear by hand: the next update deposits nothing.
	ok &= CHECK(SimAPI_SetMechSpark(body, LEVEL, 0) == 1, "spark re-set (until Clear)");
	ok &= CHECK(SimAPI_ClearMechSpark(body) == 1, "spark cleared");
	SimAPI_Shutdown();
	return ok;
}

// ---------------------------------------------------------------------------
// F — ignition of a cold premix
// ---------------------------------------------------------------------------
static int count_events(bool with_spark)
{
	if (!init_world(true, 0.5f, true) || !activate_world()) { SimAPI_Shutdown(); return -1; }
	const int body = build_cell(56.0, 56.0, 9, TYPE_F, TYPE_O);
	if (body <= 0) { SimAPI_Shutdown(); return -1; }
	int c0 = 0, d0 = 0;
	SimAPI_DebugGetCollisionCounters(&c0, &d0);
	if (with_spark && SimAPI_SetMechSpark(body, LEVEL, 5) != 1) { print_last_error("SetMechSpark"); SimAPI_Shutdown(); return -1; }
	run_updates(10);
	int c1 = 0, d1 = 0;
	SimAPI_DebugGetCollisionCounters(&c1, &d1);
	SimAPI_Shutdown();
	return c1 - c0;
}

static bool leg_ignition()
{
	SECTION("F: ignition");
	bool ok = true;
	const int cold = count_events(false);
	const int hot = count_events(true);
	std::printf("  reaction events over 10 updates: without spark %d, with spark %d\n", cold, hot);
	ok &= CHECK(cold == 0, "F: the cold premix does not react on its own");
	ok &= CHECK(hot > 0, "F: the spark ignites the premix");
	return ok;
}

// ---------------------------------------------------------------------------
// G — determinism ×2 (the pulse scene, β = 0.5)
// ---------------------------------------------------------------------------
static bool run_pulse_scene(const std::string& tag, int n_after)
{
	if (!init_world(true, 0.5f, false) || !activate_world()) { SimAPI_Shutdown(); return false; }
	const int body = build_cell(56.0, 56.0, 9, TYPE_GAS, TYPE_GAS);
	if (body <= 0) { SimAPI_Shutdown(); return false; }
	if (SimAPI_SetMechSpark(body, LEVEL, 6) != 1) { print_last_error("SetMechSpark"); SimAPI_Shutdown(); return false; }
	run_updates(n_after);
	const bool dumped = dump_content(tag);
	SimAPI_Shutdown();
	return dumped;
}

static bool leg_determinism()
{
	SECTION("G: determinism x2");
	bool ok = true;
	ok &= CHECK(run_pulse_scene("det_a", 12), "run 1");
	ok &= CHECK(run_pulse_scene("det_b", 12), "run 2");
	ok &= CHECK(content_identical("det_a", "det_b", "G"), "G: sparking runs are byte-identical");
	return ok;
}

// ---------------------------------------------------------------------------
// H — save/load mid-pulse
// ---------------------------------------------------------------------------
static bool leg_saveload()
{
	SECTION("H: save/load mid-pulse");
	bool ok = true;
	const std::string save_dir = harness::out_path("spark_save");
	// Side A: spark for 6, run 3, save, run 5 more, dump.
	if (!init_world(true, 0.5f, false) || !activate_world()) { SimAPI_Shutdown(); return false; }
	const int body = build_cell(56.0, 56.0, 9, TYPE_GAS, TYPE_GAS);
	if (body <= 0) { SimAPI_Shutdown(); return false; }
	ok &= CHECK(SimAPI_SetMechSpark(body, LEVEL, 6) == 1, "spark set for 6 updates");
	run_updates(3);
	ok &= CHECK(SimAPI_Save(save_dir.c_str()) != 0, "save");
	while (SimAPI_SaveInProgress()) std::this_thread::sleep_for(std::chrono::milliseconds(20));
	run_updates(5);
	ok &= CHECK(dump_content("sl_a"), "dump A");
	SimAPI_Shutdown();
	// Side B: load, re-activate, run the same 5, dump.
	ok &= CHECK(SimAPI_Load(save_dir.c_str()) != 0, "load");
	if (!register_snapshot_only()) { SimAPI_Shutdown(); return false; }
	ok &= CHECK(activate_world(), "re-activation after load");
	run_updates(5);
	ok &= CHECK(dump_content("sl_b"), "dump B");
	SimAPI_Shutdown();
	ok &= CHECK(content_identical("sl_a", "sl_b", "H"), "H: the loaded world continues the pulse bit-exactly");
	return ok;
}

// ---------------------------------------------------------------------------
// I — pause invariance with a burning spark
// ---------------------------------------------------------------------------
static bool leg_pause()
{
	SECTION("I: pause invariance");
	bool ok = true;
	if (!init_world(true, 0.5f, false) || !activate_world()) { SimAPI_Shutdown(); return false; }
	const int body = build_cell(56.0, 56.0, 9, TYPE_GAS, TYPE_GAS);
	if (body <= 0) { SimAPI_Shutdown(); return false; }
	ok &= CHECK(SimAPI_SetMechSpark(body, LEVEL, 0) == 1, "spark set (until Clear)");
	run_updates(5);
	ok &= CHECK(dump_content("pause_a"), "dump before the refreshes");
	ok &= CHECK(SimAPI_DebugRefresh(20) == 1, "20 paused refreshes");
	ok &= CHECK(dump_content("pause_b"), "dump after the refreshes");
	ok &= CHECK(content_identical("pause_a", "pause_b", "I"), "I: paused refreshes deposit nothing");
	SimAPI_Shutdown();
	return ok;
}

}   // namespace spark_test

int RunSpark()
{
	using namespace spark_test;
	std::printf("\n=== Spark plug gates (spark) ===\n");
	leg_rejects();
	deposit_scene("B+C: deposit + ledger", 56.0, 56.0, false);
	deposit_scene("D: seam", 73.0, 56.0, true);
	// D2: a two-site electrode astride x = 75 — sites in two domain partitions.
	deposit_scene("D2: two-site electrode astride the seam", 75.0, 56.0, true, TYPE_ELECTRODE2);
	leg_pulse();
	leg_ignition();
	leg_determinism();
	leg_saveload();
	leg_pause();
	return harness::summary();
}
