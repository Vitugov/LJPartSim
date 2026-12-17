// ============================================================================
// pauseinv_test.cu — the pause-invariance gate (docs/snapshot_staged_plan.md
// §2). The claim under test: a paused refresh (the PauseLive body) changes
// NOTHING the world carries across an update boundary.
//
// The witness is the raw content-block dump (SimAPI_DebugDumpContent, "LCNT"
// v1): per active domain the verbatim [Domain | BondCatalog?] bytes — the
// persistent state by definition (boundary accumulators, flow slots,
// measurement sections, bond rows/tags/liq included; LMOL/LBND see subsets).
// Host-side state rides alongside: collision counters, the mech telemetry
// snapshot, the energymeter record count.
//
// Legs:
//   A — N updates, dump, K refreshes (SimAPI_DebugRefresh, synchronous on the
//       owner thread), dump: byte-identical. Needs no cross-run determinism.
//   B — the leg-A run continues M updates (dump C); a fresh in-process run
//       does N + M updates with no pause (dump D): C == D. Only for scenes in
//       the determinism scope (plain, bond).
// ============================================================================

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
#include "core/configs/fields_config.h"
#include "scenarios/determinism_test.h"
#include "scenarios/pauseinv_test.h"

using namespace particle_craft::core::shared;
namespace fcfg = particle_craft::core::config::fields;

namespace pauseinv_test {

constexpr int REFRESHES = 20;   // K paused refreshes per leg A

// ============================================================================
// LCNT reader + comparison
// ============================================================================

struct LcntDomain {
	int32_t x = 0, y = 0;
	std::vector<uint8_t> bytes;
};

struct LcntDump {
	uint32_t block_size = 0;
	uint32_t bond_off = 0;
	std::vector<LcntDomain> domains;
};

static bool load_lcnt(const std::string& path, LcntDump& out)
{
	std::ifstream f(path, std::ios::binary);
	if (!f) return false;
	int32_t magic = 0, version = 0, count = 0;
	f.read(reinterpret_cast<char*>(&magic), 4);
	f.read(reinterpret_cast<char*>(&version), 4);
	f.read(reinterpret_cast<char*>(&count), 4);
	if (!f || magic != 0x544E434C || version != 1 || count < 0) return false;
	f.read(reinterpret_cast<char*>(&out.block_size), 4);
	f.read(reinterpret_cast<char*>(&out.bond_off), 4);
	out.domains.resize(count);
	for (LcntDomain& d : out.domains) {
		f.read(reinterpret_cast<char*>(&d.x), 4);
		f.read(reinterpret_cast<char*>(&d.y), 4);
		d.bytes.resize(out.block_size);
		f.read(reinterpret_cast<char*>(d.bytes.data()), out.block_size);
	}
	return static_cast<bool>(f);
}

// Byte compare with a locating report: the first differing domain, the byte
// offset inside the block and its section (Domain | BondCatalog), plus the
// total number of differing bytes over the whole dump.
static bool compare_lcnt(const std::string& path_a, const std::string& path_b,
                         const char* what)
{
	LcntDump a, b;
	if (!load_lcnt(path_a, a) || !load_lcnt(path_b, b)) {
		std::printf("  %s: LCNT load failed\n", what);
		return false;
	}
	if (a.block_size != b.block_size || a.domains.size() != b.domains.size()) {
		std::printf("  %s: shape differs (block %u/%u, domains %zu/%zu)\n", what,
			a.block_size, b.block_size, a.domains.size(), b.domains.size());
		return false;
	}
	size_t diff_bytes = 0, diff_domains = 0;
	bool reported = false;
	for (size_t d = 0; d < a.domains.size(); ++d) {
		const LcntDomain& da = a.domains[d];
		const LcntDomain& db = b.domains[d];
		if (da.x != db.x || da.y != db.y) {
			std::printf("  %s: domain #%zu offset differs (%d,%d) vs (%d,%d)\n", what,
				d, da.x, da.y, db.x, db.y);
			return false;
		}
		size_t n = 0, first = 0;
		for (size_t i = 0; i < da.bytes.size(); ++i) {
			if (da.bytes[i] != db.bytes[i]) {
				if (n == 0) first = i;
				++n;
			}
		}
		if (n == 0) continue;
		diff_bytes += n;
		++diff_domains;
		if (!reported) {
			reported = true;
			const bool in_bond = a.bond_off != 0 && first >= a.bond_off;
			std::printf("  %s: domain (%d,%d) first diff at block byte %zu (%s +%zu), "
				"%zu bytes differ in it\n", what, da.x, da.y, first,
				in_bond ? "BondCatalog" : "Domain",
				in_bond ? first - a.bond_off : first, n);
		}
	}
	std::printf("  %s: %zu domains x %u B, %zu domains / %zu bytes differ -> %s\n", what,
		a.domains.size(), a.block_size, diff_domains, diff_bytes,
		diff_bytes == 0 ? "BIT-EXACT" : "DIVERGED");
	return diff_bytes == 0;
}

// ============================================================================
// Host-side state
// ============================================================================

struct HostState {
	bool counters_valid = false;
	int committed = 0, dropped = 0;
	std::vector<MechObjectInfo> mech;
};

static HostState capture_host()
{
	HostState h;
	h.counters_valid = SimAPI_DebugGetCollisionCounters(&h.committed, &h.dropped) == 1;
	MechObjectInfo buf[64] = {};
	const int n = SimAPI_GetMechObjects(buf, 64);
	h.mech.assign(buf, buf + (n > 0 ? n : 0));
	return h;
}

static bool host_equal(const HostState& a, const HostState& b)
{
	if (a.counters_valid != b.counters_valid) return false;
	if (a.counters_valid && (a.committed != b.committed || a.dropped != b.dropped)) return false;
	if (a.mech.size() != b.mech.size()) return false;
	return a.mech.empty()
		|| std::memcmp(a.mech.data(), b.mech.data(), sizeof(MechObjectInfo) * a.mech.size()) == 0;
}

// ============================================================================
// Shared plumbing
// ============================================================================

// Snapshot-only graphics step (null interop buffers; the playpause
// precedent) — refresh() needs the publisher.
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

static bool dump_layers(const std::string& tag, int layers)
{
	for (int L = 0; L < layers; ++L) {
		const std::string path = harness::out_path(tag + "_L" + std::to_string(L) + ".bin");
		if (SimAPI_DebugDumpContent(path.c_str(), L) != 1) {
			std::printf("  DebugDumpContent(%s, layer %d) failed\n", tag.c_str(), L);
			return false;
		}
	}
	return true;
}

static std::string layer_path(const std::string& tag, int L)
{
	return harness::out_path(tag + "_L" + std::to_string(L) + ".bin");
}

static void print_last_error(const char* what)
{
	char buf[512] = {};
	SimAPI_GetLastError(buf, sizeof(buf));
	std::printf("  %s failed: %s\n", what, buf);
}

// ============================================================================
// Scene: plain — the determinism scene (two layers, 5-site star fill,
// const-active zone; every gated feature dormant).
// ============================================================================

static bool setup_plain()
{
	if (!SetupDeterminismScene()) return false;
	if (!register_snapshot_only()) {
		std::printf("  RegisterUnityRender (snapshot-only) failed\n");
		SimAPI_Shutdown();
		return false;
	}
	return true;
}

// ============================================================================
// Scene: bond — everything the pause must NOT run: formation, a live
// BondZone (lifetime burns per update only), a thermostat zone, the X1/X2
// exchange, reactions (a slow A+B -> C so K2 has work at the pause point)
// and the energymeter (stride 1 — a pause emits no record).
// Catalog/geometry follow bondreact (A bondable, B reagent, C bondable
// product, D inert background fill).
// ============================================================================

constexpr int TYPE_A = 0;
constexpr int TYPE_B = 1;
constexpr int TYPE_D = 3;
constexpr float  LATTICE_D = 1.12246f * 3.0f;
constexpr double BOND_VIEW = 300.0;

const char* BOND_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } },
    { "name": "CoreB", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "00FF00", "size": 3.0 },
    { "name": "CoreC", "mass": 20.0, "sigma": 3.4, "epsilon": 40.0, "color": "0000FF", "size": 3.4,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } },
    { "name": "CoreD", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "888888", "size": 3.0 }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "chemicalEnergy": 220.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "B", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "00FF00", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "C", "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "0000FF", "size": 3.4,
      "sites": [ { "atom": "CoreC", "x": 0.0, "y": 0.0 } ] },
    { "name": "D", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "888888", "size": 3.0,
      "sites": [ { "atom": "CoreD", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

// probability 0.02: the gas keeps reacting across the whole schedule (a
// probability-1 checkerboard burns out in a couple of updates).
const char* BOND_RULES = R"json({
  "version": 1,
  "reactions": [
    { "name": "ab-fuse",
      "fusion": { "a": "A", "b": "B", "products": ["C"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 0.02, "deltaE": 220.0 }
  ]
})json";

static int settle_fill()
{
	const std::string path = harness::out_path("pauseinv_poll.bin");
	int prev = -1, stable = 0;
	for (int round = 0; round < 200; ++round) {
		SimAPI_UpdateCamera(0.0, 0.0, BOND_VIEW, BOND_VIEW);
		cudaDeviceSynchronize();
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(path.c_str(), 0) && load_lmol_dump(path.c_str(), d)) {
			const int n = static_cast<int>(d.total_molecules());
			stable = (n > 0 && n == prev) ? stable + 1 : 0;
			if (stable >= 2) return n;
			prev = n;
		}
		std::this_thread::sleep_for(std::chrono::milliseconds(50));
	}
	return prev;
}

static int spawn_batch(std::vector<SpawnMoleculeRequest>& reqs, int layer, int auto_bonds)
{
	std::vector<SpawnResult> res(reqs.size());
	return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
		res.data(), layer, nullptr, 0, auto_bonds);
}

static bool setup_bond(const std::string& meter_path)
{
	if (SimAPI_SetSubstances(BOND_SUBSTANCES) == 0) { print_last_error("SetSubstances"); return false; }
	if (SimAPI_SetReactions(BOND_RULES) == 0) { print_last_error("SetReactions"); return false; }
	UniformFillStrategyParameters p{};
	p.particleType      = TYPE_D;
	p.densityFactor     = 0.05f;
	p.temperatureFactor = 2.0f;
	p.seed              = 0x9A05E1u;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled        = 1;
	phys.bond.formation      = 1;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!SimAPI_Initialize(s)) { std::printf("  Initialize failed\n"); return false; }
	if (!register_snapshot_only()) {
		std::printf("  RegisterUnityRender (snapshot-only) failed\n");
		SimAPI_Shutdown();
		return false;
	}
	if (settle_fill() <= 0) { std::printf("  fill never settled\n"); SimAPI_Shutdown(); return false; }

	// Clear a band, then a bonded hex body + a reacting A/B gas next to it.
	if (SimAPI_RemoveMolecules(-45.0, -80.0, 75.0, -40.0, 0) == 0) {
		print_last_error("RemoveMolecules");
		SimAPI_Shutdown();
		return false;
	}
	run_updates(1);
	std::vector<SpawnMoleculeRequest> body, gas;
	{
		const double dy = LATTICE_D * 0.8660254;
		const double x0 = 10.37 - 0.5 * LATTICE_D * 6;
		const double y0 = -60.37 - 0.5 * dy * 6;
		for (int j = 0; j < 6; ++j)
			for (int i = 0; i < 6; ++i) {
				SpawnMoleculeRequest r{};
				r.moleculeTypeId = TYPE_A;
				r.worldX = x0 + i * LATTICE_D + ((j % 2 == 0) ? LATTICE_D * 0.5 : 0.0);
				r.worldY = y0 + j * dy;
				body.push_back(r);
			}
		const double gx0 = 40.37 - 0.5 * LATTICE_D * 6;
		const double gy0 = -60.37 - 0.5 * LATTICE_D * 6;
		for (int j = 0; j < 6; ++j)
			for (int i = 0; i < 6; ++i) {
				SpawnMoleculeRequest r{};
				r.moleculeTypeId = ((i + j) % 2 == 0) ? TYPE_A : TYPE_B;
				r.worldX = gx0 + i * LATTICE_D;
				r.worldY = gy0 + j * LATTICE_D;
				r.velocityX = 0.5f * static_cast<float>(((i * 7 + j * 3) % 5) - 2);
				r.velocityY = 0.5f * static_cast<float>(((i * 3 + j * 5) % 5) - 2);
				gas.push_back(r);
			}
	}
	if (spawn_batch(body, 0, /*autoBonds*/1) != static_cast<int>(body.size())) {
		print_last_error("spawn body");
		SimAPI_Shutdown();
		return false;
	}
	if (spawn_batch(gas, 0, 0) != static_cast<int>(gas.size())) {
		print_last_error("spawn gas");
		SimAPI_Shutdown();
		return false;
	}
	// Maturation: spawns carry the intro-λ and immature molecules do not
	// react — without this the K2/Tail path is idle at the pause point.
	run_updates(40);

	// The writers the pause must skip. The BondZone lives 30 updates: it is
	// alive at the pause point of every schedule below (N = 10).
	if (SimAPI_AddBondZone(-5.0, -75.0, 25.0, -45.0, 0) <= 0) {
		print_last_error("AddBondZone");
		SimAPI_Shutdown();
		return false;
	}
	if (SimAPI_AddThermoZone(25.0, -80.0, 60.0, -40.0, 3.0f, 0.2f, 0) <= 0) {
		print_last_error("AddThermoZone");
		SimAPI_Shutdown();
		return false;
	}
	if (SimAPI_SetEnergyMeter(1, 0, meter_path.c_str()) != 1) {
		print_last_error("SetEnergyMeter");
		SimAPI_Shutdown();
		return false;
	}
	return true;
}

// ============================================================================
// Scene: twolayer — a mech axis with a drive + a pin (cross-layer coupling),
// gravity + Coulomb (charged ions) over a const-active field rect.
// ============================================================================

constexpr int TL_TYPE_A = 0;
constexpr int TL_TYPE_B = 1;
constexpr int TL_TYPE_R = 2;
constexpr int TL_TYPE_CAT = 3;
constexpr int TL_TYPE_AN = 4;

const char* TL_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0 },
    { "name": "CoreB", "mass": 20.0, "sigma": 3.0, "epsilon": 40.0, "color": "00FF00", "size": 3.0 },
    { "name": "IonCore", "mass": 20.0, "sigma": 3.0, "epsilon": 60.0, "color": "FFFFFF", "size": 3.0 }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "B", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "00FF00", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "R", "momentOfInertia": 160.0, "bondable": false, "c": 1, "color": "FFFF00", "size": 8.0,
      "sites": [ { "atom": "CoreB", "x": -2.0, "y": 0.0 },
                 { "atom": "CoreB", "x":  2.0, "y": 0.0 } ] },
    { "name": "CatIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF00FF", "size": 3.0,
      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ],
      "charges": [ { "q": 1.0, "x": 0.0, "y": 0.0 } ] },
    { "name": "AnIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "00FFFF", "size": 3.0,
      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ],
      "charges": [ { "q": -1.0, "x": 0.0, "y": 0.0 } ] }
  ]
})json";

static int spawn_grid(int layer, int cols, int rows, double x0, double y0, double step,
                      float speed, int type_even, int type_odd)
{
	std::vector<SpawnMoleculeRequest> reqs;
	for (int r = 0; r < rows; ++r)
		for (int c = 0; c < cols; ++c) {
			const float ang = static_cast<float>(((r * 7 + c * 13) % 360) * 3.14159265 / 180.0);
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = ((r + c) % 2 == 0) ? type_even : type_odd;
			q.worldX = x0 + c * step;
			q.worldY = y0 + r * step;
			q.velocityX = speed * std::cos(ang);
			q.velocityY = speed * std::sin(ang);
			reqs.push_back(q);
		}
	return spawn_batch(reqs, layer, 0);
}

// with_fields = false is the "mech" scene: the same bodies and gas without
// gravity/Coulomb — inside the determinism scope (the mech fixture
// precedent), so leg B can run on the mech Settle path.
static bool setup_twolayer(bool with_fields)
{
	if (SimAPI_SetSubstances(TL_SUBSTANCES) == 0) { print_last_error("SetSubstances"); return false; }
	if (SimAPI_SetReactions(nullptr) == 0) { print_last_error("SetReactions"); return false; }
	SimPhysicsSettings phys{};
	if (with_fields) {
		phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
		phys.intermolecularGravity.enabled  = 1;
		phys.intermolecularGravity.initialG = 50.0f;
		phys.intermolecularGravity.epsSoft  = fcfg::GRAVITY_EPS_SOFT_DEFAULT;
		phys.intermolecularGravity.lawP     = 2;
		phys.coulomb.enabled = 1;
		phys.coulomb.rPair   = fcfg::COULOMB_R_PAIR_DEFAULT;
	}
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 512, 0 } };
	if (!SimAPI_Initialize(s)) { std::printf("  Initialize failed\n"); return false; }
	if (!register_snapshot_only()) {
		std::printf("  RegisterUnityRender (snapshot-only) failed\n");
		SimAPI_Shutdown();
		return false;
	}
	SimAPI_UpdateCamera(75.0, 75.0, 300.0, 300.0);
	// Field rect = the const-active zone [0, 2)^2 domains.
	if (SimAPI_SetDomainsConstantActive(0.5, 0.5, 149.5, 149.5) != 4) {
		print_last_error("SetDomainsConstantActive");
		SimAPI_Shutdown();
		return false;
	}
	run_updates(8);
	// Residency probe: a mech add validates against the APPLIED active set.
	bool resident = false;
	for (int i = 0; i < 100 && !resident; ++i) {
		const int probe = SimAPI_AddMechBody(107.5, 107.5, 0.0f, 1 | 2 | 4, -1, -1, 30.0f);
		if (probe > 0) { SimAPI_RemoveMechObject(probe); resident = true; break; }
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	if (!resident) { std::printf("  active set never became resident\n"); SimAPI_Shutdown(); return false; }

	const int axis = SimAPI_AddMechBody(30.0, 30.0, 0.0f, 1 | 2, TL_TYPE_R, TL_TYPE_R, 0.0f);
	const int pin  = SimAPI_AddMechBody(45.0, 45.0, 0.0f, 0, TL_TYPE_B, TL_TYPE_B, 0.0f);
	if (axis <= 0 || pin <= 0) { print_last_error("AddMechBody"); SimAPI_Shutdown(); return false; }
	if (SimAPI_SetMechDrive(axis, 3, 2.0f, 320.0f) != 1) {
		print_last_error("SetMechDrive");
		SimAPI_Shutdown();
		return false;
	}
	if (spawn_grid(0, 10, 10, 12.0, 12.0, 3.6, 2.5f, TL_TYPE_A, TL_TYPE_A) != 100 ||
		spawn_grid(0, 8, 8, 85.0, 85.0, 4.0, 1.0f, TL_TYPE_CAT, TL_TYPE_AN) != 64 ||
		spawn_grid(1, 6, 6, 20.0, 20.0, 4.0, 1.5f, TL_TYPE_A, TL_TYPE_A) != 36) {
		print_last_error("spawn");
		SimAPI_Shutdown();
		return false;
	}
	return true;
}

// ============================================================================
// Legs
// ============================================================================

struct Scene {
	const char* name;
	int layers;          // layers to dump
	int n_pre;           // real updates before the pause point
	int n_post;          // real updates after it (leg B)
	bool leg_b;          // in the determinism scope
	bool meter;          // the scene runs the energymeter (stride 1, layer 0)
};

static bool setup(const Scene& sc, const std::string& meter_path)
{
	if (std::strcmp(sc.name, "plain") == 0) return setup_plain();
	if (std::strcmp(sc.name, "bond") == 0) return setup_bond(meter_path);
	if (std::strcmp(sc.name, "mech") == 0) return setup_twolayer(false);
	return setup_twolayer(true);
}

// Closes the meter and returns its layer-0 record count (-1 on failure).
static int close_meter(const std::string& path)
{
	SimAPI_SetEnergyMeter(0, 0, "");
	MeterFileData m;
	if (!load_meter_file(path, m)) return -1;
	return static_cast<int>(m.layer(0).size());
}

// One instance: setup -> n_pre -> [pause leg A] -> n_post -> final dump.
// with_pause = false is leg B's reference side (no refreshes at all).
static bool run_instance(const Scene& sc, bool with_pause, const std::string& final_tag)
{
	const std::string prefix = std::string("pauseinv_") + sc.name;
	const std::string meter_path = harness::out_path(prefix + (with_pause ? "_meter_p.txt" : "_meter_r.txt"));
	if (!setup(sc, meter_path)) {
		CHECK(false, "scene setup");
		return false;
	}
	run_updates(sc.n_pre);

	bool ok = true;
	if (with_pause) {
		const HostState before = capture_host();
		ok &= CHECK(dump_layers(prefix + "_a", sc.layers), "dump A");
		ok &= CHECK(SimAPI_DebugRefresh(REFRESHES) == 1, "DebugRefresh ran (publisher present, Paused)");
		const HostState after = capture_host();
		ok &= CHECK(dump_layers(prefix + "_b", sc.layers), "dump B");
		for (int L = 0; L < sc.layers; ++L) {
			const std::string what = std::string(sc.name) + " leg A layer " + std::to_string(L);
			ok &= CHECK(compare_lcnt(layer_path(prefix + "_a", L), layer_path(prefix + "_b", L),
				what.c_str()), "leg A: content bytes unchanged by the pause");
		}
		const bool host_ok = host_equal(before, after);
		std::printf("  %s leg A host state (counters %s %d/%d, mech %zu objects): %s\n", sc.name,
			before.counters_valid ? "on" : "off", before.committed, before.dropped,
			before.mech.size(), host_ok ? "equal" : "DIFFERS");
		ok &= CHECK(host_ok, "leg A: host-side state unchanged by the pause");
	}

	if (sc.leg_b) {
		run_updates(sc.n_post);
		ok &= CHECK(dump_layers(final_tag, sc.layers), "final dump");
	}
	if (sc.meter) {
		const int records = close_meter(meter_path);
		const int expected = sc.n_pre + (sc.leg_b ? sc.n_post : 0);
		std::printf("  %s meter records = %d (expected %d — one per REAL update)\n",
			sc.name, records, expected);
		ok &= CHECK(records == expected, "energymeter: a pause emits no record");
	}
	SimAPI_Shutdown();
	return ok;
}

static bool run_scene(const Scene& sc)
{
	SECTION(sc.name);
	const std::string prefix = std::string("pauseinv_") + sc.name;
	bool ok = run_instance(sc, true, prefix + "_c");
	if (!sc.leg_b) return ok;
	ok &= run_instance(sc, false, prefix + "_d");
	for (int L = 0; L < sc.layers; ++L) {
		const std::string what = std::string(sc.name) + " leg B layer " + std::to_string(L);
		ok &= CHECK(compare_lcnt(layer_path(prefix + "_c", L), layer_path(prefix + "_d", L),
			what.c_str()), "leg B: paused run continues bit-identically to the unpaused one");
	}
	return ok;
}

}   // namespace pauseinv_test

int RunPauseInv()
{
	using namespace pauseinv_test;
	std::printf("\n=== Pause invariance (pauseinv, K = %d refreshes) ===\n", REFRESHES);
	const Scene scenes[] = {
		//  name        layers n_pre n_post leg_b  meter
		{ "plain",     2,     30,   30,    true,  false },
		{ "bond",      1,     10,   40,    true,  true  },
		{ "mech",      2,     40,   40,    true,  false },
		{ "twolayer",  2,     40,   0,     false, false },
	};
	for (const Scene& sc : scenes) run_scene(sc);
	return harness::summary();
}
