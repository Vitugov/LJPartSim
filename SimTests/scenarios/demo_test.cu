// ============================================================================
// demo_test.cu — frame recorders for the showcase scenes (2026-11-09).
//
// The PHYSICS of every scene is that of the corresponding gate stand (here:
// bondphys_test.cu, P4 core): same catalog numbers for the gas, same thermostat
// law. What differs is the STAGING for the camera:
//   * the gas is placed by a runtime spawn on a seamless hex lattice whose
//     density is given as a FRACTION of the crystal's own (pitch R_EQ·σ = 1.0)
//     instead of the per-domain lattice filler (whose domain margins read as a
//     4×4 grid of separate crystals on screen);
//   * the vessel is the frozen skin of the active set (view 450 = 7×7 domains,
//     live interior [-187.5, 262.5]², filled whole); an optional heavy non-bondable LJ ring exists (wall=1) but
//     a hot gas knocks it apart over a long anneal;
//   * an HONEST hot start (meltT > 0): the buffers are born EMPTY by the spawn
//     (T_buf = 0 — formation sees a cold material while the kinetics are hot,
//     the bondbody «БР-2 dust» artefact), so the scene seeds every buffer at
//     meltT (SimAPI_DebugSeedEInt uniform mode, the bondbody idiom) and holds
//     the melt for `melt` updates under a hot zone before the branches diverge.
//     Both branches replay the identical melt (deterministic schedule), so the
//     divergence is the protocol alone;
//   * uniform gravity (gravity=-1 — the bondbody pick) is a scene knob.
// The run is sampled every N updates into LMOL (molecules) + LBND (bond rows)
// dumps for tools/demo_render.py (contact sheet first — the owner's eyes gate
// — then the clip frames).
//
//   demo bondphys <outdir> [key=value ...]
//     every=25 anneal=1500 cool=3000 ramp=30 dens=1.0 half=224 fill=1.0 wall=0
//     gravity=0 meltT=0 melt=0 meltc=0.2 qc=0.5 vrms=2.5 full=0 cat=0
//     <outdir>/slow/fNNNNN.lmol|.lbnd + timeline.csv   — melt + anneal + cool
//     <outdir>/quench/fNNNNN.lmol|.lbnd + timeline.csv — melt + 250 quench +
//                                                        hold to the same length
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/scenario_utils.h"
#include "common/blueprint_export.h"
#include "scenarios/demo_test.h"

using namespace particle_craft::core::shared;

namespace demo_test {

namespace fs = std::filesystem;

// ---------------------------------------------------------------------------
// Scene «crystal vs dust» — the bondphys P4 gas (type 0, verbatim numbers) plus
// a wall material (type 1): mass at the MASS_LIMIT, deep bond wells, a melt
// window the scene never reaches.
// ---------------------------------------------------------------------------
const char* BONDPHYS_CATALOG =
	R"({"version":5,
	    "atoms":[{"name":"A","mass":12.0,"sigma":3.0,"epsilon":40.0,"color":"FFFFFF","size":3.0,
	              "bond":{"eps_B":300.0,"alpha_bar":6.0}},
	             {"name":"W","mass":500.0,"sigma":3.0,"epsilon":200.0,"color":"9AA0A8","size":3.0}],
	    "molecules":[{"name":"Gas","momentOfInertia":0.0,"bondable":true,"c":8.0,
	                  "melt_window":{"T_lo":1.0,"T_hi":4.0},
	                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]},
	                 {"name":"Wall","momentOfInertia":0.0,"bondable":false,"c":8.0,
	                  "color":"9AA0A8","size":3.0,"sites":[{"atom":"W","x":0.0,"y":0.0}]}]})";

// The bondbody stand's body material (2026-07-27 clean protocol): R = eps_B/eps = 3,
// melt window 4..12 (just under the LJ ordering temperature), c = 10. The bonds set
// higher and release 2.5x less heat than the bondphys gas, so the body finishes
// bonding inside a practical cool.
const char* BONDBODY_CATALOG =
	R"({"version":5,
	    "atoms":[{"name":"A","mass":12.0,"sigma":3.0,"epsilon":40.0,"color":"FFFFFF","size":3.0,
	              "bond":{"eps_B":120.0,"alpha_bar":6.0}},
	             {"name":"W","mass":500.0,"sigma":3.0,"epsilon":200.0,"color":"9AA0A8","size":3.0}],
	    "molecules":[{"name":"Gas","momentOfInertia":0.0,"bondable":true,"c":10.0,
	                  "melt_window":{"T_lo":4.0,"T_hi":12.0},
	                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]},
	                 {"name":"Wall","momentOfInertia":0.0,"bondable":false,"c":10.0,
	                  "color":"9AA0A8","size":3.0,"sites":[{"atom":"W","x":0.0,"y":0.0}]}]})";

constexpr int    T_GAS  = 0;
constexpr int    T_WALL = 1;
constexpr double GAS_MASS    = 12.0;
constexpr double GAS_C       = 8.0;     // heat capacity of the catalog molecule
constexpr double VIEW        = 450.0;   // active set 6×6 domains; skin ≥ 37.5 from the frame
// The active set for camera (0,0) x view 450 is 7x7 domains, x,y in [-225, 300); the
// frozen skin takes 37.5 on each side, so the live interior is [-187.5, 262.5] in
// both axes: centre 37.5, half-width 225. The gas box fills ALL of it by default
// (any vacuum left beside the gas dilutes the stated density).
constexpr double BOX_C       = 37.5;    // centre of the live interior (both axes)
constexpr double GAS_HALF    = 224.0;   // default gas box half-width: up to the frozen skin
constexpr double WALL_R0     = 178.5;   // first wall row
constexpr double R_EQ        = 1.1224620483093730 * 3.0;   // LJ equilibrium distance = crystal pitch (3.367)
constexpr double WALL_PITCH  = R_EQ;
constexpr int    WALL_ROWS   = 3;
constexpr double ZONE_HALF   = 232.0;   // thermostat box covers the whole live interior
constexpr unsigned GAS_SEED  = 0x9B0DD4F4u;

// Thermostat target is a SPEED; T_buf equipartitions to ¼·m·v² (tools_state.h,
// the bondbody calibration). Intents below are in T units and converted here.
inline float zone_v(double t_intent) { return static_cast<float>(2.0 * std::sqrt(t_intent / GAS_MASS)); }

// Scene knobs (command line key=value): the slow branch's protocol and the start.
struct SceneParams {
	int    every   = 25;
	int    anneal  = 1500;  // hold at the window's top (target 1.2 ≈ T 4.3, coupling 0.1)
	int    cool    = 3000;  // total descent length
	int    ramp    = 30;    // descent steps (equal target steps 1.2 → 0.3)
	double dens    = 1.0;   // gas density as a FRACTION of the crystal's (pitch = R_EQ / sqrt(dens))
	double half    = GAS_HALF;
	double fill    = 1.0;   // fraction of the box HEIGHT filled, from the floor up (a slab born
	                        // settled: no free fall, no splash transient under gravity)
	int    wall    = 0;     // 1 = also spawn the heavy LJ ring
	float  gravity = 0.0f;  // uniform gravity, Y component (negative = down)
	double meltT   = 0.0;   // hot-start intent in T units (0 = legacy born-empty buffers, speed vrms)
	int    melt    = 0;     // hot hold before the branches diverge (updates, recorded)
	float  vrms    = 2.5f;  // start rms speed when meltT == 0
	float  meltc   = 0.2f;  // thermostat coupling of the common liquid hold
	float  qc      = 0.5f;  // thermostat coupling of the quench (1 = the fastest the law allows)
	int    cat     = 0;     // 0 = the bondphys gas (window 1..4, eps_B 300, c 8); 1 = the bondbody
	                        //     material (window 4..12, eps_B 120, c 10)
	double heat_c() const { return cat == 1 ? 10.0 : GAS_C; }
	int    full    = 0;     // 1 = the slow branch is ONE stepped descent from the melt speed to 0.3
	                        //     over anneal + cool updates (linear in the speed target) — the LJ
	                        //     lattice of a dense fluid orders far ABOVE the bond window
	double pitch() const { return R_EQ / std::sqrt(std::max(0.05, dens)); }
	float  start_v() const { return meltT > 0.0 ? zone_v(meltT) : vrms; }
};

bool init_world(const SceneParams& sp)
{
	if (SimAPI_SetSubstances(sp.cat == 1 ? BONDBODY_CATALOG : BONDPHYS_CATALOG) != 1) return false;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimPhysicsSettings phys{};
	phys.gravity             = sp.gravity;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 1;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	return SimAPI_Initialize(s) != 0;
}

// Deterministic Gaussian (Box–Muller over a 32-bit LCG).
struct Rng {
	uint32_t s;
	explicit Rng(uint32_t seed) : s(seed ? seed : 1u) {}
	double uniform() {
		s = s * 1664525u + 1013904223u;
		return (s >> 8) * (1.0 / 16777216.0) + 0.5 / 16777216.0;
	}
	double gauss() {
		const double u1 = uniform(), u2 = uniform();
		return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
	}
};

// The vessel: a ring cut out of ONE hex lattice (pitch R_EQ·σ) — every lattice
// point whose Chebyshev radius falls in [WALL_R0, WALL_R0 + WALL_ROWS rows] —
// so there are no construction seams at the corners. One atomic bonded batch
// (autoBonds).
void build_frame(std::vector<SpawnMoleculeRequest>& reqs)
{
	reqs.clear();
	const double dy = WALL_PITCH * 0.8660254;
	const double r_in  = WALL_R0 - 0.5 * dy;
	const double r_out = WALL_R0 + (WALL_ROWS - 0.5) * dy;
	const int jmax = static_cast<int>(r_out / dy) + 2;
	for (int j = -jmax; j <= jmax; ++j) {
		const double y = j * dy;
		const double shift = (j & 1) ? 0.5 * WALL_PITCH : 0.0;
		const int imax = static_cast<int>(r_out / WALL_PITCH) + 2;
		for (int i = -imax; i <= imax; ++i) {
			const double x = i * WALL_PITCH + shift;
			const double rc = std::max(std::fabs(x), std::fabs(y));
			if (rc < r_in || rc > r_out) continue;
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = T_WALL;
			q.worldX = x; q.worldY = y;
			reqs.push_back(q);
		}
	}
}

// The gas: seamless hex lattice at the requested density, Maxwellian velocities
// with rms speed `vrms`.
void build_gas(std::vector<SpawnMoleculeRequest>& reqs, float vrms, double pitch, double half, double fill)
{
	reqs.clear();
	Rng rng(GAS_SEED);
	const double dy = pitch * 0.8660254;
	const float sv = vrms / 1.41421356f;
	int j = 0;
	const double y_top = BOX_C - half + 2.0 * half * std::min(1.0, std::max(0.05, fill));
	for (double y = BOX_C - half + 0.5 * dy; y < y_top; y += dy, ++j) {
		const double shift = (j % 2) ? 0.5 * pitch : 0.0;
		for (double x = BOX_C - half + 0.5 * pitch + shift; x < BOX_C + half; x += pitch) {
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = T_GAS;
			q.worldX = x; q.worldY = y;
			q.velocityX = sv * static_cast<float>(rng.gauss());
			q.velocityY = sv * static_cast<float>(rng.gauss());
			reqs.push_back(q);
		}
	}
}

static bool zone(float target, float coupling)
{
	return SimAPI_AddThermoZone(BOX_C - ZONE_HALF, BOX_C - ZONE_HALF, BOX_C + ZONE_HALF, BOX_C + ZONE_HALF,
		target, coupling, 0) > 0;
}

// Wait until the active set around the camera accepts spawns, place the vessel
// (optional) and the gas, seed the buffers hot (meltT > 0) and let the intro-λ
// ramp run out. Returns the number of gas molecules accepted, -1 on failure.
int stage_vessel_and_gas(const SceneParams& sp)
{
	std::vector<SpawnMoleculeRequest> frame, gas;
	if (sp.wall) build_frame(frame);
	build_gas(gas, sp.start_v(), sp.pitch(), sp.half, sp.fill);
	std::vector<SpawnResult> res;

	// Wait for the active set around the camera to exist: probe with a single
	// molecule at the centre (refused = out of active bounds), then remove it.
	bool ready = false;
	for (int round = 0; round < 200 && !ready; ++round) {
		SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
		SimAPI_Update();
		cudaDeviceSynchronize();
		SpawnMoleculeRequest probe{}; probe.moleculeTypeId = T_GAS;
		probe.worldX = BOX_C; probe.worldY = BOX_C;
		SpawnResult pr{};
		if (SimAPI_SpawnMolecules(&probe, 1, &pr, 0, nullptr, 0, 0) == 1) {
			ready = true;
			SimAPI_RemoveMolecules(BOX_C - 1.0, BOX_C - 1.0, BOX_C + 1.0, BOX_C + 1.0, 0);
			for (int i = 0; i < 3; ++i) SimAPI_Update();
		} else {
			std::this_thread::sleep_for(std::chrono::milliseconds(50));
		}
	}
	if (!ready) { std::cerr << "  active set never came up\n"; return -1; }

	if (sp.wall) {
		res.assign(frame.size(), SpawnResult{});
		const int accw = SimAPI_SpawnMolecules(frame.data(), static_cast<int>(frame.size()),
			res.data(), 0, nullptr, 0, 0);
		std::cout << "  frame: " << accw << " of " << frame.size() << " wall molecules\n";
		for (int i = 0; i < 5; ++i) SimAPI_Update();
	}
	res.assign(gas.size(), SpawnResult{});
	const int acc = SimAPI_SpawnMolecules(gas.data(), static_cast<int>(gas.size()),
		res.data(), 0, nullptr, 0, 0);
	std::cout << "  gas: " << acc << " of " << gas.size() << " accepted (pitch "
	          << sp.pitch() << ", " << sp.dens * 100.0 << "% of the crystal density)\n";
	if (sp.meltT > 0.0) {
		// Honest hot start: the spawn leaves e_int = 0 (buffer-cold material);
		// seed every buffer at meltT and hold the melt under a hot zone.
		SimAPI_Update();                       // materialize the batch first
		cudaDeviceSynchronize();
		const uint32_t quanta = static_cast<uint32_t>(sp.meltT * sp.heat_c() * 128.0 + 0.5);
		const unsigned salt = ((quanta / 64u) << 16) | 0x8000u;
		const int seeded = SimAPI_DebugSeedEInt(0, salt);
		std::cout << "  hot seed: " << seeded << " molecules at T " << sp.meltT
		          << " (" << (quanta / 64u) * 64u << " quanta)\n";
		if (seeded <= 0) return -1;
		if (!zone(zone_v(sp.meltT), sp.meltc)) return -1;
	}
	// let the intro-λ ramp of the spawned gas run out before filming
	for (int i = 0; i < 40; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	return acc;
}

// ---------------------------------------------------------------------------
// Frame recorder
// ---------------------------------------------------------------------------
struct Recorder {
	fs::path dir;
	int every = 5;
	int frame = 0;
	std::ofstream timeline;

	bool open(const fs::path& d, int every_n) {
		dir = d; every = every_n;
		std::error_code ec;
		fs::create_directories(dir, ec);
		timeline.open((dir / "timeline.csv").string());
		if (!timeline) return false;
		timeline << "frame,update,phase\n";
		return true;
	}

	bool snap(int update, const char* phase) {
		SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
		cudaDeviceSynchronize();
		char name[32];
		std::snprintf(name, sizeof(name), "f%05d", frame);
		const std::string mol = (dir / (std::string(name) + ".lmol")).string();
		const std::string bnd = (dir / (std::string(name) + ".lbnd")).string();
		if (!SimAPI_DebugDumpMolecules(mol.c_str(), 0)) return false;
		if (!SimAPI_DebugDumpBonds(bnd.c_str(), 0)) return false;
		timeline << frame << ',' << update << ',' << phase << '\n';
		++frame;
		return true;
	}

	bool run(int& t, int count, const char* phase) {
		for (int i = 0; i < count; ++i) {
			SimAPI_Update();
			++t;
			if (t % every == 0 && !snap(t, phase)) return false;
		}
		return true;
	}
};

// Common opening of both branches: world, staging, first frame, the melt hold.
static bool open_branch(const fs::path& dir, const SceneParams& sp, Recorder& rec, int& t)
{
	if (!init_world(sp)) { std::cerr << "  init failed\n"; return false; }
	if (!rec.open(dir, sp.every)) { SimAPI_Shutdown(); return false; }
	if (stage_vessel_and_gas(sp) <= 0) { SimAPI_Shutdown(); return false; }
	t = 0;
	if (!rec.snap(t, "gas")) { SimAPI_Shutdown(); return false; }
	if (sp.melt > 0 && !rec.run(t, sp.melt, "melt")) { SimAPI_Shutdown(); return false; }
	SimAPI_ClearThermoZones();
	return true;
}

int scene_bondphys(const fs::path& outdir, const SceneParams& sp)
{
	const int every = sp.every;
	const int TOTAL = sp.melt + sp.anneal + sp.cool;   // the slow branch sets the common length
	std::cout << "demo bondphys -> " << outdir.string() << " (every " << every
	          << ", melt " << sp.melt << " @T " << sp.meltT << ", anneal " << sp.anneal
	          << ", cool " << sp.cool << " in " << sp.ramp << " step(s), dens " << sp.dens
	          << ", gravity " << sp.gravity << ", wall " << sp.wall << ", half " << sp.half << ")\n";

	// --- branch 1: slow cool (anneal hold at the window's top, then descend
	//     in `ramp` equal target steps from 1.2 to 0.3; ramp = 1 is the stand)
	{
		Recorder rec; int t = 0;
		if (!open_branch(outdir / "slow", sp, rec, t)) return 1;
		const int ramp = std::max(1, sp.ramp);
		if (sp.full && sp.meltT > 0.0) {
			const float v0 = zone_v(sp.meltT);
			const int span = sp.anneal + sp.cool;
			for (int k = 1; k <= ramp; ++k) {
				const float target = v0 + (0.3f - v0) * static_cast<float>(k) / ramp;
				SimAPI_ClearThermoZones();
				zone(target, 0.2f);
				const int len = span * k / ramp - span * (k - 1) / ramp;
				char phase[32];
				std::snprintf(phase, sizeof(phase), "cool T%.1f", 0.25 * GAS_MASS * target * target);
				if (!rec.run(t, len, phase)) { SimAPI_Shutdown(); return 1; }
			}
		} else {
			if (!zone(1.2f, 0.1f)) { std::cerr << "slow: zone failed\n"; SimAPI_Shutdown(); return 1; }
			if (!rec.run(t, sp.anneal, "anneal")) { SimAPI_Shutdown(); return 1; }
			for (int k = 1; k <= ramp; ++k) {
				const float target = 1.2f + (0.3f - 1.2f) * static_cast<float>(k) / ramp;
				SimAPI_ClearThermoZones();
				zone(target, 0.2f);
				const int len = sp.cool * k / ramp - sp.cool * (k - 1) / ramp;
				char phase[32];
				std::snprintf(phase, sizeof(phase), "cool %.2f", target);
				if (!rec.run(t, len, phase)) { SimAPI_Shutdown(); return 1; }
			}
		}
		if (t % every != 0) rec.snap(t, "cool 0.30");
		std::cout << "  slow: " << rec.frame << " frames\n";
		SimAPI_Shutdown();
	}

	// --- branch 2: hard quench (deep cold, strong coupling, no hold), then
	//     hold cold so both branches share one timeline.
	{
		Recorder rec; int t = 0;
		if (!open_branch(outdir / "quench", sp, rec, t)) return 1;
		if (!zone(0.05f, sp.qc)) { std::cerr << "quench: zone failed\n"; SimAPI_Shutdown(); return 1; }
		if (!rec.run(t, 250, "quench")) { SimAPI_Shutdown(); return 1; }
		if (!rec.run(t, TOTAL - sp.melt - 250, "hold")) { SimAPI_Shutdown(); return 1; }
		if (t % every != 0) rec.snap(t, "hold");
		std::cout << "  quench: " << rec.frame << " frames\n";
		SimAPI_Shutdown();
	}
	return 0;
}

// ---------------------------------------------------------------------------
// Scene «furnace» — the source / sink zones scene. Since the engine feature
// landed (docs/feed_sink_zones_plan.md) the default (`engine=1`) drives the
// inlets and the chimney through SimAPI_AddFeedZone / SimAPI_AddSinkZone; the
// host only observes. `engine=0` runs the original HOST-SIDE PROTOTYPE
// (2026-11-09), described below, for A/B comparison.
//
// Prototype: every `ctl` updates the recorder dumps the molecules,
// counts each source zone's OWN species inside its rect and spawns the deficit
// (SimAPI_SpawnMolecules, overlap-rejected positions, thermal + jet velocity);
// the chimney is a rect emptied by SimAPI_RemoveMolecules on the same cadence.
// The chamber is the live interior of a small active set (the frozen skin is
// the wall). Chemistry = the combust stand's rule shape: Coal + Oxygen ->
// Exhaust, exothermic (deltaE on the coal's chemicalEnergy), Ea-gated; energy
// buffers off (the kick is kinetic), no bonds, no gravity (at this scale a
// gravity that moves dust in reasonable time collapses the gas — H = kT/mg).
// Ignition = a hot thermostat rect over the inlets for `ignlen` updates.
// ---------------------------------------------------------------------------
constexpr int F_COAL = 0, F_OXY = 1, F_EXH = 2;
constexpr double F_MASS[3] = { 12.0, 16.0, 28.0 };

struct FurnaceParams {
	int    every   = 50;     // frame cadence
	int    updates = 12000;  // total length
	int    ctl     = 20;     // zone-control cadence
	int    ignite  = 3000;   // ignition start (update)
	int    ignlen  = 300;    // ignition length
	double ea      = 30.0;   // activation energy of the burn rule
	double de      = 100.0;  // heat of the burn rule
	int    ncoal   = 30;     // coal zone target count
	int    noxy    = 20;     // EACH oxygen zone target count
	float  jet     = 2.0f;   // inlet speed (up)
	float  feedv   = 1.0f;   // inlet thermal rms speed
	float  ignv    = 6.0f;   // ignition zone speed target
	double cam     = 112.5;  // camera centre (both axes)
	double view    = 220.0;  // camera box -> 3x3 domains, live interior 150x150
	double mind    = 3.6;    // minimum birth distance to any molecule (host prototype only)
	// 1 = the ENGINE feed / sink zones (SimAPI_AddFeedZone / AddSinkZone,
	// docs/feed_sink_zones_plan.md) — the acceptance form of the scene;
	// 0 = the original host-side control loop (kept for A/B runs).
	int    engine  = 1;
};

struct FRect {
	double x1, y1, x2, y2;
	bool has(double x, double y) const { return x >= x1 && x < x2 && y >= y1 && y < y2; }
};
struct FZone { FRect r; int type; int target; };
struct FMol { double x, y; float vx, vy; int t; };

static std::string furnace_catalog(double de)
{
	char buf[2048];
	std::snprintf(buf, sizeof(buf), R"json({
  "version": 5,
  "atoms": [
    { "name": "CoalCore", "mass": 12.0, "sigma": 3.0, "epsilon": 40.0, "color": "C9A27A", "size": 3.0 },
    { "name": "OxyCore",  "mass": 16.0, "sigma": 3.0, "epsilon": 2.0,  "color": "3D8BFD", "size": 3.0 },
    { "name": "ExhCore",  "mass": 28.0, "sigma": 3.4, "epsilon": 2.0,  "color": "FFFFFF", "size": 3.4 }
  ],
  "molecules": [
    { "name": "Coal", "chemicalEnergy": %.3f, "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "C9A27A", "size": 3.0,
      "sites": [ { "atom": "CoalCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "Oxygen", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "3D8BFD", "size": 3.0,
      "sites": [ { "atom": "OxyCore", "x": 0.0, "y": 0.0 } ] },
    { "name": "Exhaust", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FFFFFF", "size": 3.4,
      "sites": [ { "atom": "ExhCore", "x": 0.0, "y": 0.0 } ] }
  ]
})json", de);
	return std::string(buf);
}

static std::string furnace_rules(double ea, double de)
{
	char buf[512];
	std::snprintf(buf, sizeof(buf), R"json({
  "version": 1,
  "reactions": [
    { "name": "burn",
      "fusion": { "a": "Coal", "b": "Oxygen", "products": ["Exhaust"] },
      "reactionRadius": 4.5, "activationEnergy": %.3f, "probability": 1.0, "deltaE": %.3f }
  ]
})json", ea, de);
	return std::string(buf);
}

static void print_api_error(const char* what)
{
	char buf[512] = {};
	SimAPI_GetLastError(buf, sizeof(buf));
	std::cerr << "  " << what << " failed: " << buf << "\n";
}

// Dump -> flat world-space molecule list (+ the active domain extent).
static bool furnace_read(const std::string& path, const FurnaceParams& fp, std::vector<FMol>& mols,
                         int* dmin = nullptr, int* dmax = nullptr)
{
	SimAPI_UpdateCamera(fp.cam, fp.cam, fp.view, fp.view);
	cudaDeviceSynchronize();
	if (!SimAPI_DebugDumpMolecules(path.c_str(), 0)) return false;
	LmolDump d;
	if (!load_lmol_dump(path.c_str(), d)) return false;
	mols.clear();
	int lo = 1 << 30, hi = -(1 << 30);
	for (const auto& dom : d.domains) {
		lo = std::min(lo, std::min(dom.offset.x, dom.offset.y));
		hi = std::max(hi, std::max(dom.offset.x, dom.offset.y));
		for (size_t i = 0; i < dom.pos.size(); ++i)
			mols.push_back({ dom.offset.x * 75.0 + dom.pos[i].x, dom.offset.y * 75.0 + dom.pos[i].y,
			                 dom.vel[i].x, dom.vel[i].y, static_cast<int>(dom.type[i]) });
	}
	if (dmin) *dmin = lo;
	if (dmax) *dmax = hi;
	return !d.domains.empty();
}

int scene_furnace(const fs::path& outdir, const FurnaceParams& fp)
{
	std::cout << "demo furnace -> " << outdir.string() << " (updates " << fp.updates << ", ctl " << fp.ctl
	          << ", ignite " << fp.ignite << "+" << fp.ignlen << ", Ea " << fp.ea << ", dE " << fp.de
	          << ", coal " << fp.ncoal << ", oxy 2x" << fp.noxy << ", jet " << fp.jet << ")\n";
	if (SimAPI_SetSubstances(furnace_catalog(fp.de).c_str()) != 1) { print_api_error("SetSubstances"); return 1; }
	if (SimAPI_SetReactions(furnace_rules(fp.ea, fp.de).c_str()) != 1) { print_api_error("SetReactions"); return 1; }
	SimPhysicsSettings phys{};
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!SimAPI_Initialize(s)) { std::cerr << "  init failed\n"; return 1; }

	std::error_code ec;
	const fs::path run = outdir / "run";
	fs::create_directories(run, ec);
	const std::string ctl_path = (outdir / "ctl.lmol").string();
	std::ofstream timeline((run / "timeline.csv").string());
	std::ofstream census((outdir / "census.csv").string());
	timeline << "frame,update,phase\n";
	census << "update,coal,oxygen,exhaust,spawned_coal,spawned_oxy,removed,events,dropped,ke_exhaust\n";

	// Wait for the active set, then read its extent: the chamber is the live
	// interior (domains minus the 37.5 frozen skin on every side).
	bool ready = false;
	for (int round = 0; round < 200 && !ready; ++round) {
		SimAPI_UpdateCamera(fp.cam, fp.cam, fp.view, fp.view);
		SimAPI_Update();
		cudaDeviceSynchronize();
		SpawnMoleculeRequest probe{}; probe.moleculeTypeId = F_OXY;
		probe.worldX = fp.cam; probe.worldY = fp.cam;
		SpawnResult pr{};
		if (SimAPI_SpawnMolecules(&probe, 1, &pr, 0, nullptr, 0, 0) == 1) ready = true;
		else std::this_thread::sleep_for(std::chrono::milliseconds(50));
	}
	if (!ready) { std::cerr << "  active set never came up\n"; SimAPI_Shutdown(); return 1; }
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	std::vector<FMol> mols;
	int dmin = 0, dmax = 0;
	if (!furnace_read(ctl_path, fp, mols, &dmin, &dmax)) { std::cerr << "  first dump failed\n"; SimAPI_Shutdown(); return 1; }
	const double X0 = dmin * 75.0 + 37.5, X1 = (dmax + 1) * 75.0 - 37.5;
	const double cx = 0.5 * (X0 + X1);
	const FRect chamber{ X0, X0, X1, X1 };
	std::cout << "  active domains " << dmin << ".." << dmax << ", chamber [" << X0 << ", " << X1 << "]^2\n";
	SimAPI_RemoveMolecules(fp.cam - 1.0, fp.cam - 1.0, fp.cam + 1.0, fp.cam + 1.0, 0);   // the probe

	// Layout: coal inlet at the bottom centre, an oxygen inlet on each side,
	// the chimney at the top centre, the ignition rect just above the inlets.
	const double yb = X0 + 5.0, yt = yb + 20.0;
	const std::vector<FZone> zones = {
		{ { cx - 20.0, yb, cx + 20.0, yt }, F_COAL, fp.ncoal },
		{ { cx - 52.0, yb, cx - 24.0, yt }, F_OXY,  fp.noxy  },
		{ { cx + 24.0, yb, cx + 52.0, yt }, F_OXY,  fp.noxy  },
	};
	const FRect chimney{ cx - 22.0, X1 - 16.0, cx + 22.0, X1 + 2.0 };
	const FRect igniter{ cx - 45.0, yt, cx + 45.0, yt + 35.0 };
	{
		std::ofstream lay((outdir / "layout.csv").string());
		lay << "name,x1,y1,x2,y2\n";
		lay << "chamber," << chamber.x1 << ',' << chamber.y1 << ',' << chamber.x2 << ',' << chamber.y2 << '\n';
		lay << "coal," << zones[0].r.x1 << ',' << zones[0].r.y1 << ',' << zones[0].r.x2 << ',' << zones[0].r.y2 << '\n';
		lay << "oxygen," << zones[1].r.x1 << ',' << zones[1].r.y1 << ',' << zones[1].r.x2 << ',' << zones[1].r.y2 << '\n';
		lay << "oxygen," << zones[2].r.x1 << ',' << zones[2].r.y1 << ',' << zones[2].r.x2 << ',' << zones[2].r.y2 << '\n';
		lay << "chimney," << chimney.x1 << ',' << chimney.y1 << ',' << chimney.x2 << ',' << chimney.y2 << '\n';
		lay << "igniter," << igniter.x1 << ',' << igniter.y1 << ',' << igniter.x2 << ',' << igniter.y2 << '\n';
	}

	// Engine mode: the three inlets become feed zones (target density =
	// target count / rect area, the jet as the zone vector, the same cadence)
	// and the chimney a sink zone for every species. Nothing below this block
	// touches the molecules from the host any more.
	std::vector<int> feed_ids;
	int sink_id = 0;
	if (fp.engine != 0) {
		for (const FZone& z : zones) {
			const double area = (z.r.x2 - z.r.x1) * (z.r.y2 - z.r.y1);
			const ZoneEntry entry{ z.type, static_cast<float>(z.target / area) };
			const int id = SimAPI_AddFeedZone(z.r.x1, z.r.y1, z.r.x2, z.r.y2, 0, &entry, 1,
				0.0f, fp.jet, fp.feedv, 0.0f, fp.ctl);
			if (id <= 0) { print_api_error("AddFeedZone"); SimAPI_Shutdown(); return 1; }
			feed_ids.push_back(id);
		}
		sink_id = SimAPI_AddSinkZone(chimney.x1, chimney.y1, chimney.x2, chimney.y2, 0, nullptr, 0, fp.ctl);
		if (sink_id <= 0) { print_api_error("AddSinkZone"); SimAPI_Shutdown(); return 1; }
		std::cout << "  engine zones: 3 feed + 1 sink, period " << fp.ctl << "\n";
	}

	Rng rng(0xF00DFACEu);
	const float sv = fp.feedv / 1.41421356f;
	// Birth spacing: never inside the LJ wall of ANY neighbour (r_e = 1.12 sigma = 3.37;
	// a 0.9-sigma birth next to an eps-40 coal atom injects ~265 energy units per pair —
	// the first prototype run heated itself to KE ~4000 by spawning alone).
	const double min_d2 = fp.mind * fp.mind;
	int frame = 0;
	long long tot_coal = 0, tot_oxy = 0, tot_removed = 0;
	int ev_prev = 0;
	const char* phase = "feed";

	for (int t = 0; t <= fp.updates; ++t) {
		if (t == fp.ignite) {
			SimAPI_AddThermoZone(igniter.x1, igniter.y1, igniter.x2, igniter.y2, fp.ignv, 0.5f, 0);
			phase = "ignite";
		}
		if (t == fp.ignite + fp.ignlen) { SimAPI_ClearThermoZones(); phase = "burn"; }

		if (fp.engine != 0 && t % 250 == 0) {
			// Engine mode: the host only OBSERVES — a census dump and the
			// zones' own telemetry (totals are one update stale).
			if (!furnace_read(ctl_path, fp, mols)) { std::cerr << "  census dump failed at " << t << "\n"; break; }
			ZoneInfo zi[8];
			const int nz = SimAPI_GetZones(zi, 8);
			tot_coal = 0; tot_oxy = 0; tot_removed = 0;
			int deficit = 0;
			for (int i = 0; i < nz; ++i) {
				if (zi[i].id == feed_ids[0]) tot_coal += static_cast<long long>(zi[i].bornTotal);
				else if (zi[i].id == sink_id) tot_removed += static_cast<long long>(zi[i].removedTotal);
				else tot_oxy += static_cast<long long>(zi[i].bornTotal);
				deficit += zi[i].lastDeficit;
			}
			int n[3] = { 0, 0, 0 };
			double ke = 0.0;
			for (const FMol& m : mols) {
				if (m.t < 0 || m.t > 2 || !chamber.has(m.x, m.y)) continue;
				++n[m.t];
				if (m.t == F_EXH) ke += 0.5 * F_MASS[F_EXH] * (m.vx * m.vx + m.vy * m.vy);
			}
			int ev = 0, dropped = 0;
			SimAPI_DebugGetCollisionCounters(&ev, &dropped);
			census << t << ',' << n[0] << ',' << n[1] << ',' << n[2] << ',' << tot_coal << ',' << tot_oxy << ','
			       << tot_removed << ',' << ev << ',' << dropped << ',' << (n[2] ? ke / n[2] : 0.0) << '\n';
			if (t % 1000 == 0) {
				std::printf("  t=%6d %-6s coal %4d oxy %4d exhaust %4d | fed coal %lld oxy %lld, removed %lld, events %d (+%d), dropped %d, KE_exh %.1f, feed deficit %d\n",
					t, phase, n[0], n[1], n[2], tot_coal, tot_oxy, tot_removed, ev, ev - ev_prev, dropped,
					n[2] ? ke / n[2] : 0.0, deficit);
				ev_prev = ev;
			}
		}

		if (fp.engine == 0 && t % fp.ctl == 0) {
			if (!furnace_read(ctl_path, fp, mols)) { std::cerr << "  control dump failed at " << t << "\n"; break; }
			// --- sources: top every zone's own species up to its target
			std::vector<SpawnMoleculeRequest> reqs;
			int add_coal = 0, add_oxy = 0;
			for (const FZone& z : zones) {
				int have = 0;
				std::vector<std::pair<double, double>> occ;
				for (const FMol& m : mols) {
					if (m.x > z.r.x1 - 3.5 && m.x < z.r.x2 + 3.5 && m.y > z.r.y1 - 3.5 && m.y < z.r.y2 + 3.5) {
						occ.emplace_back(m.x, m.y);
						if (m.t == z.type && z.r.has(m.x, m.y)) ++have;
					}
				}
				for (int k = have; k < z.target; ++k) {
					for (int tries = 0; tries < 40; ++tries) {
						const double x = z.r.x1 + (z.r.x2 - z.r.x1) * rng.uniform();
						const double y = z.r.y1 + (z.r.y2 - z.r.y1) * rng.uniform();
						bool clash = false;
						for (const auto& o : occ) {
							const double dx = o.first - x, dy = o.second - y;
							if (dx * dx + dy * dy < min_d2) { clash = true; break; }
						}
						if (clash) continue;
						SpawnMoleculeRequest q{};
						q.moleculeTypeId = z.type;
						q.worldX = x; q.worldY = y;
						q.velocityX = sv * static_cast<float>(rng.gauss());
						q.velocityY = fp.jet + sv * static_cast<float>(rng.gauss());
						reqs.push_back(q);
						occ.emplace_back(x, y);
						(z.type == F_COAL ? add_coal : add_oxy)++;
						break;
					}
				}
			}
			if (!reqs.empty()) {
				std::vector<SpawnResult> res(reqs.size());
				SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), res.data(), 0, nullptr, 0, 0);
			}
			tot_coal += add_coal; tot_oxy += add_oxy;
			// --- sink: the chimney swallows whatever is inside it
			int in_chimney = 0;
			for (const FMol& m : mols) if (chimney.has(m.x, m.y)) ++in_chimney;
			if (in_chimney > 0) SimAPI_RemoveMolecules(chimney.x1, chimney.y1, chimney.x2, chimney.y2, 0);
			tot_removed += in_chimney;

			if (t % 250 == 0) {
				int n[3] = { 0, 0, 0 };
				double ke = 0.0;
				for (const FMol& m : mols) {
					if (m.t < 0 || m.t > 2 || !chamber.has(m.x, m.y)) continue;
					++n[m.t];
					if (m.t == F_EXH) ke += 0.5 * F_MASS[F_EXH] * (m.vx * m.vx + m.vy * m.vy);
				}
				int ev = 0, dropped = 0;
				SimAPI_DebugGetCollisionCounters(&ev, &dropped);
				census << t << ',' << n[0] << ',' << n[1] << ',' << n[2] << ',' << tot_coal << ',' << tot_oxy << ','
				       << tot_removed << ',' << ev << ',' << dropped << ',' << (n[2] ? ke / n[2] : 0.0) << '\n';
				if (t % 1000 == 0)
					std::printf("  t=%6d %-6s coal %4d oxy %4d exhaust %4d | fed coal %lld oxy %lld, removed %lld, events %d (+%d), dropped %d, KE_exh %.1f\n",
						t, phase, n[0], n[1], n[2], tot_coal, tot_oxy, tot_removed, ev, ev - ev_prev, dropped,
						n[2] ? ke / n[2] : 0.0);
				if (t % 1000 == 0) ev_prev = ev;
			}
		}

		if (t % fp.every == 0) {
			char name[32];
			std::snprintf(name, sizeof(name), "f%05d.lmol", frame);
			SimAPI_UpdateCamera(fp.cam, fp.cam, fp.view, fp.view);
			cudaDeviceSynchronize();
			if (!SimAPI_DebugDumpMolecules((run / name).string().c_str(), 0)) { std::cerr << "  frame dump failed\n"; break; }
			timeline << frame << ',' << t << ',' << phase << '\n';
			++frame;
		}
		if (t < fp.updates) SimAPI_Update();
	}
	std::cout << "  frames: " << frame << "\n";
	SimAPI_Shutdown();
	return 0;
}

static bool parse_furnace_kv(const char* arg, FurnaceParams& fp)
{
	const char* eq = std::strchr(arg, '=');
	if (!eq) return false;
	const std::string key(arg, eq - arg);
	const char* v = eq + 1;
	if      (key == "every")   fp.every   = std::max(1, std::atoi(v));
	else if (key == "updates") fp.updates = std::max(1, std::atoi(v));
	else if (key == "ctl")     fp.ctl     = std::max(1, std::atoi(v));
	else if (key == "ignite")  fp.ignite  = std::atoi(v);
	else if (key == "ignlen")  fp.ignlen  = std::max(1, std::atoi(v));
	else if (key == "ea")      fp.ea      = std::atof(v);
	else if (key == "de")      fp.de      = std::atof(v);
	else if (key == "ncoal")   fp.ncoal   = std::max(0, std::atoi(v));
	else if (key == "noxy")    fp.noxy    = std::max(0, std::atoi(v));
	else if (key == "jet")     fp.jet     = static_cast<float>(std::atof(v));
	else if (key == "feedv")   fp.feedv   = static_cast<float>(std::atof(v));
	else if (key == "ignv")    fp.ignv    = static_cast<float>(std::atof(v));
	else if (key == "cam")     fp.cam     = std::atof(v);
	else if (key == "view")    fp.view    = std::atof(v);
	else if (key == "mind")    fp.mind    = std::atof(v);
	else if (key == "engine")  fp.engine  = std::atoi(v);
	else return false;
	return true;
}

// ---------------------------------------------------------------------------
// Scene «boiler» — a furnace in a HOUSING, a central flue, two water tanks with
// loose lids (2026-11-10, v2 after the owner's review of the first run; v3 =
// ENGINE feed / sink zones + the portable form, docs/zones_editor_furnace_task.md).
//
// The fire: ENGINE feed zones (SimAPI_AddFeedZone) — two thin blower strips at
// the mouths of the NICHES at the ends of the firebox, each born with a directed
// speed toward the centre (forced draft); the streams meet under the CENTRAL
// flue, whose two walls are the tanks' inner walls (a fire-tube layout). The
// flue's upper part and the two attics are ENGINE sink zones. `mix` picks what
// the strips feed: 0 = fuel left / oxidizer right (a diffusion flame: it burns
// only along the contact line of the two clouds), 1 = the ready MIXTURE in both
// strips (two entries per zone). The host only observes (a census dump + the
// zones' telemetry). Everything solid is the steam stand's idiom: bonded
// P23-lattice pieces (vertical comb) held by PinSpline23 nails, a two-layer
// bond world with formation off and the energy buffers on.
//   * housing = «Firebrick» (P23 atom, small heat capacity), a closed frame
//     with a ledge inside each tank;
//   * heat exchangers = two mirrored «HeatPlate» pieces: a 3-row web (firebox
//     roof = tank floor) + the nailed flue wall + a ledge;
//   * lids = «Lid»: an atom of mass 40 (4 until 2026-12-21) on the same lattice, two rows, NOT
//     nailed — each lid lies on the two ledges of its tank and seals it; steam
//     pressure above the lid's weight lifts it, the steam leaves through the
//     side slots into the attic (a sink) and the lid drops back;
//   * water = the catalog Water, a block on each web; uniform gravity;
//   * ignition = the spark plug (a Pin1_23 electrode at the floor centre).
// `ground` picks the foundation: 1 = the body stands on the frozen skin (the
// v2 stand form), 0 = PORTABLE — the body hangs clear of the skin on a dense
// set of nails (the form a client blueprint needs: the launcher chooses the
// active rect, the skin is not there to lean on).
// Heat reaches the water through the buffer exchange (energy.exchangeBeta, the
// global conduction knob) and the per-substance heat capacities c.
// Run from the repo root (reads Sim/substances.json).
//   demo boiler <outdir> [key=value ...] [export=<StreamingAssets dir>]
//     export: builds the scene, writes blueprints/<name>.json (name=, default
//     boiler) + reactions/boiler.json under the directory and exits (no run).
//   Body variants (2026-12-21): fire=<rows> the firebox height (16; the blower
//     strips keep their size and stay at the floor), fluecap=0 no roof over the
//     flue, fluesink=0 no sink in the flue, atticsink=0 no sinks above the tanks,
//     vent=<columns> a roof opening above each tank, waterh=<height of the water
//     block>, up=<rows of domains simulated above>. lids=0 drops the lids AND their ledges.
// ---------------------------------------------------------------------------
struct BoilerParams {
	int    every   = 100;    // frame cadence
	int    updates = 12000;  // total length after the build
	int    ctl     = 20;     // zone evaluation period
	int    feed    = 1500;   // feed zones opened (the water settles before)
	int    ignite  = 5000;   // spark on (the two streams need time to meet)
	int    ignlen  = 300;    // spark length
	double ea      = 250.0;  // WELL above the head-on impact energy of the two streams (mu = 1: about 25): the
	                         // jets meet under the flue, part of the gas goes up the flue and FALLS BACK under
	                         // gravity at 5..6, and a falling molecule meeting a rising one makes rare pairs above
	                         // 100 — at Ea 60 / 100 the mixture lights itself within ~1500 updates of feeding, at
	                         // 130 in one run of four; 250 held 20 000 updates without a spark
	int    ncoal   = 20;
	int    noxy    = 20;
	float  jet     = 3.5f;   // directed birth speed toward the centre
	double zw      = 8.0;    // thickness of the blower strip at the niche mouth. THIN on purpose: a molecule born
	                         // deep inside a dense cloud loses its directed speed in one free path (the first v2
	                         // runs fed 8..15 per 1000 updates by pressure alone); from a strip thinner than the
	                         // free path the stream leaves freely and the flux is n * v * height
	float  feedv   = 1.0f;
	float  tbuf    = -1.0f;  // T_buf of a newborn; < 0 = equipartition with feedv (m * feedv^2 / 4): a newborn
	                         // with an EMPTY buffer drains its own kinetic energy into it
	int    mix     = 1;      // 0 = fuel left / oxidizer right; 1 = the mixture in both strips (ncoal / noxy are then
	                         // the totals over both strips)
	int    ground  = 0;      // 1 = stand on the frozen skin; 0 = portable (dense nails, clear of the skin)
	int    probe   = 0;      // > 0: for that many updates after `feed` dump after EVERY update and report the
	                         // closest pair of gas molecules (a stand instrument: birth clearance of a mixture)
	float  level   = 250.0f; // spark level (energy units per partner buffer)
	float  gravity = -0.15f;
	int    gramp   = 1200;   // gravity is switched on LINEARLY over this many updates: a step load makes the
	                         // body sag and rebound, and in a frictionless world the kicked lids bounce forever
	float  beta    = 0.5f;   // energy.exchangeBeta
	double elh     = 16.0;   // electrode height above the floor (clear of the floor's pair lists)
	int    lidrows = 2;
	int    water   = 1;      // 0 = no water (structure-only check)
	int    lids    = 1;
	int    weld    = 0;      // 1 = weld every nail to its pocket (BondZone). OFF: with eps_B 500000 the booked
	                         // formation heat is a bomb (the housing read T 39 000 and boiled the water by itself)
	// Variants of the body (2026-12-21, the owner's staging for a video). The defaults are the scene as it was.
	int    fire    = 16;     // firebox height in lattice rows; everything above it moves up with it. The blower
	                         // strips keep the height of the 16-row firebox and stay at the floor
	int    fluecap = 1;      // 0 = no roof over the flue: it opens to the outside
	int    fluesink = 1;     // 0 = no sink zone in the upper part of the flue
	int    atticsink = 1;    // 0 = no sink zones in the attics above the tanks
	double waterh  = 22.0;   // height of the water block in each tank, world units (22 = 8 rows, 100 molecules
	                         // a tank; 47 = 16 rows)
	int    vent    = 0;      // > 0: an opening in the roof above each tank, that many lattice columns wide
	                         // (a tank is 17 columns), centred on the tank: the steam leaves to the outside
	int    up      = 0;      // extra rows of domains simulated above the body (a taller body gets the rows it
	                         // needs by itself)
	std::string name = "boiler";   // export: blueprints/<name>.json (the reactions file stays reactions/boiler.json)
};

struct BMol { double x, y; float vx, vy; int t; uint32_t e; };

// The scene's substances are SHIPPED (Sim/substances.json): Coal / Oxygen / Exhaust,
// Firebrick, HeatPlate, Lid. The numbers the stand needs from them, kept next to
// the catalog's by hand (a mismatch of the first is refused loudly by the
// reactions validator: deltaE must equal Coal's chemicalEnergy):
constexpr double B_DE     = 300.0;  // heat of the burn rule = Coal.chemicalEnergy
constexpr double B_CBRICK = 0.5;    // Firebrick.c  — the housing: small heat capacity
constexpr double B_CPLATE = 1.0;    // HeatPlate.c  — webs and flue walls
constexpr double B_MFUEL  = 2.0;    // mass of the fuel AND of the oxidizer molecule (the exhaust weighs their sum).
                                    // LIGHT on purpose: the scale height kT/(m g) of a cold gas of mass 12..16 under a
                                    // gravity that keeps water down is below one unit — the reagents lie in puddles at
                                    // the niches, nothing mixes and the flue cannot draw. The fuel's LJ well is 5
                                    // (cohesion): at 40 it clumps in the niche and the feed stalls

namespace boiler {
const double AW = 1.1224620483093730 * 2.988038;   // P23 row pitch 3.354
const double CW = AW * 0.86602540378443865;        // column pitch 2.9047
const int    KMAX = 70, JBASE = 60;                // housing box in columns / rows (KMAX even: mirror keeps parity)
static int   JMAX = JBASE;                         // rows of this run: JBASE plus the extra firebox rows
const double BX0 = 75.0 - 0.5 * KMAX * CW;
// The body STANDS ON THE GROUND: row 0 is born 0.1 above the frozen skin's inner edge
// (y = -37.5 for a zone anchored at domain -1); its first sag under gravity dips the
// bottom atoms into the skin, which pins them — a rigid, adiabatic foundation with no
// play (a body hanging on nails alone rattles in the nail pockets and throws the lids).
// `ground=0` re-centres the body in the live interior instead (set per run).
static double BY0 = -37.5 + 0.1;
inline double nx(int k) { return BX0 + k * CW; }
inline double ny(int k, int j) { return BY0 + AW * (j + 0.5 * (k & 1)); }
struct Node { int k, j; int t = -1; };   // t = molecule type override (mixed-material body)

inline void cell7(int i, int j, int oi[7], int oj[7])
{
	const int lo = (i & 1) ? j : j - 1;
	const int hi = (i & 1) ? j + 1 : j;
	const int ii[7] = { i, i, i, i - 1, i - 1, i + 1, i + 1 };
	const int jj[7] = { j, j - 1, j + 1, lo, hi, lo, hi };
	for (int c = 0; c < 7; ++c) { oi[c] = ii[c]; oj[c] = jj[c]; }
}

inline void box(std::vector<Node>& out, int k0, int k1, int j0, int j1, int t = -1)
{
	for (int k = k0; k <= k1; ++k) for (int j = j0; j <= j1; ++j) out.push_back({ k, j, t });
}
inline std::vector<Node> mirrored(const std::vector<Node>& src)
{
	std::vector<Node> o;
	for (const Node& n : src) o.push_back({ KMAX - n.k, n.j, n.t });
	return o;
}

// Spawn one bonded piece minus its nail cells, then nail it. Returns accepted == requested.
static bool spawn_piece(const char* name, std::vector<Node> nodes, const std::vector<Node>& nails,
                        int type, int type_nail, std::vector<int>& nail_ids,
                        std::vector<std::pair<double, double>>* nail_xy = nullptr)
{
	for (const Node& n : nails) {
		int ci[7], cj[7];
		cell7(n.k, n.j, ci, cj);
		std::vector<Node> kept;
		for (const Node& p : nodes) {
			bool hole = false;
			for (int c = 0; c < 7 && !hole; ++c) hole = (p.k == ci[c] && p.j == cj[c]);
			if (!hole) kept.push_back(p);
		}
		nodes.swap(kept);
	}
	std::vector<SpawnMoleculeRequest> reqs;
	for (const Node& p : nodes) {
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = p.t >= 0 ? p.t : type; q.worldX = nx(p.k); q.worldY = ny(p.k, p.j);
		reqs.push_back(q);
	}
	std::vector<SpawnResult> res(reqs.size());
	if (bp_export::recorder() != nullptr) bp_export::recorder()->current_label = name;
	const int acc = bp_export::spawn_call(reqs.data(), static_cast<int>(reqs.size()), res.data(), 0, nullptr, 0, 1);
	std::printf("  piece %-8s %d of %d molecules, %d nails\n", name, acc, static_cast<int>(reqs.size()),
		static_cast<int>(nails.size()));
	if (acc != static_cast<int>(reqs.size())) { print_api_error("piece spawn"); return false; }
	for (const Node& n : nails) {
		const int id = bp_export::add_mech_body(nx(n.k), ny(n.k, n.j), 1.5707963f, 1 | 2, type_nail, -1, 0.0f);
		if (id <= 0) { print_api_error("nail"); return false; }
		nail_ids.push_back(id);
		if (nail_xy) nail_xy->emplace_back(nx(n.k), ny(n.k, n.j));
	}
	return true;
}

// The shipped catalog, whole (the scene's substances are part of it).
static std::string build_catalog()
{
	std::ifstream f("Sim/substances.json", std::ios::binary);
	if (!f) return std::string();
	std::stringstream ss; ss << f.rdbuf();
	return ss.str();
}
} // namespace boiler

static bool boiler_read(const std::string& path, std::vector<BMol>& mols)
{
	cudaDeviceSynchronize();
	if (!SimAPI_DebugDumpMolecules(path.c_str(), 0)) return false;
	LmolDump d;
	if (!load_lmol_dump(path.c_str(), d)) return false;
	mols.clear();
	for (const auto& dom : d.domains)
		for (size_t i = 0; i < dom.pos.size(); ++i)
			mols.push_back({ dom.offset.x * 75.0 + dom.pos[i].x, dom.offset.y * 75.0 + dom.pos[i].y,
			                 dom.vel[i].x, dom.vel[i].y, static_cast<int>(dom.type[i]), dom.e_int[i] });
	return !d.domains.empty();
}

int scene_boiler(const fs::path& outdir, const BoilerParams& bp, const std::string& export_dir)
{
	using namespace boiler;
	std::cout << "demo boiler -> " << outdir.string() << " (updates " << bp.updates << ", feed " << bp.feed
	          << ", ignite " << bp.ignite << "+" << bp.ignlen << ", Ea " << bp.ea << ", dE " << B_DE
	          << ", jet " << bp.jet << ", gravity " << bp.gravity << " (ramp " << bp.gramp << "), beta " << bp.beta
	          << ", mix " << bp.mix << ", ground " << bp.ground << ")\n";
	const bool exporting = !export_dir.empty();
	const int E = std::max(-8, bp.fire - 16);          // extra firebox rows: every row index above the firebox moves by E
	JMAX = JBASE + E;
	// portable: the body's bottom stays where the 60-row body had it (centred on the 4-domain zone); a taller body grows upward
	BY0 = bp.ground ? -37.5 + 0.1 : 75.0 - 0.5 * (JBASE + 0.5) * AW;
	const std::string catalog = build_catalog();
	if (catalog.empty()) { std::cerr << "  Sim/substances.json not readable (run from the repo root)\n"; return 1; }
	const std::vector<std::string> names = bp_export::molecule_names(catalog);
	auto find = [&](const char* n) {
		for (size_t i = 0; i < names.size(); ++i) if (names[i] == n) return static_cast<int>(i);
		return -1;
	};
	const int T_COAL = find("Coal"), T_OXY = find("Oxygen"), T_EXH = find("Exhaust"), T_WATER = find("Water");
	const int T_BRICK = find("Firebrick"), T_PLATE = find("HeatPlate"), T_LID = find("Lid");
	const int T_NAIL = find("PinSpline23"), T_PIN = find("Pin1_23");
	if (T_COAL < 0 || T_OXY < 0 || T_EXH < 0 || T_WATER < 0 || T_BRICK < 0 || T_PLATE < 0 || T_LID < 0 || T_NAIL < 0 || T_PIN < 0) {
		std::cerr << "  a scene substance is missing from the catalog\n"; return 1;
	}
	if (SimAPI_SetSubstances(catalog.c_str()) != 1) { print_api_error("SetSubstances"); return 1; }
	std::string rules;
	{
		char buf[512];
		std::snprintf(buf, sizeof(buf), R"json({
  "version": 1,
  "reactions": [
    { "name": "burn",
      "fusion": { "a": "Coal", "b": "Oxygen", "products": ["Exhaust"] },
      "reactionRadius": 4.5, "activationEnergy": %.3f, "probability": 1.0, "deltaE": %.3f }
  ]
}
)json", bp.ea, B_DE);
		rules = buf;
		if (SimAPI_SetReactions(rules.c_str()) != 1) { print_api_error("SetReactions"); return 1; }
	}
	SimPhysicsSettings phys{};
	phys.gravity = bp.gramp > 0 ? 0.0f : bp.gravity;
	phys.bond.enabled = 1; phys.bond.formation = 0;
	phys.energy.enabled = 1; phys.energy.exchangeBeta = bp.beta;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, /*simulateTwoLayers*/1, 256 } };
	if (!SimAPI_Initialize(s)) { print_api_error("Initialize"); return 1; }
	{
		// rows of domains the body needs (10 units clear of the frozen skin, as the 60-row body has in 4 rows), plus `up`
		const double body_top = BY0 + (JMAX + 0.5) * AW;
		const int rows = std::max(4, static_cast<int>(std::ceil((body_top + 10.0 + 112.5) / 75.0))) + std::max(0, bp.up);
		bool zone_ok;
		if (rows == 4) zone_ok = activate_zone_no_tick(-1, 4, 16);
		else {
			zone_ok = SimAPI_SetDomainsConstantActive(-75.0 + 0.5, -75.0 + 0.5, 225.0 - 0.5, (rows - 1) * 75.0 - 0.5) == 4 * rows;
			for (int i = 0; zone_ok && i < 200; ++i) {
				std::this_thread::sleep_for(std::chrono::milliseconds(25));
				LmolDump d;
				const std::string poll = (outdir / "zone_poll.bin").string();
				std::error_code ecz; fs::create_directories(outdir, ecz);
				if (SimAPI_DebugDumpMolecules(poll.c_str(), 0) == 1 && load_lmol_dump(poll.c_str(), d)
					&& static_cast<int>(d.domains.size()) >= 4 * rows) break;
				if (i == 199) zone_ok = false;
			}
			std::printf("  zone: 4 x %d domains (body top %.1f, %d extra row(s) above)\n", rows, body_top, std::max(0, bp.up));
		}
		if (!zone_ok) { std::cerr << "  zone never came up\n"; SimAPI_Shutdown(); return 1; }
	}

	std::error_code ec;
	const fs::path run = outdir / "run";
	fs::create_directories(run, ec);
	const std::string ctl_path = (outdir / "ctl.lmol").string();
	bp_export::Recorder rec;
	if (exporting) bp_export::recorder() = &rec;

	// ---- solids -----------------------------------------------------------
	// columns: frame 0..6 | left tank 7..23 | flue wall 24..30 | flue 31..39 | flue wall 40..46 | right tank 47..63 | frame 64..70
	// rows:    floor 0..6 | firebox 7..22 | web 23..25 | tank 26.. | ledges 41..43 | lid 44.. | attic | roof 54..60
	const int JL0 = 41 + E, JL1 = 43 + E, JLID = 44 + E;
	std::vector<int> nail_ids;
	std::vector<std::pair<double, double>> nail_xy;
	// the roof opening above the left tank (columns 7..23, centre 15); the right one is its mirror
	const int vent_k0 = 15 - (bp.vent - 1) / 2, vent_k1 = 15 + bp.vent / 2;
	auto in_vent = [&](int k) { return bp.vent > 0 && k >= vent_k0 && k <= vent_k1; };
	{
		std::vector<Node> housing;
		for (int k = 0; k <= KMAX; ++k) for (int j = 0; j <= JMAX; ++j)
			if (k <= 6 || k >= KMAX - 6 || j <= 6
				|| (j >= JMAX - 6 && (bp.fluecap || k < 31 || k > 39) && !in_vent(k) && !in_vent(KMAX - k))) housing.push_back({ k, j });
		if (bp.lids) { box(housing, 7, 11, JL0, JL1); box(housing, KMAX - 11, KMAX - 7, JL0, JL1); }
		// ONE bonded body of two materials: the frame and its ledges are Firebrick, the
		// webs, the flue walls and their ledges are HeatPlate (same atom — autoBonds
		// joins them); nothing hangs on nails alone, the lids' four ledges cannot move
		// against each other.
		std::vector<Node> plate;
		box(plate, 7, 23, 23 + E, 25 + E, T_PLATE);      // web: firebox roof = tank floor
		box(plate, 24, 30, 21 + E, JMAX - 7, T_PLATE);   // flue wall, up to the roof
		if (bp.lids) box(plate, 19, 23, JL0, JL1, T_PLATE);   // ledge
		const std::vector<Node> plate_r = mirrored(plate);
		housing.insert(housing.end(), plate.begin(), plate.end());
		housing.insert(housing.end(), plate_r.begin(), plate_r.end());
		// ground=1: six nails, the frozen skin under the floor is the foundation.
		// ground=0: nothing to stand on — twenty nails (frame sides / floor / roof
		// and the two flue walls), so the body neither sags nor rattles in its pockets.
		std::vector<Node> hn = { {3, 15}, {3, 48 + E}, {KMAX - 3, 15}, {KMAX - 3, 48 + E},
		                         {20, JMAX - 3}, {50, JMAX - 3} };
		if (!bp.ground) {
			hn.clear();
			for (int j : { 10, 25 + E, 40 + E, 54 + E }) { hn.push_back({ 3, j }); hn.push_back({ KMAX - 3, j }); }
			// a taller firebox: its side walls get nails of their own, 15 rows apart as the rest
			for (int j = 25; j <= 25 + E - 8; j += 15) { hn.push_back({ 3, j }); hn.push_back({ KMAX - 3, j }); }
			// with a vent the roof nail above each tank moves to the strip left between the vent and the frame
			const int kr = bp.vent > 0 ? 9 : 14;
			for (int k : { 14, 28, 42, 56 }) hn.push_back({ k, 3 });
			for (int k : { kr, 28, 42, KMAX - kr }) hn.push_back({ k, JMAX - 3 });
			for (int j : { 32 + E, 46 + E }) { hn.push_back({ 27, j }); hn.push_back({ KMAX - 27, j }); }
		}
		if (!spawn_piece("body", housing, hn, T_BRICK, T_NAIL, nail_ids, &nail_xy)) { SimAPI_Shutdown(); return 1; }
		if (bp.lids) {
			std::vector<Node> lid;
			box(lid, 9, 21, JLID, JLID + bp.lidrows - 1);
			if (!spawn_piece("lid L", lid, {}, T_LID, T_NAIL, nail_ids)) { SimAPI_Shutdown(); return 1; }
			if (!spawn_piece("lid R", mirrored(lid), {}, T_LID, T_NAIL, nail_ids)) { SimAPI_Shutdown(); return 1; }
		}
	}
	// geometry in world units
	const double cx = nx(KMAX / 2);
	const double fire_x0 = nx(6) + 3.5;                                    // firebox free left edge
	const double floor_y = ny(0, 6) + 0.5 * AW;                            // floor top face
	const double web_y0 = ny(0, 23 + E), web_y1 = ny(0, 25 + E) + 0.5 * AW;   // plate web
	const double roof_y = ny(0, JMAX - 6);
	auto mirror = [&](const FRect& r) { return FRect{ 2.0 * cx - r.x2, r.y1, 2.0 * cx - r.x1, r.y2 }; };
	// blower strip, left niche mouth: the height of the 16-row firebox, standing on the floor
	const FRect coal_r{ fire_x0 + 26.5 - bp.zw, floor_y + 4.0, fire_x0 + 26.5, ny(0, 23) - 4.0 };
	const FRect oxy_r = mirror(coal_r);                                                    // right niche
	const FRect flue_sink{ nx(30) + 3.6, web_y1 + 28.0, nx(40) - 3.6, roof_y - 4.0 };
	const FRect tankL{ nx(6) + 4.0, web_y1 + 4.0, nx(24) - 4.0, web_y1 + 4.0 + bp.waterh };
	const FRect tankR = mirror(tankL);
	const FRect atticL{ nx(6) + 4.0, ny(0, JLID + bp.lidrows + 4), nx(24) - 4.0, roof_y - 4.0 };
	const FRect atticR = mirror(atticL);
	const double el_x = cx, el_y = floor_y + bp.elh;
	rec.current_label = "electrode";
	const int electrode = bp_export::add_mech_body(el_x, el_y, 0.0f, 7, T_PIN, -1, 0.0f);
	if (electrode <= 0) { print_api_error("electrode"); SimAPI_Shutdown(); return 1; }
	bp_export::note_mech_spark(electrode, bp.level, bp.ignlen);
	for (int i = 0; i < 40; ++i) SimAPI_Update();      // payloads leave their ghost phase
	if (bp.weld) {
		// the steam stand's thin-wall standard, applied to every nail: one-shot
		// BondZones weld the payload to its pocket ring
		int zones_ok = 0;
		for (const auto& w : nail_xy)
			if (SimAPI_AddBondZone(w.first - 7.0, w.second - 7.0, w.first + 7.0, w.second + 7.0, 0) > 0) ++zones_ok;
		std::printf("  welded %d of %d nails\n", zones_ok, static_cast<int>(nail_xy.size()));
		for (int i = 0; i < 35; ++i) SimAPI_Update();
	}

	int n_water = 0;
	if (bp.water) {
		const double pitch = 1.1224620483093730 * 3.166, dy = pitch * 0.8660254;
		std::vector<SpawnMoleculeRequest> reqs;
		for (const FRect& wr : { tankL, tankR }) {
			int row = 0;
			for (double y = wr.y1; y <= wr.y2; y += dy, ++row)
				for (double x = wr.x1 + ((row & 1) ? 0.5 * pitch : 0.0); x <= wr.x2; x += pitch) {
					SpawnMoleculeRequest q{}; q.moleculeTypeId = T_WATER; q.worldX = x; q.worldY = y;
					reqs.push_back(q);
				}
		}
		std::vector<SpawnResult> res(reqs.size());
		rec.current_label = "water";
		n_water = bp_export::spawn_call(reqs.data(), static_cast<int>(reqs.size()), res.data(), 0, nullptr, 0, 0);
		std::printf("  water: %d of %d molecules (two tanks)\n", n_water, static_cast<int>(reqs.size()));
	}
	{
		std::ofstream lay((outdir / "layout.csv").string());
		lay << "name,x1,y1,x2,y2\n";
		auto row = [&](const char* n, const FRect& r) { lay << n << ',' << r.x1 << ',' << r.y1 << ',' << r.x2 << ',' << r.y2 << '\n'; };
		row("frame", FRect{ nx(0) - 4.0, ny(0, 0) - 4.0, nx(KMAX) + 4.0, ny(0, JMAX) + 6.0 });
		row("coal", coal_r); row("oxygen", oxy_r); if (bp.fluesink) row("sink", flue_sink);
		if (bp.lids && bp.atticsink) { row("sink", atticL); row("sink", atticR); }
		std::ofstream ty((outdir / "types.csv").string());
		ty << "name,id,c\n";
		ty << "coal," << T_COAL << ",1\noxygen," << T_OXY << ",1\nexhaust," << T_EXH << ",1\nwater," << T_WATER << ",10\n";
		ty << "brick," << T_BRICK << ',' << B_CBRICK << "\nplate," << T_PLATE << ',' << B_CPLATE << "\nlid," << T_LID << ",1\n";
		ty << "nail," << T_NAIL << ",10\nelectrode," << T_PIN << ",10\n";
	}

	// ---- the engine zones --------------------------------------------------
	// Feed: the two blower strips, born CLOSED and opened at `feed` (in a client
	// blueprint the owner opens the valves). Sinks: the flue's upper part and the
	// two attics, every species (a sink never removes bonded matter — the lids).
	const float tbuf = bp.tbuf >= 0.0f ? bp.tbuf : static_cast<float>(0.25 * B_MFUEL * bp.feedv * bp.feedv);
	const double strip_area = (coal_r.x2 - coal_r.x1) * (coal_r.y2 - coal_r.y1);
	auto add_feed = [&](const FRect& r, double n_coal, double n_oxy, float dir) {
		ZoneEntry e[2]; int n = 0;
		if (n_coal > 0.0) e[n++] = ZoneEntry{ T_COAL, static_cast<float>(n_coal / strip_area) };
		if (n_oxy > 0.0)  e[n++] = ZoneEntry{ T_OXY,  static_cast<float>(n_oxy / strip_area) };
		return bp_export::add_feed_zone(r.x1, r.y1, r.x2, r.y2, 0, e, n, dir * bp.jet, 0.0f, bp.feedv, tbuf, bp.ctl, false);
	};
	const int feed_l = bp.mix ? add_feed(coal_r, 0.5 * bp.ncoal, 0.5 * bp.noxy, +1.0f) : add_feed(coal_r, bp.ncoal, 0.0, +1.0f);
	const int feed_r = bp.mix ? add_feed(oxy_r, 0.5 * bp.ncoal, 0.5 * bp.noxy, -1.0f) : add_feed(oxy_r, 0.0, bp.noxy, -1.0f);
	if (feed_l <= 0 || feed_r <= 0) { print_api_error("AddFeedZone"); SimAPI_Shutdown(); return 1; }
	const int sink_flue = bp.fluesink
		? bp_export::add_sink_zone(flue_sink.x1, flue_sink.y1, flue_sink.x2, flue_sink.y2, 0, nullptr, 0, bp.ctl, true) : 0;
	int sink_al = 0, sink_ar = 0;
	const bool attic_sinks = bp.lids && bp.atticsink;
	if (attic_sinks) {
		sink_al = bp_export::add_sink_zone(atticL.x1, atticL.y1, atticL.x2, atticL.y2, 0, nullptr, 0, bp.ctl, true);
		sink_ar = bp_export::add_sink_zone(atticR.x1, atticR.y1, atticR.x2, atticR.y2, 0, nullptr, 0, bp.ctl, true);
	}
	if ((bp.fluesink && sink_flue <= 0) || (attic_sinks && (sink_al <= 0 || sink_ar <= 0))) { print_api_error("AddSinkZone"); SimAPI_Shutdown(); return 1; }
	std::printf("  engine zones: 2 feed (strip density coal %.4f oxy %.4f per unit^2, T_buf %.2f) + %d sink, period %d\n",
		(bp.mix ? 0.5 * bp.ncoal : bp.ncoal) / strip_area, (bp.mix ? 0.5 * bp.noxy : bp.noxy) / strip_area, tbuf,
		(attic_sinks ? 2 : 0) + (bp.fluesink ? 1 : 0), bp.ctl);

	if (exporting) {
		// The blueprint: every recorded batch / body / zone at its birth pose, the
		// autoBonds graphs read back from the live catalog, the world envelope and
		// the reactions document next to it.
		bp_export::recorder() = nullptr;
		char err[256] = {};
		const int bonds = bp_export::resolve_auto_bonds(rec, 0, err, sizeof(err));
		if (bonds < 0) { std::cerr << "  export: " << err << "\n"; SimAPI_Shutdown(); return 1; }
		bp_export::print_summary(rec);
		bp_export::WorldEnvelope world;
		world.gravity = bp.gravity; world.exchange_beta = bp.beta; world.reactions_file = "boiler.json";
		world.gravity_ramp = bp.gramp;
		const bool ok = bp_export::ensure_dir(export_dir + "/blueprints") && bp_export::ensure_dir(export_dir + "/reactions")
			&& bp_export::write_document(export_dir + "/blueprints/" + bp.name + ".json", rec, names, "substances.json", &world,
				bp_export::Selection::whole({}))
			&& bp_export::write_text(export_dir + "/reactions/boiler.json", rules);
		std::printf("  export: %d bonds resolved -> %s/blueprints/%s.json + reactions/boiler.json (%s)\n",
			bonds, export_dir.c_str(), bp.name.c_str(), ok ? "written" : "FAILED");
		SimAPI_Shutdown();
		return ok ? 0 : 1;
	}

	std::ofstream timeline((run / "timeline.csv").string());
	std::ofstream census((outdir / "census.csv").string());
	timeline << "frame,update,phase\n";
	census << "update,coal,oxygen,exhaust,water,vapor,T_exhaust,T_web,T_wall,T_brick,T_water,kT_water,"
	          "fed_left,fed_right,removed,steam_out,events,dropped,feed_deficit,max_brick_shift,lidL_y,lidR_y,lidL_tilt,lidR_tilt\n";
	std::vector<BMol> mols;
	int frame = 0, ev_prev = 0;
	double pool_top = tankL.y2, lid0 = 0.0;
	bool lid0_set = false;
	const char* phase = "settle";

	for (int t = 0; t <= bp.updates; ++t) {
		if (bp.gramp > 0 && t <= bp.gramp && t % 10 == 0)
			SimAPI_SetGravity(0.0f, bp.gravity * static_cast<float>(t) / static_cast<float>(bp.gramp));
		if (t == bp.feed) {
			SimAPI_SetZoneEnabled(feed_l, 1); SimAPI_SetZoneEnabled(feed_r, 1);
			phase = "feed";
		}
		if (t == bp.ignite) {
			if (SimAPI_SetMechSpark(electrode, bp.level, bp.ignlen) != 1) print_api_error("SetMechSpark");
			phase = "ignite";
		}
		if (t == bp.ignite + bp.ignlen) phase = "burn";

		if (t % 250 == 0) {
			// The host only OBSERVES: a census dump and the zones' own telemetry
			// (totals are one update stale).
			if (!boiler_read(ctl_path, mols)) { std::cerr << "  census dump failed at " << t << "\n"; break; }
			ZoneInfo zi[8];
			const int nz = SimAPI_GetZones(zi, 8);
			long long fed_l = 0, fed_r = 0, tot_removed = 0, tot_steam = 0;
			int deficit = 0;
			for (int i = 0; i < nz; ++i) {
				if (zi[i].id == feed_l) fed_l = static_cast<long long>(zi[i].bornTotal);
				else if (zi[i].id == feed_r) fed_r = static_cast<long long>(zi[i].bornTotal);
				else if (zi[i].id == sink_flue) tot_removed = static_cast<long long>(zi[i].removedTotal);
				else tot_steam += static_cast<long long>(zi[i].removedTotal);
				deficit += zi[i].lastDeficit;
			}
			int n[4] = { 0, 0, 0, 0 }, vapor = 0, nweb = 0, nwall = 0, nbrick = 0, nl[2] = { 0, 0 };
			double e_exh = 0, e_web = 0, e_wall = 0, e_brick = 0, e_water = 0, ke_water = 0, shift = 0;
			double ly[2] = { 0, 0 }, lend[2][2] = { { 0, 0 }, { 0, 0 } }; int nend[2][2] = { { 0, 0 }, { 0, 0 } };
			std::vector<double> wy;
			for (const BMol& m : mols) {
				const double e = m.e / 128.0;
				if (m.t == T_COAL) ++n[0];
				else if (m.t == T_OXY) ++n[1];
				else if (m.t == T_EXH) { ++n[2]; e_exh += e; }
				else if (m.t == T_WATER) {
					++n[3]; e_water += e; wy.push_back(m.y);
					ke_water += 0.5 * 18.0 * (m.vx * m.vx + m.vy * m.vy);
				}
				else if (m.t == T_PLATE) {
					if (m.y < web_y1 + 1.0 && (m.x < nx(24) - 1.0 || m.x > nx(46) + 1.0)) { ++nweb; e_web += e; }
					else { ++nwall; e_wall += e; }
				}
				else if (m.t == T_LID) {
					const int side = m.x < cx ? 0 : 1;
					ly[side] += m.y; ++nl[side];
					const double mid = side == 0 ? 0.5 * (nx(9) + nx(21)) : 0.5 * (nx(49) + nx(61));
					const int end = m.x < mid ? 0 : 1;
					lend[side][end] += m.y; ++nend[side][end];
				}
				else if (m.t == T_BRICK) {
					++nbrick; e_brick += e;
					const double fk = (m.x - BX0) / CW, k0 = std::floor(fk + 0.5);
					const double fj = (m.y - BY0) / AW - 0.5 * (static_cast<long long>(k0) & 1), j0 = std::floor(fj + 0.5);
					shift = std::max(shift, std::hypot((fk - k0) * CW, (fj - j0) * AW));
				}
			}
			std::sort(wy.begin(), wy.end());
			if (t == bp.feed && !wy.empty()) pool_top = wy[static_cast<size_t>(0.95 * (wy.size() - 1))];
			for (double y : wy) if (y > pool_top + 8.0) ++vapor;
			const double lidL = nl[0] ? ly[0] / nl[0] : 0.0, lidR = nl[1] ? ly[1] / nl[1] : 0.0;
			if (!lid0_set && t >= 500 && nl[0]) { lid0 = 0.5 * (lidL + lidR); lid0_set = true; }
			auto tilt = [&](int sd) {
				return (nend[sd][0] && nend[sd][1]) ? lend[sd][1] / nend[sd][1] - lend[sd][0] / nend[sd][0] : 0.0;
			};
			int ev = 0, dropped = 0;
			SimAPI_DebugGetCollisionCounters(&ev, &dropped);
			const double T_exh = n[2] ? e_exh / n[2] : 0.0, T_web = nweb ? e_web / nweb / B_CPLATE : 0.0;
			const double T_wall = nwall ? e_wall / nwall / B_CPLATE : 0.0, T_brick = nbrick ? e_brick / nbrick / B_CBRICK : 0.0;
			const double T_water = n[3] ? e_water / n[3] / 10.0 : 0.0, kT_water = n[3] ? ke_water / n[3] : 0.0;
			census << t << ',' << n[0] << ',' << n[1] << ',' << n[2] << ',' << n[3] << ',' << vapor << ','
			       << T_exh << ',' << T_web << ',' << T_wall << ',' << T_brick << ',' << T_water << ',' << kT_water << ','
			       << fed_l << ',' << fed_r << ',' << tot_removed << ',' << tot_steam << ',' << ev << ',' << dropped << ','
			       << deficit << ',' << shift << ',' << lidL << ',' << lidR << ',' << tilt(0) << ',' << tilt(1) << '\n';
			if (t % 500 == 0) {
				std::printf("  t=%6d %-6s coal %3d oxy %3d (fed %lld+%lld, deficit %d) exh %3d (out %lld) water %3d (vapor %3d, steam out %lld) | T exh %.0f web %.1f wall %.1f brick %.1f water %.2f (kT %.1f) | events %d (+%d) | lids %+.2f %+.2f shift %.2f\n",
					t, phase, n[0], n[1], fed_l, fed_r, deficit, n[2], tot_removed, n[3], vapor, tot_steam, T_exh, T_web, T_wall, T_brick, T_water, kT_water,
					ev, ev - ev_prev, lid0_set ? lidL - lid0 : 0.0, lid0_set ? lidR - lid0 : 0.0, shift);
				ev_prev = ev;
			}
		}

		if (t % bp.every == 0) {
			char name[32];
			std::snprintf(name, sizeof(name), "f%05d.lmol", frame);
			cudaDeviceSynchronize();
			if (!SimAPI_DebugDumpMolecules((run / name).string().c_str(), 0)) { std::cerr << "  frame dump failed\n"; break; }
			timeline << frame << ',' << t << ',' << phase << '\n';
			++frame;
		}
		if (t < bp.updates) SimAPI_Update();
		if (bp.probe > 0 && t >= bp.feed && t < bp.feed + bp.probe && boiler_read(ctl_path, mols)) {
			// closest gas-gas pair right after this update (a newborn is at its birth point)
			std::vector<const BMol*> gas;
			for (const BMol& m : mols) if (m.t == T_COAL || m.t == T_OXY) gas.push_back(&m);
			double best = 1e30; const BMol* pa = nullptr; const BMol* pb = nullptr;
			for (size_t i = 0; i < gas.size(); ++i) for (size_t j = i + 1; j < gas.size(); ++j) {
				const double d = std::hypot(gas[i]->x - gas[j]->x, gas[i]->y - gas[j]->y);
				if (d < best) { best = d; pa = gas[i]; pb = gas[j]; }
			}
			if (pa && best < 3.0)
				std::printf("  probe t=%d gas %zu closest %.3f: %s (%.2f, %.2f) v (%.2f, %.2f) - %s (%.2f, %.2f) v (%.2f, %.2f)\n",
					t + 1, gas.size(), best, pa->t == T_COAL ? "coal" : "oxy", pa->x, pa->y, pa->vx, pa->vy,
					pb->t == T_COAL ? "coal" : "oxy", pb->x, pb->y, pb->vx, pb->vy);
		}
	}
	std::cout << "  frames: " << frame << ", nails " << nail_ids.size() << "\n";
	SimAPI_Shutdown();
	return 0;
}

static bool parse_boiler_kv(const char* arg, BoilerParams& bp)
{
	const char* eq = std::strchr(arg, '=');
	if (!eq) return false;
	const std::string key(arg, eq - arg);
	const char* v = eq + 1;
	if      (key == "every")   bp.every   = std::max(1, std::atoi(v));
	else if (key == "updates") bp.updates = std::max(1, std::atoi(v));
	else if (key == "ctl")     bp.ctl     = std::max(1, std::atoi(v));
	else if (key == "feed")    bp.feed    = std::atoi(v);
	else if (key == "ignite")  bp.ignite  = std::atoi(v);
	else if (key == "ignlen")  bp.ignlen  = std::max(1, std::atoi(v));
	else if (key == "ea")      bp.ea      = std::atof(v);
	else if (key == "ncoal")   bp.ncoal   = std::max(0, std::atoi(v));
	else if (key == "noxy")    bp.noxy    = std::max(0, std::atoi(v));
	else if (key == "jet")     bp.jet     = static_cast<float>(std::atof(v));
	else if (key == "zw")      bp.zw      = std::max(2.0, std::atof(v));
	else if (key == "feedv")   bp.feedv   = static_cast<float>(std::atof(v));
	else if (key == "tbuf")    bp.tbuf    = static_cast<float>(std::atof(v));
	else if (key == "mix")     bp.mix     = std::atoi(v);
	else if (key == "ground")  bp.ground  = std::atoi(v);
	else if (key == "probe")   bp.probe   = std::atoi(v);
	else if (key == "level")   bp.level   = static_cast<float>(std::atof(v));
	else if (key == "gravity") bp.gravity = static_cast<float>(std::atof(v));
	else if (key == "gramp")   bp.gramp   = std::max(0, std::atoi(v));
	else if (key == "beta")    bp.beta    = static_cast<float>(std::atof(v));
	else if (key == "elh")     bp.elh     = std::atof(v);
	else if (key == "lidrows") bp.lidrows = std::max(1, std::atoi(v));
	else if (key == "water")   bp.water   = std::atoi(v) != 0;
	else if (key == "lids")    bp.lids    = std::atoi(v) != 0;
	else if (key == "weld")    bp.weld    = std::atoi(v) != 0;
	else if (key == "fire")    bp.fire    = std::clamp(std::atoi(v), 8, 80);
	else if (key == "fluecap") bp.fluecap = std::atoi(v) != 0;
	else if (key == "fluesink") bp.fluesink = std::atoi(v) != 0;
	else if (key == "atticsink") bp.atticsink = std::atoi(v) != 0;
	else if (key == "waterh")  bp.waterh  = std::clamp(std::atof(v), 3.0, 80.0);
	else if (key == "vent")    bp.vent    = std::clamp(std::atoi(v), 0, 9);
	else if (key == "up")      bp.up      = std::clamp(std::atoi(v), 0, 8);
	else if (key == "name")    bp.name    = v;
	else return false;
	return true;
}

static bool parse_kv(const char* arg, SceneParams& sp)
{
	const char* eq = std::strchr(arg, '=');
	if (!eq) return false;
	const std::string key(arg, eq - arg);
	const char* v = eq + 1;
	if      (key == "every")   sp.every   = std::max(1, std::atoi(v));
	else if (key == "anneal")  sp.anneal  = std::max(0, std::atoi(v));
	else if (key == "cool")    sp.cool    = std::max(1, std::atoi(v));
	else if (key == "ramp")    sp.ramp    = std::max(1, std::atoi(v));
	else if (key == "dens")    sp.dens    = std::min(1.05, std::max(0.05, std::atof(v)));
	else if (key == "half")    sp.half    = std::min(224.0, std::max(50.0, std::atof(v)));
	else if (key == "fill")    sp.fill    = std::min(1.0, std::max(0.05, std::atof(v)));
	else if (key == "wall")    sp.wall    = std::atoi(v) != 0;
	else if (key == "gravity") sp.gravity = static_cast<float>(std::atof(v));
	else if (key == "meltT")   sp.meltT   = std::max(0.0, std::atof(v));
	else if (key == "melt")    sp.melt    = std::max(0, std::atoi(v));
	else if (key == "vrms")    sp.vrms    = static_cast<float>(std::atof(v));
	else if (key == "full")    sp.full    = std::atoi(v) != 0;
	else if (key == "cat")     sp.cat     = std::atoi(v) == 1 ? 1 : 0;
	else if (key == "meltc")   sp.meltc   = std::min(1.0f, std::max(0.01f, static_cast<float>(std::atof(v))));
	else if (key == "qc")      sp.qc      = std::min(1.0f, std::max(0.01f, static_cast<float>(std::atof(v))));
	else return false;
	return true;
}

} // namespace demo_test

int RunDemo(int argc, char** argv)
{
	using namespace demo_test;
	// argv[0] = "demo" (the dispatcher passes argv + 1), argv[1] = scene name
	if (argc < 3) {
		std::cerr << "usage: demo bondphys <outdir> [every=25] [anneal=1500] [cool=3000] [ramp=30] "
		             "[dens=1.0] [half=224] [wall=0] [gravity=0] [meltT=0] [melt=0] [vrms=2.5] [full=0]\n";
		return 2;
	}
	const std::string scene = argv[1];
	const fs::path outdir = argv[2];
	if (scene == "furnace") {
		FurnaceParams fp;
		for (int i = 3; i < argc; ++i) {
			if (!parse_furnace_kv(argv[i], fp)) {
				std::cerr << "demo furnace: bad argument '" << argv[i] << "'\n";
				return 2;
			}
		}
		return scene_furnace(outdir, fp);
	}
	if (scene == "boiler") {
		BoilerParams bp;
		std::string export_dir;
		for (int i = 3; i < argc; ++i) {
			if (std::strncmp(argv[i], "export=", 7) == 0) { export_dir = argv[i] + 7; continue; }
			if (!parse_boiler_kv(argv[i], bp)) {
				std::cerr << "demo boiler: bad argument '" << argv[i] << "'\n";
				return 2;
			}
		}
		return scene_boiler(outdir, bp, export_dir);
	}
	SceneParams sp;
	for (int i = 3; i < argc; ++i) {
		if (!parse_kv(argv[i], sp)) {
			std::cerr << "demo: bad argument '" << argv[i] << "' (expected key=value)\n";
			return 2;
		}
	}
	if (scene == "bondphys") return scene_bondphys(outdir, sp);
	std::cerr << "demo: unknown scene '" << scene << "' (known: bondphys, furnace, boiler)\n";
	return 2;
}
