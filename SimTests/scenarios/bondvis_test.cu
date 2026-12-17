// ============================================================================
// bondvis_test.cu — bond rendering gates (docs/bond_render_plan.md §5).
//
// World: the shipped water (type 3, single-site, bondable) over a sparse
// tagless background, formation OFF (the bond graph changes only by our own
// spawns/removals). Bodies: an explicit 8-chain and an auto-hex patch that
// straddles the x = 75 domain seam. The truth is the bond catalog (LBND:
// live half-records / 2) and the molecule positions (LMOL); the witness is
// the last published bond snapshot (LBSG).
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <thread>
#include <tuple>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "scenarios/bondvis_test.h"

using namespace particle_craft::core::shared;

namespace bondvis_test {

constexpr int      TYPE       = 3;        // water (single-site, bondable)
constexpr float    TYPE_SIGMA = 3.166f;
constexpr float    PATCH_D    = 1.12246f * TYPE_SIGMA;
constexpr double   VIEW       = 300.0;
constexpr double   EDGE       = 75.0;     // domain edge
constexpr int      BOND_CAP   = 65536;
constexpr double   TOL        = 0.02;     // vis_pos_t + half-delta quantization

struct Seg { double ax, ay, bx, by; uint32_t packed; };

static bool init_world(bool bonds)
{
	if (!load_substances_file("substances.json")) return false;
	UniformFillStrategyParameters p{};
	p.particleType      = TYPE;
	p.densityFactor     = 0.05f;
	p.temperatureFactor = 2.0f;
	p.seed              = 0xB0DD515u;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	if (bonds) {
		phys.bond.enabled        = 1;
		phys.bond.formation      = 0;   // the graph changes only by our edits
		phys.energy.enabled      = 1;
		phys.energy.exchangeBeta = 0.5f;
	}
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!SimAPI_Initialize(s)) return false;
	UnityRenderSettings render{};
	render.bondBufferSize = BOND_CAP;   // a bond snapshot, null interop buffer
	SimVisualSettings vis{ 2.0f, 8192, 1 };
	return SimAPI_RegisterUnityRender(render, vis);
}

static int settle_fill()
{
	const std::string path = harness::out_path("bondvis_poll.bin");
	int prev = -1, stable = 0;
	for (int round = 0; round < 200; ++round) {
		SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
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

static void build_patch(std::vector<SpawnMoleculeRequest>& reqs, double cx, double cy, int w, int h)
{
	const double dy = PATCH_D * 0.8660254;
	const double x0 = cx - 0.5 * PATCH_D * w;
	const double y0 = cy - 0.5 * dy * h;
	reqs.clear();
	for (int j = 0; j < h; ++j)
		for (int i = 0; i < w; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = TYPE;
			r.worldX = x0 + i * PATCH_D + ((j % 2 == 0) ? PATCH_D * 0.5 : 0.0);
			r.worldY = y0 + j * dy;
			reqs.push_back(r);
		}
}

static bool load_segments(const std::string& path, std::vector<Seg>& out, int& mode)
{
	std::ifstream f(path, std::ios::binary);
	if (!f) return false;
	int32_t h[9];
	f.read(reinterpret_cast<char*>(h), sizeof(h));
	if (!f || h[0] != 0x4753424C || h[1] != 1) return false;
	mode = h[3];
	out.clear();
	for (int s = 0; s < h[8]; ++s) {
		int32_t head[3];
		f.read(reinterpret_cast<char*>(head), sizeof(head));
		for (int i = 0; i < head[2]; ++i) {
			float rec[4]; uint32_t packed = 0;
			f.read(reinterpret_cast<char*>(rec), sizeof(rec));
			f.read(reinterpret_cast<char*>(&packed), 4);
			const double ox = head[0] * EDGE, oy = head[1] * EDGE;
			out.push_back(Seg{ ox + rec[0], oy + rec[1], ox + rec[2], oy + rec[3], packed });
		}
	}
	return static_cast<bool>(f);
}

// Bonds per the catalog (half-records / 2) and the world molecule positions.
static bool truth(size_t& bonds, std::vector<std::pair<double, double>>& mols)
{
	const std::string bpath = harness::out_path("bondvis_lbnd.bin");
	const std::string mpath = harness::out_path("bondvis_lmol.bin");
	LbndDump b;
	LmolDump m;
	if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0) || !load_lbnd_dump(bpath.c_str(), b)) return false;
	if (!SimAPI_DebugDumpMolecules(mpath.c_str(), 0) || !load_lmol_dump(mpath.c_str(), m)) return false;
	bonds = b.total_records() / 2;
	mols.clear();
	for (const auto& d : m.domains)
		for (const auto& p : d.pos) mols.emplace_back(d.offset.x * EDGE + p.x, d.offset.y * EDGE + p.y);
	return true;
}

static double nearest(const std::vector<std::pair<double, double>>& mols, double x, double y)
{
	double best = 1e30;
	for (const auto& m : mols) best = std::min(best, std::hypot(m.first - x, m.second - y));
	return best;
}

// The snapshot vs the truth: count, duplicates, endpoints on molecules.
static void check_strain(const char* label, const std::vector<Seg>& segs, double sigma);

static bool check_snapshot(const char* label, std::vector<Seg>* keep = nullptr)
{
	SimAPI_DebugRefresh(1);   // publish from the current (paused) state
	std::vector<Seg> segs;
	int mode = -1;
	const std::string path = harness::out_path("bondvis_lbsg.bin");
	char msg[256];
	if (!CHECK(SimAPI_DebugDumpBondSegments(path.c_str(), 0) == 1 && load_segments(path, segs, mode),
		"LBSG dump loads")) return false;
	size_t bonds = 0;
	std::vector<std::pair<double, double>> mols;
	if (!CHECK(truth(bonds, mols), "LBND/LMOL truth loads")) return false;

	std::set<std::tuple<long, long, long, long>> uniq;
	double worst = 0.0;
	for (const Seg& s : segs) {
		long a0 = std::lround(s.ax * 10), a1 = std::lround(s.ay * 10);
		long b0 = std::lround(s.bx * 10), b1 = std::lround(s.by * 10);
		if (std::tie(b0, b1) < std::tie(a0, a1)) { std::swap(a0, b0); std::swap(a1, b1); }
		uniq.insert({ a0, a1, b0, b1 });
		worst = std::max(worst, nearest(mols, s.ax, s.ay));
		worst = std::max(worst, nearest(mols, s.bx, s.by));
	}
	std::printf("  %s: display mode %d, segments %zu, catalog bonds %zu, unique %zu, "
		"worst endpoint offset %.4f\n", label, mode, segs.size(), bonds, uniq.size(), worst);
	bool ok = true;
	std::snprintf(msg, sizeof(msg), "%s: one segment per bond", label);
	ok &= CHECK(segs.size() == bonds, msg);
	std::snprintf(msg, sizeof(msg), "%s: no duplicate segments", label);
	ok &= CHECK(uniq.size() == segs.size(), msg);
	std::snprintf(msg, sizeof(msg), "%s: every endpoint on a molecule", label);
	ok &= CHECK(worst <= TOL, msg);
	// Single-site water: every pair has m = 1 (class bits 0), and the drawn
	// ends ARE the bonded sites in both modes — the strain mirror applies.
	bool single = true;
	for (const Seg& s : segs) single &= ((s.packed & 0x7FFFu) == 0u);
	std::snprintf(msg, sizeof(msg), "%s: single-site pairs carry class 0", label);
	ok &= CHECK(single, msg);
	check_strain(label, segs, TYPE_SIGMA);
	if (keep != nullptr) *keep = segs;
	return ok;
}

// ---- packed word (docs/render_buffers.md §2) -------------------------------
static int    seg_m(uint32_t p) { return static_cast<int>(p & 0xFu) + 1; }
static int    seg_i(uint32_t p) { return static_cast<int>((p >> 4) & 0xFu); }
static double seg_u(uint32_t p) { return static_cast<double>(p >> 16) / 65535.0; }
// The host mirror of bond_packing::strain_bits (snapshot.h).
static double strain_mirror(double r_over_sigma)
{
	double u = (r_over_sigma - 0.3) / 2.2;
	u = std::min(1.0, std::max(0.0, u));
	return std::floor(u * 65535.0 + 0.5) / 65535.0;
}
static double seg_len(const Seg& s) { return std::hypot(s.bx - s.ax, s.by - s.ay); }

// Strain vs the host mirror over the segment's own ends (Atoms mode: the
// bonded sites; single-site worlds: also Molecules mode). σ_AB = sigma.
static void check_strain(const char* label, const std::vector<Seg>& segs, double sigma)
{
	double worst = 0.0;
	for (const Seg& s : segs) worst = std::max(worst, std::fabs(seg_u(s.packed) - strain_mirror(seg_len(s) / sigma)));
	char msg[256];
	std::printf("  %s: strain vs host mirror, worst |du| %.5f\n", label, worst);
	std::snprintf(msg, sizeof(msg), "%s: strain matches the host mirror", label);
	CHECK(worst <= 0.002, msg);   // vis_pos_t + half-delta quantization of the ends
}

// ---- multiplicity scenes ---------------------------------------------------
// A two-site dimer and a linear trimer (sites spaced by the bond rest length
// r_e, so stacked copies bond site-to-site at rest) + a single-site W.
constexpr float  MS_SIGMA = 3.166f;
constexpr double MS_D     = 1.12246 * MS_SIGMA;   // r_e
constexpr int    MS_W = 0, MS_D2 = 1, MS_T3 = 2;

const char* MS_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "S", "mass": 18.0, "sigma": 3.166, "epsilon": 65.0, "color": "16B5C9", "size": 3.166,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } }
  ],
  "molecules": [
    { "name": "W", "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "0E9AC4", "size": 3.166,
      "sites": [ { "atom": "S", "x": 0.0, "y": 0.0 } ] },
    { "name": "D2", "momentOfInertia": 113.7, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "8FBF7F", "size": 7.0,
      "sites": [ { "atom": "S", "x": -1.77685, "y": 0.0 }, { "atom": "S", "x": 1.77685, "y": 0.0 } ] },
    { "name": "T3", "momentOfInertia": 454.7, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "C079C9", "size": 10.5,
      "sites": [ { "atom": "S", "x": -3.5537, "y": 0.0 }, { "atom": "S", "x": 0.0, "y": 0.0 },
                 { "atom": "S", "x": 3.5537, "y": 0.0 } ] }
  ]
})json";

static bool init_multi_world()
{
	if (SimAPI_SetSubstances(MS_SUBSTANCES) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::printf("  SetSubstances failed: %s\n", buf);
		return false;
	}
	EmptyStrategyParameters ep{};
	const auto gen = createWorldGenSettings(ep);
	SimPhysicsSettings phys{};
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!SimAPI_Initialize(s)) return false;
	UnityRenderSettings render{};
	render.bondBufferSize = BOND_CAP;
	SimVisualSettings vis{ 2.0f, 8192, 1 };
	if (!SimAPI_RegisterUnityRender(render, vis)) return false;
	SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	return true;
}

static SpawnMoleculeRequest ms_req(int type, double x, double y, float theta = 0.0f)
{
	SpawnMoleculeRequest r{};
	r.moleculeTypeId = type;
	r.worldX = x;
	r.worldY = y;
	r.orientation = theta;
	return r;
}

static bool ms_spawn(const std::vector<SpawnMoleculeRequest>& reqs, const std::vector<SpawnBondRequest>& links)
{
	std::vector<SpawnResult> res(reqs.size());
	return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), res.data(), 0,
		links.data(), static_cast<int>(links.size()), 0) == static_cast<int>(reqs.size());
}

// Refresh the paused state in one display mode and load its segments.
static bool ms_snapshot(int mode, std::vector<Seg>& segs)
{
	SimAPI_SetDisplayMode(mode);
	SimAPI_DebugRefresh(1);
	int got = -1;
	const std::string path = harness::out_path("bondvis_ms_lbsg.bin");
	return SimAPI_DebugDumpBondSegments(path.c_str(), 0) == 1 && load_segments(path, segs, got) && got == mode;
}

static void run_multiplicity_section()
{
	SECTION("multiple bonds (Molecules mode) + strain");
	if (!CHECK(init_multi_world(), "multi-site bond world init")) return;

	// S1 — a double-bond ladder across the x = 75 seam (each dimer's two
	// sites sit in different domains: the siblings come from two blocks).
	// S2 — a tilted double pair (the two bonds carry different strains).
	// S3 — a triple-bond trimer stack. S4 — a W bonded to both dimer sites.
	int pairs = 0, bonds = 0;
	{
		std::vector<SpawnMoleculeRequest> r;
		std::vector<SpawnBondRequest> l;
		for (int j = 0; j < 4; ++j) r.push_back(ms_req(MS_D2, 75.0, 20.31 + j * MS_D));
		for (int j = 0; j < 3; ++j) { l.push_back({ j, 0, j + 1, 0 }); l.push_back({ j, 1, j + 1, 1 }); }
		CHECK(ms_spawn(r, l), "S1 ladder spawned");
		pairs += 3; bonds += 6;
	}
	{
		std::vector<SpawnMoleculeRequest> r{ ms_req(MS_D2, 20.17, -40.23), ms_req(MS_D2, 20.17, -40.23 + MS_D, 0.12f) };
		std::vector<SpawnBondRequest> l{ { 0, 0, 1, 0 }, { 0, 1, 1, 1 } };
		CHECK(ms_spawn(r, l), "S2 tilted pair spawned");
		pairs += 1; bonds += 2;
	}
	{
		std::vector<SpawnMoleculeRequest> r;
		std::vector<SpawnBondRequest> l;
		for (int j = 0; j < 3; ++j) r.push_back(ms_req(MS_T3, -30.29, 30.13 + j * MS_D));
		for (int j = 0; j < 2; ++j) for (int s = 0; s < 3; ++s) l.push_back({ j, s, j + 1, s });
		CHECK(ms_spawn(r, l), "S3 trimer stack spawned");
		pairs += 2; bonds += 6;
	}
	{
		const double h = std::sqrt(3.6 * 3.6 - 0.25 * MS_D * MS_D);
		std::vector<SpawnMoleculeRequest> r{ ms_req(MS_D2, -30.41, -40.07), ms_req(MS_W, -30.41, -40.07 + h) };
		std::vector<SpawnBondRequest> l{ { 1, 0, 0, 0 }, { 1, 0, 0, 1 } };
		CHECK(ms_spawn(r, l), "S4 W-dimer triangle spawned");
		pairs += 1; bonds += 2;
	}
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	std::vector<Seg> mol, atom;
	if (!CHECK(ms_snapshot(1, atom), "Atoms snapshot loads")) { SimAPI_Shutdown(); return; }
	if (!CHECK(ms_snapshot(0, mol), "Molecules snapshot loads")) { SimAPI_Shutdown(); return; }
	std::printf("  bonds %d (pairs %d): Molecules segments %zu, Atoms segments %zu\n",
		bonds, pairs, mol.size(), atom.size());
	CHECK(static_cast<int>(mol.size()) == bonds, "Molecules: one line per bond");
	CHECK(static_cast<int>(atom.size()) == bonds, "Atoms: one segment per bond");

	bool atoms_single = true;
	for (const Seg& s : atom) atoms_single &= ((s.packed & 0x7FFFu) == 0u);
	CHECK(atoms_single, "Atoms: class bits are 0 (no multiplicity offset)");
	check_strain("multi atoms", atom, MS_SIGMA);

	// Molecules: group the lines by their (COM, COM) ends.
	LmolDump md;
	const std::string mpath = harness::out_path("bondvis_ms_lmol.bin");
	if (!CHECK(SimAPI_DebugDumpMolecules(mpath.c_str(), 0) && load_lmol_dump(mpath.c_str(), md), "LMOL loads")) {
		SimAPI_Shutdown(); return;
	}
	std::vector<std::pair<double, double>> coms;
	for (const auto& d : md.domains)
		for (const auto& p : d.pos) coms.emplace_back(d.offset.x * EDGE + p.x, d.offset.y * EDGE + p.y);
	const auto com_of_point = [&](double x, double y) {
		int best = -1; double bd = 1e30;
		for (int k = 0; k < static_cast<int>(coms.size()); ++k) {
			const double dd = std::hypot(coms[k].first - x, coms[k].second - y);
			if (dd < bd) { bd = dd; best = k; }
		}
		return best;
	};
	std::map<std::pair<int, int>, std::vector<const Seg*>> groups, atom_groups;
	for (const Seg& s : mol) groups[{ com_of_point(s.ax, s.ay), com_of_point(s.bx, s.by) }].push_back(&s);
	for (const Seg& s : atom) {
		int a = com_of_point(s.ax, s.ay), b = com_of_point(s.bx, s.by);
		atom_groups[{ a, b }].push_back(&s);
		if (a != b) atom_groups[{ b, a }].push_back(&s);
	}
	std::printf("  Molecules: %zu molecule pairs\n", groups.size());
	CHECK(static_cast<int>(groups.size()) == pairs, "Molecules: lines group into the spawned pairs");

	bool m_ok = true, i_ok = true, order_ok = true;
	for (const auto& g : groups) {
		const auto& lines = g.second;
		const int m = static_cast<int>(lines.size());
		std::vector<int> seen;
		for (const Seg* s : lines) { m_ok &= (seg_m(s->packed) == m); seen.push_back(seg_i(s->packed)); }
		std::sort(seen.begin(), seen.end());
		for (int k = 0; k < m; ++k) i_ok &= (seen[k] == k);
		// The geometric order: the i-th line carries the strain of the bond
		// whose site midpoint is i-th along the normal (−t.y, t.x).
		const Seg& f = *lines[0];
		const double nx = -(f.by - f.ay), ny = f.bx - f.ax;
		std::vector<std::pair<double, uint32_t>> sides;
		for (const Seg* a : atom_groups[g.first])
			sides.push_back({ nx * (0.5 * (a->ax + a->bx) - f.ax) + ny * (0.5 * (a->ay + a->by) - f.ay), a->packed >> 16 });
		std::sort(sides.begin(), sides.end());
		std::printf("    pair (%d, %d): m %d |", g.first.first, g.first.second, m);
		for (const Seg* s : lines) std::printf(" i%d u %.4f", seg_i(s->packed), seg_u(s->packed));
		std::printf("\n");
		if (static_cast<int>(sides.size()) != m) { order_ok = false; continue; }
		for (const Seg* s : lines) order_ok &= ((s->packed >> 16) == sides[seg_i(s->packed)].second);
	}
	CHECK(m_ok, "Molecules: every line carries its pair's multiplicity m");
	CHECK(i_ok, "Molecules: line indices of a pair are exactly 0..m-1");
	CHECK(order_ok, "Molecules: line i carries the strain of the i-th bond along the normal");

	// The tilted pair really has two different strains (the order check is not vacuous).
	{
		bool distinct = false;
		for (const auto& g : groups)
			if (g.second.size() == 2 && (g.second[0]->packed >> 16) != (g.second[1]->packed >> 16)) distinct = true;
		CHECK(distinct, "S2: the double pair's bonds carry distinct strains");
	}

	// Pause determinism: a second refresh repeats the packed words.
	{
		std::vector<Seg> again;
		ms_snapshot(0, again);
		bool same = again.size() == mol.size();
		for (size_t k = 0; same && k < mol.size(); ++k) same = (again[k].packed == mol[k].packed);
		CHECK(same, "pause: the packed words repeat bit-exactly");
	}
	SimAPI_Shutdown();
}

// The shipped catalog's two-site "Dimer" (substances.json, type 8 — the
// client's "Multi-bond demo"): stacked pairs with 2, 3 and 4 bonds (the
// crosswise ones stretched to ~1.6σ) must draw m = 2/3/4 lines and hold.
static void run_shipped_dimer_section()
{
	SECTION("shipped Dimer (multi-bond demo pairs)");
	constexpr int DIMER = 8;
	if (!CHECK(load_substances_file("substances.json"), "shipped catalog loads")) return;
	EmptyStrategyParameters ep{};
	const auto gen = createWorldGenSettings(ep);
	SimPhysicsSettings phys{};
	phys.bond.enabled = 1;
	phys.bond.formation = 0;
	phys.energy.enabled = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!CHECK(SimAPI_Initialize(s), "shipped bond world init")) return;
	UnityRenderSettings render{};
	render.bondBufferSize = BOND_CAP;
	SimVisualSettings vis{ 2.0f, 8192, 1 };
	if (!CHECK(SimAPI_RegisterUnityRender(render, vis), "visuals")) { SimAPI_Shutdown(); return; }
	SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	const SpawnBondRequest all[4] = { { 0, 0, 1, 0 }, { 0, 1, 1, 1 }, { 0, 0, 1, 1 }, { 0, 1, 1, 0 } };
	for (int count = 2; count <= 4; ++count) {
		std::vector<SpawnMoleculeRequest> r{ ms_req(DIMER, 12.0 * count, 10.0), ms_req(DIMER, 12.0 * count, 10.0 + MS_D) };
		std::vector<SpawnBondRequest> l(all, all + count);
		char msg[96];
		std::snprintf(msg, sizeof(msg), "Dimer pair with %d bonds spawned", count);
		CHECK(ms_spawn(r, l), msg);
	}
	for (int i = 0; i < 300; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	std::vector<Seg> mol;
	if (!CHECK(ms_snapshot(0, mol), "Molecules snapshot loads")) { SimAPI_Shutdown(); return; }
	std::map<long, std::vector<int>> by_pair;   // keyed by the line's rounded a.x
	for (const Seg& sg : mol) by_pair[std::lround(sg.ax)].push_back(seg_m(sg.packed));
	std::printf("  after 300 updates: %zu lines in %zu pairs\n", mol.size(), by_pair.size());
	bool ok = mol.size() == 9 && by_pair.size() == 3;
	for (const auto& p : by_pair) {
		const int m = static_cast<int>(p.second.size());
		for (int v : p.second) ok &= (v == m);
		std::printf("    pair at x~%ld: %d lines, m %d, u", p.first, m, p.second.empty() ? 0 : p.second[0]);
		for (const Seg& sg : mol) if (std::lround(sg.ax) == p.first) std::printf(" %.3f", seg_u(sg.packed));
		std::printf("\n");
	}
	CHECK(ok, "the 2/3/4-bond pairs hold and draw m = 2/3/4 lines");
	SimAPI_Shutdown();
}

}   // namespace bondvis_test

int RunBondVis()
{
	using namespace bondvis_test;
	std::printf("\n=== Bond rendering (bondvis) ===\n");

	SECTION("bond world");
	if (!init_world(true)) { CHECK(false, "bond world init"); return harness::summary(); }
	if (!CHECK(settle_fill() > 0, "fill settled")) { SimAPI_Shutdown(); return harness::summary(); }

	// An explicit chain + an auto-hex patch across the x = 75 seam.
	{
		constexpr int CHAIN_N = 8;
		std::vector<SpawnMoleculeRequest> chain(CHAIN_N);
		for (int i = 0; i < CHAIN_N; ++i) {
			chain[i] = SpawnMoleculeRequest{};
			chain[i].moleculeTypeId = TYPE;
			chain[i].worldX = -14.0 + i * PATCH_D;
			chain[i].worldY = 60.37;
		}
		std::vector<SpawnBondRequest> links(CHAIN_N - 1);
		for (int i = 0; i < CHAIN_N - 1; ++i) links[i] = SpawnBondRequest{ i, 0, i + 1, 0 };
		std::vector<SpawnResult> cres(CHAIN_N);
		CHECK(SimAPI_SpawnMolecules(chain.data(), CHAIN_N, cres.data(), 0,
			links.data(), CHAIN_N - 1, 0) == CHAIN_N, "chain spawned");

		std::vector<SpawnMoleculeRequest> patch;
		build_patch(patch, 75.0, -30.37, 8, 6);   // straddles the x = 75 seam
		std::vector<SpawnResult> pres(patch.size());
		CHECK(SimAPI_SpawnMolecules(patch.data(), static_cast<int>(patch.size()), pres.data(), 0,
			nullptr, 0, /*autoBonds*/1) == static_cast<int>(patch.size()), "seam patch spawned");
	}
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	// Molecules mode (the default display mode): COM endpoints.
	std::vector<Seg> live;
	check_snapshot("molecules mode", &live);

	// The pause shows the same segments (Viewable == Staged content).
	{
		std::vector<Seg> paused;
		check_snapshot("pause (Viewable)", &paused);
		CHECK(paused.size() == live.size(), "pause: same segment count as the live snapshot");
	}

	// Atoms mode: site endpoints (single-site type: the same places).
	SimAPI_SetDisplayMode(1);
	SimAPI_Update();
	cudaDeviceSynchronize();
	check_snapshot("atoms mode");

	// The draw count API matches the snapshot (one layer, front visible).
	{
		for (int i = 0; i < 3; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		SimAPI_Update();
		cudaDeviceSynchronize();
		size_t bonds = 0;
		std::vector<std::pair<double, double>> mols;
		truth(bonds, mols);
		const int api = SimAPI_GetBondCount();
		std::printf("  SimAPI_GetBondCount = %d (catalog bonds %zu)\n", api, bonds);
		CHECK(api == static_cast<int>(bonds), "GetBondCount == catalog bonds");
	}

	// A removal drops its bonds from the next snapshot (the death channel
	// clears the partners' halves the same update).
	CHECK(SimAPI_RemoveMolecules(75.0, -45.0, 95.0, -15.0, 0) == 1, "remove part of the seam patch");
	SimAPI_Update();
	cudaDeviceSynchronize();
	check_snapshot("after removal");
	SimAPI_Shutdown();

	SECTION("bond-free world");
	if (!init_world(false)) { CHECK(false, "bond-free init"); return harness::summary(); }
	settle_fill();
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	CHECK(SimAPI_DebugDumpBondSegments(harness::out_path("bondvis_none.bin").c_str(), 0) == 0,
		"bond-free world: no bond snapshot");
	CHECK(SimAPI_GetBondCount() == 0, "bond-free world: bond count 0");
	SimAPI_Shutdown();

	run_multiplicity_section();
	run_shipped_dimer_section();

	return harness::summary();
}
