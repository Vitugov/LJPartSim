// ============================================================================
// Steam engine stand — Steam-3 (docs/steam_engine_worklog.md §4; Steam-1/2 are in git history).
//
// Layer A: housing (Part23 comb, pitch 3.354), piston / spool / crank disc
// (Piston23 comb, pitch 5.030). Layer B: the conrod only (Э4 geometry).
// The valve is ONE spool plate sliding vertically in its own bore beside the
// cylinder: below the port it joins the port to the chest above (admission),
// above the port it joins the port to the open bottom (exhaust). The spool is
// moved by two {X,θ}-anchored Pin1 bodies with a Y velocity drive closed on
// the crank angle every update (a software eccentric; the mechanical drive is
// the next step).
//
//   steam build [upd=200]                — no gas: every body alive, nothing drifts
//   steam valve [upd=1500]               — chest charged, spool closed → open → exhaust
//   steam run   [upd=20000] [A] [deltaDeg] [kickUpd] [slice]  — self-run, count revolutions
//   steam export <dir>                   — pc-blueprint JSON of the assembly (no updates)
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/engine_geometry.h"
#include "common/engine_blueprint.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "common/scenario_utils.h"
#include "scenarios/steam_test.h"

namespace {

using engine_geom::Vec2;
using particle_craft::core::shared::SpawnMoleculeRequest;
using particle_craft::core::shared::SpawnResult;
using particle_craft::core::shared::MechObjectInfo;
using particle_craft::core::shared::EmptyStrategyParameters;
using particle_craft::core::shared::SimPhysicsSettings;
using particle_craft::core::shared::SimSettings;

constexpr double PI   = 3.14159265358979324;
constexpr double R_EQ = engine_geom::R_EQ_FACTOR;
constexpr double SIG_P = 2.988038, SIG_S = 4.48122, SIG_G = 2.556;
const double AW = R_EQ * SIG_P;                 // housing row pitch   3.354
const double AP = R_EQ * SIG_S;                 // moving-part pitch   5.030
const double CW = AW * engine_build::COMB_DX;   // housing column pitch 2.9047

// catalog type ids, resolved by NAME from Sim/substances.json
int T_GAS = -1, T_PISTON = -1, T_BEAR = -1, T_PIN1 = -1, T_PART = -1, T_SPLINE = -1;

// ---- housing lattice: column k, row j (vertical comb, odd columns half-shifted) ----
double HX0 = 75.0;             // x of column KC; +CW/2 when the bore has an even number of columns
constexpr int    KC  = 15;
constexpr double HY0 = 53.0;   // y of row 0 (even columns)
inline Vec2 hnode(int k, int j) { return { HX0 + (k - KC) * CW, HY0 + AW * (j + 0.5 * (k & 1)) }; }

// ---- geometry knobs (all in columns / rows unless stated) — Steam-2 ----
struct Geo {
	int kL0 = 0,  kL1 = 10;     // left wall, 11 columns (the head and the upper inter-bore wall are bonded to it)
	int kB0 = 11, kB1 = 27;     // main bore: 17 free columns (piston 11, 2:3 fit)
	int kR0 = 28, kR1 = 34;     // inter-bore wall, 7 columns (nails seat mechanically, no weld)
	int kV0 = 35, kV1 = 45;     // valve bore: 11 free columns (spool 7)
	int kO0 = 46, kO1 = 52;     // outer wall = valve bore's right wall
	int kE0 = 117, kE1 = 123;   // chest right wall
	int jW0 = 7;                // cylinder / valve-bore walls start row (y 76.5; the offset disc sweeps r 34)
	int jCeil = 35;             // first head row over the bore: full-width clearance above the piston (top at TDC 126.0) so the whole port faces the bore
	int jHead1 = 41;            // last head row (7 rows)
	int jPort0 = 30, jPort1 = 34;   // port rows through the inter-bore wall (5 rows, 13.9 A free)
	int kPock0 = 99;            // ceiling pocket disabled (its 5 A throat was the exhaust bottleneck)
	int jPart = 48;             // top row of the inter-bore / outer walls (valve bore opens to the chest above)
	int jFloor0 = 42;           // chest floor right of the outer wall: rows jFloor0..jPart (7 rows)
	int jTop = 103;             // last row of the top wall (rows jTop-6..jTop)
	int jAux0 = 23, jAux1 = 26; // auxiliary uniflow exhaust port through the left wall, uncovered by the piston near BDC (jAux1 < jAux0 = none)
	int pistonCols = 11, pistonRows = 8, pistonCellI = 5, pistonCellJ = 5;   // 2x wider, 2x taller (owner 2026-11-06)
	int pistonSkirt = 1;        // arch under the crown: columns 3..7 lose rows 0..2, columns 2 and 8 rows 0..1 (weight)
	int rodRows = 23;           // joints 18 a = 90.5 A apart: the skirt clears the crank disc by 14 A at BDC; dog-bone shank
	int kExt0 = -14, jExt0 = -10;   // the lower-left wall piece grows left and down to (kExt0, jExt0), nails in the new part
	double discR = 33.5, discOffset = 0.0;   // crank disc radius / centre offset (offset used by shape 0 only)
	int discShape = 1;          // 0 = round (offset) disc; 1 = counterweight: half-disc r discR opposite the pin + hub r 12 + blob r 11 around the pin
	int spoolCols = 7, spoolRows = 7;        // L 16.35 = p 10.06 + lap 6.3
	double A = 30.0;            // eccentric throw; free opening = min(A - lap - 7.05, port free height)
	double deltaDeg = 207.0;    // admission -15..141 deg, exhaust 165..321 deg
	double Kp = 3.0;            // position loop gain (1/tau)
	double Ki = 2.0;            // integral gain (1/tau^2): removes the sag under the chest pressure
	double gain = 3000.0;       // velocity regulator stiffness (requested; halved until accepted)
	double gasSpeed = 30.0;
	float gravity = -1.0f;
	int energy = 1;             // the E1 buffer exchange (production: on, beta 0.5)
	int cam = 1;                // 0 = sinusoid (eccentric), 1 = cam profile: admission [camAdmOn, camAdmOff), exhaust [camAdmOff, camExhOff), closed otherwise
	double camAdmOn = -30.0, camAdmOff = 90.0, camExhOn = 120.0, camExhOff = 330.0;   // crank degrees after TDC
	double kickV = -12.0;       // starter: piston-pin Y velocity target during the kick
	int admMaxUpd = 0;          // governor: close the admission after this many updates (0 = off)
	double spoolVmax = 80.0;    // spool speed clamp (A/tau)
};

struct Assembly {
	int axis_id = 0, crank_pin_id = 0, piston_pin_id = 0, spool_pin_a = 0, spool_pin_b = 0;
	double axx = 0, axy = 0;          // crank axis
	double y_port = 0;                // port centre (spool s = 0)
	double spool_dy = 0;              // pin A y - spool centre y
	double spool_x = 0;
	double piston_top_dy = 0;         // piston top y - piston pin y
	std::vector<int> nails;
	std::vector<Vec2> weld_points;    // nail pockets to weld with BondZones (thin walls)
	int housing_mols = 0, moving_mols = 0, gas_mols = 0;
	int pieces = 0;
	double phi0_deg = 60.0;
};

// The editor variant: a 7-column inter-bore wall whose nails need no BondZone weld
// (a blueprint cannot express a live weld). Everything right of the wall shifts 2 columns.
void widen_mid_wall(Geo& g) { g.kR1 += 2; g.kV0 += 2; g.kV1 += 2; g.kO0 += 2; g.kO1 += 2; }

// Variant: piston 7x4 in an 11-column bore (2:3 fit); everything right of the bore shifts 3 columns.
void widen_bore(Geo& g)
{
	g.kB1 += 3; g.kR0 += 3; g.kR1 += 3; g.kV0 += 3; g.kV1 += 3; g.kO0 += 3; g.kO1 += 3;
	g.pistonCols = 7; g.pistonCellI = 3; g.pistonCellJ = 2;
}

void run_updates(int n) { for (int i = 0; i < n; ++i) SimAPI_Update(); }

std::string read_file(const char* path)
{
	std::ifstream f(path, std::ios::binary);
	if (!f) return std::string();
	std::stringstream ss; ss << f.rdbuf();
	return ss.str();
}

// Molecule names by catalog index; tolerant of spaces around the colon
// (the shipped Sim/substances.json is pretty-printed, bp_export's reader is not).
std::vector<std::string> catalog_names(const std::string& catalog)
{
	std::vector<std::string> names;
	size_t pos = catalog.find("\"molecules\"");
	if (pos == std::string::npos) return names;
	const std::string key = "\"name\"";
	while ((pos = catalog.find(key, pos)) != std::string::npos) {
		pos += key.size();
		while (pos < catalog.size() && (catalog[pos] == ' ' || catalog[pos] == ':' || catalog[pos] == '	')) ++pos;
		if (pos >= catalog.size() || catalog[pos] != '"') break;
		++pos;
		const size_t end = catalog.find('"', pos);
		if (end == std::string::npos) break;
		names.push_back(catalog.substr(pos, end - pos));
		pos = end + 1;
	}
	return names;
}

bool resolve_types(const std::string& catalog)
{
	const std::vector<std::string> names = catalog_names(catalog);
	auto find = [&](const char* n) {
		for (size_t i = 0; i < names.size(); ++i) if (names[i] == n) return static_cast<int>(i);
		return -1;
	};
	T_GAS = find("Gas"); T_PISTON = find("Piston23"); T_BEAR = find("Bearing6_23");
	T_PIN1 = find("Pin1_23"); T_PART = find("Part23"); T_SPLINE = find("PinSpline23");
	std::printf("  types: Gas %d Piston23 %d Bearing6_23 %d Pin1_23 %d Part23 %d PinSpline23 %d\n",
		T_GAS, T_PISTON, T_BEAR, T_PIN1, T_PART, T_SPLINE);
	return T_GAS >= 0 && T_PISTON >= 0 && T_BEAR >= 0 && T_PIN1 >= 0 && T_PART >= 0 && T_SPLINE >= 0;
}

// ---- generic spawners -------------------------------------------------------

engine_build::SpawnOutcome spawn_nodes(const std::vector<Vec2>& nodes, int type, int layer, int auto_bonds = 1)
{
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(nodes.size());
	for (const Vec2& n : nodes) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type; r.worldX = n.x; r.worldY = n.y;
		reqs.push_back(r);
	}
	std::vector<SpawnResult> res(reqs.size());
	engine_build::SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer, nullptr, 0, auto_bonds);
	return out;
}

// A (cols x rows) plate of the moving-part lattice with N joint cells (7-node
// hex holes carrying a Bearing6 molecule), one bonded batch, rotated by `tilt`
// about the first cell. Copy of engine_build::spawn_plate_with_joints with the
// 2:3 catalog types.
struct PlateBuild { engine_build::SpawnOutcome spawn; std::vector<Vec2> joints; int mols = 0; std::vector<Vec2> nodes; };

PlateBuild spawn_plate(double cx, double cy, int cols, int rows, const int* ci_, const int* cj_, int n_cells,
                       int layer, double tilt = 0.0, const std::function<bool(int, int)>* keep = nullptr)
{
	const double w = engine_build::patch_width(AP, cols), h = engine_build::patch_height(AP, rows);
	PlateBuild out;
	std::vector<int> ci(static_cast<size_t>(7) * n_cells), cj(ci.size());
	for (int c = 0; c < n_cells; ++c) {
		engine_build::joint_cell_indices(ci_[c], cj_[c], ci.data() + 7 * c, cj.data() + 7 * c);
		const Vec2 n = engine_build::lattice_node(AP, ci_[c], cj_[c]);
		out.joints.push_back({ cx - 0.5 * w + n.x, cy - 0.5 * h + n.y });
	}
	const Vec2 pivot = out.joints[0];
	const double ct = std::cos(tilt), st = std::sin(tilt);
	auto place = [&](double x, double y) {
		const double dx = x - pivot.x, dy = y - pivot.y;
		return Vec2{ pivot.x + dx * ct - dy * st, pivot.y + dx * st + dy * ct };
	};
	std::vector<SpawnMoleculeRequest> reqs;
	for (int i = 0; i < cols; ++i) for (int j = 0; j < rows; ++j) {
		bool in_cell = false;
		for (size_t k = 0; k < ci.size(); ++k) if (ci[k] == i && cj[k] == j) { in_cell = true; break; }
		if (in_cell) continue;
		if (keep && !(*keep)(i, j)) continue;
		const Vec2 n = engine_build::lattice_node(AP, i, j);
		const Vec2 p = place(cx - 0.5 * w + n.x, cy - 0.5 * h + n.y);
		SpawnMoleculeRequest r{}; r.moleculeTypeId = T_PISTON; r.worldX = p.x; r.worldY = p.y;
		reqs.push_back(r); ++out.mols; out.nodes.push_back(p);
	}
	for (int c = 0; c < n_cells; ++c) {
		const Vec2 p = place(out.joints[c].x, out.joints[c].y);
		SpawnMoleculeRequest r{}; r.moleculeTypeId = T_BEAR; r.worldX = p.x; r.worldY = p.y;
		r.orientation = static_cast<float>(tilt);
		reqs.push_back(r);
		out.joints[c] = p;
	}
	std::vector<SpawnResult> res(reqs.size());
	out.spawn.requested = static_cast<int>(reqs.size());
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), out.spawn.requested, res.data(), layer, nullptr, 0, 1);
	return out;
}

// The crank disc: a round patch of the moving lattice with joint cells. The
// patch is centred `offset` A away from the axis, opposite to the first
// non-axis cell (the crank pin) — a flywheel that is also a counterweight.
PlateBuild spawn_disc(double cx, double cy, double radius, const int* ci_, const int* cj_, int n_cells, int layer,
                      double offset = 0.0, int shape = 0)
{
	PlateBuild out;
	std::vector<int> ci(static_cast<size_t>(7) * n_cells), cj(ci.size());
	for (int c = 0; c < n_cells; ++c) {
		engine_build::joint_cell_indices(ci_[c], cj_[c], ci.data() + 7 * c, cj.data() + 7 * c);
		const Vec2 n = engine_build::lattice_node(AP, ci_[c], cj_[c]);
		out.joints.push_back({ cx + n.x, cy + n.y });
	}
	double ox = 0.0, oy = 0.0;
	if (n_cells > 1 && offset > 0.0) {
		const Vec2 pin = engine_build::lattice_node(AP, ci_[1], cj_[1]);
		const double len = std::hypot(pin.x, pin.y);
		ox = -offset * pin.x / len; oy = -offset * pin.y / len;
	}
	std::vector<SpawnMoleculeRequest> reqs;
	const int span = static_cast<int>((radius + offset) / (AP * engine_build::COMB_DX)) + 2;
	for (int i = -span; i <= span; ++i) for (int j = -span; j <= span; ++j) {
		const Vec2 n = engine_build::lattice_node(AP, i, j);
		if (shape == 0) {
			if (std::hypot(n.x - ox, n.y - oy) > radius) continue;
		} else {
			// counterweight: hub + pin blob + the half-disc on the far side of the pin
			const Vec2 pin = engine_build::lattice_node(AP, ci_[1], cj_[1]);
			const double plen = std::hypot(pin.x, pin.y), rn = std::hypot(n.x, n.y);
			const double along = (n.x * pin.x + n.y * pin.y) / plen;   // + toward the pin
			const bool hub = rn <= 12.0, blob = std::hypot(n.x - pin.x, n.y - pin.y) <= 11.0, cw = rn <= radius && along <= -1.0;
			if (!(hub || blob || cw)) continue;
		}
		bool in_cell = false;
		for (size_t k = 0; k < ci.size(); ++k) if (ci[k] == i && cj[k] == j) { in_cell = true; break; }
		if (in_cell) continue;
		SpawnMoleculeRequest r{}; r.moleculeTypeId = T_PISTON; r.worldX = cx + n.x; r.worldY = cy + n.y;
		reqs.push_back(r); ++out.mols; out.nodes.push_back({ cx + n.x, cy + n.y });
	}
	for (int c = 0; c < n_cells; ++c) {
		SpawnMoleculeRequest r{}; r.moleculeTypeId = T_BEAR; r.worldX = out.joints[c].x; r.worldY = out.joints[c].y;
		reqs.push_back(r);
	}
	std::vector<SpawnResult> res(reqs.size());
	out.spawn.requested = static_cast<int>(reqs.size());
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), out.spawn.requested, res.data(), layer, nullptr, 0, 1);
	return out;
}

// Gas on a square grid of pitch 1.131σ inside a rect (already inset by the caller).
engine_build::SpawnOutcome spawn_gas_rect(double x0, double y0, double x1, double y1, double speed, unsigned salt)
{
	const double pitch = engine_build::GAS_PITCH * SIG_G;
	std::vector<SpawnMoleculeRequest> reqs;
	unsigned k = 0;
	for (double y = y0; y <= y1; y += pitch) for (double x = x0; x <= x1; x += pitch, ++k) {
		const double t = 2.0 * PI * engine_build::hash_unit(k, salt);
		SpawnMoleculeRequest q{}; q.moleculeTypeId = T_GAS; q.worldX = x; q.worldY = y;
		q.velocityX = static_cast<float>(speed * std::cos(t)); q.velocityY = static_cast<float>(speed * std::sin(t));
		reqs.push_back(q);
	}
	std::vector<SpawnResult> res(reqs.size());
	engine_build::SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	if (out.requested > 0)
		out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), 0, nullptr, 0, 0);
	return out;
}

// ---- housing pieces ----------------------------------------------------------

struct Piece {
	const char* name;
	std::vector<Vec2> nodes;
	std::vector<std::pair<int,int>> nail_cells;   // (k, j) cell centres carved out for PinSpline nails
	bool weld = false;                            // thin wall: weld the nail rings with BondZones (the Э4 standard)
};

// Collect the nodes of a k/j box, minus holes; `keep(k,j)` filters.
template <class F>
void box_nodes(Piece& p, int k0, int k1, int j0, int j1, F keep)
{
	for (int k = k0; k <= k1; ++k) for (int j = j0; j <= j1; ++j) if (keep(k, j)) p.nodes.push_back(hnode(k, j));
}

// Remove the 7 nodes of a nail cell at (k, j) from a piece and remember the nail.
void carve_nail(Piece& p, int k, int j)
{
	int ci[7], cj[7];
	engine_build::joint_cell_indices(k, j, ci, cj);
	std::vector<Vec2> kept;
	kept.reserve(p.nodes.size());
	for (const Vec2& n : p.nodes) {
		bool hole = false;
		for (int c = 0; c < 7 && !hole; ++c) {
			const Vec2 h = hnode(ci[c], cj[c]);
			if (std::fabs(h.x - n.x) < 1e-6 && std::fabs(h.y - n.y) < 1e-6) hole = true;
		}
		if (!hole) kept.push_back(n);
	}
	p.nodes.swap(kept);
	p.nail_cells.push_back({ k, j });
}

// Connected components of a node set at the lattice pitch (host check).
int components(const std::vector<Vec2>& nodes, double a)
{
	const size_t n = nodes.size();
	std::vector<int> comp(n, -1);
	int count = 0;
	const double r2 = (1.08 * a) * (1.08 * a);
	for (size_t s = 0; s < n; ++s) {
		if (comp[s] >= 0) continue;
		std::vector<size_t> stack{ s };
		comp[s] = count;
		while (!stack.empty()) {
			const size_t u = stack.back(); stack.pop_back();
			for (size_t v = 0; v < n; ++v) {
				if (comp[v] >= 0) continue;
				const double dx = nodes[u].x - nodes[v].x, dy = nodes[u].y - nodes[v].y;
				if (dx * dx + dy * dy <= r2) { comp[v] = count; stack.push_back(v); }
			}
		}
		++count;
	}
	return count;
}

std::vector<Piece> housing_pieces(const Geo& g)
{
	std::vector<Piece> ps;
	auto all = [](int, int) { return true; };
	// ONE bonded body (owner 2026-11-06: the chest's top wall is welded to its side walls):
	// left wall above the drain port + head + inter-bore wall above the valve port +
	// outer wall + chest floor + chest right wall + top wall.
	{
		Piece p{ "body" };
		box_nodes(p, g.kL0, g.kL1, g.jAux1 + 1, g.jTop - 7, all);                 // left wall up to the top wall
		box_nodes(p, g.kB0, g.kB1, g.jCeil, g.jHead1, all);                        // head
		box_nodes(p, g.kR0, g.kR1, g.jPort1 + 1, g.jPart, all);                    // inter-bore wall above the port
		box_nodes(p, g.kO0, g.kO1, g.jW0, g.jPart, all);                           // outer wall
		box_nodes(p, g.kO1 + 1, g.kE1, g.jFloor0, g.jPart, all);                   // chest floor
		box_nodes(p, g.kE0, g.kE1, g.jPart + 1, g.jTop - 7, all);                  // chest right wall
		box_nodes(p, g.kL0, g.kE1, g.jTop - 6, g.jTop, all);                       // top wall, full width
		for (int j : { g.jAux1 + 5, 44, 62, 80, 92 }) carve_nail(p, 5, j);
		carve_nail(p, (g.kB0 + g.kB1) / 2, g.jCeil + 3);
		carve_nail(p, (g.kR0 + g.kR1) / 2, g.jPort1 + 5); carve_nail(p, (g.kR0 + g.kR1) / 2, g.jPart - 3);
		for (int j : { 12, 24, 36, g.jPart - 3 }) carve_nail(p, (g.kO0 + g.kO1) / 2, j);
		for (int k = 60; k <= 105; k += 15) carve_nail(p, k, g.jFloor0 + 3);
		for (int j : { g.jPart + 10, 76, 92 }) carve_nail(p, (g.kE0 + g.kE1) / 2, j);
		for (int k = 20; k <= 110; k += 15) carve_nail(p, k, g.jTop - 3);
		ps.push_back(std::move(p));
	}
	// left wall below the drain port, grown left and down (owner 2026-11-06: the small piece
	// shook on its two nails): a block from (kExt0, jExt0) cut back around the crank disc,
	// nails in the new part.
	{
		Piece p{ "wall_left_low" };
		const double ax = 75.0, ay = 38.0, keep_r = g.discR + 4.2 + 8.0;
		box_nodes(p, g.kExt0, g.kL1, g.jExt0, g.jAux0 - 1, [&](int k, int j) {
			if (k >= g.kL0 && j >= g.jW0) return true;                              // the wall itself
			if (k >= g.kL0 && j < g.jW0 && k > g.kL0 + 4) return false;             // nothing under the bore side
			const Vec2 n = hnode(k, j);
			return std::hypot(n.x - ax, n.y - ay) >= keep_r;
		});
		carve_nail(p, g.kExt0 + 6, g.jExt0 + 7); carve_nail(p, g.kExt0 + 6, g.jExt0 + 19); carve_nail(p, g.kExt0 + 6, g.jAux0 - 5);
		carve_nail(p, g.kL0 - 2, g.jExt0 + 13);
		ps.push_back(std::move(p));
	}
	// inter-bore wall below the valve port: its own nailed piece
	{
		Piece p{ "wall_mid_low" };
		box_nodes(p, g.kR0, g.kR1, g.jW0, g.jPort0 - 1, all);
		carve_nail(p, (g.kR0 + g.kR1) / 2, g.jW0 + 4); carve_nail(p, (g.kR0 + g.kR1) / 2, g.jPort0 - 6);
		p.weld = false;   // owner 2026-11-06: mech molecules are not welded
		ps.push_back(std::move(p));
	}
	return ps;
}

// Minimum centre distance between two node sets (host geometry check).
double min_dist(const std::vector<Vec2>& a, const std::vector<Vec2>& b)
{
	double best = 1e30;
	for (const Vec2& u : a) for (const Vec2& v : b) {
		const double dx = u.x - v.x, dy = u.y - v.y, d2 = dx * dx + dy * dy;
		if (d2 < best) best = d2;
	}
	return std::sqrt(best);
}

// ---- telemetry helpers -------------------------------------------------------

struct Mech { int n = 0; MechObjectInfo info[64]; };
Mech mech_snapshot() { Mech m; m.n = SimAPI_GetMechObjects(m.info, 64); return m; }
const MechObjectInfo* find_mech(const Mech& m, int id) { for (int i = 0; i < m.n; ++i) if (m.info[i].id == id) return &m.info[i]; return nullptr; }

double crank_deg(const Mech& m, const Assembly& a, double fallback)
{
	const MechObjectInfo* p = find_mech(m, a.crank_pin_id);
	if (!p) return fallback;
	return std::atan2(p->worldX - a.axx, p->worldY - a.axy) * 180.0 / PI;   // 0 = TDC, + = CW
}

struct GasCount { int bore = 0, pocket_port = 0, valve = 0, chest = 0, outside = 0, total = 0, all_mols = 0; double v2_chest = 0, v2_bore = 0, v2_port = 0; };

GasCount count_gas(const Geo& g, double piston_top)
{
	GasCount c;
	const std::string path = harness::out_path("steam_l0.lmol");
	LmolDump d;
	cudaDeviceSynchronize();
	if (!SimAPI_DebugDumpMolecules(path.c_str(), 0) || !load_lmol_dump(path.c_str(), d)) return c;
	const double xb0 = hnode(g.kB0, 0).x - 1.0, xb1 = hnode(g.kB1, 0).x + 1.0;
	const double xr0 = hnode(g.kR0, 0).x - 1.0, xr1 = hnode(g.kR1, 0).x + 1.0;
	const double xv0 = hnode(g.kV0, 0).x - 1.0, xv1 = hnode(g.kV1, 0).x + 1.0;
	const double y_ceil = hnode(g.kB0 + 1, g.jCeil).y, y_floor = hnode(g.kB0 + 1, g.jHead1).y;
	const double y_p0 = hnode(g.kR0 + 1, g.jPort0).y - 3.0, y_p1 = hnode(g.kR0 + 1, g.jPort1).y + 5.0;
	const double y_part = hnode(g.kR0 + 1, g.jPart).y;
	const double x_l = hnode(g.kL1, 0).x, x_e = hnode(g.kE0, 0).x, y_top = hnode(0, g.jTop - 6).y;
	for (const auto& dom : d.domains) {
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			++c.all_mols;
			if ((dom.type[i] & 0x7FFF) != T_GAS) continue;
			++c.total;
			const double x = dom.offset.x * 75.0 + dom.pos[i].x, y = dom.offset.y * 75.0 + dom.pos[i].y;
			const double v2 = static_cast<double>(dom.vel[i].x) * dom.vel[i].x + static_cast<double>(dom.vel[i].y) * dom.vel[i].y;
			const bool in_bore = x > xb0 && x < xb1, in_wall = x > xr0 && x < xr1, in_valve = x > xv0 && x < xv1;
			if (in_bore && y > piston_top - 1.0 && y < y_ceil) { ++c.bore; c.v2_bore += v2; }
			else if ((in_wall && y > y_p0 && y < y_p1) || (in_bore && y >= y_ceil && y < y_floor)) { ++c.pocket_port; c.v2_port += v2; }
			else if (in_valve && y < y_part) ++c.valve;
			else if (y > y_floor && x > x_l && x < x_e && y < y_top) { ++c.chest; c.v2_chest += v2; }
			else ++c.outside;
		}
	}
	return c;
}

// SVG of both layers, coloured by type (my eyes on the assembly).
void write_svg(const std::string& path, double x0, double y0, double x1, double y1, double S = 2.0)
{
	cudaDeviceSynchronize();
	LmolDump d[2];
	const std::string m0 = harness::out_path("steam_snap0.lmol"), m1 = harness::out_path("steam_snap1.lmol");
	if (!SimAPI_DebugDumpMolecules(m0.c_str(), 0) || !load_lmol_dump(m0.c_str(), d[0])) return;
	if (!SimAPI_DebugDumpMolecules(m1.c_str(), 1) || !load_lmol_dump(m1.c_str(), d[1])) d[1] = LmolDump{};
	const int W = static_cast<int>((x1 - x0) * S), H = static_cast<int>((y1 - y0) * S);
	FILE* f = std::fopen(path.c_str(), "w");
	if (!f) return;
	std::fprintf(f, "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %d %d'><rect width='%d' height='%d' fill='#FBF6EC'/>\n", W, H, W, H);
	for (int layer = 0; layer < 2; ++layer) {
		for (const auto& dom : d[layer].domains) for (size_t i = 0; i < dom.pos.size(); ++i) {
			const double wx = dom.offset.x * 75.0 + dom.pos[i].x, wy = dom.offset.y * 75.0 + dom.pos[i].y;
			if (wx < x0 || wx > x1 || wy < y0 || wy > y1) continue;
			const int t = dom.type[i] & 0x7FFF;
			const char* col = "#999999"; double r = 1.5;
			if (t == T_PART) { col = "#A3C98A"; r = 0.5 * SIG_P; }
			else if (t == T_PISTON) { col = layer ? "#C77D2E" : "#0E9AC4"; r = 0.5 * SIG_S; }
			else if (t == T_BEAR) { col = "#2F7D4F"; r = 2.5; }
			else if (t == T_PIN1) { col = "#E8833A"; r = 0.5 * SIG_S; }
			else if (t == T_SPLINE) { col = "#F1655A"; r = 3.3; }
			else if (t == T_GAS) { col = "#D04040"; r = 0.5 * SIG_G; }
			std::fprintf(f, "<circle cx='%.1f' cy='%.1f' r='%.1f' fill='%s' fill-opacity='%.2f'/>\n",
				(wx - x0) * S, (y1 - wy) * S, r * S, col, layer ? 0.55 : 1.0);
		}
	}
	std::fprintf(f, "</svg>\n");
	std::fclose(f);
}

// ---- the assembly ----------------------------------------------------------

bool init_world(int zone_size, float gravity = -1.0f, int energy = 1)
{
	const std::string catalog = read_file("Sim/substances.json");
	if (!harness::check(!catalog.empty(), "steam: Sim/substances.json read (run from the repo root)")) return false;
	if (!harness::check(resolve_types(catalog), "steam: 2:3 types + Gas found in the catalog")) return false;
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "steam: catalog accepted")) {
		char err[2048]{}; SimAPI_GetLastError(err, sizeof(err)); std::printf("  [diag] %s\n", err); return false;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity = gravity;
	phys.bond.enabled = 1; phys.bond.formation = 0;
	phys.energy.enabled = energy; phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, /*simulateTwoLayers*/1, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "steam: world initialized")) return false;
	if (!harness::check(activate_zone_no_tick(-1, zone_size, zone_size * zone_size), "steam: zone up")) { SimAPI_Shutdown(); return false; }
	return true;
}

// Builds everything except the gas. Returns false on any refusal.
bool build_assembly(const Geo& g, Assembly& a, bp_export::Recorder* rec)
{
	auto label = [&](const char* l) { if (rec) rec->current_label = l; };
	bool ok = true;
	// the bore centre sits between two columns when the bore width is even
	HX0 = 75.0 + (((g.kB1 - g.kB0 + 1) % 2 == 0) ? ((g.kB0 + g.kB1) * 0.5 - KC) * -CW : 0.0);
	HX0 = 75.0 - ((g.kB0 + g.kB1) * 0.5 - KC) * CW;   // x(bore centre) = 75 for any bore

	// ---- crank disc, layer 0: offset flywheel/counterweight, axis cell (0,0), pin cell (3,1) ----
	label("crank");
	const int dci[2] = { 0, 3 }, dcj[2] = { 0, 1 };
	const PlateBuild disc = spawn_disc(75.0, 38.0, g.discR, dci, dcj, 2, 0, g.discOffset, g.discShape);
	ok &= harness::check(components(disc.nodes, AP) <= 3, "steam: crank disc lattice is connected (cells aside)");
	ok &= harness::check(disc.spawn.ok(), "steam: crank disc accepted");
	a.axx = disc.joints[0].x; a.axy = disc.joints[0].y;
	const double cpx = disc.joints[1].x, cpy = disc.joints[1].y;
	const double throw_r = std::hypot(cpx - a.axx, cpy - a.axy);
	a.phi0_deg = std::atan2(cpx - a.axx, cpy - a.axy) * 180.0 / PI;

	// ---- rod, layer 1 ----
	label("rod");
	const int ROD_COLS = 5, ROD_ROWS = g.rodRows;
	const int rci[2] = { 2, 2 }, rcj[2] = { 2, ROD_ROWS - 3 };
	const double rod_len = (rcj[1] - rcj[0]) * AP;
	const double rod_tilt = std::asin((cpx - 75.0) / rod_len);
	const Vec2 rb = engine_build::lattice_node(AP, rci[0], rcj[0]);
	const double rcx = cpx + 0.5 * engine_build::patch_width(AP, ROD_COLS) - rb.x;
	const double rcy = cpy + 0.5 * engine_build::patch_height(AP, ROD_ROWS) - rb.y;
	// dog-bone: full width around both bearing cells, a 3-column shank between them
	const std::function<bool(int, int)> rod_keep = [&](int i, int j) { return !(j >= 6 && j <= ROD_ROWS - 7) || (i >= 1 && i <= 3); };
	const PlateBuild rod = spawn_plate(rcx, rcy, ROD_COLS, ROD_ROWS, rci, rcj, 2, 1, rod_tilt, &rod_keep);
	ok &= harness::check(rod.spawn.ok(), "steam: rod accepted");
	const double ppx = rod.joints[1].x, ppy = rod.joints[1].y;
	ok &= harness::check(std::fabs(ppx - 75.0) < 1e-6, "steam: small end on the bore axis");

	// ---- piston, layer 0 ----
	label("piston");
	const Vec2 pn = engine_build::lattice_node(AP, g.pistonCellI, g.pistonCellJ);
	const int pci[1] = { g.pistonCellI }, pcj[1] = { g.pistonCellJ };
	// skirt: the crown keeps 5 rows around the bearing cell, the two side skirts keep the full height
	const std::function<bool(int, int)> skirt_keep = [&](int i, int j) {
		if (!g.pistonSkirt) return true;
		const int e = std::min(i, g.pistonCols - 1 - i);   // distance from the nearer side
		if (e >= 3) return j >= 3;
		if (e == 2) return j >= 2;
		return true;
	};
	const PlateBuild pist = spawn_plate(ppx + 0.5 * engine_build::patch_width(AP, g.pistonCols) - pn.x,
	                                    ppy + 0.5 * engine_build::patch_height(AP, g.pistonRows) - pn.y,
	                                    g.pistonCols, g.pistonRows, pci, pcj, 1, 0, 0.0, &skirt_keep);
	ok &= harness::check(components(pist.nodes, AP) <= 2, "steam: the piston lattice is one body (bearing cell aside)");
	ok &= harness::check(pist.spawn.ok(), "steam: piston accepted");
	a.piston_top_dy = engine_build::patch_height(AP, g.pistonRows) - pn.y;
	a.moving_mols = disc.mols + rod.mols + pist.mols;

	// ---- spool, layer 0, parked at s(phi0) ----
	label("spool");
	a.y_port = 0.5 * (hnode(g.kR0 + 1, g.jPort0).y + hnode(g.kR0 + 1, g.jPort1).y);
	a.spool_x = hnode((g.kV0 + g.kV1) / 2, 0).x;
	double s0 = g.A * std::sin((a.phi0_deg + g.deltaDeg) * PI / 180.0);
	if (g.cam) {
		double f = std::fmod(a.phi0_deg - g.camAdmOn, 360.0); if (f < 0.0) f += 360.0;
		s0 = (f < g.camAdmOff - g.camAdmOn) ? -g.A : ((f >= g.camExhOn - g.camAdmOn && f < g.camExhOff - g.camAdmOn) ? g.A : 0.0);
	}
	const int rmid = (g.spoolRows - 1) / 2;
	const int coff = std::min(3, (g.spoolRows - 3) / 2);
	const int sci[2] = { 3, 3 }, scj[2] = { rmid - coff, rmid + coff };
	const Vec2 mid = engine_build::lattice_node(AP, 3, rmid);
	const double scx = a.spool_x + 0.5 * engine_build::patch_width(AP, g.spoolCols) - mid.x;
	const double scy = a.y_port + s0 + 0.5 * engine_build::patch_height(AP, g.spoolRows) - mid.y;
	const PlateBuild spool = spawn_plate(scx, scy, g.spoolCols, g.spoolRows, sci, scj, 2, 0);
	ok &= harness::check(spool.spawn.ok(), "steam: spool accepted");
	a.spool_dy = spool.joints[0].y - (a.y_port + s0);
	a.moving_mols += spool.mols;

	// ---- housing pieces: host checks first, then spawn ----
	const std::vector<Piece> pieces = housing_pieces(g);
	a.pieces = static_cast<int>(pieces.size());
	std::vector<Vec2> housing;
	for (const Piece& p : pieces) housing.insert(housing.end(), p.nodes.begin(), p.nodes.end());
	{
		// crank disc over a full turn
		double c_disc = 1e30, sweep = 0.0;
		for (const Vec2& n : disc.nodes) sweep = std::max(sweep, std::hypot(n.x - a.axx, n.y - a.axy));
		for (int ang = 0; ang < 360; ang += 5) {
			const double ct = std::cos(ang * PI / 180.0), st = std::sin(ang * PI / 180.0);
			std::vector<Vec2> rot; rot.reserve(disc.nodes.size());
			for (const Vec2& n : disc.nodes) {
				const double dx = n.x - a.axx, dy = n.y - a.axy;
				rot.push_back({ a.axx + dx * ct - dy * st, a.axy + dx * st + dy * ct });
			}
			c_disc = std::min(c_disc, min_dist(rot, housing));
		}
		// piston at TDC and BDC
		auto shifted = [](const std::vector<Vec2>& src, double dy) {
			std::vector<Vec2> o; o.reserve(src.size());
			for (const Vec2& n : src) o.push_back({ n.x, n.y + dy });
			return o;
		};
		const double pin_tdc = a.axy + throw_r + rod_len, pin_bdc = a.axy - throw_r + rod_len;
		const double c_tdc = min_dist(shifted(pist.nodes, pin_tdc - ppy), housing);
		const double c_bdc = min_dist(shifted(pist.nodes, pin_bdc - ppy), housing);
		// spool at both extremes
		const double c_sp_lo = min_dist(shifted(spool.nodes, -g.A - s0), housing);
		const double c_sp_hi = min_dist(shifted(spool.nodes, +g.A - s0), housing);
		double sp_lo = 1e30, sp_hi = -1e30, pist_lo = 1e30;
		for (const Vec2& n : spool.nodes) { sp_lo = std::min(sp_lo, n.y - g.A - s0); sp_hi = std::max(sp_hi, n.y + g.A - s0); }
		for (const Vec2& n : pist.nodes) pist_lo = std::min(pist_lo, n.y + pin_bdc - ppy);
		std::printf("  [geom] disc sweep r %.1f, clearance to housing over a turn %.2f A; piston TDC %.2f / BDC %.2f; spool -A %.2f / +A %.2f (contact S23-P23 4.19)\n",
			sweep, c_disc, c_tdc, c_bdc, c_sp_lo, c_sp_hi);
		std::printf("  [geom] piston top TDC %.1f, bottom BDC %.1f (walls from y %.1f); spool span y %.1f..%.1f (bore walls y %.1f..%.1f); ceiling y %.1f\n",
			pin_tdc + a.piston_top_dy, pist_lo, hnode(g.kL1, g.jW0).y, sp_lo, sp_hi,
			hnode(g.kO0, g.jW0).y, hnode(g.kO0, g.jPart).y, hnode(g.kB0 + 1, g.jCeil).y);
		// piston vs crank disc, same layer, over the whole turn (the check Steam-2 lacked: its piston hit the counterweight at BDC)
		double c_pd = 1e30; int c_pd_ang = 0;
		for (int ang = 0; ang < 360; ang += 5) {
			const double ph = (a.phi0_deg + ang) * PI / 180.0, t = ang * PI / 180.0;
			const double pin_y = a.axy + throw_r * std::cos(ph) + std::sqrt(rod_len * rod_len - std::pow(throw_r * std::sin(ph), 2));
			std::vector<Vec2> rot; rot.reserve(disc.nodes.size());
			for (const Vec2& n : disc.nodes) {            // clockwise by ang
				const double dx = n.x - a.axx, dy = n.y - a.axy;
				rot.push_back({ a.axx + dx * std::cos(t) + dy * std::sin(t), a.axy - dx * std::sin(t) + dy * std::cos(t) });
			}
			const double dmin = min_dist(rot, shifted(pist.nodes, pin_y - ppy));
			if (dmin < c_pd) { c_pd = dmin; c_pd_ang = (int)std::fmod(a.phi0_deg + ang, 360.0); }
		}
		double p_lo = 1e30, p_hi = -1e30;
		for (const Vec2& n : pist.nodes) { p_lo = std::min(p_lo, n.y); p_hi = std::max(p_hi, n.y); }
		const double piston_h = p_hi - p_lo, drain_h = (g.jAux1 - g.jAux0 + 2) * AW;
		std::printf("  [geom] piston vs crank disc over a turn: min %.2f A at crank %d deg (contact S23-S23 5.03); piston height %.1f vs drain port %.1f (x%.2f)\n",
			c_pd, c_pd_ang, piston_h, drain_h, piston_h / drain_h);
		ok &= harness::check(c_pd >= 5.03 + 8.0, "steam geom: the piston clears the crank disc by >= 8 A over the whole turn");
		ok &= harness::check(piston_h >= 2.0 * drain_h, "steam geom: the piston is at least twice as tall as the drain port");
		ok &= harness::check(c_disc >= 4.0, "steam geom: the crank disc clears the housing over a full turn");
		ok &= harness::check(c_tdc >= 4.0 && c_bdc >= 4.0, "steam geom: the piston clears the housing at TDC and BDC");
		ok &= harness::check(c_sp_lo >= 4.0 && c_sp_hi >= 4.0, "steam geom: the spool clears the housing at both extremes");
		ok &= harness::check(sp_lo > hnode(g.kO0, g.jW0).y && sp_hi < hnode(g.kO0, g.jPart).y, "steam geom: the spool never leaves its bore");
	}
	for (const Piece& p : pieces) {
		label(p.name);
		const int comps = components(p.nodes, AW);
		char msg[160];
		std::snprintf(msg, sizeof(msg), "steam: piece %s is one body (%d nodes, %d comps)", p.name, (int)p.nodes.size(), comps);
		ok &= harness::check(comps == 1, msg);
		const engine_build::SpawnOutcome so = spawn_nodes(p.nodes, T_PART, 0);
		std::snprintf(msg, sizeof(msg), "steam: piece %s accepted whole (%d/%d)", p.name, so.accepted, so.requested);
		ok &= harness::check(so.ok(), msg);
		a.housing_mols += so.accepted;
		for (const auto& c : p.nail_cells) {
			const Vec2 n = hnode(c.first, c.second);
			const int id = bp_export::add_mech_body(n.x, n.y, engine_build::NAIL_THETA0,
				engine_build::ANCHOR_X | engine_build::ANCHOR_Y, T_SPLINE, -1, 0.0f);
			if (id > 0) a.nails.push_back(id);
			if (p.weld) a.weld_points.push_back(n);
		}
	}
	int want_nails = 0; for (const Piece& p : pieces) want_nails += static_cast<int>(p.nail_cells.size());
	ok &= harness::check(static_cast<int>(a.nails.size()) == want_nails, "steam: every nail created");

	// ---- mech: main axis one-sided, crank + piston pins twin, spool pins {X,theta} front-only ----
	label("crank");
	a.axis_id = bp_export::add_mech_body(a.axx, a.axy, 0.0f, engine_build::ANCHOR_X | engine_build::ANCHOR_Y, T_PIN1, -1, 0.0f);
	a.crank_pin_id = bp_export::add_mech_body(cpx, cpy, 0.0f, 0, T_PIN1, T_PIN1, 0.0f);
	label("piston");
	a.piston_pin_id = bp_export::add_mech_body(ppx, ppy, 0.0f, 0, T_PIN1, T_PIN1, 0.0f);
	label("spool");
	a.spool_pin_a = bp_export::add_mech_body(spool.joints[0].x, spool.joints[0].y, 0.0f,
		engine_build::ANCHOR_X | engine_build::ANCHOR_THETA, T_PIN1, -1, 0.0f);
	a.spool_pin_b = bp_export::add_mech_body(spool.joints[1].x, spool.joints[1].y, 0.0f,
		engine_build::ANCHOR_X | engine_build::ANCHOR_THETA, T_PIN1, -1, 0.0f);
	ok &= harness::check(a.axis_id > 0 && a.crank_pin_id > 0 && a.piston_pin_id > 0 && a.spool_pin_a > 0 && a.spool_pin_b > 0,
		"steam: axis, crank pin, piston pin, two spool pins created");

	std::printf("  crank %d+2 (R %.0f offset %.0f at %.1f,%.1f) pin (%.2f,%.2f) phi0 %.1f deg  rod %d+2 tilt %.2f deg  piston %d+1 (%dx%d) pin (%.2f,%.2f)\n",
		disc.mols, g.discR, g.discOffset, a.axx, a.axy, cpx, cpy, a.phi0_deg, rod.mols, rod_tilt * 180.0 / PI,
		pist.mols, g.pistonCols, g.pistonRows, ppx, ppy);
	std::printf("  spool %d+2 (%dx%d) at x %.1f, port centre y %.1f, parked s0 %.1f (A %.0f, delta %.0f)  housing %d mols in %d pieces, %d nails (%d welded)\n",
		spool.mols, g.spoolCols, g.spoolRows, a.spool_x, a.y_port, s0, g.A, g.deltaDeg, a.housing_mols, a.pieces,
		(int)a.nails.size(), (int)a.weld_points.size());
	return ok;
}

// Let the payloads leave their ghost phase, then weld the thin-wall nail rings
// with one-shot BondZones around their pockets (Э4 thin-wall standard).
void settle_and_weld(const Assembly& a)
{
	run_updates(40);
	int zones = 0;
	for (const Vec2& w : a.weld_points)
		if (SimAPI_AddBondZone(w.x - 7.0, w.y - 7.0, w.x + 7.0, w.y + 7.0, 0) > 0) ++zones;
	harness::check(zones == static_cast<int>(a.weld_points.size()), "steam: every weld zone accepted");
	run_updates(35);
}

// Chest charge: one rect above the valve-bore walls, inset 14 A from every
// solid (3 contact + 11 ghost). The left bay over the head fills by itself.
int charge_chest(const Geo& g, Assembly& a, bp_export::Recorder* rec)
{
	const double ins = 14.0;
	const double x0 = hnode(g.kL1, 0).x + ins, x1 = hnode(g.kE0, 0).x - ins;
	const double y0 = hnode(g.kR0 + 1, g.jPart).y + ins, y1 = hnode(0, g.jTop - 6).y - ins;
	if (rec) rec->current_label = "charge";
	const engine_build::SpawnOutcome o = spawn_gas_rect(x0, y0, x1, y1, g.gasSpeed, 23u);
	harness::check(o.ok(), "steam: the charge accepted whole");
	if (rec) bp_export::replace_last_batch_with_gas(*rec, 0, x0, y0, x1, y1, T_GAS, g.gasSpeed, 4.0, 23u);
	std::printf("  charge rect [%.0f..%.0f]x[%.0f..%.0f]: %d molecules\n", x0, x1, y0, y1, o.accepted);
	a.gas_mols = o.accepted;
	return o.accepted;
}

// ---- the software eccentric ----------------------------------------------------

struct Servo {
	double gain = 0.0;        // accepted regulator stiffness
	double Kp = 1.0, Ki = 0.0, integ = 0.0;
	int cam = 0; double camAdmOn = -30.0, camAdmOff = 50.0, camExhOn = 130.0, camExhOff = 330.0;
	int admMaxUpd = 0, adm_age = 0, adm_cuts = 0; bool adm_cut = false;   // governor state
	double vmax = 40.0;
	double A = 29.0, delta = 228.0 * PI / 180.0;
	bool on = false;
	double last_phi = 0.0, unwrapped = 0.0, omega = 0.0;   // deg, deg, rad/τ
	bool have_phi = false;
	double err_max = 0.0;
	int rejects = 0;
};

// Spool displacement command s(phi) and its feed-forward ds/dphi (per radian).
// cam = 0: the eccentric sinusoid. cam = 1: admission (s = -A) on
// [camAdmOn, camAdmOff), exhaust (s = +A) on [camAdmOff, camExhOff), closed
// (s = 0) for the rest of the turn; the PI loop and the 40 A/tau clamp shape
// the transitions.
void spool_command(const Servo& s, double phi_deg, double& disp, double& ddisp)
{
	if (!s.cam) {
		const double ph = phi_deg * PI / 180.0 + s.delta;
		disp = s.A * std::sin(ph); ddisp = s.A * std::cos(ph);
		return;
	}
	double f = std::fmod(phi_deg - s.camAdmOn, 360.0);
	if (f < 0.0) f += 360.0;
	const double adm = s.camAdmOff - s.camAdmOn, ex0 = s.camExhOn - s.camAdmOn, ex1 = s.camExhOff - s.camAdmOn;
	disp = (f < adm) ? -s.A : ((f >= ex0 && f < ex1) ? s.A : 0.0);
	ddisp = 0.0;
}

// Accept the largest gain the library allows (halving from the request).
double accept_gain(int id, double request)
{
	double c = request;
	for (int i = 0; i < 12; ++i) {
		if (SimAPI_SetMechDrive(id, 2, 0.0f, static_cast<float>(c)) == 1) { SimAPI_ClearMechDrive(id); return c; }
		c *= 0.5;
	}
	return 0.0;
}

// One servo step (call once per update, after the update): reads the crank,
// commands both spool pins. dt per update is read from the library constants.
void servo_step(Servo& s, const Assembly& a, double dt)
{
	const Mech m = mech_snapshot();
	const double phi = crank_deg(m, a, s.last_phi);
	if (!s.have_phi) { s.last_phi = phi; s.unwrapped = phi; s.have_phi = true; }
	double d = phi - s.last_phi;
	while (d > 180.0) d -= 360.0;
	while (d < -180.0) d += 360.0;
	s.unwrapped += d;
	s.last_phi = phi;
	const double om_inst = d * PI / 180.0 / dt;
	s.omega = 0.9 * s.omega + 0.1 * om_inst;
	if (!s.on) return;
	const MechObjectInfo* pa = find_mech(m, a.spool_pin_a);
	if (!pa) return;
	double disp = 0.0, ddisp = 0.0;
	spool_command(s, phi, disp, ddisp);
	if (s.cam && s.admMaxUpd > 0) {
		if (disp < 0.0) {            // inside the admission window
			if (++s.adm_age > s.admMaxUpd) { if (!s.adm_cut) { s.adm_cut = true; ++s.adm_cuts; } disp = 0.0; }
		} else { s.adm_age = 0; s.adm_cut = false; }
	}
	const double y_target = a.y_port + disp + a.spool_dy;
	const double v_ff = ddisp * s.omega;
	const double e = y_target - pa->worldY;
	s.err_max = std::max(s.err_max, std::fabs(e));
	s.integ = std::max(-6.0, std::min(6.0, s.integ + e * dt));
	double v = s.Kp * e + s.Ki * s.integ + v_ff;
	v = std::max(-s.vmax, std::min(s.vmax, v));
	if (SimAPI_SetMechDrive(a.spool_pin_a, 2, static_cast<float>(v), static_cast<float>(s.gain)) != 1) ++s.rejects;
	if (SimAPI_SetMechDrive(a.spool_pin_b, 2, static_cast<float>(v), static_cast<float>(s.gain)) != 1) ++s.rejects;
}

// One SimAPI_Update advances the clock by TIME_STEP x NARROW_PHASE_ITERATIONS
// (Sim/core/configs); read once from the library header constants below.
constexpr double SIM_DT_PER_UPDATE = 0.001 * 10;   // TIME_STEP x NARROW_PHASE_ITERATIONS
double sim_dt() { return SIM_DT_PER_UPDATE; }

void print_header()
{
	std::printf("  %7s %8s %9s %7s %8s %8s %6s %6s %6s %6s %6s %6s %5s %6s %6s\n",
		"update", "crank", "unwrap", "omega", "spool_y", "target", "bore", "port", "valve", "chest", "out", "gas", "mech", "vChest", "vBore");
}

void print_row(int upd, const Servo& s, const Assembly& a, const Geo& g)
{
	const Mech m = mech_snapshot();
	const MechObjectInfo* pa = find_mech(m, a.spool_pin_a);
	const MechObjectInfo* pp = find_mech(m, a.piston_pin_id);
	const double piston_top = pp ? pp->worldY + a.piston_top_dy : 0.0;
	const GasCount c = count_gas(g, piston_top);
	double disp = 0.0, ddisp = 0.0;
	spool_command(s, s.last_phi, disp, ddisp);
	const double tgt = a.y_port + disp + a.spool_dy;
	std::printf("  %7d %8.1f %9.1f %7.3f %8.1f %8.1f %6d %6d %6d %6d %6d %6d %5d %6.1f %6.1f\n",
		upd, s.last_phi, s.unwrapped, s.omega, pa ? pa->worldY : 0.0, tgt,
		c.bore, c.pocket_port, c.valve, c.chest, c.outside, c.total, m.n,
		c.chest ? std::sqrt(c.v2_chest / c.chest) : 0.0, c.bore ? std::sqrt(c.v2_bore / c.bore) : 0.0);
}

// ---- indicator diagram (stand instrumentation, not part of the machine) ----
// Every `trace` updates: working gas = bore + clearance/port region; its
// pressure P = sum(1/2 m v^2) / V_free (2D ideal gas: P V = N kT, kT = mean KE);
// force on the piston F = P * w_gas; work dW = F * (-dy_piston). Summed per
// revolution (TDC to TDC) and printed with the crank speed at that TDC.
struct Indicator {
	int every = 0;
	double w_gas = 0.0, y_ceil_free = 0.0, v_port = 0.0;   // geometry (A, A, A^2)
	double last_top = 0.0; bool have = false;
	double w_rev = 0.0, w_pos = 0.0, w_neg = 0.0; int n_max = 0; double p_max = 0.0;
	int rev = 0; double last_turn = 0.0;
};

void indicator_sample(Indicator& ind, const Servo& s, const Assembly& a, const Geo& g, int upd)
{
	const Mech m = mech_snapshot();
	const MechObjectInfo* pp = find_mech(m, a.piston_pin_id);
	if (!pp) return;
	const double top = pp->worldY + a.piston_top_dy;
	const GasCount c = count_gas(g, top);
	const int n = c.bore + c.pocket_port;
	const double ke = 0.5 * 4.0 * (c.v2_bore + c.v2_port);            // gas mass 4
	const double v_free = std::max(20.0, ind.w_gas * (ind.y_ceil_free - (top + 3.95))) + ind.v_port;
	const double pressure = ke / v_free;
	if (ind.have) {
		const double dw = pressure * ind.w_gas * (ind.last_top - top);   // + when the piston descends under pressure
		ind.w_rev += dw; if (dw > 0) ind.w_pos += dw; else ind.w_neg += dw;
	}
	ind.last_top = top; ind.have = true;
	ind.n_max = std::max(ind.n_max, n); ind.p_max = std::max(ind.p_max, pressure);
	const double turn = std::floor((s.unwrapped) / 360.0);
	if (turn > ind.last_turn) {
		++ind.rev;
		std::printf("  [ind] rev %d at upd %d: gas work %+.0f (down %+.0f, up %+.0f), max charge %d, max P %.0f, omega %.3f\n",
			(int)turn, upd, ind.w_rev, ind.w_pos, ind.w_neg, ind.n_max, ind.p_max, s.omega);
		ind.w_rev = ind.w_pos = ind.w_neg = 0.0; ind.n_max = 0; ind.p_max = 0.0;
	}
	if (turn != ind.last_turn) ind.last_turn = turn;
}

// ---- modes ------------------------------------------------------------------

int mode_build(const Geo& g, int updates)
{
	harness::section("steam build: assembly without gas");
	if (!init_world(7)) return 1;
	Assembly a;
	const bool built = build_assembly(g, a, nullptr);
	write_svg(harness::out_path("steam_build_t0.svg"), -30.0, 0.0, 400.0, 410.0);
	if (!built) { SimAPI_Shutdown(); return 1; }
	settle_and_weld(a);
	Servo s; s.A = g.A; s.delta = g.deltaDeg * PI / 180.0; s.Kp = g.Kp; s.Ki = g.Ki;
	const double dt = sim_dt();
	const int mech0 = mech_snapshot().n;
	print_header();
	print_row(0, s, a, g);
	const int slice = std::max(1, updates / 8);
	for (int u = 0; u < updates; u += slice) {
		for (int k = 0; k < slice; ++k) { SimAPI_Update(); servo_step(s, a, dt); }
		print_row(u + slice, s, a, g);
	}
	const Mech m = mech_snapshot();
	harness::check(m.n == mech0, "steam build: every mech body still alive");
	const MechObjectInfo* pa = find_mech(m, a.spool_pin_a);
	harness::check(pa && std::fabs(pa->worldX - a.spool_x) < 0.5, "steam build: spool pin stays on the valve-bore axis");
	write_svg(harness::out_path("steam_build_t1.svg"), -30.0, 0.0, 400.0, 410.0);
	std::printf("  svg: %s, %s\n", harness::out_path("steam_build_t0.svg").c_str(), harness::out_path("steam_build_t1.svg").c_str());
	SimAPI_Shutdown();
	return 0;
}

// The spool is parked closed (s = 0) for the first third, then held at full
// admission (s = -A), then at full exhaust (s = +A): leak, fill rate, emptying.
int mode_valve(const Geo& g, int updates)
{
	harness::section("steam valve: static valve / flow passport");
	if (!init_world(7)) return 1;
	Assembly a;
	Geo g2 = g;
	// park the spool closed regardless of the crank angle: fake delta so that s(phi0) = 0
	const bool built = build_assembly(g2, a, nullptr);
	if (!built) { SimAPI_Shutdown(); return 1; }
	settle_and_weld(a);   // payload ghost phase + thin-wall welds
	charge_chest(g, a, nullptr);
	run_updates(10);
	const double dt = sim_dt();
	Servo s; s.A = 0.0; s.Kp = g.Kp; s.delta = 0.0;
	s.gain = accept_gain(a.spool_pin_a, g.gain);
	std::printf("  drive gain accepted: %.0f (requested %.0f)\n", s.gain, g.gain);
	harness::check(s.gain > 0.0, "steam valve: a Y drive on the spool pin is accepted");
	write_svg(harness::out_path("steam_valve_t0.svg"), -30.0, 0.0, 400.0, 410.0);
	// three legs: hold at s = 0 (closed), s = -A (admission), s = +A (exhaust)
	const double legs[3] = { 0.0, -g.A, +g.A };
	const char* names[3] = { "closed", "admission", "exhaust" };
	print_header();
	int upd = 0;
	const int per_leg = updates / 3, slice = std::max(1, per_leg / 6);
	for (int leg = 0; leg < 3; ++leg) {
		std::printf("  -- leg %s: hold s = %.0f --\n", names[leg], legs[leg]);
		for (int u = 0; u < per_leg; u += slice) {
			for (int k = 0; k < slice; ++k) {
				SimAPI_Update();
				const Mech m = mech_snapshot();
				const MechObjectInfo* pa = find_mech(m, a.spool_pin_a);
				if (!pa) continue;
				const double y_target = a.y_port + legs[leg] + a.spool_dy;
				double v = std::max(-40.0, std::min(40.0, s.Kp * (y_target - pa->worldY)));
				SimAPI_SetMechDrive(a.spool_pin_a, 2, (float)v, (float)s.gain);
				SimAPI_SetMechDrive(a.spool_pin_b, 2, (float)v, (float)s.gain);
			}
			upd += slice;
			Servo sv = s; sv.A = legs[leg]; sv.delta = PI / 2.0; sv.last_phi = 0.0;   // print the held target
			print_row(upd, sv, a, g);
		}
		write_svg(harness::out_path(std::string("steam_valve_") + names[leg] + ".svg"), -30.0, 0.0, 400.0, 410.0);
	}
	harness::check(mech_snapshot().n > 0, "steam valve: mech bodies alive at the end");
	SimAPI_Shutdown();
	return 0;
}

int mode_run(const Geo& g, int updates, int kick_updates, int slice, int snap_every = 0, int trace = 0)
{
	harness::section("steam run: charged chest, software eccentric, free crank");
	std::printf("  gravity %.2f, energy exchange %d, gas speed %.0f\n", g.gravity, g.energy, g.gasSpeed);
	if (!init_world(7, g.gravity, g.energy)) return 1;
	Assembly a;
	if (!build_assembly(g, a, nullptr)) { SimAPI_Shutdown(); return 1; }
	settle_and_weld(a);
	if (g.gasSpeed > 0.0) charge_chest(g, a, nullptr); else std::printf("  NO CHARGE (coast-down)\n");
	run_updates(10);
	const double dt = sim_dt();
	Servo s; s.A = g.A; s.delta = g.deltaDeg * PI / 180.0; s.Kp = g.Kp; s.Ki = g.Ki;
	s.cam = g.cam; s.camAdmOn = g.camAdmOn; s.camAdmOff = g.camAdmOff; s.camExhOn = g.camExhOn; s.camExhOff = g.camExhOff;
	s.admMaxUpd = g.admMaxUpd; s.vmax = g.spoolVmax;
	s.gain = accept_gain(a.spool_pin_a, g.gain);
	std::printf("  drive gain accepted: %.0f (requested %.0f), dt %.4f; %s\n", s.gain, g.gain, dt,
		g.cam ? "CAM profile" : "eccentric sinusoid");
	if (g.cam) std::printf("  cam: admission %.0f..%.0f deg, exhaust %.0f..%.0f deg\n", g.camAdmOn, g.camAdmOff, g.camExhOn, g.camExhOff);
	harness::check(s.gain > 0.0, "steam run: a Y drive on the spool pin is accepted");
	s.on = true;
	if (kick_updates > 0) {
		const double ck = accept_gain(a.piston_pin_id, 2000.0);
		std::printf("  kick: piston pin Y drive target %.0f for %d updates, gain %.0f\n", g.kickV, kick_updates, ck);
		SimAPI_SetMechDrive(a.piston_pin_id, 2, (float)g.kickV, (float)ck);
	}
	write_svg(harness::out_path("steam_run_t0.svg"), -30.0, 0.0, 400.0, 410.0);
	print_header();
	print_row(0, s, a, g);
	const int mech0 = mech_snapshot().n;
	Indicator ind; ind.every = trace;
	ind.w_gas = (hnode(g.kB1 + 1, 0).x - hnode(g.kB0 - 1, 0).x) - 6.22;        // face distance minus two gas-wall contacts
	ind.y_ceil_free = hnode(g.kB0 + 1, g.jCeil).y - 3.11;
	ind.v_port = (hnode(g.kR1, 0).x - hnode(g.kR0, 0).x + CW) * ((g.jPort1 - g.jPort0 + 2) * AW - 6.22);
	if (trace > 0) std::printf("  indicator: every %d upd, w_gas %.1f, ceiling(free) %.1f, port volume %.0f\n", trace, ind.w_gas, ind.y_ceil_free, ind.v_port);
	const auto t_start = std::chrono::steady_clock::now();
	double rev_max = 0.0, best_unwrapped = -1e30;
	int upd = 0, best_upd = 0;
	bool stalled = false;
	bool kicked_off = kick_updates <= 0;
	while (upd < updates) {
		for (int k = 0; k < slice && upd < updates; ++k) {
			SimAPI_Update(); ++upd;
			servo_step(s, a, dt);
			if (trace > 0 && upd % trace == 0) indicator_sample(ind, s, a, g, upd);
			if (s.unwrapped > best_unwrapped + 20.0) { best_unwrapped = s.unwrapped; best_upd = upd; }
			if (upd - best_upd > 2500) { stalled = true; break; }
			if (!kicked_off && (upd >= kick_updates || s.unwrapped >= 150.0)) {
				SimAPI_ClearMechDrive(a.piston_pin_id); kicked_off = true;
				std::printf("  starter released at update %d, crank %.1f deg, omega %.3f\n", upd, s.unwrapped, s.omega);
			}
		}
		print_row(upd, s, a, g);
		if (snap_every > 0 && upd % snap_every == 0) {
			char nm[64]; std::snprintf(nm, sizeof(nm), "steam_run_u%05d.svg", upd);
			write_svg(harness::out_path(nm), -30.0, 0.0, 180.0, 230.0, 4.0);
		}
		rev_max = std::max(rev_max, (s.unwrapped - a.phi0_deg) / 360.0);
		if (mech_snapshot().n != mech0) { std::printf("  [stop] a mech body died\n"); break; }
		if (stalled) { std::printf("  [stop] stalled: no progress since update %d (%.2f revolutions)\n", best_upd, (best_unwrapped - a.phi0_deg) / 360.0); break; }
	}
	const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
	write_svg(harness::out_path("steam_run_t1.svg"), -30.0, 0.0, 400.0, 410.0);
	std::printf("  revolutions (unwrapped from park): %.2f   max %.2f   governor cuts %d   rejects %d   wall %.1f s (%.0f upd/s)\n",
		(s.unwrapped - a.phi0_deg) / 360.0, rev_max, s.adm_cuts, s.rejects, wall, upd / std::max(wall, 1e-3));
	harness::check(mech_snapshot().n == mech0, "steam run: every mech body alive at the end");
	SimAPI_Shutdown();
	return 0;
}

int mode_export(const Geo& g, const std::string& dir)
{
	harness::section("steam export: assembly -> pc-blueprint JSON (no updates)");
	if (!harness::check(bp_export::ensure_dir(dir) && bp_export::ensure_dir(dir + "/parts"), "steam export: dirs")) return 1;
	if (!init_world(7)) return 1;
	bp_export::Recorder rec;
	bp_export::recorder() = &rec;
	Assembly a;
	const bool built = build_assembly(g, a, &rec);
	charge_chest(g, a, &rec);
	bp_export::recorder() = nullptr;
	char err[512] = {};
	const int r0 = bp_export::resolve_auto_bonds(rec, 0, err, sizeof(err));
	harness::check(r0 >= 0, "steam export: layer 0 bonds resolved"); if (r0 < 0) std::printf("  [diag] %s\n", err);
	const int r1 = bp_export::resolve_auto_bonds(rec, 1, err, sizeof(err));
	harness::check(r1 >= 0, "steam export: layer 1 bonds resolved"); if (r1 < 0) std::printf("  [diag] %s\n", err);
	bp_export::print_summary(rec);
	const std::string catalog = read_file("Sim/substances.json");
	const std::vector<std::string> names = catalog_names(catalog);
	bp_export::WorldEnvelope world; world.gravity = -1.0f;
	bool wrote = bp_export::write_document(dir + "/steam_engine.json", rec, names, "substances.json", &world,
		bp_export::Selection::whole({}));
	for (const char* part : { "crank", "rod", "piston", "spool" })
		wrote = bp_export::write_document(dir + "/parts/" + part + ".json", rec, names, "substances.json", nullptr,
			bp_export::Selection::part(part)) && wrote;
	harness::check(wrote && built, "steam export: steam_engine.json + parts written");
	std::printf("  written to %s\n", dir.c_str());
	SimAPI_Shutdown();
	return 0;
}

} // namespace

int RunSteam(int argc, char** argv)
{
	const char* mode = (argc > 1) ? argv[1] : "build";
	Geo g;
	std::printf("=== Steam-1 stand (steam %s) ===\n", mode);
	int rc = 0;
	if (std::strcmp(mode, "build") == 0) {
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 200;
		rc = mode_build(g, upd);
	} else if (std::strcmp(mode, "valve") == 0) {
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 1500;
		if (argc > 3) g.A = std::atof(argv[3]);
		rc = mode_valve(g, upd);
	} else if (std::strcmp(mode, "run") == 0) {
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 20000;
		if (argc > 3) g.A = std::atof(argv[3]);
		if (argc > 4) g.deltaDeg = std::atof(argv[4]);
		const int kick = (argc > 5) ? std::atoi(argv[5]) : 0;
		const int slice = (argc > 6) ? std::atoi(argv[6]) : 500;
		if (argc > 7) g.gravity = static_cast<float>(std::atof(argv[7]));
		if (argc > 8) g.energy = std::atoi(argv[8]);
		if (argc > 9) g.gasSpeed = std::atof(argv[9]);
		if (argc > 10) g.cam = std::atoi(argv[10]);
		if (argc > 11) g.camAdmOff = std::atof(argv[11]);
		if (argc > 12) g.camExhOff = std::atof(argv[12]);
		if (argc > 13) g.camAdmOn = std::atof(argv[13]);
		if (argc > 14) g.kickV = std::atof(argv[14]);
		if (argc > 16) g.camExhOn = std::atof(argv[16]);
		if (argc > 17) g.admMaxUpd = std::atoi(argv[17]);
		if (argc > 18) g.spoolVmax = std::atof(argv[18]);
		const int snap = (argc > 15) ? std::atoi(argv[15]) : 0;
		const int trace = (argc > 19) ? std::atoi(argv[19]) : 0;
		if (argc > 20 && std::atoi(argv[20]) != 0) widen_mid_wall(g);
		if (argc > 21 && std::atoi(argv[21]) != 0) widen_bore(g);
		rc = mode_run(g, upd, kick, slice, snap, trace);
	} else if (std::strcmp(mode, "export") == 0) {
		const std::string dir = (argc > 2) ? argv[2] : harness::out_path("steam_export");
		rc = mode_export(g, dir);
	} else {
		std::printf("usage: steam build [upd] | valve [upd] [A] | run [upd] [A] [deltaDeg] [kickUpd] [slice] | export <dir>\n");
		return 2;
	}
	const int code = harness::summary();
	std::printf("  RESULT: %s\n", code == 0 && rc == 0 ? "PASS" : "FAIL");
	return code != 0 ? code : rc;
}
