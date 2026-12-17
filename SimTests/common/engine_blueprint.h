#pragma once

// ============================================================================
// ICE stapler (docs/ice_engine_worklog.md Э1.3) — the BLUEPRINT layer: turns a
// declarative part description into engine calls.
//
// A part is a patch of the triangular lattice (step a = 2^(1/6)*sigma) with
// POCKETS carved out of it; a pin is a ring molecule installed as a mech body
// whose payload lands in a pocket. Nothing here is engine state — it is all
// host arithmetic plus two SimAPI calls (SpawnMolecules with autoBonds, and
// AddMechBody), so a blueprint can be rehearsed, printed and diffed before it
// ever touches the GPU.
//
// Catalog convention of this stapler (Э1.1), all from ONE atom:
//   type 0 "Part"       — single site, bondable: the construction material;
//   type 1 "PinSpline"  — 6-site ring at R = a: COMMENSURATE with the pocket's
//                         6-fold wall, so it splines (anchor nails, crank shaft);
//   type 2 "PinBearing" — 11-site ring at R = a: coprime with 6, so its
//                         rotation barrier is identically zero (rod joints).
// Both rings seat exactly on carved lattice nodes — see the Э1.2 table.
//
// FORMATION IS OFF in engine worlds (bond.formation = 0), which is what makes
// the bearing a bearing: at R = a every pin-site/wall contact sits at 1.122σ,
// squarely inside the formation window σ..√2σ, so a formation-ON world would
// WELD the pin into its pocket on the first update. Bonds therefore come from
// exactly two places — birth bonds of a spawn batch, and an explicit BondZone.
// ============================================================================

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/engine_geometry.h"
#include "common/blueprint_export.h"   // spawn_call / add_mech_body: the recordable indirection

namespace engine_build {

using particle_craft::core::shared::SpawnMoleculeRequest;
using particle_craft::core::shared::SpawnResult;

// ---- catalog ---------------------------------------------------------------

// Molecule type ids, in catalog order.
// TYPE_PISTON is the SAME substance as TYPE_PART (same atom, so the contact
// with the bore is the same cold WCA) — a separate type only so a dump can tell
// the moving part from the part it slides in. Separate spawn batches also mean
// no bond ever forms between them: the piston is free by construction.
enum MoleculeType : int {
	TYPE_PART = 0, TYPE_PIN_SPLINE = 1, TYPE_PIN_BEARING = 2, TYPE_GAS = 3,
	TYPE_PISTON = 4, TYPE_PISTON_MONO = 5, TYPE_PISTON_H12 = 6, TYPE_PISTON_H8 = 7,
	TYPE_PISTON_ROD4 = 8, TYPE_PISTON_HEXH = 9, TYPE_PISTON_TRI = 10,
	TYPE_PART_TRI = 11, TYPE_NAIL_PLUG = 12, TYPE_BEARING6 = 13, TYPE_PIN1 = 14,
	TYPE_SPRING = 15, TYPE_LOAD = 16, TYPE_SPRING_NAIL = 17, TYPE_SPRING_NAIL3 = 18,
	TYPE_LOAD_BAR3 = 19, TYPE_SPRING_CORE = 20, TYPE_SPRING_NAIL4 = 21,
	TYPE_LOAD_BAR4 = 22, TYPE_LOAD_BAR2 = 23, TYPE_PLUNGER_CAP = 24,
	TYPE_CAM_HUB = 25, TYPE_CAM_NOSE_A = 26, TYPE_CAM_NOSE_B = 27,
	TYPE_CAM_NOSE_C = 28
};

// ---- the CAM (owner 2026-07-31, hex-map JSON spec: base + nose) ------------
// Cells on the vertical-comb lattice as (u, k): x = COMB_DX*a*u, y = 0.5*a*k
// (even u -> even k, odd u -> odd k). EXACT read of the owner's map JSON
// (Untitled_Map.json, flat-top axial q,r; u = q-7, k = -2(r-8)-(q-7); centre
// cell = axial 7,8). dense-forest = hub + nose, plains = body.
// The HUB: the owner's 13-cell pinwheel — a vertical 5-cell spine with
// asymmetric arms, torque to the disc by shape-lock. The two FAR diagonal
// cells {-2,4},{2,-4} lie 13.2 A out — over the validator's 12.5 A
// site-radius cap — so the mech molecule carries 11 sites and those two
// cells spawn as WELDED BODY singles at the same nodes (geometry exact;
// flagged to the owner 2026-07-31).
inline constexpr int CAM_HUB_CELLS[11][2] = {
	{0,0},
	{0,2},{0,4},{0,-2},{0,-4},                          // the spine
	{-1,1},{-1,-1},{1,-1},{1,-3},                       // near arms
	{2,0},{-2,0} };                                     // far arms
// The BODY: ordinary single-site molecules (welded lattice), 29 map cells
// + the two demoted hub cells = 31.
inline constexpr int CAM_BODY_CELLS[31][2] = {
	{1,1},{2,-2},{-1,3},{-2,2},{-1,-3},{1,-5},{2,-6},{1,-7},{2,-8},
	{3,-5},{3,-7},{3,-9},{1,-9},{0,-6},{-1,-5},{3,-3},{-2,-2},{3,-1},
	{2,2},{-3,3},{-3,1},{-3,-1},{4,-2},{-3,-3},{1,3},{-1,5},{-2,6},
	{0,6},{-3,5},
	{-2,4},{2,-4} };                                    // demoted hub cells
// The NOSE (owner's 3-molecule partition, map rev 2, 2026-07-31): the
// dense-forest STRIKE TIP (6 cells) is the owner's molecule VERBATIM; the
// steppe arc (10 cells) has a bounding radius of 16.4 A — over the
// validator's 12.5 A site-radius cap (rule of thumb: ONE molecule must fit a
// 12.5 A circle ~ 5 hexes across) — so it is split at the far-from-contact
// end into ARC (7) + TAIL (3). All three weld to each other and to the body
// via the batch autoBonds.
inline constexpr int CAM_NOSE_A_CELLS[3][2] = {          // tail (steppe, lower-left)
	{0,-8},{-1,-7},{-2,-4} };
inline constexpr double CAM_NOSE_A_OU = -1.0, CAM_NOSE_A_OK = -6.0;
inline constexpr int CAM_NOSE_B_CELLS[7][2] = {          // arc (steppe, right flank)
	{4,-4},{4,-6},{4,-8},{4,-10},{4,-12},{2,-12},{1,-11} };
inline constexpr double CAM_NOSE_B_OU = 2.75, CAM_NOSE_B_OK = -8.0;
inline constexpr int CAM_NOSE_C_CELLS[6][2] = {          // strike tip (dense, VERBATIM)
	{3,-11},{2,-10},{3,-13},{3,-15},{4,-14},{4,-16} };
inline constexpr double CAM_NOSE_C_OU = 3.0, CAM_NOSE_C_OK = -13.0;

// Nail PLUG (owner 2026-07-28): the nail is reshaped to fit a carve of FOUR
// triangle molecules — the |>,<| pair of one band plus the pair of the next
// band (which sits one row higher by the phase rule), i.e. a sheared 4-column
// staircase, 3 sites per column, each next column +0.5 row. The carve is
// CANONICAL: adjacent bands always differ by +1 row (band phases go +1 mod 3),
// so one catalog molecule fits every pocket. 12 sites, wall material.
inline constexpr double PLUG_XC[12] = { 0,0,0, 1,1,1, 2,2,2, 3,3,3 };
inline constexpr double PLUG_YR[12] = { 0,1,2, 0.5,1.5,2.5, 1,2,3, 1.5,2.5,3.5 };
inline constexpr double PLUG_CXU = 1.5;    // centroid, in column units (x COMB_DX)
inline constexpr double PLUG_CY = 1.75;

// Triangle-3 (owner 2026-07-28): the SMALLEST rigid block — two sites plus one
// nestled between them, all pairs at the lattice pitch. The owner's three
// arguments against hex-H: (1) a 10-mer crystal is implausible as a product of
// cooling self-assembly, a 3-mer is not; (2) hex-H is too big; (3) hex-H edges
// are ragged. The mirrored orientation is the SAME molecule rotated 180 deg
// (equilateral triangle), so ONE catalog type covers both.
// Local sites, centred, units of the lattice step a:
inline constexpr double TRI_X[3] = { -0.28867513, -0.28867513, 0.57735027 };
inline constexpr double TRI_Y[3] = { -0.5, 0.5, 0.0 };

// ---- H-blocks (owner 2026-07-28) -------------------------------------------
//
// The multi-site building BLOCK for rigid bonded bodies: an H of two vertical
// legs (columns 0 and 3, `leg_rows` sites each) and a ONE-row crossbar (columns
// 1-2 at the middle row). Bodies tile them in running bond: the vertical period
// is legs minus pocket depth, belts shift by 2 columns, and each pocket receives
// one leg from each of TWO different neighbours. The tiling is a PERFECT
// partition of the triangular lattice (cell 4 x period = site count), so an
// H-body is node-for-node the same lattice as a single-site body — same mass,
// same surface — just cut into rigid pieces.
//
// Why it beats compact tiles: (1) a seam cannot peel bond-by-bond, both banks
// are rigid so every bond of the lap loads at once; (2) the joint's angular
// stiffness goes as d^2 with d = the leg's penetration; (3) MECHANICAL
// interlock — sliding belt over belt requires legs to pass THROUGH crossbars,
// which WCA forbids even with every bond broken (pavers' dilatancy).
//
// Two finalists (owner's row-removal rule): legs 5 -> 12 sites (pocket depth 2,
// lever 6.7 A), legs 3 -> 8 sites (depth 1, lever 3.4 A).
inline int h_leg_rows(int type) { return (type == TYPE_PISTON_H12) ? 5 : 3; }
inline int h_bar_row(int leg_rows) { return (leg_rows - 1) / 2; }
inline int h_pocket_depth(int leg_rows) { return leg_rows - 1 - h_bar_row(leg_rows); }
inline int h_belt_period(int leg_rows) { return leg_rows - h_pocket_depth(leg_rows); }

// Node set / centroid / catalog-JSON of one H block — defined after the
// lattice block below (they need lattice_node).
inline std::vector<engine_geom::Vec2> h_block_nodes(double a, int leg_rows);
inline engine_geom::Vec2 h_block_centroid(double a, int leg_rows);
inline std::string h_sites_json(double a, int leg_rows, const char* atom);

// Monolithic piston geometry (owner 2026-07-28, restoring the original sketch:
// load-bearing parts are ONE molecule — the constraint between its sites is
// exact, not a spring). Measured reason: a bonded slab at eps_B 480 is kneaded
// out of shape by v = 30 gas (form factor x2.27 over 800 updates), while the
// same slab in an empty bore stays rigid (x1.01).
//
//   crown: CROWN_SITES sites in a row spanning the full width;
//   skirt: 2 sites per side, hanging below the crown at the extreme x, giving
//          the second bearing base that limits rocking.
// Total must stay within lj::PER_MOLECULE_LIMIT = 16.
// ⚠ HARD CATALOG LIMIT: every site must lie within RADIUS_LIMIT = 12.5 A of the
// molecule centre (validator code SITE_RADIUS). A monolith is therefore at most
// 25 A across, and a skirt eats into that budget diagonally:
//     (width/2)^2 + skirt_depth^2 <= 12.5^2
// This is exactly the constraint the 2026-07-10 sketch flagged, and it SIZES
// THE ENGINE: the bore must be narrow enough for a one-molecule piston.
constexpr double MONO_RADIUS_LIMIT = 12.5;
// The width/skirt trade is the WHOLE design decision for a monolithic piston:
// both compete for the same 12.5 A radius budget. A wide crown seals a big
// bore but leaves a stub of a skirt, and the stub cannot hold the piston
// square — measured 10.8 deg of lean on a 21.8 A crown with 5.5 A of skirt.
// Narrower crown, deeper skirt: less swept area, but it stays upright.
constexpr int    MONO_CROWN_SITES = 6;
constexpr int    MONO_SKIRT_PAIRS = 2;     // per side -> 4 sites
constexpr double MONO_SKIRT_DEPTH = 9.0;   // A, bottom of the skirt below the crown

// Widest monolith that still fits the site-radius budget with this skirt.
// 1% under the limit: the validator's inequality is strict and float rounding
// of the JSON round trip must not land exactly ON 12.5.
inline double mono_max_width(double skirt_depth)
{
	const double r = 0.99 * MONO_RADIUS_LIMIT;
	const double h2 = r * r - skirt_depth * skirt_depth;
	return (h2 > 0.0) ? 2.0 * std::sqrt(h2) : 0.0;
}

// Anchor mask bits (sim_api.h): 1 = X, 2 = Y, 4 = THETA.
enum AnchorMask : int { ANCHOR_X = 1, ANCHOR_Y = 2, ANCHOR_THETA = 4, ANCHOR_FULL = 7 };

// Owner 2026-07-29: BACK TO SINGLE-SITE construction for everything; the
// multi-site blocks (tri/hex-H/…) stay in the catalog as studied alternatives.
// Body sigma 3.9 / eps_B 6000, piston sigma 4.45 (near SIGMA_MAX 4.4888) /
// eps_B 8000 — stiffness budget check (wall retype 2026-08-01: the core's
// WCA rides eps_M now, budget = (2*36*eps_B + 57*eps_M)*dt^2/(mu*sigma^2) ~
// 0.005 for both pairs, well under the 0.04 plank; the old 57*eps_B term is
// gone — ×1.79 eps_B headroom at alpha_bar 6).
constexpr double PART_SIGMA = 3.9;    // A     — construction material
constexpr double PART_EPS   = 40.0;   // K (LJ; the 8000 experiment reverted 2026-07-29)
// 48 (owner 2026-07-29): the body is nailed down and never travels, so mass
// costs nothing — and heavier anchors soak momentum instead of tearing.
constexpr double PART_MASS  = 48.0;
constexpr int    SPLINE_SITES  = 6;
constexpr int    BEARING_SITES = 11;

// Working gas: light, small, NON-bondable (it must never join the lattice).
// Note the pair rule (bond_dict_lookup.cuh:96): liq_pair is the MEAN of the two
// sides, so a non-bondable gas (liq = 1) against a cold wall (liq = 0) runs at
// liq_pair = 0.5 — half attractive LJ, half WCA. Gas therefore WETS the walls a
// little; that is physics of this engine, not a bug, and it helps sealing.
constexpr double GAS_SIGMA = 2.556;  // = SIGMA_MIN, the validator floor (owner 2026-07-29: probe the small-gas limit now that ghost embedding is cured)
constexpr double GAS_EPS   = 25.0;
// Runtime knob since 2026-07-29 (the owner sweeps it): the burrowing the mass
// sweep chased turned out to be intro-λ ghosts, so mass is a free lever again.
inline double& gas_mass_ref() { static double m = 4.0; return m; }   // passport: 4.0 (owner 2026-07-29)
// Spawn pitch, in units of GAS_SIGMA: 1.6/sqrt(2) — owner 2026-07-29: density x2.
constexpr double GAS_PITCH = 1.13137;

inline double lattice_a() { return engine_geom::R_EQ_FACTOR * PART_SIGMA; }

// Column pitch of the vertical comb, in units of a (full explanation in the
// lattice-orientation block below). Declared up here because the piston fit is
// solved against it.
inline constexpr double COMB_DX = 0.86602540378443865;

// Piston substance: the SAME lattice geometry, a DELIBERATELY INCOMMENSURATE
// sigma (owner 2026-07-28). At sigma_piston / sigma_part = 1.18034 the piston's
// own lattice pitch and the bore wall's corrugation period never line up, so no
// position along the stroke drops many piston molecules into wall dimples at
// once — the same trick that made the 11-site bearing frictionless against a
// 6-fold pocket. The ratio is picked to have a long, non-repeating expansion
// rather than a short fraction like 6/5.
// The piston sigma is SOLVED, not chosen (owner 2026-07-28: "зазор с каждой
// стороны 3.67 A, без дополнительного превышения" — i.e. exactly the pair's
// equilibrium contact, no free play). The problem is self-consistent: the
// equilibrium distance depends on sigma_piston, and sigma_piston sets the
// piston's width. With D = centre-to-centre distance between the two facing
// WALL molecules and n piston columns:
//
//     width  = (n-1) * COMB_DX * R_EQ * s
//     gap    = R_EQ * (sigma_part + s) / 2      (per side, equilibrium)
//     width + 2*gap = D
//  => s = (D - R_EQ*sigma_part) / ((n-1)*COMB_DX*R_EQ + R_EQ)
//
// The result is irrational by construction (COMB_DX = sqrt3/2, R_EQ = 2^(1/6)),
// so the piston pitch stays incommensurate with the wall's — no stroke position
// drops a row of piston molecules into wall dimples at once.
inline double piston_sigma_for_fit(double wall_face_distance, int cols)
{
	const double k = (cols - 1) * COMB_DX * engine_geom::R_EQ_FACTOR;
	return (wall_face_distance - engine_geom::R_EQ_FACTOR * PART_SIGMA)
	     / (k + engine_geom::R_EQ_FACTOR);
}

// Owner's hex-H, transposed 90 deg: flange columns Δc = 0 and 3, web at (1, 2)
// and (2, 1.5). Column x = Δc·(√3/2)a; heights include the comb half-shift of
// the odd LOCAL columns (blocks sit on odd world columns, so local Δc 0 and 2
// are the shifted ones). Shared by the catalog, the plate generator and the
// SVG renderer — one source of truth for the shape.
inline constexpr double HEXH_XC[10] = { 0,0,0,0, 1, 2, 3,3,3,3 };
inline constexpr double HEXH_YR[10] = { 0.5,1.5,2.5,3.5, 2.0, 1.5, 0.0,1.0,2.0,3.0 };
inline constexpr double HEXH_CX = 1.5 * 0.86602540378443865;   // centroid, units of a
inline constexpr double HEXH_CY = 1.75;

// Runtime piston sigma: set by the scene once the bore is known (the catalog
// needs it before anything spawns). Default kept for scenes that do not care.
inline double& piston_sigma_ref() { static double s = 4.45; return s; }

// Piston atom mass — a free material parameter, and a LOAD-BEARING one for a
// monolith. A 12-site monolith at the wall's own mass weighs 144 against the
// 1152 of the bonded slab it replaces, and the charge simply fires it out of
// the cylinder. Density is what the designer picks; default sized so a
// 12-site monolith matches the slab it replaced.
inline double& piston_atom_mass_ref() { static double m = 96.0; return m; }
inline double piston_atom_mass() { return piston_atom_mass_ref(); }
// The spring atom "R" (SpringNode / nails). Default 12 = the historic passport
// value; the springcell stand dials it down (owner 2026-07-31).
inline double& spring_atom_mass_ref() { static double m = 12.0; return m; }
inline double spring_atom_mass() { return spring_atom_mass_ref(); }
inline double piston_sigma() { return piston_sigma_ref(); }
inline double piston_lattice_a() { return engine_geom::R_EQ_FACTOR * piston_sigma(); }

// ---- lattice orientation ---------------------------------------------------
//
// VERTICAL COMB (owner 2026-07-28): columns are straight, the OFFSET runs along
// the column, so a vertical face x = const is a perfectly even line of pitch a —
// a smooth cylinder wall. (The previous horizontal comb put straight ROWS
// horizontally, which left every vertical wall serrated by a/2 = 1.68 A with a
// 5.83 A period — a washboard for the piston to catch on.) The trade is that
// HORIZONTAL faces are now the serrated ones; the floor of a cylinder does not
// slide against anything, so that is the right way round.
//
//   column i -> x = a * (sqrt3/2) * i      (pitch 0.866a)
//   row j    -> y = a * (j + 0.5*(i&1))    (pitch a, odd columns half-shifted)
inline engine_geom::Vec2 lattice_node(double a, int i, int j)
{
	return { a * COMB_DX * i, a * (j + 0.5 * (i & 1)) };
}

// Footprint of an (cols x rows) patch on this lattice.
inline double patch_width(double a, int cols)  { return (cols - 1) * a * COMB_DX; }
inline double patch_height(double a, int rows) { return (rows - 1) * a + 0.5 * a; }

// ---- H-block bodies (declared above, need lattice_node) --------------------

inline std::vector<engine_geom::Vec2> h_block_nodes(double a, int leg_rows)
{
	const int bar = h_bar_row(leg_rows);
	std::vector<engine_geom::Vec2> out;
	for (int j = 0; j < leg_rows; ++j) {
		out.push_back(lattice_node(a, 0, j));
		out.push_back(lattice_node(a, 3, j));
	}
	out.push_back(lattice_node(a, 1, bar));
	out.push_back(lattice_node(a, 2, bar));
	return out;
}

inline engine_geom::Vec2 h_block_centroid(double a, int leg_rows)
{
	const std::vector<engine_geom::Vec2> nodes = h_block_nodes(a, leg_rows);
	engine_geom::Vec2 c{};
	for (const auto& n : nodes) { c.x += n.x; c.y += n.y; }
	c.x /= nodes.size(); c.y /= nodes.size();
	return c;
}

inline std::string h_sites_json(double a, int leg_rows, const char* atom)
{
	const std::vector<engine_geom::Vec2> nodes = h_block_nodes(a, leg_rows);
	const engine_geom::Vec2 c = h_block_centroid(a, leg_rows);
	std::string s;
	for (size_t k = 0; k < nodes.size(); ++k) {
		char b[96];
		std::snprintf(b, sizeof(b), "%s{\"atom\":\"%s\",\"x\":%.5f,\"y\":%.5f}",
			k ? "," : "", atom, nodes[k].x - c.x, nodes[k].y - c.y);
		s += b;
	}
	return s;
}

// Ring sites as a JSON fragment: N sites on radius R.
inline std::string ring_sites_json(int count, double radius)
{
	std::string s;
	for (int k = 0; k < count; ++k) {
		const double t = 2.0 * 3.14159265358979324 * k / count;
		char buf[96];
		std::snprintf(buf, sizeof(buf), "%s{\"atom\":\"P\",\"x\":%.6f,\"y\":%.6f}",
			k ? "," : "", radius * std::cos(t), radius * std::sin(t));
		s += buf;
	}
	return s;
}

// The stapler catalog. melt_window is REQUIRED for bondable molecules and
// forbidden otherwise (validator rule); the parts run COLD (below T_lo), which
// is what puts every contact on the WCA branch.
// gas_c is DELIBERATELY low: the buffer exchange equipartitions kinetic energy
// into e_int at rate ~c, so a c = 10 working gas swallows its own pressure
// within a few hundred updates (measured: <|v|> 8.0 -> 2.4). The speed/scale
// doctrine calls for a LOW-c working gas — pressure must stay in motion, where
// the piston can see it.
// NOTE: the piston substance takes its sigma from piston_sigma_ref(), so a
// scene that fits a piston must set that BEFORE composing the catalog.
// eps_b applies to the WALL atom; eps_b_piston (< 0 = same) to the piston atom
// (owner 2026-07-29: wall 6000, piston 8000).
// alpha_bar = the dimensionless Morse WIDTH: bond spring k = 2*eps_B*(a/sigma)^2
// — quadratic in alpha at the same well depth. Interstitial gas has to stretch
// lattice bonds to wedge in, so alpha is the anti-penetration knob that does
// NOT touch the gas pair forces at all (gas is bondless).
// eps_w = the WALL atom's LJ epsilon (containment knob, 2026-07-29): the
// gas-wall repulsive barrier scales as sqrt(eps_G * eps_w) — bonds hold the
// lattice together but repel nothing; at the stock sqrt(25*40) ~ 32 the hot
// gas tail (KE up to ~8000 u at the velocity cap) wedges into interstitials.
// eps_b_spring = the SPRING STEEL knob (Э5.0, owner 2026-07-30): atom R shares
// the piston sigma (one lattice pitch for the whole valve train) but carries
// its own LOW eps_B — the spring rate scales linearly with it, decoupled from
// structural strength. eps_LJ 20 keeps the validator's eps_B > eps_LJ rule
// satisfiable down to eps_B ~ 25.
inline std::string catalog_json(double t_lo = 4.0, double t_hi = 12.0, double c_heat = 10.0,
                                double eps_b = 120.0, double gas_c = 1.0,
                                double mono_width = 36.0, double eps_b_piston = -1.0,
                                double alpha_bar = 6.0, double eps_w = PART_EPS,
                                double eps_b_spring = 1000.0, double load_mass = 12.0,
                                double sigma_core_atom = 2.556)
{
	const double R = lattice_a();
	char head[1536];
	std::snprintf(head, sizeof(head),
		"{\"version\":5,"
		"\"atoms\":[{\"name\":\"P\",\"mass\":%.3f,\"sigma\":%.3f,\"epsilon\":%.3f,"
		"\"color\":\"8FBF7F\",\"size\":%.3f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"G\",\"mass\":%.3f,\"sigma\":%.3f,\"epsilon\":%.3f,"
		"\"color\":\"F1655A\",\"size\":%.3f},"
		"{\"name\":\"S\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"0E9AC4\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"R\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"C079C9\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"L\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"C77D2E\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"Q\",\"mass\":12.000,\"sigma\":%.4f,\"epsilon\":20.000,"
		"\"color\":\"E86FA8\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}}],"
		"\"molecules\":[",
		PART_MASS, PART_SIGMA, eps_w, PART_SIGMA, eps_b, alpha_bar,
		gas_mass_ref(), GAS_SIGMA, GAS_EPS, GAS_SIGMA,
		piston_atom_mass(), piston_sigma(), PART_EPS, piston_sigma(),
		(eps_b_piston > 0.0) ? eps_b_piston : eps_b, alpha_bar,
		spring_atom_mass(), piston_sigma(), 20.0, piston_sigma(), eps_b_spring, alpha_bar,
		load_mass, piston_sigma(), 20.0, piston_sigma(), eps_b_spring, alpha_bar,
		sigma_core_atom, sigma_core_atom, eps_b_spring, alpha_bar);

	char part[384];
	std::snprintf(part, sizeof(part),
		"{\"name\":\"Part\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"8FBF7F\",\"size\":%.3f,"
		"\"sites\":[{\"atom\":\"P\",\"x\":0.0,\"y\":0.0}]}",
		c_heat, t_lo, t_hi, PART_SIGMA);

	char spline_head[256], bearing_head[256];
	std::snprintf(spline_head, sizeof(spline_head),
		",{\"name\":\"PinSpline\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"F1655A\",\"size\":%.3f,\"sites\":[",
		c_heat, t_lo, t_hi, 2.0 * R);
	std::snprintf(bearing_head, sizeof(bearing_head),
		",{\"name\":\"PinBearing\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"0E9AC4\",\"size\":%.3f,\"sites\":[",
		c_heat, t_lo, t_hi, 2.0 * R);

	char gas[320];
	std::snprintf(gas, sizeof(gas),
		",{\"name\":\"Gas\",\"momentOfInertia\":0.0,\"bondable\":false,\"c\":%.1f,"
		"\"color\":\"F1655A\",\"size\":%.3f,\"sites\":[{\"atom\":\"G\",\"x\":0.0,\"y\":0.0}]}",
		gas_c, GAS_SIGMA);

	// Monolithic piston: crown row + skirt sites, sized to `mono_width`.
	std::string mono_sites;
	{
		const double half = 0.5 * mono_width;
		const double step = (MONO_CROWN_SITES > 1)
			? mono_width / (MONO_CROWN_SITES - 1) : 0.0;
		for (int k = 0; k < MONO_CROWN_SITES; ++k) {
			char b[96];
			std::snprintf(b, sizeof(b), "%s{\"atom\":\"S\",\"x\":%.5f,\"y\":0.0}",
				k ? "," : "", -half + step * k);
			mono_sites += b;
		}
		for (int k = 1; k <= MONO_SKIRT_PAIRS; ++k) {
			const double y = -MONO_SKIRT_DEPTH * k / MONO_SKIRT_PAIRS;
			char b[160];
			std::snprintf(b, sizeof(b),
				",{\"atom\":\"S\",\"x\":%.5f,\"y\":%.5f},{\"atom\":\"S\",\"x\":%.5f,\"y\":%.5f}",
				-half, y, half, y);
			mono_sites += b;
		}
	}
	char mono_head[320];
	std::snprintf(mono_head, sizeof(mono_head),
		",{\"name\":\"PistonMono\",\"bondable\":false,\"c\":%.1f,"
		"\"color\":\"F1655A\",\"size\":%.3f,\"sites\":[",
		c_heat, mono_width);

	char piston[384];
	std::snprintf(piston, sizeof(piston),
		"{\"name\":\"Piston\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"0E9AC4\",\"size\":%.3f,"
		"\"sites\":[{\"atom\":\"S\",\"x\":0.0,\"y\":0.0}]}",
		c_heat, t_lo, t_hi, piston_sigma());

	// H blocks on the PISTON material's own lattice (types 6 and 7).
	// ⚠ `c` is PER MOLECULE in the catalog. A multi-site block collects hits
	// through every site but banks them into ONE buffer, so its c must scale
	// with the site count or the block blows through the melt window at a
	// fraction of the single-site body's heating (measured: an H-12 plate shed
	// 55 -> 34 bonds in 125 updates purely by melting its own bond weights).
	const double ap = piston_lattice_a();
	char h_head[2][256];
	std::snprintf(h_head[0], sizeof(h_head[0]),
		",{\"name\":\"PistonH12\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"F1655A\",\"size\":%.3f,\"sites\":[",
		std::fmin(c_heat * 12.0, 100.0), t_lo, t_hi, 4.0 * ap);   // validator caps c at 100
	std::snprintf(h_head[1], sizeof(h_head[1]),
		",{\"name\":\"PistonH8\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"FFC24B\",\"size\":%.3f,\"sites\":[",
		std::fmin(c_heat * 8.0, 100.0), t_lo, t_hi, 2.5 * ap);

	// Hex-H (owner 2026-07-28, drawn in a hex editor — the picture is the
	// spec): two 4-site flanges one lattice-half out of phase, joined by a
	// rigid 2-site diagonal web. An I-beam, really: flanges laminate into
	// solid horizontal plates, the web is INTRAmolecular (absolutely stiff),
	// and the bond lever is the whole flange, 4a. The assembly's outermost
	// flange dangles — the owner's accepted congenital trait of H layouts.
	// Sites on the hex rows (row pitch 0.866a, even rows shifted +a/2):
	//   r3: 0,1,2,3 | r2: 1.5 | r1: 2 | r0: 0.5,1.5,2.5,3.5
	char hexh_head[256];
	std::snprintf(hexh_head, sizeof(hexh_head),
		",{\"name\":\"PistonHexH\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"16B5C9\",\"size\":%.3f,\"sites\":[",
		std::fmin(c_heat * 10.0, 100.0), t_lo, t_hi, 3.5 * ap);
	std::string hexh_sites;
	{
		// The owner's H TRANSPOSED 90 deg (owner 2026-07-28: flanges vertical,
		// so the wall-facing faces are flat — a vertical-comb column has ONE
		// exact x). Columns Δc, heights y/a; Δc 0 and 2 carry the half-shift.
		for (int k = 0; k < 10; ++k) {
			char b[96];
			std::snprintf(b, sizeof(b), "%s{\"atom\":\"S\",\"x\":%.5f,\"y\":%.5f}",
				k ? "," : "",
				HEXH_XC[k] * COMB_DX * ap - HEXH_CX * ap,
				HEXH_YR[k] * ap - HEXH_CY * ap);
			hexh_sites += b;
		}
	}

	// Rod-4 (owner 2026-07-28): a LINE of four sites at the lattice pitch —
	// the simplest possible rigid block, laid brick-fashion with the rod's
	// length ACROSS the load. Crowns come out dead straight; the edge notches
	// on the offset rows are the accepted price.
	char rod_head[256];
	std::snprintf(rod_head, sizeof(rod_head),
		",{\"name\":\"PistonRod4\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C079C9\",\"size\":%.3f,\"sites\":[",
		std::fmin(c_heat * 4.0, 100.0), t_lo, t_hi, 3.0 * ap);
	std::string rod_sites;
	for (int k = 0; k < 4; ++k) {
		char b[96];
		std::snprintf(b, sizeof(b), "%s{\"atom\":\"S\",\"x\":%.5f,\"y\":0.0}",
			k ? "," : "", (k - 1.5) * ap);
		rod_sites += b;
	}

	char tri_head[256];
	std::snprintf(tri_head, sizeof(tri_head),
		",{\"name\":\"PistonTri\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"2F7D4F\",\"size\":%.3f,\"sites\":[",
		std::fmin(c_heat * 3.0, 100.0), t_lo, t_hi, 1.2 * ap);
	std::string tri_sites;
	for (int k = 0; k < 3; ++k) {
		char b[96];
		std::snprintf(b, sizeof(b), "%s{\"atom\":\"S\",\"x\":%.5f,\"y\":%.5f}",
			k ? "," : "", TRI_X[k] * ap, TRI_Y[k] * ap);
		tri_sites += b;
	}

	// Wall-material triangle + the nail plug (both on atom P, wall lattice).
	const double aw = lattice_a();
	char ptri_head[256];
	std::snprintf(ptri_head, sizeof(ptri_head),
		",{\"name\":\"PartTri\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"8FBF7F\",\"size\":%.3f,\"sites\":[",
		std::fmin(c_heat * 3.0, 100.0), t_lo, t_hi, 1.2 * aw);
	std::string ptri_sites;
	for (int k = 0; k < 3; ++k) {
		char b[96];
		std::snprintf(b, sizeof(b), "%s{\"atom\":\"P\",\"x\":%.5f,\"y\":%.5f}",
			k ? "," : "", TRI_X[k] * aw, TRI_Y[k] * aw);
		ptri_sites += b;
	}
	char plug_head[256];
	std::snprintf(plug_head, sizeof(plug_head),
		",{\"name\":\"NailPlug\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"45403A\",\"size\":%.3f,\"sites\":[",
		100.0, t_lo, t_hi, 3.0 * aw);
	std::string plug_sites;
	for (int k = 0; k < 12; ++k) {
		char b[96];
		std::snprintf(b, sizeof(b), "%s{\"atom\":\"P\",\"x\":%.5f,\"y\":%.5f}",
			k ? "," : "",
			(PLUG_XC[k] - PLUG_CXU) * COMB_DX * aw,
			(PLUG_YR[k] - PLUG_CY) * aw);
		plug_sites += b;
	}

	// Э4 joint standard (owner 2026-07-30). Bearing6 = the FIRST HEX SHELL of
	// the piston lattice fused into ONE rigid 6-site molecule: sites at angles
	// 30+60k deg (vertical-comb registration) on radius = the lattice pitch.
	// Pin1 = a single site of the same atom, whose contact radius
	// R_EQ*sigma_S EQUALS that pitch: the pin is born SEATED — zero play, zero
	// preload, and (one site = no angular structure) rotation ripple is
	// IDENTICALLY zero. The residual load-direction anisotropy of the hex cage
	// measured mu ~ 5e-6 (F=500) .. 3e-4 (F=5000) — see the worklog. Pin1 is
	// bondable so its cold contacts run on the eps_B wall scale, but it is
	// NEVER welded (formation stays off in engine worlds).
	char joint_head[320];
	std::snprintf(joint_head, sizeof(joint_head),
		",{\"name\":\"Bearing6\",\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"2F7D4F\",\"size\":%.3f,\"sites\":[",
		std::fmin(c_heat * 6.0, 100.0), t_lo, t_hi, 2.0 * ap);
	std::string joint_sites;
	for (int k = 0; k < 6; ++k) {
		const double t = 3.14159265358979324 * (30.0 + 60.0 * k) / 180.0;
		char b[96];
		std::snprintf(b, sizeof(b), "%s{\"atom\":\"S\",\"x\":%.6f,\"y\":%.6f}",
			k ? "," : "", ap * std::cos(t), ap * std::sin(t));
		joint_sites += b;
	}
	char pin1[320];
	std::snprintf(pin1, sizeof(pin1),
		",{\"name\":\"Pin1\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":%.1f,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"E8833A\",\"size\":%.3f,"
		"\"sites\":[{\"atom\":\"S\",\"x\":0.0,\"y\":0.0}]}",
		c_heat, t_lo, t_hi, piston_sigma());

	std::string json = head;
	json += part;
	// Nail ring + a CENTRE site (owner 2026-07-29, visual): the 7-node carve
	// has a hollow middle; the 7th site fills it. Seating unchanged — the
	// centre node was always part of the carve.
	json += spline_head;  json += ring_sites_json(SPLINE_SITES, R);
	json += ",{\"atom\":\"P\",\"x\":0.0,\"y\":0.0}]}";
	json += bearing_head; json += ring_sites_json(BEARING_SITES, R); json += "]}";
	json += gas;
	json += ",";
	json += piston;
	json += mono_head; json += mono_sites; json += "]}";
	// Study forms only: capped lattice step so the farthest H-12 site (2.6a
	// from centroid) stays inside RADIUS_LIMIT even at piston sigma 4.45.
	const double ah = std::fmin(ap, 4.75);
	json += h_head[0]; json += h_sites_json(ah, 5, "S"); json += "]}";
	json += h_head[1]; json += h_sites_json(ah, 3, "S"); json += "]}";
	json += rod_head; json += rod_sites; json += "]}";
	json += hexh_head; json += hexh_sites; json += "]}";
	json += tri_head; json += tri_sites; json += "]}";
	json += ptri_head; json += ptri_sites; json += "]}";
	json += plug_head; json += plug_sites; json += "]}";
	json += joint_head; json += joint_sites; json += "]}";
	json += pin1;
	{
		char spring[640];
		std::snprintf(spring, sizeof(spring),
			",{\"name\":\"SpringNode\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C079C9\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"R\",\"x\":0.0,\"y\":0.0}]},"
			"{\"name\":\"LoadNode\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C77D2E\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"L\",\"x\":0.0,\"y\":0.0}]}",
			c_heat, t_lo, t_hi, piston_sigma(),
			c_heat, t_lo, t_hi, piston_sigma());
		json += spring;
		// The SPRING-lattice nail (Э5.0b, 2026-07-30): a 6+1 ring of the
		// spring atom on the SPRING pitch — the wall-lattice PinSpline (R
		// 4.378, phase 90) is born 2.2 A inside the WCA cores of a pocket
		// carved in the spring lattice (R 4.995, HORIZONTAL comb: shell at
		// 0+60k deg) and detonates the floor. Spawn phase 0.
		char snail_head[256];
		std::snprintf(snail_head, sizeof(snail_head),
			",{\"name\":\"SpringNail\",\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"6B4E71\",\"size\":%.3f,\"sites\":[",
			c_heat, t_lo, t_hi, 2.0 * piston_lattice_a());
		json += snail_head;
		for (int k = 0; k < 6; ++k) {
			const double t = 2.0 * 3.14159265358979324 * k / 6.0;
			char b[96];
			std::snprintf(b, sizeof(b), "%s{\"atom\":\"R\",\"x\":%.6f,\"y\":%.6f}",
				k ? "," : "", piston_lattice_a() * std::cos(t), piston_lattice_a() * std::sin(t));
			json += b;
		}
		json += ",{\"atom\":\"R\",\"x\":0.0,\"y\":0.0}]}";
		// The 3-atom nail (owner, rig v3): a LINE of three spring atoms at the
		// lattice pitch — one fully-anchored payload IS the whole floor.
		char n3[512];
		std::snprintf(n3, sizeof(n3),
			",{\"name\":\"SpringNail3\",\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"6B4E71\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"R\",\"x\":%.6f,\"y\":0.0},{\"atom\":\"R\",\"x\":0.0,\"y\":0.0},"
			"{\"atom\":\"R\",\"x\":%.6f,\"y\":0.0}]}",
			c_heat, t_lo, t_hi, 2.0 * piston_lattice_a(),
			-piston_lattice_a(), piston_lattice_a());
		json += n3;
		// The RIGID load bar (owner, rig v3.1): the same 3-atom line as the
		// nail but FREE and of the LOAD atom — its mass is the weight knob,
		// and one molecule cannot fold (the 3-molecule chain hinged over the
		// cell top and slid off before the cell broke).
		char lb[512];
		std::snprintf(lb, sizeof(lb),
			",{\"name\":\"LoadBar3\",\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C77D2E\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0},{\"atom\":\"L\",\"x\":0.0,\"y\":0.0},"
			"{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0}]}",
			c_heat, t_lo, t_hi, 2.0 * piston_lattice_a(),
			-piston_lattice_a(), piston_lattice_a());
		json += lb;
		// Variant (а) core (owner 2026-07-30): the cell's CENTRE at SIGMA_MIN,
		// same epsilons — shorter tie rest (3.93 vs the 4.995 node distance)
		// pre-tensions the waist, and the small core lowers the WCA ceiling
		// the edges can descend to. The stroke is the prize; force is repriced
		// via eps_B.
		char sc[384];
		std::snprintf(sc, sizeof(sc),
			",{\"name\":\"SpringCore\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"E86FA8\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"Q\",\"x\":0.0,\"y\":0.0}]}",
			c_heat, t_lo, t_hi, sigma_core_atom);
		json += sc;
		// The 4-atom nail (owner, tall-cell rig): same line, one atom longer —
		// the V-groove between its two middle atoms sits exactly on the axis.
		// ⚠ Catalog ORDER == the TYPE_* enum: this entry must stay LAST-added
		// before the close (type 21) — inserting mid-list shifted every later
		// type by one and silently retyped the spawns (2026-07-30).
		char n4[640];
		std::snprintf(n4, sizeof(n4),
			",{\"name\":\"SpringNail4\",\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"6B4E71\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"R\",\"x\":%.6f,\"y\":0.0},{\"atom\":\"R\",\"x\":%.6f,\"y\":0.0},"
			"{\"atom\":\"R\",\"x\":%.6f,\"y\":0.0},{\"atom\":\"R\",\"x\":%.6f,\"y\":0.0}]}",
			c_heat, t_lo, t_hi, 3.0 * piston_lattice_a(),
			-1.5 * piston_lattice_a(), -0.5 * piston_lattice_a(),
			0.5 * piston_lattice_a(), 1.5 * piston_lattice_a());
		json += n4;
		// The 4-atom load bar (owner 2026-07-31, mega-rhomb rig): the FREE
		// mirror of SpringNail4. A 3-atom bar over the mega rhomb's flat
		// 3-node top row lands ATOM-ON-ATOM (same lattice phase) — an
		// unstable point balance that shears the cell sideways. The 4-atom
		// bar is the lattice's own next row (+-a/2, +-3a/2): middle atoms in
		// the two pockets, outer atoms on the diagonal contacts. Weight =
		// 4 x load_mass. ⚠ Keep LAST (type 22) — catalog order == TYPE_*.
		char lb4[640];
		std::snprintf(lb4, sizeof(lb4),
			",{\"name\":\"LoadBar4\",\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C77D2E\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0},{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0},"
			"{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0},{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0}]}",
			c_heat, t_lo, t_hi, 3.0 * piston_lattice_a(),
			-1.5 * piston_lattice_a(), -0.5 * piston_lattice_a(),
			0.5 * piston_lattice_a(), 1.5 * piston_lattice_a());
		json += lb4;
		// The 2-site load bar (owner 2026-07-31): the mega rhomb's 3-node top
		// row has TWO pockets at +-a/2 — a two-site dumbbell drops one site
		// into each and presses straight down, no wedge on the outer row
		// atoms (the 4-atom bar's outer sites spread the top row sideways).
		// Weight = 2 x load_mass. ⚠ Keep LAST (type 23) — order == TYPE_*.
		char lb2[512];
		std::snprintf(lb2, sizeof(lb2),
			",{\"name\":\"LoadBar2\",\"bondable\":true,\"c\":%.1f,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C77D2E\",\"size\":%.3f,"
			"\"sites\":[{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0},{\"atom\":\"L\",\"x\":%.6f,\"y\":0.0}]}",
			c_heat, t_lo, t_hi, piston_lattice_a(),
			-0.5 * piston_lattice_a(), 0.5 * piston_lattice_a());
		json += lb2;
		// The PLUNGER CAP (owner 2026-07-31, hex-map picture, Э5.1 gas well):
		// ONE mech-payload molecule of FIVE piston-atom sites on the plunger
		// lattice's next shell — an arch that nests on the 3-column crown with
		// every site at exact rest (centre over the middle column, mid pair
		// over the outer columns, outer pair overhanging). Wider than the
		// bore: it cannot enter the channel — the cap IS the retention stop
		// against the gas preload. Future: the shared axis payload between the
		// plunger (front layer) and the valve pusher (back layer).
		// ⚠ Keep LAST (type 24) — catalog order == TYPE_*.
		{
			const double apx = piston_lattice_a();
			char cap[768];
			std::snprintf(cap, sizeof(cap),
				",{\"name\":\"PlungerCap\",\"bondable\":false,\"c\":%.1f,"
				"\"color\":\"A8CF8E\",\"size\":%.3f,"
				"\"sites\":[{\"atom\":\"S\",\"x\":0.0,\"y\":0.0},"
				"{\"atom\":\"S\",\"x\":%.6f,\"y\":%.6f},{\"atom\":\"S\",\"x\":%.6f,\"y\":%.6f},"
				"{\"atom\":\"S\",\"x\":%.6f,\"y\":%.6f},{\"atom\":\"S\",\"x\":%.6f,\"y\":%.6f}]}",
				c_heat, 2.0 * 1.73205080757 * apx,
				-COMB_DX * apx, -0.5 * apx,  COMB_DX * apx, -0.5 * apx,
				-2.0 * COMB_DX * apx, -apx,  2.0 * COMB_DX * apx, -apx);
			json += cap;
		}
		// The CAM HUB (type 25) + CAM NOSE (type 26), owner 2026-07-31: both
		// of the PISTON atom (owner: one potential everywhere). The hub is a
		// mech payload (bondable false, shape-locked); the nose is a bondable
		// monolith (welds to the disc via batch autoBonds). `c` is PER
		// MOLECULE — scaled by the site count, validator-capped at 100.
		{
			const double apx = piston_lattice_a();
			auto emit_cells = [&](const char* name, const int (*cells)[2], int n,
			                      double ou, double ok, bool bondable, double c_mol) {
				char head[256];
				std::snprintf(head, sizeof(head),
					",{\"name\":\"%s\",\"bondable\":%s,\"c\":%.1f,"
					"%s\"color\":\"2F5D34\",\"size\":%.3f,\"sites\":[",
					name, bondable ? "true" : "false", c_mol,
					bondable ? "\"melt_window\":{\"T_lo\":4.00,\"T_hi\":12.00}," : "",
					5.0 * apx);
				json += head;
				const double ox = COMB_DX * apx * ou;
				const double oy = 0.5 * apx * ok;
				for (int i = 0; i < n; ++i) {
					char b[96];
					std::snprintf(b, sizeof(b), "%s{\"atom\":\"S\",\"x\":%.6f,\"y\":%.6f}",
						i ? "," : "",
						COMB_DX * apx * cells[i][0] - ox,
						0.5 * apx * cells[i][1] - oy);
					json += b;
				}
				json += "]}";
			};
			emit_cells("CamHub", CAM_HUB_CELLS, 11, 0.0, 0.0, false,
				std::fmin(c_heat * 11.0, 100.0));
			emit_cells("CamNoseA", CAM_NOSE_A_CELLS, 3,
				CAM_NOSE_A_OU, CAM_NOSE_A_OK, true, std::fmin(c_heat * 3.0, 100.0));
			emit_cells("CamNoseB", CAM_NOSE_B_CELLS, 7,
				CAM_NOSE_B_OU, CAM_NOSE_B_OK, true, std::fmin(c_heat * 7.0, 100.0));
			emit_cells("CamNoseC", CAM_NOSE_C_CELLS, 6,
				CAM_NOSE_C_OU, CAM_NOSE_C_OK, true, std::fmin(c_heat * 6.0, 100.0));
		}
	}
	json += "]}";
	return json;
}

// ---- parts -----------------------------------------------------------------

struct Pocket {
	double x = 0.0, y = 0.0;     // centre, WORLD coordinates
	double carve_in_a = 1.05;    // 1.05 = 7 nodes (spline), 1.80 = 13 (bearing)
};

// A rectangular patch of the triangular lattice, minus its pockets.
// (cols x rows) counts NODES; the patch is centred on (cx, cy).
struct PartRect {
	double cx = 0.0, cy = 0.0;
	int cols = 8, rows = 4;
	std::vector<Pocket> pockets;
};

// Node positions of a part, pockets already removed.
inline std::vector<engine_geom::Vec2> part_nodes(const PartRect& p)
{
	const double a = lattice_a();
	std::vector<engine_geom::Vec2> out;
	out.reserve(static_cast<size_t>(p.cols) * p.rows);
	const double w = patch_width(a, p.cols);
	const double h = patch_height(a, p.rows);
	for (int j = 0; j < p.rows; ++j) {
		for (int i = 0; i < p.cols; ++i) {
			const engine_geom::Vec2 n = lattice_node(a, i, j);
			const double x = p.cx - 0.5 * w + n.x;
			const double y = p.cy - 0.5 * h + n.y;
			bool carved = false;
			for (const Pocket& k : p.pockets) {
				const double dx = x - k.x, dy = y - k.y;
				if (std::sqrt(dx * dx + dy * dy) < k.carve_in_a * a) { carved = true; break; }
			}
			if (!carved) out.push_back({ x, y });
		}
	}
	return out;
}

// Snap a world point to the nearest node of a part's lattice — pockets must be
// centred on real nodes, otherwise the carve is lopsided and the pin does not
// seat. Returns the snapped centre.
inline engine_geom::Vec2 snap_to_part_lattice(const PartRect& p, double x, double y)
{
	const double a = lattice_a();
	const double w = patch_width(a, p.cols);
	const double h = patch_height(a, p.rows);
	engine_geom::Vec2 best{ x, y };
	double best_d2 = 1e30;
	for (int j = 0; j < p.rows; ++j) {
		for (int i = 0; i < p.cols; ++i) {
			const engine_geom::Vec2 n = lattice_node(a, i, j);
			const double nx = p.cx - 0.5 * w + n.x;
			const double ny = p.cy - 0.5 * h + n.y;
			const double d2 = (nx - x) * (nx - x) + (ny - y) * (ny - y);
			if (d2 < best_d2) { best_d2 = d2; best = { nx, ny }; }
		}
	}
	return best;
}

struct SpawnOutcome {
	int requested = 0;
	int accepted = 0;
	bool ok() const { return requested > 0 && accepted == requested; }
};

// Spawn a part as ONE atomic bonded batch: autoBonds lets the library derive
// the hex graph itself (every site pair inside σ..√2σ — at step a = 1.122σ
// that is exactly the six nearest neighbours).
inline SpawnOutcome spawn_part(const PartRect& p, int layer = 0, int type = TYPE_PART)
{
	const std::vector<engine_geom::Vec2> nodes = part_nodes(p);
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(nodes.size());
	for (const engine_geom::Vec2& n : nodes) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type;
		r.worldX = n.x;
		r.worldY = n.y;
		reqs.push_back(r);
	}
	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/1);
	return out;
}

// ---- vessels ---------------------------------------------------------------

// A closed rectangular vessel: a lattice patch (cols x rows) with its interior
// hollowed out, leaving `wall` node rows of material all around.
struct Vessel {
	double cx = 0.0, cy = 0.0;
	int cols = 20, rows = 16;
	int wall = 6;              // wall thickness in NODE rows
	std::vector<Pocket> pockets;   // nail sockets carved INTO the wall
};

inline std::vector<engine_geom::Vec2> vessel_nodes(const Vessel& v)
{
	const double a = lattice_a();
	std::vector<engine_geom::Vec2> out;
	const double w = patch_width(a, v.cols);
	const double h = patch_height(a, v.rows);
	for (int j = 0; j < v.rows; ++j) {
		for (int i = 0; i < v.cols; ++i) {
			const bool inside_hollow = (i >= v.wall && i < v.cols - v.wall)
			                        && (j >= v.wall && j < v.rows - v.wall);
			if (inside_hollow) continue;
			const engine_geom::Vec2 n = lattice_node(a, i, j);
			const double x = v.cx - 0.5 * w + n.x;
			const double y = v.cy - 0.5 * h + n.y;
			bool carved = false;
			for (const Pocket& k : v.pockets) {
				const double dx = x - k.x, dy = y - k.y;
				if (std::sqrt(dx * dx + dy * dy) < k.carve_in_a * a) { carved = true; break; }
			}
			if (!carved) out.push_back({ x, y });
		}
	}
	return out;
}

// Four nail sockets in the wall: two in the TOP band, two in the BOTTOM, each
// snapped onto a real lattice node and sunk to the wall's mid-thickness so the
// 7-node pocket keeps material on both of its sides. Requires wall >= 5 rows
// (a pocket spans 3 rows and wants a row of meat either side) — returns empty
// otherwise, which is the caller's signal that this wall is too thin to nail.
inline std::vector<Pocket> vessel_wall_pockets(const Vessel& v, double x_frac = 0.28)
{
	std::vector<Pocket> out;
	if (v.wall < 5) return out;
	const double a = lattice_a();
	const double w = patch_width(a, v.cols);
	const double h = patch_height(a, v.rows);
	// Mid-thickness of the bottom and top wall bands (rows run along y now).
	const int j_bottom = v.wall / 2;
	const int j_top    = v.rows - 1 - v.wall / 2;
	const int i_left   = static_cast<int>(std::lround((0.5 - x_frac) * (v.cols - 1)));
	const int i_right  = static_cast<int>(std::lround((0.5 + x_frac) * (v.cols - 1)));
	for (int j : { j_bottom, j_top }) {
		for (int i : { i_left, i_right }) {
			const engine_geom::Vec2 n = lattice_node(a, i, j);
			out.push_back({ v.cx - 0.5 * w + n.x, v.cy - 0.5 * h + n.y, 1.05 });
		}
	}
	return out;
}

// The clear inner rectangle of a vessel (world coordinates), shrunk by `margin`
// lattice steps so a fill does not start inside the wall's repulsion.
struct Rect { double x0, y0, x1, y1; };

inline Rect vessel_cavity(const Vessel& v, double margin_in_a = 1.0)
{
	const double a = lattice_a();
	const double w = patch_width(a, v.cols);
	const double h = patch_height(a, v.rows);
	const double m = margin_in_a * a;
	return { v.cx - 0.5 * w + v.wall * a * COMB_DX + m,
	         v.cy - 0.5 * h + v.wall * a + m,
	         v.cx + 0.5 * w - v.wall * a * COMB_DX - m,
	         v.cy + 0.5 * h - v.wall * a - m };
}

inline SpawnOutcome spawn_vessel(const Vessel& v, int layer = 0)
{
	const std::vector<engine_geom::Vec2> nodes = vessel_nodes(v);
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(nodes.size());
	for (const engine_geom::Vec2& n : nodes) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = TYPE_PART;
		r.worldX = n.x;
		r.worldY = n.y;
		reqs.push_back(r);
	}
	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/1);
	return out;
}

// ---- cylinders -------------------------------------------------------------

// A CLOSED BOX since 2026-07-29 (owner: vertical symmetry too): floor + two
// side walls + ceiling, all `wall` thick. `bore` counts the CLEAR inner node
// columns; the inner chamber height is height - 2*wall rows.
struct Cylinder {
	double cx = 0.0, cy = 0.0;   // centre of the whole footprint
	int bore = 14;               // clear inner width, in node columns
	int height = 30;             // total height, in node rows
	int wall = 12;
	bool open_bottom = false;    // Э4.3: no floor — the classic crankcase (the
	                             // crank disc shares layer 0 with the body)
	bool open_top = false;       // Э5.0: no ceiling — a WELL (spring guide)
	std::vector<Pocket> pockets; // nail sockets in the side walls
};

inline int cylinder_cols(const Cylinder& c) { return c.bore + 2 * c.wall; }

inline std::vector<engine_geom::Vec2> cylinder_nodes(const Cylinder& c)
{
	const double a = lattice_a();
	const int cols = cylinder_cols(c);
	const double w = patch_width(a, cols);
	const double h = patch_height(a, c.height);
	std::vector<engine_geom::Vec2> out;
	for (int i = 0; i < cols; ++i) {
		for (int j = 0; j < c.height; ++j) {
			// Hollow = between the side walls, above the floor AND below the
			// ceiling (closed box, vertical symmetry — owner 2026-07-29).
			// open_bottom drops the floor; open_top drops the ceiling.
			const bool bore_column = (i >= c.wall && i < cols - c.wall);
			const bool in_chamber = (j >= (c.open_bottom ? 0 : c.wall))
			                     && (j < c.height - (c.open_top ? 0 : c.wall));
			if (bore_column && in_chamber) continue;
			const engine_geom::Vec2 n = lattice_node(a, i, j);
			const double x = c.cx - 0.5 * w + n.x;
			const double y = c.cy - 0.5 * h + n.y;
			bool carved = false;
			for (const Pocket& k : c.pockets) {
				const double dx = x - k.x, dy = y - k.y;
				if (std::sqrt(dx * dx + dy * dy) < k.carve_in_a * a) { carved = true; break; }
			}
			if (!carved) out.push_back({ x, y });
		}
	}
	return out;
}

// Two nail sockets, one per side wall, at mid-thickness and mid-height.
// Three nails per side wall — top, middle, bottom (owner 2026-07-28, after the
// t800 snapshot showed the walls tearing open: two mid-height nails let the
// wall tops splay outward under pressure).
inline std::vector<Pocket> cylinder_wall_pockets(const Cylinder& c)
{
	std::vector<Pocket> out;
	if (c.wall < 5) return out;
	const double a = lattice_a();
	const int cols = cylinder_cols(c);
	const double w = patch_width(a, cols);
	const double h = patch_height(a, c.height);
	// Bottom pair sits 2 cells LOWER than its fraction (owner 2026-07-29: the
	// tear ran between the chamber and the bottom nail — moving the nail down
	// lengthens that ligament).
	// FOUR pairs (owner 2026-07-29, second revision): the body still tore
	// around the BOTTOM nails, so the extreme pairs move 2 more cells outward
	// (4 total beyond their fractions) and the middle two sit at EQUAL vertical
	// spacing between them (+-1 cell). For height 50: rows 3, 17, 32, 46 —
	// gaps 14/15/14.
	const int j_bot = static_cast<int>(std::lround(0.15 * (c.height - 1))) - 4;
	const int j_top = static_cast<int>(std::lround(0.85 * (c.height - 1))) + 4;
	const int rows4[4] = {
		j_bot,
		static_cast<int>(std::lround(j_bot + (j_top - j_bot) / 3.0)),
		static_cast<int>(std::lround(j_bot + 2.0 * (j_top - j_bot) / 3.0)),
		j_top };
	for (int j : rows4) {
		for (int side = 0; side < 2; ++side) {
			const int i = (side == 0) ? (c.wall / 2) : (cols - 1 - c.wall / 2);
			const engine_geom::Vec2 n = lattice_node(a, i, j);
			out.push_back({ c.cx - 0.5 * w + n.x, c.cy - 0.5 * h + n.y, 1.05 });
		}
	}
	return out;
}

// The clear bore rectangle above the floor (world coordinates).
inline Rect cylinder_bore_rect(const Cylinder& c, double margin_in_a = 0.7)
{
	const double a = lattice_a();
	const int cols = cylinder_cols(c);
	const double w = patch_width(a, cols);
	const double h = patch_height(a, c.height);
	const double m = margin_in_a * a;
	return { c.cx - 0.5 * w + c.wall * a * COMB_DX + m,
	         c.cy - 0.5 * h + c.wall * a + m,
	         c.cx + 0.5 * w - c.wall * a * COMB_DX - m,
	         c.cy + 0.5 * h - c.wall * a - m };   // capped by the ceiling now
}

// Distance between the CENTRES of the two facing wall molecules — the only
// base that means anything physically. (The distance between the outermost
// EMPTY columns is one column pitch shorter on each side; measuring clearance
// against that phantom line is what made the earlier numbers confusing.)
inline double cylinder_wall_face_distance(const Cylinder& c)
{
	const double a = lattice_a();
	return (c.bore + 1) * a * COMB_DX;
}

// Clear span between the outermost EMPTY columns (kept for gas fills).
inline double cylinder_bore_width(const Cylinder& c)
{
	const double a = lattice_a();
	return patch_width(a, cylinder_cols(c)) - 2.0 * c.wall * a * COMB_DX;
}

inline SpawnOutcome spawn_cylinder(const Cylinder& c, int layer = 0)
{
	const std::vector<engine_geom::Vec2> nodes = cylinder_nodes(c);
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(nodes.size());
	for (const engine_geom::Vec2& n : nodes) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = TYPE_PART;
		r.worldX = n.x;
		r.worldY = n.y;
		reqs.push_back(r);
	}
	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/1);
	return out;
}

// A piston: a slab built on the PISTON's own (incommensurate) lattice, sized to
// fill `bore_width` minus `gap` of clearance on EACH side, `rows` tall, centred
// at (cx, cy). TYPE_PISTON so a dump can tell it from the bore it rides in.
//
// The column count is derived from the bore, not passed in: the piston's pitch
// differs from the wall's by design, so "13 columns" would mean a different
// width for each material and the clearance would drift with every tweak.
struct PistonBuild {
	SpawnOutcome spawn;
	int    cols = 0, rows = 0;
	double width = 0.0;      // actual, A
	double gap = 0.0;        // per side, A
};

// `cols` is given, not derived: the sigma was solved for exactly this column
// count (piston_sigma_for_fit), so choosing it here would break the fit.
inline PistonBuild spawn_piston(double cx, double cy, double wall_face_distance,
                                int cols, int rows, int type, int layer = 0)
{
	const double ap = piston_lattice_a();
	PistonBuild pb;
	pb.rows = rows;
	pb.cols = cols;
	pb.width = patch_width(ap, cols);
	pb.gap = 0.5 * (wall_face_distance - pb.width);

	const double w = pb.width;
	const double h = patch_height(ap, rows);
	std::vector<SpawnMoleculeRequest> reqs;
	for (int i = 0; i < pb.cols; ++i) {
		for (int j = 0; j < rows; ++j) {
			const engine_geom::Vec2 n = lattice_node(ap, i, j);
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = type;
			r.worldX = cx - 0.5 * w + n.x;
			r.worldY = cy - 0.5 * h + n.y;
			reqs.push_back(r);
		}
	}
	std::vector<SpawnResult> res(reqs.size());
	pb.spawn.requested = static_cast<int>(reqs.size());
	pb.spawn.accepted = bp_export::spawn_call(reqs.data(), pb.spawn.requested, res.data(),
	                                          layer, nullptr, 0, /*autoBonds*/1);
	return pb;
}

// Width of a monolithic piston that seats at exact equilibrium in this bore.
// Unlike the bonded slab, a monolith's sites sit wherever we put them, so the
// width is EXACT — no quantisation by a lattice pitch.
inline double mono_piston_width(double wall_face_distance)
{
	const double r_eq = engine_geom::R_EQ_FACTOR * 0.5 * (PART_SIGMA + piston_sigma());
	return wall_face_distance - 2.0 * r_eq;
}

// Spawn the monolith: ONE molecule, so one request.
inline SpawnOutcome spawn_piston_mono(double cx, double cy, int layer = 0)
{
	SpawnMoleculeRequest r{};
	r.moleculeTypeId = TYPE_PISTON_MONO;
	r.worldX = cx;
	r.worldY = cy;
	SpawnResult res{};
	SpawnOutcome out;
	out.requested = 1;
	out.accepted = bp_export::spawn_call(&r, 1, &res, layer, nullptr, 0, 0);
	return out;
}

// ---- the Э4 hex joint cell (owner 2026-07-30) ------------------------------
//
// A joint is ONE lattice cell repurposed: the centre node becomes the PIN (a
// mech payload, spawned separately by AddMechBody at the node), its six
// neighbours become the Bearing6 molecule, and the rest of the plate is the
// plate. autoBonds welds the bearing to the surrounding lattice at the natural
// pitch (every bearing-site <-> plate pair sits at a = 1.1225*sigma, inside
// the birth window sigma..sqrt2*sigma) — the shell keeps the exact bonds it
// had before fusing. The pin is NOT in the batch, so autoBonds cannot weld it.

// The seven (i, j) indices of a cell centred on (i, j) — vertical comb parity.
inline void joint_cell_indices(int i, int j, int out_i[7], int out_j[7])
{
	const int lo = (i & 1) ? j : j - 1;
	const int hi = (i & 1) ? j + 1 : j;
	const int ii[7] = { i, i, i, i - 1, i - 1, i + 1, i + 1 };
	const int jj[7] = { j, j - 1, j + 1, lo, hi, lo, hi };
	for (int k = 0; k < 7; ++k) { out_i[k] = ii[k]; out_j[k] = jj[k]; }
}

// World position of a plate's (i, j) node — for placing the pin and for
// solving a second part's centre so the two joints share one node.
inline engine_geom::Vec2 plate_node_world(double cx, double cy, int cols, int rows,
                                          int i, int j)
{
	const double ap = piston_lattice_a();
	const engine_geom::Vec2 n = lattice_node(ap, i, j);
	return { cx - 0.5 * patch_width(ap, cols) + n.x,
	         cy - 0.5 * patch_height(ap, rows) + n.y };
}

struct JointPlate {
	SpawnOutcome spawn;
	engine_geom::Vec2 joint{};   // world position of the pin node
	int plate_mols = 0;          // single-site molecules (the bearing adds one more)
};

struct JointPlateN {
	SpawnOutcome spawn;
	std::vector<engine_geom::Vec2> joints;   // world position per cell
	int plate_mols = 0;
};

// Spawn a (cols x rows) piston-material plate with N joint cells, as ONE
// atomic bonded batch, optionally rigidly rotated by `tilt` about the FIRST
// cell's node (a pendulum is born tilted and at rest — the ghost-safe way to
// start a swing; intro-lambda forbids birth velocities near a seated pin: the
// payload is a ghost for ~30 updates and a moving part would drift into
// overlap before the pin materializes). The rod is the two-cell case: big end
// + small end.
inline JointPlateN spawn_plate_with_joints(double cx, double cy, int cols, int rows,
                                           const int* cell_i, const int* cell_j,
                                           int n_cells, int layer,
                                           double tilt = 0.0, int type = TYPE_PISTON)
{
	const double ap = piston_lattice_a();
	const double w = patch_width(ap, cols), h = patch_height(ap, rows);
	JointPlateN out;
	std::vector<int> ci(static_cast<size_t>(7) * n_cells), cj(ci.size());
	for (int c = 0; c < n_cells; ++c) {
		joint_cell_indices(cell_i[c], cell_j[c], ci.data() + 7 * c, cj.data() + 7 * c);
		out.joints.push_back(plate_node_world(cx, cy, cols, rows, cell_i[c], cell_j[c]));
	}
	const engine_geom::Vec2 pivot = out.joints[0];
	const double ct = std::cos(tilt), st = std::sin(tilt);
	auto place = [&](double x, double y) {
		const double dx = x - pivot.x, dy = y - pivot.y;
		return engine_geom::Vec2{ pivot.x + dx * ct - dy * st,
		                          pivot.y + dx * st + dy * ct };
	};

	std::vector<SpawnMoleculeRequest> reqs;
	for (int i = 0; i < cols; ++i) {
		for (int j = 0; j < rows; ++j) {
			bool in_cell = false;
			for (size_t k = 0; k < ci.size(); ++k) {
				if (ci[k] == i && cj[k] == j) { in_cell = true; break; }
			}
			if (in_cell) continue;
			const engine_geom::Vec2 n = lattice_node(ap, i, j);
			const engine_geom::Vec2 p = place(cx - 0.5 * w + n.x, cy - 0.5 * h + n.y);
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = type;
			r.worldX = p.x;
			r.worldY = p.y;
			reqs.push_back(r);
			++out.plate_mols;
		}
	}
	for (int c = 0; c < n_cells; ++c) {
		// the bearing molecules, rotated WITH the body so their sites stay in
		// registry with the rotated welds
		const engine_geom::Vec2 p = place(out.joints[c].x, out.joints[c].y);
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = TYPE_BEARING6;
		r.worldX = p.x;
		r.worldY = p.y;
		r.orientation = static_cast<float>(tilt);
		reqs.push_back(r);
		out.joints[c] = p;   // report the AS-BUILT joint position
	}
	std::vector<SpawnResult> res(reqs.size());
	out.spawn.requested = static_cast<int>(reqs.size());
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), out.spawn.requested, res.data(),
	                                           layer, nullptr, 0, /*autoBonds*/1);
	return out;
}

// The single-cell wrapper (the Э4.1 pendulum stand).
inline JointPlate spawn_plate_with_joint(double cx, double cy, int cols, int rows,
                                         int cell_i, int cell_j, int layer,
                                         double tilt = 0.0, int type = TYPE_PISTON)
{
	const JointPlateN n = spawn_plate_with_joints(cx, cy, cols, rows,
		&cell_i, &cell_j, 1, layer, tilt, type);
	JointPlate out;
	out.spawn = n.spawn;
	out.joint = n.joints.empty() ? engine_geom::Vec2{} : n.joints[0];
	out.plate_mols = n.plate_mols;
	return out;
}

// Э4.2: the crank — a ROUND patch of the piston lattice with N joint cells,
// one atomic bonded batch (same autoBonds weld as the plate). Node (0, 0) of
// the local lattice sits exactly on (cx, cy); cells are given in node indices
// (negative indices are fine — the comb parity formula holds for them).
struct DiscBuild {
	SpawnOutcome spawn;
	std::vector<engine_geom::Vec2> joints;   // world position per cell
	int disc_mols = 0;                       // single-site molecules in the batch
};

inline DiscBuild spawn_disc_with_joints(double cx, double cy, double radius,
                                        const int* cell_i, const int* cell_j,
                                        int n_cells, int layer)
{
	const double ap = piston_lattice_a();
	DiscBuild out;
	std::vector<int> ci(static_cast<size_t>(7) * n_cells), cj(ci.size());
	for (int c = 0; c < n_cells; ++c) {
		joint_cell_indices(cell_i[c], cell_j[c], ci.data() + 7 * c, cj.data() + 7 * c);
		const engine_geom::Vec2 n = lattice_node(ap, cell_i[c], cell_j[c]);
		out.joints.push_back({ cx + n.x, cy + n.y });
	}
	std::vector<SpawnMoleculeRequest> reqs;
	const int span = static_cast<int>(radius / (ap * COMB_DX)) + 2;
	for (int i = -span; i <= span; ++i) {
		for (int j = -span; j <= span; ++j) {
			const engine_geom::Vec2 n = lattice_node(ap, i, j);
			if (std::sqrt(n.x * n.x + n.y * n.y) > radius) continue;
			bool in_cell = false;
			for (size_t k = 0; k < ci.size() && !in_cell; ++k) {
				if (ci[k] == i && cj[k] == j) in_cell = true;
			}
			if (in_cell) continue;
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = TYPE_PISTON;
			r.worldX = cx + n.x;
			r.worldY = cy + n.y;
			reqs.push_back(r);
			++out.disc_mols;
		}
	}
	for (int c = 0; c < n_cells; ++c) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = TYPE_BEARING6;
		r.worldX = out.joints[c].x;
		r.worldY = out.joints[c].y;
		reqs.push_back(r);
	}
	std::vector<SpawnResult> res(reqs.size());
	out.spawn.requested = static_cast<int>(reqs.size());
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), out.spawn.requested, res.data(),
	                                           layer, nullptr, 0, /*autoBonds*/1);
	return out;
}

// ---- the Э5.0 hex-cell SPRING (owner 2026-07-30) ----------------------------
//
// The owner's find: a hex cell of SEVEN single-site molecules whose CENTRE is
// bonded to only TWO opposite ring nodes (the tie across the waist); the four
// dropped centre bonds un-triangulate the cell into a mechanism. Compressing
// the cell along the tie's perpendicular flattens the hexagon, the waist MUST
// widen (the perimeter is near-inextensible) and the widening STRETCHES the
// tie — compression is converted into bond TENSION, the only soft long-travel
// element this physics has (the WCA core allows ~0.2 A; a bond stretches
// ~0.9 sigma to the taper). Cells stack sharing edge pairs: travel adds,
// stiffness divides.
//
// Built on the HORIZONTAL comb of the spring lattice (rows horizontal, pitch
// a_s; odd rows carry the shared edge pairs at +-a_s/2, even rows carry
// left/centre/right at -a_s/0/+a_s). The bond graph is EXPLICIT (autoBonds
// would weld the four dropped bonds right back — they sit at 1.12 sigma,
// inside the birth window; for the same reason the spring DIES in a
// formation-ON world and near a BondZone).
struct SpringBuild {
	SpawnOutcome spawn;
	double top_y = 0.0;        // y of the top shared pair
	double base_y = 0.0;       // y of the bottom shared pair
	int nodes = 0;
	int bonds = 0;             // explicit graph size as built
};

// sigma_core < 0 = uniform (the core shares the ring sigma). Otherwise the
// cell is spawned in its ANALYTIC equilibrium shape (owner 2026-07-30: a
// pre-tensioned cell born on lattice nodes starts with a jerk and skews):
//   w  = tie rest      = R_EQ * (sigma_ring + sigma_core) / 2   (waist x)
//   dx = w - a/2, h = sqrt(a^2 - dx^2)                          (half height)
// — every bond at rest, zero net force at birth; uniform sigma degenerates
// to the plain lattice (w = a, h = 0.866 a).
inline SpringBuild spawn_spring_column(double cx, double base_y, int n_cells, int layer,
                                       int core_type = TYPE_SPRING,
                                       double sigma_core = -1.0,
                                       bool with_core = true)
{
	const double as = piston_lattice_a();       // spring atom shares the piston sigma
	const double sc = (sigma_core > 0.0) ? sigma_core : piston_sigma();
	const double w = engine_geom::R_EQ_FACTOR * 0.5 * (piston_sigma() + sc);
	const double dxw = w - 0.5 * as;
	const double h = std::sqrt(as * as - dxw * dxw);
	struct Node { double x, y; int r; bool centre; };
	std::vector<Node> nds;
	for (int r = -1; r <= 2 * n_cells - 1; ++r) {
		const double y = base_y + (r + 1) * h;
		if (((r % 2) + 2) % 2 == 0) {
			nds.push_back({ cx - w, y, r, false });
			if (with_core) nds.push_back({ cx, y, r, true });
			nds.push_back({ cx + w, y, r, false });
		} else {
			nds.push_back({ cx - 0.5 * as, y, r, false });
			nds.push_back({ cx + 0.5 * as, y, r, false });
		}
	}
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(nds.size());
	for (const Node& n : nds) {
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = n.centre ? core_type : TYPE_SPRING;
		q.worldX = n.x;
		q.worldY = n.y;
		reqs.push_back(q);
	}
	// Explicit graph: every lattice-neighbour pair EXCEPT centre <-> edge-row.
	std::vector<SpawnBondRequest> bonds;
	for (size_t i = 0; i < nds.size(); ++i) {
		for (size_t j = i + 1; j < nds.size(); ++j) {
			const double d = std::hypot(nds[i].x - nds[j].x, nds[i].y - nds[j].y);
			if (d > 1.06 * as) continue;
			const bool dropped = (nds[i].centre && nds[j].r != nds[i].r)
			                  || (nds[j].centre && nds[i].r != nds[j].r);
			if (dropped) continue;
			bonds.push_back({ static_cast<int>(i), 0, static_cast<int>(j), 0 });
		}
	}
	std::vector<SpawnResult> res(reqs.size());
	SpringBuild out;
	out.base_y = base_y;
	out.top_y = base_y + 2.0 * n_cells * h;
	out.nodes = static_cast<int>(nds.size());
	out.bonds = static_cast<int>(bonds.size());
	out.spawn.requested = static_cast<int>(reqs.size());
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), out.spawn.requested, res.data(),
		layer, bonds.data(), static_cast<int>(bonds.size()), /*autoBonds*/0);
	return out;
}

// ---- the OCTA cell (Э5.0d, owner 2026-07-31) --------------------------------
//
// An 8-ring + a 9th centre molecule of the SAME sigma. Centre bonds to the
// two rightmost and two leftmost ring nodes (4 bonds); ring carries 8
// perimeter bonds — 12 total. The regular octagon is IMPOSSIBLE at rest
// (centre..vertex = 1.31 a), but the ALL-BONDS-AT-REST shape exists and is
// unique up to symmetry (owner-approved): the waist pairs sit on hex nodes
// (+-0.866 a, +-0.5 a), the top/bottom pairs at (+-0.5 a, +-h) with
// h = 0.5 a + sqrt(a^2 - (0.866 a - 0.5 a)^2) = 1.4306 a — a vertically
// elongated octagon, width 1.73 a x height 2.86 a. Zero net force at birth.
// Compression pushes the top pair down, the waist MUST widen, and widening
// stretches the four centre ties — the comb cell's spring principle with a
// longer lever (top pair rides 1.43 a over the centre vs 0.87 a).
// The bottom pair spacing is a — it nests in the 3-atom nail's two hex
// pockets exactly like the comb cell.
inline SpringBuild spawn_octa_cell(double cx, double base_y, int layer)
{
	const double a = piston_lattice_a();
	const double wx = a * 0.86602540378;               // waist x
	const double dxt = wx - 0.5 * a;                   // waist -> top-pair x gap
	const double h = 0.5 * a + std::sqrt(a * a - dxt * dxt);   // 1.4306 a
	const double cy = base_y + h;                      // bottom pair at base_y
	// 0 = centre; ring CCW from bottom-right.
	const double nx[9] = { 0.0,
		 0.5 * a,  wx,  wx,  0.5 * a, -0.5 * a, -wx, -wx, -0.5 * a };
	const double ny[9] = { 0.0,
		-h, -0.5 * a, 0.5 * a, h, h, 0.5 * a, -0.5 * a, -h };
	// perimeter 1..8..1 + centre to the waist pairs (right 2,3; left 6,7).
	const int eb[12][2] = { {1,2},{2,3},{3,4},{4,5},{5,6},{6,7},{7,8},{8,1},
	                        {0,2},{0,3},{0,6},{0,7} };
	std::vector<SpawnMoleculeRequest> reqs;
	for (int i = 0; i < 9; ++i) {
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = TYPE_SPRING;
		q.worldX = cx + nx[i];
		q.worldY = cy + ny[i];
		reqs.push_back(q);
	}
	std::vector<SpawnBondRequest> bonds;
	for (int k = 0; k < 12; ++k) bonds.push_back({ eb[k][0], 0, eb[k][1], 0 });
	std::vector<SpawnResult> res(reqs.size());
	SpringBuild out;
	out.base_y = base_y;
	out.top_y = cy + h;
	out.nodes = 9;
	out.bonds = 12;
	out.spawn.requested = 9;
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), 9, res.data(),
		layer, bonds.data(), 12, /*autoBonds*/0);
	return out;
}

// ---- the MEGA RHOMB (Э5.0e, owner 2026-07-31) -------------------------------
//
// The rhombus (2 equilateral triangles glued over a horizontal waist tie:
// 4 nodes, 5 bonds, ZERO soft modes) as the building element. Four of them
// share edges into one big rhombus (9 nodes, 16 bonds), then four flanking
// triangles (two apex-up below, two apex-down above) widen the point vertices
// into FLAT 3-node rows top and bottom: 13 nodes, 24 bonds, every face a
// triangle — rigid by construction (26 - 3 - 24 = -1, one redundant), the
// hollow-hex/octa zero-energy shape-family disease is closed structurally.
// Compression rides the diagonals (stiff) and must stretch the three tie
// floors (bottom waist pair, middle row of 3, top waist pair) — the comb
// principle, stacked. Every node on the triangular lattice, every bond at
// rest a: trivial analytic equilibrium. The bottom row (-a, 0, +a) nests in
// the THREE pockets of the 4-atom nail (atoms at +-a/2, +-3a/2).
inline SpringBuild spawn_mega_rhomb(double cx, double base_y, int layer)
{
	const double a = piston_lattice_a();
	const double s3 = 0.86602540378 * a;      // row height
	struct P { double x, y; };
	std::vector<P> nds;
	for (int r = 0; r <= 4; ++r) {
		const double y = base_y + r * s3;
		if (r % 2 == 0) {
			nds.push_back({ cx - a, y });
			nds.push_back({ cx, y });
			nds.push_back({ cx + a, y });
		} else {
			nds.push_back({ cx - 0.5 * a, y });
			nds.push_back({ cx + 0.5 * a, y });
		}
	}
	std::vector<SpawnMoleculeRequest> reqs;
	for (const P& n : nds) {
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = TYPE_SPRING;
		q.worldX = n.x;
		q.worldY = n.y;
		reqs.push_back(q);
	}
	// Fully triangulated = EVERY lattice-neighbour pair bonded (24 of them).
	std::vector<SpawnBondRequest> bonds;
	for (size_t i = 0; i < nds.size(); ++i) {
		for (size_t j = i + 1; j < nds.size(); ++j) {
			if (std::hypot(nds[i].x - nds[j].x, nds[i].y - nds[j].y) <= 1.06 * a) {
				bonds.push_back({ static_cast<int>(i), 0, static_cast<int>(j), 0 });
			}
		}
	}
	std::vector<SpawnResult> res(reqs.size());
	SpringBuild out;
	out.base_y = base_y;
	out.top_y = base_y + 4.0 * s3;
	out.nodes = static_cast<int>(nds.size());
	out.bonds = static_cast<int>(bonds.size());
	out.spawn.requested = static_cast<int>(reqs.size());
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), out.spawn.requested, res.data(),
		layer, bonds.data(), static_cast<int>(bonds.size()), /*autoBonds*/0);
	return out;
}

// ---- the TALL cell (Э5.0c, owner 2026-07-30) --------------------------------
//
// The small-core cell's PREFERRED equilibrium (the state it kept falling
// into), rotated long-axis-vertical and BORN there. Closed form (verified
// against the measured sigma-3.0 relaxed shape): tie rest t, ring pitch a,
//   phi = acos(1 - a^2/(2 t^2)) / 2,
//   r3  = t sin(phi) + sqrt(t^2 sin^2(phi) + a^2 - t^2)   (vertex radius)
// Nodes (core-relative): vertices (0, +-r3) — UNBONDED to the core, the load
// path; ties at (+-t cos(phi), -+t sin(phi)); the other two ring nodes REST
// ON the core's WCA contact at (+-t cos(phi), +-t sin(phi)) — zero force at
// the boundary. Every bond exactly at rest: stationary at birth, nothing
// left to extrude. The stroke = the vertex's r3 - t of free travel to the
// core contact, per vertex.
inline SpringBuild spawn_tall_cell(double cx, double base_y, int layer, double sigma_core)
{
	const double a = piston_lattice_a();
	const double t = engine_geom::R_EQ_FACTOR * 0.5 * (piston_sigma() + sigma_core);
	const double phi = 0.5 * std::acos(1.0 - a * a / (2.0 * t * t));
	const double s = std::sin(phi), c = std::cos(phi);
	const double r3 = t * s + std::sqrt(t * t * s * s + a * a - t * t);
	const double nx[7] = { 0.0,  t * c,  t * c, 0.0, -t * c, -t * c, 0.0 };
	const double ny[7] = { 0.0, -t * s,  t * s,  r3,  t * s, -t * s, -r3 };
	// perimeter 1-2-3-4-5-6-1 + FOUR centre bonds (owner 2026-07-30: all four
	// side nodes tie to the core — they already sit at the tie rest, so the
	// geometry is unchanged, but the degenerate diagonal migration is killed
	// by the graph). Only core<->top and core<->bottom stay unbonded: 10 bonds.
	const int eb[10][2] = { {1,2},{2,3},{3,4},{4,5},{5,6},{6,1},{0,1},{0,4},{0,2},{0,5} };

	std::vector<SpawnMoleculeRequest> reqs;
	for (int i = 0; i < 7; ++i) {
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = (i == 0) ? TYPE_SPRING_CORE : TYPE_SPRING;
		q.worldX = cx + nx[i];
		q.worldY = base_y + r3 + ny[i];   // bottom vertex at base_y
		reqs.push_back(q);
	}
	std::vector<SpawnBondRequest> bonds;
	for (int k = 0; k < 10; ++k) bonds.push_back({ eb[k][0], 0, eb[k][1], 0 });
	std::vector<SpawnResult> res(reqs.size());
	SpringBuild out;
	out.base_y = base_y;
	out.top_y = base_y + 2.0 * r3;
	out.nodes = 7;
	out.bonds = 10;
	out.spawn.requested = 7;
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), 7, res.data(), layer,
		bonds.data(), 10, /*autoBonds*/0);
	return out;
}

// Rod-4 brick plate on the HORIZONTAL comb of the piston's own lattice (rows
// straight along x at pitch a_p, row spacing 0.866*a_p, odd rows hex-shifted
// +a_p/2): even rows carry `row_sites/4` full rods flush with both edges; odd
// rows shift the brick pattern by HALF A ROD (2 sites) and stay inside the
// width, leaving the owner's accepted notches at the edges. Rod length runs
// ACROSS the load (the stroke is vertical), so compression passes through
// hex-packed straight rows — the strong direction of a brick wall.
inline SpawnOutcome spawn_rod_plate(double cx, double cy, int row_sites, int rows,
                                    int layer = 0)
{
	const double a = piston_lattice_a();
	const double w = (row_sites - 1) * a;
	const double h = (rows - 1) * a * COMB_DX;
	std::vector<SpawnMoleculeRequest> reqs;
	for (int r = 0; r < rows; ++r) {
		const bool odd = (r & 1) != 0;
		const double hex_shift = odd ? 0.5 * a : 0.0;
		const int m0 = odd ? 2 : 0;                       // brick offset, in sites
		const int m_end = odd ? row_sites - 2 : row_sites;
		for (int m = m0; m + 4 <= m_end; m += 4) {
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = TYPE_PISTON_ROD4;
			q.worldX = cx - 0.5 * w + (m + 1.5) * a + hex_shift;
			q.worldY = cy - 0.5 * h + r * a * COMB_DX;
			reqs.push_back(q);
		}
	}
	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/1);
	return out;
}

// Hex-H tiling (owner's map, 2026-07-28 — my first butt-joined assembly left
// the web rows 3/4 EMPTY; this is the correct DENSE packing): base rows every
// TWO lattice rows, each next base row sheared +2a, horizontal period 5a
// within a base row. Blocks interpenetrate — a flange run of one block and a
// web site of another complete every row to exactly 5 cells per 5a period.
// Algebra: even row g=2t carries r0 of base t (4 cells: x ≡ 2t+{0.5..3.5}
// mod 5) + r2 of base t-1 (x ≡ 2t-0.5 ≡ 2t+4.5) = all five residues; odd rows
// mirror with r1/r3. A PERFECT partition — voids only at the boundary (the
// owner's accepted "final layer").
// TRANSPOSED dense tiling (owner 2026-07-28: flanges vertical so the bore-facing
// faces are flat). Bases on ODD columns every 2, vertical residue bj ≡ bc
// (mod 5). Coverage algebra (both column parities): even col c = flange of band
// c-3 (4 cells) + web of band c-1 at +2 → residues {ρ..ρ+3} ∪ {ρ+4}; odd col
// c = flange of band c (4) + web of band c-2 at +1 → {ρ..ρ+3} ∪ {ρ+4}. Perfect
// partition; the ragged "final layer" now lies on the TOP/BOTTOM (a sawtooth
// crown, accepted), the sides are flat flange columns with a 1-site notch
// every 5 rows.
struct HexHBase { int bc; int bj; };
struct HexHLayout {
	std::vector<HexHBase> blocks;
	int min_col = 1 << 30, max_col = -(1 << 30);
	double min_y = 1e9, max_y = -1e9;   // in units of a
	int rows = 0;
};

inline HexHLayout hexh_layout(int width_cols, int total_rows, bool reinforce_edges = false)
{
	HexHLayout L;
	L.rows = total_rows;
	for (int bc = 1; bc + 3 <= width_cols - 1; bc += 2) {
		for (int bj = bc % 5; bj + 3.5 <= total_rows - 0.5 + 1e-9; bj += 5) {
			L.blocks.push_back({ bc, bj });
			if (bc < L.min_col) L.min_col = bc;
			if (bc + 3 > L.max_col) L.max_col = bc + 3;
			if (bj < L.min_y) L.min_y = bj;                 // col3 bottom
			if (bj + 3.5 > L.max_y) L.max_y = bj + 3.5;     // col0 top
		}
	}
	// Owner 2026-07-28: TWO molecules touch the bore per side, not one — add
	// the next block of the LEFT band above the plate and the next block of
	// the RIGHT band below it (the tiling's own positions, just past the
	// nominal row range).
	if (reinforce_edges && !L.blocks.empty()) {
		int top_left = -(1 << 30), bot_right = 1 << 30;
		for (const HexHBase& b : L.blocks) {
			if (b.bc == L.min_col && b.bj > top_left) top_left = b.bj;
			if (b.bc == L.max_col - 3 && b.bj < bot_right) bot_right = b.bj;
		}
		L.blocks.push_back({ L.min_col, top_left + 5 });
		if (top_left + 8.5 > L.max_y) L.max_y = top_left + 8.5;
		L.blocks.push_back({ L.max_col - 3, bot_right - 5 });
		if (bot_right - 5 < L.min_y) L.min_y = bot_right - 5;
	}
	return L;
}

inline int hexh_span_cols(const HexHLayout& L) { return L.max_col - L.min_col + 1; }

inline SpawnOutcome spawn_hexh_plate(double cx, double cy, const HexHLayout& L,
                                     int layer = 0)
{
	const double a = piston_lattice_a();
	const double x_mid = 0.5 * (L.min_col + L.max_col) * COMB_DX;
	const double y_mid = 0.5 * (L.min_y + L.max_y);
	std::vector<SpawnMoleculeRequest> reqs;
	for (const HexHBase& b : L.blocks) {
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = TYPE_PISTON_HEXH;
		q.worldX = cx + (b.bc * COMB_DX + HEXH_CX - x_mid) * a;
		q.worldY = cy + (b.bj + HEXH_CY - y_mid) * a;
		reqs.push_back(q);
	}
	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/1);
	return out;
}

// Triangle-3 plate (the owner's tiling): bands of COLUMN PAIRS on the vertical
// comb, each band filled by alternating |> and <| triangles with a 3-row
// period; band phases staggered. EVERY column comes out completely full, so
// both wall-facing faces are perfectly flat — no notches at all. <| is |>
// spawned with orientation pi.
inline SpawnOutcome spawn_tri_plate(double cx, double cy, int cols, int rows,
                                    bool drop_bottom_right = false,
                                    int left_top_extra = 0, int layer = 0)
{
	const double a = piston_lattice_a();
	const double w = patch_width(a, cols);
	const double h = (rows - 0.5) * a;
	std::vector<SpawnMoleculeRequest> reqs;
	const int last_band = cols / 2 - 1;
	for (int band = 0; 2 * band + 1 < cols; ++band) {
		const int c = 2 * band;                 // even column of the pair
		// SINGLE-CONTACT CORNERS (the owner's actual goal, 2026-07-28, stated
		// after several rounds of edge sculpting): the four corner molecules
		// are the most loaded, so each must touch the wall with exactly ONE
		// site. On the LEFT face the one-site toucher is <| (its lone even-col
		// site), on the RIGHT it is |> (its lone odd-col site) — so the edge
		// bands get FIXED phases (left 2, right 0; exact for rows == 2 mod 3),
		// and only they: the interior keeps band % 3 untouched.
		int phase = band % 3;
		if (band == 0) phase = 2;
		else if (band == last_band) phase = 0;
		const int band_rows = rows + ((band == 0) ? left_top_extra : 0);
		for (int j = phase - 3; j < band_rows; j += 3) {
			// |> based at (c, j): sites (c, j), (c, j+1), (c+1, j+0.5)
			if (j >= 0 && j + 1 <= band_rows - 1) {
				SpawnMoleculeRequest q{};
				q.moleculeTypeId = TYPE_PISTON_TRI;
				q.worldX = cx - 0.5 * w + (c * COMB_DX + 0.28867513) * a;
				q.worldY = cy - 0.5 * h + (j + 0.5) * a;
				reqs.push_back(q);
			}
			// <| based one row up: sites (c+1, j+1.5), (c+1, j+2.5), (c, j+2)
			if (j + 1 >= 0 && j + 2 <= band_rows - 1) {
				SpawnMoleculeRequest q{};
				q.moleculeTypeId = TYPE_PISTON_TRI;
				q.orientation = 3.14159265f;
				q.worldX = cx - 0.5 * w + (c * COMB_DX + 0.57735027) * a;
				q.worldY = cy - 0.5 * h + (j + 2.0) * a;
				reqs.push_back(q);
			}
		}
	}
	// CORNER-TAIL SUPPORT (owner 2026-07-28): a corner molecule's inward pair
	// must never dangle unbonded. Of the four single-contact corners only the
	// TOP-LEFT one ends above its inboard neighbour band (band 1 tops one row
	// lower), so band 1 gains its phase-legal |> at j = rows-1 — one molecule,
	// cells (2, rows-1), (2, rows), (3, rows-0.5) — bracing the corner's tail.
	if (cols >= 4) {
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = TYPE_PISTON_TRI;
		q.worldX = cx - 0.5 * w + (2.0 * COMB_DX + 0.28867513) * a;
		q.worldY = cy - 0.5 * h + (rows - 0.5) * a;
		reqs.push_back(q);
	}

	// The bottom-right dangler drop was specific to the 12-col phase pattern
	// (owner later asked the corner BACK on the 14-col piston) — off by default.
	if (drop_bottom_right && reqs.size() > 1) {
		size_t worst = 0;
		for (size_t i = 1; i < reqs.size(); ++i) {
			const double dy = reqs[i].worldY - reqs[worst].worldY;
			if (dy < -0.6 * a || (std::fabs(dy) <= 0.6 * a
			                      && reqs[i].worldX > reqs[worst].worldX)) {
				worst = i;
			}
		}
		reqs.erase(reqs.begin() + worst);
	}

	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/1);
	return out;
}

// Cylinder body from wall-material triangles (owner 2026-07-28: the same
// masonry as the piston). Bands of column pairs, phase = band % 3, triangles
// clipped to the cylinder region (floor + two side walls, open top). Nail
// POCKETS carve four whole triangles (the canonical staircase) at
// mid-thickness of each wall, three heights; the matching NailPlug payload
// centres come back so the caller can install the mech bodies.
inline SpawnOutcome spawn_tri_cylinder(const Cylinder& c,
                                       std::vector<engine_geom::Vec2>& pocket_centres,
                                       int layer = 0)
{
	const double a = lattice_a();
	const int cols = cylinder_cols(c);
	const double w = patch_width(a, cols);
	const double h = patch_height(a, c.height);
	const double x0 = c.cx - 0.5 * w, y0 = c.cy - 0.5 * h;

	auto allowed = [&](int i, double y) -> bool {
		if (i < 0 || i >= cols) return false;
		if (y < -0.25 || y > c.height - 1 + 0.75) return false;
		const bool bore_col = (i >= c.wall && i < cols - c.wall);
		// Floor ceiling at wall - 1.25, not - 0.75 (owner 2026-07-28: of the 9
		// floor bands every third — phase 1 — topped its |> at y = wall-1 while
		// the neighbours topped at wall-2..-1.5: three molecules sticking up
		// into the chamber. The half-step lower ceiling rejects exactly those.)
		if (bore_col && y > c.wall - 1.25) return false;
		return true;
	};

	// Pocket carve list: (band, j0) marks four triangles: band {R@j0, L@j0+1},
	// band+1 {R@j0+1, L@j0+2}.
	struct Carve { int band; int j0; };
	std::vector<Carve> carves;
	pocket_centres.clear();
	const int wall_bands = c.wall / 2;
	const int band_left  = wall_bands / 2 - 1;                       // mid-thickness
	const int band_right = (c.wall + c.bore) / 2 + wall_bands / 2 - 1;
	const double fracs[] = { 0.15, 0.5, 0.85 };
	for (int A : { band_left, band_right }) {
		const int phase = A % 3;
		for (double fr : fracs) {
			int j0 = phase + 3 * static_cast<int>(std::lround(
				(fr * (c.height - 1) - phase) / 3.0));
			if (j0 < 0) j0 += 3;
			while (j0 + 3.5 > c.height - 1) j0 -= 3;
			carves.push_back({ A, j0 });
			pocket_centres.push_back({
				x0 + (2 * A + 1.5) * COMB_DX * a,
				y0 + (j0 + PLUG_CY) * a });
		}
	}
	auto carved = [&](int band, bool right_tri, int jbase) -> bool {
		for (const Carve& k : carves) {
			if (band == k.band     &&  right_tri && jbase == k.j0)     return true;
			if (band == k.band     && !right_tri && jbase == k.j0 + 1) return true;
			if (band == k.band + 1 &&  right_tri && jbase == k.j0 + 1) return true;
			if (band == k.band + 1 && !right_tri && jbase == k.j0 + 2) return true;
		}
		return false;
	};

	std::vector<SpawnMoleculeRequest> reqs;
	for (int band = 0; 2 * band + 1 < cols; ++band) {
		const int cc = 2 * band;
		const int phase = band % 3;
		for (int j = phase - 3; j < c.height; j += 3) {
			// |> at (cc, j): cells (cc, j), (cc, j+1), (cc+1, j+0.5)
			if (allowed(cc, j) && allowed(cc, j + 1) && allowed(cc + 1, j + 0.5)
			 && !carved(band, true, j)) {
				SpawnMoleculeRequest q{};
				q.moleculeTypeId = TYPE_PART_TRI;
				q.worldX = x0 + (cc * COMB_DX + 0.28867513) * a;
				q.worldY = y0 + (j + 0.5) * a;
				reqs.push_back(q);
			}
			// <| at base j+1: cells (cc+1, j+1.5), (cc+1, j+2.5), (cc, j+2)
			if (allowed(cc + 1, j + 1.5) && allowed(cc + 1, j + 2.5) && allowed(cc, j + 2)
			 && !carved(band, false, j + 1)) {
				SpawnMoleculeRequest q{};
				q.moleculeTypeId = TYPE_PART_TRI;
				q.orientation = 3.14159265f;
				q.worldX = x0 + (cc * COMB_DX + 0.57735027) * a;
				q.worldY = y0 + (j + 2.0) * a;
				reqs.push_back(q);
			}
		}
	}
	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/1);
	return out;
}

// Piston sigma for a HORIZONTAL-comb rod plate: within-row site pitch is a_p
// itself (not 0.866*a_p), so the fit solves differently from the column form:
//     (n-1)*R_EQ*s + R_EQ*(s + sigma_part) = D  =>  s = (D/R_EQ - sigma_part)/n
// `row_span` is the widest site-centre span across ALL rows, in units of a —
// NOT necessarily (row_sites - 1): a layout whose shifted rows run flush ends
// half a pitch wider (hex-H: 11.5 for 12 sites; measured the hard way — the
// unaccounted half-pitch buried the bottom flange 1.7 A into the wall's WCA
// and the born-jammed plate climbed the bore shedding bonds, gas or no gas).
inline double piston_sigma_for_row_fit(double wall_face_distance, double row_span)
{
	return (wall_face_distance / engine_geom::R_EQ_FACTOR - PART_SIGMA) / (row_span + 1.0);
}

// A plate laid up from H blocks in running bond. `band_blocks` H's in the even
// belts (odd belts carry one fewer, shifted 2 columns in — stepped edges, ring
// lands); `belts` belts stacked at the tiling period. All world-column origins
// stay EVEN so the half-shift pattern inside every block is identical and one
// catalog type serves every position.
struct HPlateBuild {
	SpawnOutcome spawn;
	int molecules = 0;
	double width = 0.0;    // between outermost site centres of a full belt
	double height = 0.0;
};

inline HPlateBuild spawn_h_plate(double cx, double cy, int band_blocks, int belts,
                                 int type, int layer = 0)
{
	const double a = piston_lattice_a();
	const int legs = h_leg_rows(type);
	const int period = h_belt_period(legs);
	const engine_geom::Vec2 centroid = h_block_centroid(a, legs);

	const int total_cols = 4 * band_blocks;
	const int total_rows = period * (belts - 1) + legs;
	const double w = (total_cols - 1) * a * COMB_DX;
	const double h = (total_rows - 1) * a + 0.5 * a;

	std::vector<SpawnMoleculeRequest> reqs;
	for (int t = 0; t < belts; ++t) {
		const int shift = 2 * (t & 1);
		const int blocks = band_blocks - (t & 1);
		for (int b = 0; b < blocks; ++b) {
			const engine_geom::Vec2 org = lattice_node(a, 4 * b + shift, period * t);
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = type;
			r.worldX = cx - 0.5 * w + org.x + centroid.x;
			r.worldY = cy - 0.5 * h + org.y + centroid.y;
			reqs.push_back(r);
		}
	}
	std::vector<SpawnResult> res(reqs.size());
	HPlateBuild out;
	out.molecules = static_cast<int>(reqs.size());
	out.width = w;
	out.height = total_rows * a;
	out.spawn.requested = out.molecules;
	out.spawn.accepted = bp_export::spawn_call(reqs.data(), out.molecules, res.data(),
	                                           layer, nullptr, 0, /*autoBonds*/1);
	return out;
}

// Deterministic unit hash (no rand: scenes must repeat run to run).
inline double hash_unit(unsigned k, unsigned salt)
{
	unsigned h = k * 2654435761u ^ (salt + 0x9E3779B9u);
	h ^= h >> 15; h *= 2246822519u; h ^= h >> 13; h *= 3266489917u; h ^= h >> 16;
	return static_cast<double>(h) * (1.0 / 4294967296.0);
}

// Fill a rectangle with gas on a square grid of pitch `pitch`, each molecule
// given speed `speed` in a deterministic pseudo-random direction. Bondless
// batch: no autoBonds (the gas must stay a gas).
inline SpawnOutcome spawn_gas(const Rect& r, double pitch, double speed,
                              unsigned salt = 1u, int layer = 0)
{
	std::vector<SpawnMoleculeRequest> reqs;
	unsigned k = 0;
	for (double y = r.y0; y <= r.y1; y += pitch) {
		for (double x = r.x0; x <= r.x1; x += pitch, ++k) {
			const double t = 2.0 * 3.14159265358979324 * hash_unit(k, salt);
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = TYPE_GAS;
			q.worldX = x;
			q.worldY = y;
			q.velocityX = static_cast<float>(speed * std::cos(t));
			q.velocityY = static_cast<float>(speed * std::sin(t));
			reqs.push_back(q);
		}
	}
	std::vector<SpawnResult> res(reqs.size());
	SpawnOutcome out;
	out.requested = static_cast<int>(reqs.size());
	out.accepted = bp_export::spawn_call(reqs.data(), out.requested, res.data(), layer,
	                                     nullptr, 0, /*autoBonds*/0);
	return out;
}

// Install a pin: a mech body whose payload is the ring molecule. A nail is
// fully anchored ({X,Y,THETA}) and splines; a crank shaft anchors {X,Y} and
// leaves THETA free; a rod joint anchors THETA only and rides the parts.
inline int add_pin(double x, double y, int mask, int type_front, int type_back = -1,
                   float theta0 = 0.0f, float aperture_d = 0.0f)
{
	return bp_export::add_mech_body(x, y, theta0, mask, type_front, type_back, aperture_d);
}

// Nails spin FREE (owner 2026-07-28, superseding the 15-deg experiment): the
// anchor holds {X, Y} only and THETA finds its own registration in the pocket —
// a misaligned nail seats itself instead of fighting the wall.
//
// Spawn phase 90 deg (owner 2026-07-29): on the VERTICAL comb a node's six
// neighbours sit at angles 30+60k, but ring_sites() starts at angle 0 — a
// theta0 = 0 nail is born 30 deg OFF registration, jammed against its pocket
// and prying the body apart from update one. 90 deg lands every site on a
// shell node exactly.
inline constexpr float NAIL_THETA0 = 1.5707963f;

}
