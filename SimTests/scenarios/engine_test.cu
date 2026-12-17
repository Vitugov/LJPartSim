// ============================================================================
// ICE stapler (docs/ice_engine_worklog.md) — the engine's build-and-measure
// scenario. Grows one section per rung of the ladder; today it carries Э1.2:
//
//   engine geom   — the "pin in a closed pocket" fitting table. Pure host
//                   arithmetic (no GPU, no SimAPI): for each candidate it
//                   reports the closest approach, the rotation barrier, the
//                   radial stiffness and the breakaway force, so the SPLINE
//                   fits (anchor nail, crank shaft) and the BEARING fits (the
//                   two rod joints) can be chosen from numbers.
//
// Cold parts interact through WCA only (owner 2026-07-28) — there is no
// attractive tail to hold anything, so every fit here is a closed pocket and
// every number is a repulsion sum.
// ============================================================================

#include <chrono>
#include <cmath>
#include <ctime>
#include <cstdio>
#include <string>
#include <thread>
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
#include "scenarios/engine_test.h"

namespace {

using engine_geom::Material;
using engine_geom::FitReport;

// The construction material stand-in: the single-site bondable substance the
// bond stands already use (sigma 3.0, epsilon 40) — Э1.1 will pin the real
// catalog numbers, the geometry conclusions are scale-free in sigma.
constexpr double PART_SIGMA = 3.0;
constexpr double PART_EPS   = 40.0;

struct Candidate {
	const char* name;
	int    sites;          // ring site count
	double carve_in_a;     // pocket carve radius, in lattice steps
	double pin_sigma;      // pin material sigma (the free knob — owner 2026-07-28)
	double radius_in_a;    // explicit ring radius; <= 0 = auto (largest clearing)
};

// Returns the evaluated fit so the caller can gate on it.
FitReport report(const Candidate& c, const Material& part) {
	const Material pin{ c.pin_sigma, PART_EPS };
	const double a = engine_geom::lattice_step(part);
	const int pocket = engine_geom::pocket_node_count(a, 3, c.carve_in_a * a);

	const double radius = (c.radius_in_a > 0.0)
		? c.radius_in_a * a
		: engine_geom::max_pin_radius(part, pin, c.sites, c.carve_in_a * a);

	const FitReport r = engine_geom::evaluate_fit(part, pin, c.sites, radius, c.carve_in_a * a);
	const double spacing = engine_geom::ring_site_spacing(c.sites, radius);
	const double pin_r_eq = engine_geom::R_EQ_FACTOR * engine_geom::pair_sigma(part, pin);
	const auto cls = engine_geom::classify_fit(r.min_gap, r.contact_r_eq, 1e-4);

	std::printf("  %-18s sites=%2d pocket=%2d nodes sigma_p=%.2f  R=%.3fa%s\n",
		c.name, c.sites, pocket, c.pin_sigma, radius / a,
		c.radius_in_a > 0.0 ? " (explicit)" : " (auto-fit)");
	std::printf("      gap %6.3f A vs contact %6.3f -> %-12s   ring spacing %5.3f A (%s)\n",
		r.min_gap, r.contact_r_eq, engine_geom::fit_class_name(cls),
		spacing, spacing <= pin_r_eq ? "sealed" : "POROUS");
	std::printf("      rotation barrier %10.3f K   radial k %10.1f K/A^2\n",
		r.rotation_barrier, r.radial_stiffness);
	std::printf("      resist @0.05a %8.1f   @0.10a %9.1f   @0.20a %11.1f  K/A\n",
		r.resist_005a, r.resist_010a, r.resist_020a);
	return r;
}

// Э1.2 section: measure first, then gate on what the geometry actually says.
void section_geometry()
{
	harness::section("geom: pin-in-pocket fitting table (Э1.2)");

	const Material part{ PART_SIGMA, PART_EPS };
	const double a = engine_geom::lattice_step(part);
	std::printf("  part material: sigma %.3f A, epsilon %.1f K -> lattice step a = %.4f A\n",
		part.sigma, part.epsilon, a);
	std::printf("  pocket of 7 nodes = carve radius 1.05a; 19 nodes = 1.80a\n\n");

	// The owner's baseline: a 6-site ring of the SAME material sitting exactly
	// on the six carved nodes (R = a explicitly) — the pin becomes a
	// continuation of the lattice: every contact rests AT equilibrium.
	const Candidate spline_6{ "spline 6-in-7", 6, 1.05, PART_SIGMA, 1.00 };

	// Bearings: site counts coprime with the wall's 6-fold symmetry, so the
	// corrugation cancels around the turn instead of adding up. Radius is
	// auto-fitted to the largest that clears the wall at EVERY phase.
	const Candidate bearing_7 { "bearing 7-in-7",   7, 1.05, PART_SIGMA, 0.0 };
	const Candidate bearing_11{ "bearing 11-in-13", 11, 1.80, PART_SIGMA, 0.0 };
	const Candidate bearing_13{ "bearing 13-in-13", 13, 1.80, PART_SIGMA, 0.0 };

	const FitReport spline  = report(spline_6,  part);
	const FitReport bear7   = report(bearing_7,  part);
	const FitReport bear11  = report(bearing_11, part);
	const FitReport bear13  = report(bearing_13, part);
	(void)bear7;

	std::printf("\n");
	harness::check(engine_geom::classify_fit(spline.min_gap, spline.contact_r_eq, 1e-4)
		== engine_geom::FitClass::Seated,
		"geom: the 6-in-7 pin seats exactly on the carved nodes (zero-force equilibrium)");
	harness::check(spline.rotation_barrier > 100.0 * bear13.rotation_barrier,
		"geom: the commensurate 6-fold ring splines at least 100x harder than the 13-fold bearing");
	harness::check(bear11.radial_stiffness > 0.0 && bear13.radial_stiffness > 0.0,
		"geom: a bearing pocket is still radially stiff (a closed pocket positions the pin)");
	harness::check(spline.resist_010a > 0.0 && bear13.resist_010a > 0.0,
		"geom: both fits push back when driven off centre (WCA closure, no free play)");
}

// ============================================================================
// Э1.3/Э1.4 — the stapler proper: a plate nailed to the world.
//
// The gate is DIFFERENTIAL. The same plate is built twice, identically, in a
// world with gravity: once with two fully-anchored spline pins seated in its
// pockets, once with the pockets left empty. Nails hold it or they do not, and
// the two centre-of-mass drops answer that without any absolute threshold to
// argue about.
// ============================================================================

using namespace particle_craft::core::shared;

constexpr double VIEW_SPAN   = 300.0;
// Working point of the Э1 gate. The Э2 sweep (worklog) measured this material's
// carrying limit: at g = -0.2 and -0.5 a nailed plate SETTLES; at g = -1.0 the
// lattice creeps and stretches no matter how thick the plate or how many nails
// — that is a material-strength question (eps_B), not a fitting question.
constexpr float  BUILD_GRAV  = -0.5f;
constexpr int    PLATE_COLS  = 14;
int              PLATE_ROWS  = 5;   // overridable from argv (thickness sweep)
constexpr double PLATE_CX    = 0.37;    // off the domain seam
constexpr double PLATE_CY    = 0.37;

// Owner 2026-07-29 (supersedes the 480 era): wall eps_B 6000, piston eps_B
// 8000, single-site lattices, fixed sigmas (wall 3.9, piston 4.45). Design
// speed stays v = 30 (47% of VELOCITY_LIMIT 63.9, tail ~unclipped).
double BUILD_EPS_B  = 16000.0;  // wall (owner 2026-07-29; passes the stiffness
                                // plank easily at mass 48: budget ~0.006 vs 0.04)
double PISTON_EPS_B = 8000.0;
double PISTON_SIGMA = 4.45;     // fixed by owner, NOT solved from the bore
// alpha experiment (owner 2026-07-29): 12 vs the default 6 = 4x stiffer bond
// springs at the same eps_B; stiffness budget 0.015 (wall) / 0.023 (piston),
// both under the 0.04 plank thanks to the heavy wall mass.
double BOND_ALPHA   = 6.0;

// ENGINE-GRADE MELT WINDOW ("steel") — full rationale at the piston stand
// where it was discovered; declared here because every catalog uses it.
double ENGINE_T_LO = 1000.0;
double ENGINE_T_HI = 1500.0;

bool init_build_world(float gravity_y)
{
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0, BUILD_EPS_B);
	if (SimAPI_SetSubstances(catalog.c_str()) != 1) {
		std::printf("  SetSubstances rejected: %s\n", "see GetLastError");
		return false;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = gravity_y;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;   // pins must NOT weld into their pockets
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	return SimAPI_Initialize(s) != 0;
}

// The plate, with `n_pockets` (2 or 4) pockets snapped onto real lattice nodes.
// Pockets sit on the middle row, spread symmetrically about the centre.
engine_build::PartRect make_plate(int n_pockets)
{
	engine_build::PartRect plate;
	plate.cx = PLATE_CX;
	plate.cy = PLATE_CY;
	plate.cols = PLATE_COLS;
	plate.rows = PLATE_ROWS;
	const double a = engine_build::lattice_a();
	const double row_h = a * 0.86602540378443865;
	// 2 nails: one row through the middle. 4 nails: two TOP, two BOTTOM — the
	// pair that resists rotation as well as translation (owner 2026-07-28).
	// A 7-node pocket spans 3 rows, so two bands need >= 8 rows of plate.
	const double dy = (n_pockets == 4) ? (PLATE_ROWS - 3) * 0.5 * row_h : 0.0;
	const double xs[] = { -4.0, 4.0 };
	for (int k = 0; k < n_pockets; ++k) {
		const double x = PLATE_CX + xs[k % 2] * a;
		const double y = (n_pockets == 4) ? (PLATE_CY + ((k < 2) ? -dy : dy)) : PLATE_CY;
		const auto p = engine_build::snap_to_part_lattice(plate, x, y);
		plate.pockets.push_back({ p.x, p.y, 1.05 });
	}
	return plate;
}

struct BodyState {
	int    count = 0;
	double cx = 0.0, cy = 0.0;
	double min_y = 0.0, max_y = 0.0;   // vertical extent: tells sag from travel
	double span_x = 0.0;
	long long halves = 0;              // live bond half-records over the plate
	bool   ok = false;
};

// Centre of mass of the PART molecules (pins are a different type and are
// excluded — they are anchored by definition and would mask the drop).
BodyState measure_plate(const char* tag)
{
	const std::string path = harness::out_path(tag);
	const std::string bpath = harness::out_path("engine_probe.lbnd");
	BodyState s;
	cudaDeviceSynchronize();
	LmolDump d;
	if (!SimAPI_DebugDumpMolecules(path.c_str(), 0) || !load_lmol_dump(path.c_str(), d)) return s;

	// Bond census over the SAME paused state (the bondformation join idiom:
	// dumps do not mutate, so slot i is the same molecule in both files).
	LbndDump bd;
	const bool have_bonds = SimAPI_DebugDumpBonds(bpath.c_str(), 0)
	                     && load_lbnd_dump(bpath.c_str(), bd);
	double sx = 0.0, sy = 0.0;
	double lo_y = 1e30, hi_y = -1e30, lo_x = 1e30, hi_x = -1e30;
	size_t dom_index = 0;
	for (const auto& dom : d.domains) {
		const LbndDomain* db = nullptr;
		if (have_bonds && dom_index < bd.domains.size()
			&& bd.domains[dom_index].mol_count == dom.pos.size()) {
			db = &bd.domains[dom_index];
		}
		++dom_index;
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			if ((dom.type[i] & 0x7FFF) != engine_build::TYPE_PART) continue;
			if (db != nullptr) {
				const LbndPair span = db->mol_to_sites[i];
				for (int r = 0; r < span.b; ++r) s.halves += db->partner_count[span.a + r];
			}
			const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
			const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
			sx += wx; sy += wy;
			if (wy < lo_y) lo_y = wy;
			if (wy > hi_y) hi_y = wy;
			if (wx < lo_x) lo_x = wx;
			if (wx > hi_x) hi_x = wx;
			++s.count;
		}
	}
	if (s.count > 0) {
		s.cx = sx / s.count; s.cy = sy / s.count;
		s.min_y = lo_y; s.max_y = hi_y; s.span_x = hi_x - lo_x;
		s.ok = true;
	}
	return s;
}

void run_updates(int n) { for (int i = 0; i < n; ++i) SimAPI_Update(); }

// One leg of the differential gate. Returns the vertical drop of the plate's
// centre of mass over `updates`.
double build_leg(bool with_nails, int updates, const char* tag,
                 float gravity_y, int n_pockets, int* spawned = nullptr,
                 double* out_settling = nullptr)
{
	if (!harness::check(init_build_world(gravity_y),
		(std::string("build[") + tag + "]: world initialized (bonds on, formation OFF)").c_str())) {
		return 0.0;
	}
	if (!harness::check(activate_zone_no_tick(-1, 3, 9),
		(std::string("build[") + tag + "]: 3x3 constant-active zone up").c_str())) {
		SimAPI_Shutdown();
		return 0.0;
	}

	const engine_build::PartRect plate = make_plate(n_pockets);
	const engine_build::SpawnOutcome out = engine_build::spawn_part(plate);
	harness::check(out.ok(),
		(std::string("build[") + tag + "]: plate batch accepted whole (bonded batches are atomic)").c_str());
	if (spawned) *spawned = out.accepted;

	int nails = 0;
	if (with_nails) {
		for (const engine_build::Pocket& k : plate.pockets) {
			const int id = engine_build::add_pin(k.x, k.y, engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
			                                     engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0);
			if (id > 0) ++nails;
		}
		harness::check(nails == static_cast<int>(plate.pockets.size()),
			(std::string("build[") + tag + "]: every nail installed").c_str());
	}

	run_updates(4);                       // let the spawn land and the pins register
	const BodyState start = measure_plate("engine_start.lmol");

	// Time profile: a held plate must SETTLE (drop rate -> 0); a falling one
	// keeps accelerating. Two endpoint samples cannot tell those apart.
	std::printf("  %-8s  %8s %9s %9s %9s %8s\n", tag, "update", "COM y", "drop", "height", "bonds");
	std::printf("            %8d %9.3f %9.3f %9.3f %8lld\n",
		0, start.cy, 0.0, start.max_y - start.min_y, start.halves / 2);
	const int slices = 8;
	double drop = 0.0;
	BodyState last = start;
	BodyState mid = start;
	for (int k = 1; k <= slices; ++k) {
		run_updates(updates / slices);
		last = measure_plate("engine_step.lmol");
		if (!last.ok) break;
		if (k == slices / 2) mid = last;
		std::printf("            %8d %9.3f %9.3f %9.3f %8lld\n",
			k * (updates / slices), last.cy, start.cy - last.cy,
			last.max_y - last.min_y, last.halves / 2);
	}
	// A held body SETTLES: the second half drifts no further than the first.
	// A falling one accelerates, so its second half always drifts more.
	if (out_settling != nullptr && start.ok && mid.ok && last.ok) {
		const double first  = std::fabs(start.cy - mid.cy);
		const double second = std::fabs(mid.cy - last.cy);
		*out_settling = (first > 1e-9) ? (second / first) : 0.0;
		std::printf("            drift 1st half %.3f A, 2nd half %.3f A -> ratio %.2f\n",
			first, second, *out_settling);
	}

	if (start.ok && last.ok) {
		drop = start.cy - last.cy;
		std::printf("  %-8s  molecules %3d -> %3d   x-span %.2f -> %.2f A\n",
			tag, start.count, last.count, start.span_x, last.span_x);
	} else {
		harness::check(false, (std::string("build[") + tag + "]: plate visible in both dumps").c_str());
	}
	SimAPI_Shutdown();
	return drop;
}

// ============================================================================
// Э2 — MATERIAL AND CONTAINMENT. A closed vessel is filled with hot gas and
// asked one question: how much of it is still inside after N updates, and is
// the vessel still a vessel. Everything the engine does later (compression,
// ignition, exhaust) is this test with harder numbers.
//
// Blow-by is counted GEOMETRICALLY (gas molecules outside the wall envelope),
// not by "molecules that vanished" — an escapee is still alive, just outside.
// ============================================================================

struct BoxCensus {
	int gas_in = 0, gas_out = 0;
	int wall = 0;
	long long wall_bonds = 0;
	double gas_speed = 0.0;      // mean |v| of the gas — the pressure proxy
	double wall_spread = 0.0;    // max |displacement| of wall nodes: deformation
	long long all_bonds = 0;     // diagnostic: halves across the whole dump
	size_t dom_mol = 0, dom_bnd = 0;
	bool ok = false;
};

BoxCensus census_box(const engine_build::Vessel& v)
{
	const std::string mp = harness::out_path("engine_box.lmol");
	const std::string bp = harness::out_path("engine_box.lbnd");
	BoxCensus c;
	cudaDeviceSynchronize();
	LmolDump d;
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return c;
	LbndDump bd;
	const bool have_bonds = SimAPI_DebugDumpBonds(bp.c_str(), 0) && load_lbnd_dump(bp.c_str(), bd);

	// The wall envelope: the vessel's own outline, with half a lattice step of
	// slack so a molecule sitting ON the wall is not called an escapee.
	const double a = engine_build::lattice_a();
	const double w = (v.cols - 1) * a + 0.5 * a;
	const double h = (v.rows - 1) * a * 0.86602540378443865;
	const double x0 = v.cx - 0.5 * w - 0.5 * a, x1 = v.cx + 0.5 * w + 0.5 * a;
	const double y0 = v.cy - 0.5 * h - 0.5 * a, y1 = v.cy + 0.5 * h + 0.5 * a;

	double vsum = 0.0;
	size_t di = 0;
	for (const auto& dom : d.domains) {
		const LbndDomain* db = nullptr;
		if (have_bonds && di < bd.domains.size() && bd.domains[di].mol_count == dom.pos.size()) {
			db = &bd.domains[di];
		}
		++di;
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
			const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
			if ((dom.type[i] & 0x7FFF) == engine_build::TYPE_GAS) {
				const bool inside = (wx > x0 && wx < x1 && wy > y0 && wy < y1);
				if (inside) ++c.gas_in; else ++c.gas_out;
				vsum += std::sqrt(static_cast<double>(dom.vel[i].x) * dom.vel[i].x
				                + static_cast<double>(dom.vel[i].y) * dom.vel[i].y);
			} else if ((dom.type[i] & 0x7FFF) == engine_build::TYPE_PART) {
				++c.wall;
				const double dx = std::fabs(wx - v.cx) - 0.5 * w;
				const double dy = std::fabs(wy - v.cy) - 0.5 * h;
				const double bulge = std::fmax(dx, dy);
				if (bulge > c.wall_spread) c.wall_spread = bulge;
				if (db != nullptr) {
					const LbndPair span = db->mol_to_sites[i];
					for (int r = 0; r < span.b; ++r) c.wall_bonds += db->partner_count[span.a + r];
				}
			}
		}
	}
	const int gas_total = c.gas_in + c.gas_out;
	if (gas_total > 0) c.gas_speed = vsum / gas_total;
	// Diagnostic: total half-records across the WHOLE bond dump, independent of
	// the per-domain join — tells "no bonds at all" apart from "join failed".
	if (have_bonds) {
		for (const auto& db : bd.domains) {
			for (size_t r = 0; r < db.partner_count.size(); ++r) c.all_bonds += db.partner_count[r];
		}
		c.dom_mol = d.domains.size();
		c.dom_bnd = bd.domains.size();
	}
	c.ok = true;
	return c;
}

double BOX_GAS_C = 1.0;   // working-gas heat capacity (argv), see catalog_json

// (ENGINE_T_LO/HI declared above with the build constants.) Why "steel": the
// bond stands' {4, 12} is a GAMEPLAY material — gas at v = 30 carries T_buf ~
// 900 (¼mv²), the exchange drags any touching part toward it, and a {4,12}
// part MELTS: liq -> 1, bond weights fade to zero. What looked like kneading
// (slab x2.27) or masonry failure (H-12 55 -> 1 bonds under fire, 55/55 when
// cold) was the material liquefying. Machine parts get a window far above
// every working temperature, so liq stays 0 and bonds stay bonds.
// ⚠ THE SPAWN RECTANGLE IS SMALLER THAN THE ACTIVE SET. Every OPEN edge of the
// active zone pins its outer FROZEN_SKIN_CHUNKS = 3 chunks (37.5 A), and content
// edits are refused there. For a 3x3 zone anchored at (-1,-1) the skin-free
// rectangle is [-37.5, 112.5]^2, so a body must be centred inside it — hence
// (37.5, 37.5) below, not the origin.
//
// This bit me hard (2026-07-28): a body centred at the origin hit the west/south
// skin, ONE rejected molecule cancelled the whole batch (bonded batches are
// atomic), and nothing spawned at all. It read as "wide batches lose their
// bonds" because the GAS still spawned — it rides a separate, bondless batch.
// There is NO size limit on a bonded batch; a 137 A body across three domains
// bonds perfectly when it is centred clear of the skin.
int    BOX_COLS  = 38;
int    BOX_ROWS  = 34;
double BOX_CX    = 37.5;   // centre of the skin-free rectangle
double BOX_CY    = 37.5;

struct BoxResult {
	double leak_pct = 0.0;
	double bulge = 0.0;
	long long bonds_lost = 0;
	long long bonds_start = 0;
	int nails = 0;
	int wall_landed = 0, wall_requested = 0;
	bool ok = false;
};

// One (wall thickness, gas speed) point of the containment sweep.
BoxResult box_leg(int wall_rows, double gas_speed, int updates, double eps_b,
                  double eps_w = engine_build::PART_EPS)
{
	BoxResult out;
	// mono_width: the box never spawns a monolith, but the CATALOG carries the
	// substance and the validator checks its site radii — pass the widest
	// mono that FITS (the raw 36.0 default trips SITE_RADIUS at 18 A > 12.5).
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0, eps_b,
	                                                       BOX_GAS_C,
	                                                       engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH),
	                                                       -1.0, 6.0, eps_w);
	if (SimAPI_SetSubstances(catalog.c_str()) != 1) {
		// LOUD reject: the validator report names the violated plank — a bare
		// FAIL here cost a bisect (2026-07-29: PART_EPS 8000 vs eps_B 6000
		// tripped PAIR_EPS_B_NOT_ABOVE_EPS through the PISTON atom's pair).
		char err[2048] = {};
		SimAPI_GetLastError(err, sizeof(err));
		std::printf("  catalog REJECTED:\n%s\n", err);
		harness::check(false, "box: catalog accepted");
		return out;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = 0.0f;    // containment is not a sagging test
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "box: world initialized")) return out;
	if (!harness::check(activate_zone_no_tick(-1, 3, 9), "box: zone up")) {
		SimAPI_Shutdown();
		return out;
	}

	engine_build::Vessel v;
	v.cx = BOX_CX; v.cy = BOX_CY;
	v.cols = BOX_COLS; v.rows = BOX_ROWS; v.wall = wall_rows;
	v.pockets = engine_build::vessel_wall_pockets(v);   // empty when wall < 5

	const engine_build::SpawnOutcome shell = engine_build::spawn_vessel(v);
	int nails = 0;
	for (const engine_build::Pocket& k : v.pockets) {
		if (engine_build::add_pin(k.x, k.y, engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		                          engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0) > 0) ++nails;
	}
	const engine_build::Rect cav = engine_build::vessel_cavity(v, 1.0);
	const engine_build::SpawnOutcome gas =
		engine_build::spawn_gas(cav, engine_build::GAS_PITCH * engine_build::GAS_SIGMA, gas_speed, 7u);

	run_updates(4);
	const BoxCensus start = census_box(v);
	run_updates(updates);
	const BoxCensus end = census_box(v);

	const double leak = (start.gas_in > 0)
		? 100.0 * static_cast<double>(end.gas_out) / start.gas_in : 0.0;
	// `landed` is the molecule count read back from the DUMP, not the API's
	// optimistic accept: an owner-side refusal (frozen skin, capacity) reports
	// OK and then spawns nothing. Printing only `accepted` once cost me an
	// afternoon — a vessel that never existed read as a leaky one.
	std::printf("  wall %2d  nails %d  v=%4.1f | shell %3d/%3d landed  gas %3d | leaked %3d (%5.1f%%)"
		"  <|v|> %5.2f -> %5.2f  bulge %+6.2f A  bonds %lld -> %lld\n",
		wall_rows, nails, gas_speed, start.wall, shell.accepted, gas.accepted,
		end.gas_out, leak, start.gas_speed, end.gas_speed,
		end.wall_spread - start.wall_spread, start.wall_bonds / 2, end.wall_bonds / 2);

	out.leak_pct = leak;
	out.bulge = end.wall_spread - start.wall_spread;
	out.bonds_lost = (start.wall_bonds - end.wall_bonds) / 2;
	out.nails = nails;
	out.bonds_start = start.wall_bonds / 2;
	out.wall_landed = start.wall;
	out.wall_requested = shell.accepted;
	out.ok = start.ok && end.ok && start.gas_in > 0;
	SimAPI_Shutdown();
	return out;
}

void section_box(int updates, double eps_b)
{
	harness::section("box: containment sweep — wall thickness vs gas speed (Э2.1)");
	std::printf("  vessel 20x16 nodes, gas pitch 1.6*sigma_gas, %d updates, gravity off\n", updates);

	// Speed scale (owner 2026-07-28): v = 30 is the TARGET mean molecular speed
	// after ignition. The library's own cap is VELOCITY_LIMIT = GUARD/(2*N_iter)
	// / dt = 63.9, so v = 30 sits at 47% of it and a thermalized 2D distribution
	// with that mean loses only ~2.8% of its tail to the clamp — the tail still
	// looks like a tail. (v = 60 would be 94% of the cap: nearly every molecule
	// pinned at the ceiling, which is a clamp artefact, not hotter gas.)
	const double speeds[] = { 15.0, 30.0, 45.0 };
	// Wall thickness in node rows; 12 is the owner's working spec (2026-07-28).
	const int walls[] = { 6, 9, 12 };
	BoxResult grid[3][3];
	for (int wi = 0; wi < 3; ++wi) {
		for (int k = 0; k < 3; ++k) grid[wi][k] = box_leg(walls[wi], speeds[k], updates, eps_b);
	}

	std::printf("\n");
	harness::check(grid[0][0].nails == 4 && grid[2][0].nails == 4,
		"box: every wall >= 5 rows carries all four nails (2 top, 2 bottom)");
	// The trap that cost an afternoon: an owner-side refusal returns OK and
	// spawns nothing. Assert the vessel is REALLY there before believing any
	// containment number measured against it.
	for (int wi = 0; wi < 3; ++wi) {
		harness::check(grid[wi][0].wall_landed == grid[wi][0].wall_requested
		            && grid[wi][0].wall_landed > 0,
			"box: the vessel actually landed (dump count == accepted count)");
	}
	for (int k = 0; k < 3; ++k) {
		harness::check(grid[2][k].ok && grid[2][k].leak_pct == 0.0,
			"box: the thickest wall is TIGHT across the whole speed range");
		// Integrity, not perfection: at v = 60 single contacts do snap under
		// direct hits without the vessel ceasing to be a vessel. The bar is the
		// STRUCTURE surviving (>= 95% of the graph), and tightness above carries
		// the actual containment requirement.
		const double kept = grid[2][k].bonds_start > 0
			? 1.0 - static_cast<double>(grid[2][k].bonds_lost) / grid[2][k].bonds_start : 0.0;
		harness::check(kept >= 0.95,
			"box: the thickest wall keeps >= 95% of its bond graph at every speed");
	}
	harness::check(grid[2][2].bulge <= grid[0][2].bulge,
		"box: wall thickness reduces the pressure bulge at the top speed");
}

// ============================================================================
// Э2.2 — CONTAINMENT vs WALL LJ EPSILON (owner 2026-07-29). The penetration
// finding: the gas-wall repulsive barrier scales as sqrt(eps_G * eps_w) and
// has NOTHING to do with mass or eps_B — at the stock eps_w = 40 the barrier
// into a lattice interstitial is ~3.4k u while the hot gas tail carries up
// to ~8k u (the velocity cap), so the tail wedges in. This sweep holds the
// leakiest corner of the box fixed (thin wall, top speed) and walks eps_w:
// leak%% must die by sqrt(eps_G * eps_w) outrunning the tail.
// ============================================================================
void section_epsw(int updates, double eps_b, int wall_rows, double gas_speed)
{
	harness::section("epsw: containment vs wall LJ epsilon (Э2.2)");
	std::printf("  wall %d rows, gas v = %.0f, eps_B %.0f, %d updates; "
		"barrier ~ sqrt(%.0f * eps_w)\n",
		wall_rows, gas_speed, eps_b, updates, engine_build::GAS_EPS);

	// The exothermic plank (validator): eps_B_AB must EXCEED eps_AB, so the
	// ladder must stay below eps_b — loud reject otherwise, not a silent leg.
	const double ladder[] = { 40.0, 400.0, 4000.0 };
	BoxResult legs[3];
	for (int k = 0; k < 3; ++k) {
		if (ladder[k] >= eps_b) {
			std::printf("  eps_w %.0f skipped: >= eps_B %.0f (exothermic plank)\n",
				ladder[k], eps_b);
			continue;
		}
		legs[k] = box_leg(wall_rows, gas_speed, updates, eps_b, ladder[k]);
	}

	std::printf("\n");
	for (int k = 0; k < 3; ++k) {
		if (!legs[k].ok) continue;
		harness::check(legs[k].wall_landed == legs[k].wall_requested && legs[k].wall_landed > 0,
			"epsw: the vessel actually landed (dump count == accepted count)");
	}
	// The physics gate: raising eps_w must not make containment WORSE, and the
	// top rung must contain what the stock 40 could not (if 40 was already
	// tight at this corner, the sweep degenerates — loosen the corner, not
	// the bar). Passport-loose otherwise: numbers are the deliverable.
	if (legs[0].ok && legs[2].ok) {
		harness::check(legs[2].leak_pct <= legs[0].leak_pct,
			"epsw: leak%% is non-increasing in eps_w over the ladder");
		harness::check(legs[2].leak_pct == 0.0,
			"epsw: the top rung (eps_w 4000) is TIGHT at the leaky corner");
	}
}

// ============================================================================
// Э3 — PISTON IN A CYLINDER. An open-topped bore, a slab piston dropped into
// it, gas underneath. Three questions, all answered by watching the piston's
// centre of mass: does it ride without jamming, does it stay square in the
// bore, and does the charge escape past it (blow-by).
//
// The differential control is the SAME cylinder with NO gas: the piston must
// then sink to the floor. If it hangs in both legs, the bore is gripping it and
// nothing about the gas leg means anything.
// ============================================================================

// Bore, in clear node columns. 22 = the owner's "1.5x wider" (2026-07-28):
// exactly 1.5 would be 21, but the triangle masonry needs the bore boundary on
// a band edge (bore EVEN), so it rounds up. The monolith path needs 9.
// Fixed-sigma fit (owner 2026-07-29): piston 12 cols at sigma 4.45 spans
// 47.58 A; bore 14 on the 3.9 wall gives a 56.87 A face span -> gap 4.64 vs
// pair equilibrium 4.686 = a 0.045 A (-1%) preload. Best integer combo.
int    PISTON_BORE   = 14;
int    PISTON_ROWS   = 4;    // piston thickness (halved, owner 2026-07-29)
// Piston column count. The piston's sigma is SOLVED so that this many columns
// sit at exact equilibrium contact with both walls (owner 2026-07-28: clearance
// = the equilibrium distance itself, no extra play). 12 columns against a
// 14-column bore gives sigma_piston ~= 3.42 (+14% over the wall) — still an
// irrational ratio, so the pitches stay incommensurate.
// Piston span in columns; scales with the bore (18 against bore 22 keeps
// sigma_piston ~= 3.6, ratio 1.20 to the wall — still incommensurate). Must be
// EVEN: the triangle bands are column pairs.
int    PISTON_COLS   = 12;
// Piston form: 0 = single-site slab (the WORKING form again, owner 2026-07-29,
// on the stiff materials), 1 = monolith, 2/3 = H masonry, 4 = rod-4,
// 5 = hex-H tiling, 6 = triangle-3 bands (all kept as studied alternatives).
int    PISTON_FORM   = 0;
float  PISTON_GRAV   = -0.5f;   // scene gravity for the piston stand (argv)
// CLOSED BOX (owner 2026-07-29): inner chamber 36 rows + wall 7 top and bottom
// = 50 rows (217 A). That EXCEEDS the 3x3 zone's 150 A skin-free rectangle, so
// the piston stand runs a 4x4 zone (225 A free) centred at (75, 75).
int    CYL_HEIGHT    = 50;
double PISTON_CX     = 75.0;
double PISTON_CY     = 75.0;

struct PistonState {
	int    piston_n = 0;
	double y = 0.0;          // piston centre of mass
	// Squareness, decomposed. The half-vs-half difference used earlier CANNOT
	// tell a tilted piston from a bent one, and it read 5x above the tilt the
	// clearance geometrically allows — so measure the two separately:
	double tilt_deg = 0.0;   // least-squares slope of y over x, as an angle
	double bend = 0.0;       // RMS of the residual about that line: deformation
	int    gas_below = 0, gas_above = 0;
	long long halves = 0;    // bond half-records over the piston's molecules
	bool   is_mono = false;
	bool   ok = false;
};

PistonState measure_piston(double split_x, double piston_y_hint)
{
	const std::string mp = harness::out_path("engine_piston.lmol");
	const std::string bp = harness::out_path("engine_piston.lbnd");
	PistonState s;
	cudaDeviceSynchronize();
	LmolDump d;
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return s;
	LbndDump bd;
	const bool have_bonds = SimAPI_DebugDumpBonds(bp.c_str(), 0) && load_lbnd_dump(bp.c_str(), bd);

	double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, syy = 0.0;
	size_t di = 0;
	for (const auto& dom : d.domains) {
		const LbndDomain* db = nullptr;
		if (have_bonds && di < bd.domains.size() && bd.domains[di].mol_count == dom.pos.size()) {
			db = &bd.domains[di];
		}
		++di;
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
			const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
			if ((dom.type[i] & 0x7FFF) == engine_build::TYPE_PISTON_MONO) {
				// A monolith IS one molecule: its tilt is its orientation, read
				// straight off the dump — no regression, no shape term (the
				// constraint between its sites is exact by construction).
				s.y = wy;
				s.piston_n = 1;
				double deg = static_cast<double>(dom.orient_raw[i])
				           * (360.0 / 4294967296.0);
				if (deg > 180.0) deg -= 360.0;
				s.tilt_deg = deg;
				s.bend = 1.0;
				s.is_mono = true;
				continue;
			}
			if ((dom.type[i] & 0x7FFF) == engine_build::TYPE_PISTON
			 || (dom.type[i] & 0x7FFF) == engine_build::TYPE_PISTON_H12
			 || (dom.type[i] & 0x7FFF) == engine_build::TYPE_PISTON_H8
			 || (dom.type[i] & 0x7FFF) == engine_build::TYPE_PISTON_ROD4
			 || (dom.type[i] & 0x7FFF) == engine_build::TYPE_PISTON_HEXH
			 || (dom.type[i] & 0x7FFF) == engine_build::TYPE_PISTON_TRI) {
				// For H masonry the regression runs over BLOCK CENTRES: each
				// block is rigid, so the residual measures the masonry's joints
				// working, not any intra-block flex.
				sx += wx; sy += wy;
				sxx += wx * wx; sxy += wx * wy; syy += wy * wy;
				++s.piston_n;
				if (db != nullptr) {
					const LbndPair span = db->mol_to_sites[i];
					for (int r = 0; r < span.b; ++r) s.halves += db->partner_count[span.a + r];
				}
			} else if ((dom.type[i] & 0x7FFF) == engine_build::TYPE_GAS) {
				if (wy < piston_y_hint) ++s.gas_below; else ++s.gas_above;
			}
		}
	}
	if (s.is_mono) { s.ok = true; return s; }
	if (s.piston_n > 0) {
		const double n = s.piston_n;
		s.y = sy / n;
		const double Sxx = sxx - sx * sx / n;
		const double Sxy = sxy - sx * sy / n;
		const double Syy = syy - sy * sy / n;
		if (Sxx > 1e-9) {
			const double slope = Sxy / Sxx;
			s.tilt_deg = std::atan(slope) * 180.0 / 3.14159265358979324;
			const double resid = Syy - slope * Sxy;      // >= 0 by construction
			s.bend = std::sqrt(std::fmax(resid, 0.0) / n);
		}
		s.ok = true;
	}
	return s;
}

// ---------------------------------------------------------------------------
// Scene snapshots (owner request): draw the world as an SVG — walls, pins, gas
// and the piston with its real site layout (multi-site molecules reconstructed
// from position + orientation; the dump carries centres only).
//
// ⚠ LMOL type discipline (2026-07-30 hunt): the dump carries the RAW MolType
// word — bit 15 is mech's reaction-parity "bit A" on tracked payloads, and an
// unmasked compare made every front payload invisible to these tools (two
// false failure diagnoses shipped on that). EVERY dump consumer in this file
// masks `& 0x7FFF`.
// ---------------------------------------------------------------------------
const char* g_snap_prefix = nullptr;

void write_scene_svg(const std::string& path, double view_cx, double view_cy, double half)
{
	const std::string mp = harness::out_path("engine_snap.lmol");
	cudaDeviceSynchronize();
	LmolDump d;
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return;

	const double S = 6.0;                         // px per angstrom
	const int W = static_cast<int>(2.0 * half * S);
	FILE* f = std::fopen(path.c_str(), "w");
	if (f == nullptr) return;
	std::fprintf(f, "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %d %d'>\n", W, W);
	std::fprintf(f, "<rect width='%d' height='%d' fill='#FBF6EC'/>\n", W, W);

	auto put = [&](double wx, double wy, double r, const char* fill) {
		const double u = (wx - (view_cx - half)) * S;
		const double v = ((view_cy + half) - wy) * S;
		if (u < -30.0 || u > W + 30.0 || v < -30.0 || v > W + 30.0) return;
		std::fprintf(f, "<circle cx='%.1f' cy='%.1f' r='%.1f' fill='%s' stroke='#00000022'/>\n",
			u, v, r * S, fill);
	};

	const double ap = engine_build::piston_lattice_a();

	for (const auto& dom : d.domains) {
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
			const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
			const double th = static_cast<double>(dom.orient_raw[i])
			                * (6.283185307179586 / 4294967296.0);
			const double ct = std::cos(th), st = std::sin(th);
			switch ((dom.type[i] & 0x7FFF)) {
			case engine_build::TYPE_PART:
				put(wx, wy, 0.5 * engine_build::PART_SIGMA, "#8FBF7F");
				break;
			case engine_build::TYPE_PART_TRI: {
				const double aw = engine_build::lattice_a();
				for (int k = 0; k < 3; ++k) {
					const double lx = engine_build::TRI_X[k] * aw;
					const double ly = engine_build::TRI_Y[k] * aw;
					put(wx + lx * ct - ly * st, wy + lx * st + ly * ct,
					    0.5 * engine_build::PART_SIGMA, "#8FBF7F");
				}
				break;
			}
			case engine_build::TYPE_NAIL_PLUG: {
				const double aw = engine_build::lattice_a();
				for (int k = 0; k < 12; ++k) {
					const double lx = (engine_build::PLUG_XC[k] - engine_build::PLUG_CXU)
					                * engine_build::COMB_DX * aw;
					const double ly = (engine_build::PLUG_YR[k] - engine_build::PLUG_CY) * aw;
					put(wx + lx * ct - ly * st, wy + lx * st + ly * ct,
					    0.5 * engine_build::PART_SIGMA, "#45403A");
				}
				break;
			}
			case engine_build::TYPE_GAS:
				put(wx, wy, 0.5 * engine_build::GAS_SIGMA, "#F1655A");
				break;
			case engine_build::TYPE_PIN_SPLINE:
				for (int k = 0; k < 6; ++k) {
					const double t = th + k * 1.0471975511965976;
					put(wx + engine_build::lattice_a() * std::cos(t),
					    wy + engine_build::lattice_a() * std::sin(t),
					    0.5 * engine_build::PART_SIGMA, "#45403A");
				}
				put(wx, wy, 0.5 * engine_build::PART_SIGMA, "#45403A");   // filled centre
				break;
			case engine_build::TYPE_PISTON_HEXH: {
				// Colour per BLOCK (hash of its centre) so the tiling reads
				// like the owner's hex map — neighbours in different colours.
				static const char* PAL[5] =
					{ "#0E9AC4", "#2F7D4F", "#7A5EA8", "#C77D2E", "#B5486B" };
				unsigned hh = static_cast<unsigned>(llround(wx * 4.0)) * 2654435761u
				            ^ static_cast<unsigned>(llround(wy * 4.0)) * 2246822519u;
				hh ^= hh >> 13; hh *= 3266489917u; hh ^= hh >> 16;
				const char* fill = PAL[hh % 5u];
				for (int k = 0; k < 10; ++k) {
					const double lx = (engine_build::HEXH_XC[k] * engine_build::COMB_DX
					                   - engine_build::HEXH_CX) * ap;
					const double ly = (engine_build::HEXH_YR[k] - engine_build::HEXH_CY) * ap;
					put(wx + lx * ct - ly * st, wy + lx * st + ly * ct,
					    0.5 * engine_build::piston_sigma(), fill);
				}
				break;
			}
			case engine_build::TYPE_PISTON_TRI: {
				static const char* PAL[5] =
					{ "#0E9AC4", "#2F7D4F", "#7A5EA8", "#C77D2E", "#B5486B" };
				unsigned hh = static_cast<unsigned>(llround(wx * 4.0)) * 2654435761u
				            ^ static_cast<unsigned>(llround(wy * 4.0)) * 2246822519u;
				hh ^= hh >> 13; hh *= 3266489917u; hh ^= hh >> 16;
				const char* fill = PAL[hh % 5u];
				for (int k = 0; k < 3; ++k) {
					const double lx = engine_build::TRI_X[k] * ap;
					const double ly = engine_build::TRI_Y[k] * ap;
					put(wx + lx * ct - ly * st, wy + lx * st + ly * ct,
					    0.5 * engine_build::piston_sigma(), fill);
				}
				break;
			}
			default:
				put(wx, wy, 0.5 * engine_build::piston_sigma(), "#0E9AC4");
				break;
			}
		}
	}
	std::fprintf(f, "</svg>\n");
	std::fclose(f);
	std::printf("  [snap] %s\n", path.c_str());
}

// One leg: `with_gas` = charged bore, otherwise an empty one (the control).
// Returns the piston's net travel (positive = it went UP).
double piston_leg(bool with_gas, double gas_speed, int updates, const char* tag,
                  double* out_tilt = nullptr, int* out_blowby = nullptr,
                  double* out_bend = nullptr)
{
	engine_build::Cylinder probe;
	probe.bore = PISTON_BORE; probe.height = CYL_HEIGHT; probe.wall = 7;
	const double face_d = engine_build::cylinder_wall_face_distance(probe);

	// A monolith's sites go wherever we place them, so its width is exact and
	// sigma is free — keep the incommensurate ratio. Every LATTICE form (slab,
	// H masonry — both span 12 columns) has sigma SOLVED for its column count.
	// Row-form spans: rod-4 keeps its offset rows inset (span = n-1 pitches);
	// hex-H's span comes from its own dense-tiling layout (pure integers, so it
	// is known before sigma is).
	const engine_build::HexHLayout hexh =
		engine_build::hexh_layout(PISTON_COLS + 1, (PISTON_ROWS <= 6) ? 10 : PISTON_ROWS,
		                          /*reinforce_edges*/true);
	// Owner 2026-07-29: sigma is FIXED (4.45), not solved from the bore — the
	// fit is chosen by integer geometry instead (see PISTON_BORE). The solved-
	// fit helpers stay for the multi-site study forms.
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	// Piston ATOM mass by form: lattice forms (slab, H masonry) use the wall
	// material's 12 — their mass comes from their many sites. The monolith has
	// only 12-16 sites for a whole piston, so its atoms carry 96 to weigh the
	// same as the slab it replaces. Leaving 96 on a lattice form makes the
	// piston 5x heavier than the charge can hold — measured: an H-12 plate at
	// 5760 sank tilting instead of riding.
	engine_build::piston_atom_mass_ref() = (PISTON_FORM == 1) ? 96.0 : 12.0;

	// The monolith TYPE exists in the catalog whichever form is under test, so
	// its width must respect the site-radius budget even when the bore is too
	// wide for it to be USED (the validator checks every declared type).
	const double mono_budget = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const double mono_w = std::fmin(engine_build::mono_piston_width(face_d), mono_budget);
	if (PISTON_FORM == 1) {
		if (!harness::check(engine_build::mono_piston_width(face_d) <= mono_budget,
			"piston: the monolith fits the catalog's site-radius budget")) {
			std::printf("  [diag] bore needs a %.2f A piston, the 12.5 A site radius allows %.2f A"
				" (skirt %.1f A) -> narrow the bore\n",
				engine_build::mono_piston_width(face_d), mono_budget,
				engine_build::MONO_SKIRT_DEPTH);
			return 0.0;
		}
	}

	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0, BUILD_EPS_B,
	                                                       BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "piston: catalog accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] catalog rejected: %s\n", err);
		return 0.0;
	}

	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = PISTON_GRAV;   // -0.5 default: weight to push back
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "piston: world initialized")) return 0.0;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "piston: zone up")) {
		SimAPI_Shutdown();
		return 0.0;
	}

	engine_build::Cylinder cyl;
	cyl.cx = PISTON_CX; cyl.cy = PISTON_CY;
	cyl.bore = PISTON_BORE; cyl.height = CYL_HEIGHT; cyl.wall = 7;

	// Single-site body again (owner 2026-07-29); ring-6 nails in 7-node
	// pockets, {X,Y} anchored, free THETA (self-seating).
	cyl.pockets = engine_build::cylinder_wall_pockets(cyl);
	const engine_build::SpawnOutcome shell = engine_build::spawn_cylinder(cyl);
	int nails = 0;
	for (const engine_build::Pocket& k : cyl.pockets) {
		if (engine_build::add_pin(k.x, k.y, engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		                          engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0) > 0) ++nails;
	}

	// Charge first, piston on top of it.
	const engine_build::Rect bore = engine_build::cylinder_bore_rect(cyl, 0.7);
	const double a = engine_build::lattice_a();
	const double charge_top = bore.y0 + 0.42 * (bore.y1 - bore.y0);
	engine_build::SpawnOutcome gas;
	if (with_gas) {
		// GHOST CLEARANCE (owner diagnosis 2026-07-29): a non-bonded batch is
		// born with intro-λ 2^-33 doubling per update — ~26 updates of near-
		// zero interaction, ~8-10 A of free flight at v=30. Molecules touching
		// a lattice during the ramp MATERIALIZE INSIDE it: every "penetration"
		// we chased was this. The thermostat variant (cold spawn + warm-up
		// zone) is blocked — zones stamp whole domain cells and would rescale
		// the SOLIDS too (T ~ 10800 vs the 1500 melt window). So the charge
		// keeps its velocities but spawns INSET from every lattice by more
		// than a ghost can travel before maturity.
		const double ghost_inset = 11.0;
		const engine_build::Rect charge{ bore.x0 + ghost_inset, bore.y0 + ghost_inset,
		                                 bore.x1 - ghost_inset, charge_top - ghost_inset };
		gas = engine_build::spawn_gas(charge, engine_build::GAS_PITCH * engine_build::GAS_SIGMA, gas_speed, 11u);
	}

	// Piston centre height: clear of the charge by the plate's own bottom
	// extent PLUS a margin (owner 2026-07-28: the gas was spawning right on
	// the piston's bottom sites — the old +2a measured to the plate CENTRE
	// and forgot the plate has a lower half).
	const double ap_now = engine_build::piston_lattice_a();
	double bottom_ext = 0.0;
	switch (PISTON_FORM) {
	case 1:  bottom_ext = engine_build::MONO_SKIRT_DEPTH; break;
	case 4:  bottom_ext = 0.5 * ((PISTON_ROWS <= 6 ? 8 : PISTON_ROWS)) * ap_now
	                       * engine_build::COMB_DX; break;
	case 5:  bottom_ext = 0.5 * (hexh.max_y - hexh.min_y) * ap_now; break;
	case 6:  bottom_ext = 0.5 * ((PISTON_ROWS <= 6 ? 8 : PISTON_ROWS)) * ap_now; break;
	default: bottom_ext = 0.5 * engine_build::patch_height(ap_now, PISTON_ROWS); break;
	}
	const double piston_y = charge_top + 3.5 + bottom_ext;
	engine_build::PistonBuild pist;
	const char* form_name = "slab";
	if (PISTON_FORM == 1) {
		pist.spawn = engine_build::spawn_piston_mono(cyl.cx, piston_y);
		pist.cols = engine_build::MONO_CROWN_SITES;
		pist.rows = 1;
		pist.width = mono_w;
		pist.gap = 0.5 * (face_d - mono_w);
		form_name = "MONOLITH";
	} else if (PISTON_FORM == 2 || PISTON_FORM == 3) {
		const int type = (PISTON_FORM == 2) ? engine_build::TYPE_PISTON_H12
		                                    : engine_build::TYPE_PISTON_H8;
		// 12 columns = 3 blocks per even belt. Belt count: PISTON_ROWS doubles
		// as the belt knob when it is small (<= 6); otherwise defaults sized to
		// ~the slab's 8 rows.
		const int belts = (PISTON_ROWS <= 6) ? PISTON_ROWS
		                : ((PISTON_FORM == 2) ? 2 : 4);
		const engine_build::HPlateBuild hp = engine_build::spawn_h_plate(
			cyl.cx, piston_y, /*band_blocks*/3, belts, type);
		pist.spawn = hp.spawn;
		pist.cols = PISTON_COLS;
		pist.rows = belts;
		pist.width = hp.width;
		pist.gap = 0.5 * (face_d - hp.width);
		form_name = (PISTON_FORM == 2) ? "H-12 masonry" : "H-8 masonry";
	} else if (PISTON_FORM == 4) {
		const int rows = (PISTON_ROWS <= 6) ? 8 : PISTON_ROWS;
		pist.spawn = engine_build::spawn_rod_plate(cyl.cx, piston_y, PISTON_COLS, rows);
		pist.cols = PISTON_COLS;
		pist.rows = rows;
		pist.width = (PISTON_COLS - 1) * engine_build::piston_lattice_a();
		pist.gap = 0.5 * (face_d - pist.width);
		form_name = "rod-4 brickwork";
	} else if (PISTON_FORM == 5) {
		pist.spawn = engine_build::spawn_hexh_plate(cyl.cx, piston_y, hexh);
		pist.cols = engine_build::hexh_span_cols(hexh);
		pist.rows = hexh.rows;
		pist.width = (engine_build::hexh_span_cols(hexh) - 1)
		           * engine_build::COMB_DX * engine_build::piston_lattice_a();
		pist.gap = 0.5 * (face_d - pist.width);
		form_name = "hex-H dense tiling (rot 90)";
	} else if (PISTON_FORM == 6) {
		const int rows = (PISTON_ROWS <= 6) ? 8 : PISTON_ROWS;
		pist.spawn = engine_build::spawn_tri_plate(cyl.cx, piston_y, PISTON_COLS, rows);
		pist.cols = PISTON_COLS;
		pist.rows = rows;
		pist.width = engine_build::patch_width(engine_build::piston_lattice_a(), PISTON_COLS);
		pist.gap = 0.5 * (face_d - pist.width);
		form_name = "tri-3 bands";
	} else {
		pist = engine_build::spawn_piston(cyl.cx, piston_y, face_d, PISTON_COLS,
		                                  PISTON_ROWS, engine_build::TYPE_PISTON);
	}

	// The pair equilibrium this fit was solved against — printed so the gap can
	// be read as "equilibrium + X", the only comparison that means anything.
	const double r_eq_pair = engine_geom::R_EQ_FACTOR
		* 0.5 * (engine_build::PART_SIGMA + engine_build::piston_sigma());

	run_updates(4);
	const PistonState start = measure_piston(cyl.cx, piston_y);
	std::printf("  %-8s cyl %4d  piston %s (%d units, %.2f A wide)  gas %3d  nails %d\n",
		tag, shell.accepted, form_name, pist.spawn.accepted, pist.width,
		gas.accepted, nails);
	std::printf("            wall-face span %.2f A  gap/side %.3f A  pair equilibrium %.3f A"
		"  (excess %+.3f)  sigma_piston %.4f\n",
		face_d, pist.gap, r_eq_pair, pist.gap - r_eq_pair, engine_build::piston_sigma());
	std::printf("            %8s %9s %9s %8s %8s %8s %7s\n",
		"update", "piston y", "travel", "tilt-deg", "shape", "gas up", "bonds");
	std::printf("            %8d %9.3f %9.3f %8.2f %8.2f %8d %7lld\n",
		0, start.y, 0.0, start.tilt_deg, 1.0, start.gas_above, start.halves / 2);
	if (g_snap_prefix != nullptr && with_gas) {
		write_scene_svg(std::string(g_snap_prefix) + "_t0.svg", PISTON_CX, PISTON_CY, 115.0);
	}

	// Where the guide ends: above this the piston is out of the bore and any
	// tilt it develops is free-body tumbling, not a fit measurement. Vertical
	// comb: rows run at the FULL pitch a (the 0.866 factor is the COLUMN pitch
	// — using it here under-reported the wall top by 10 A).
	const double cyl_top = cyl.cy + 0.5 * engine_build::patch_height(a, cyl.height);

	PistonState last = start;
	// One slice (= one table row and one filmstrip frame) per 100 updates
	// (owner 2026-07-29).
	const int slices = (updates >= 100) ? updates / 100 : 1;
	bool escaped = false;
	double tilt_max = 0.0, bend_max = 0.0;
	for (int k = 1; k <= slices; ++k) {
		run_updates(updates / slices);
		last = measure_piston(cyl.cx, last.y);
		if (!last.ok) break;
		if (last.y > cyl_top) escaped = true;
		// Filmstrip (owner 2026-07-29: the end frame is AFTER the slam into
		// the cushion — embedments must be judged on pre-impact frames).
		if (g_snap_prefix != nullptr && with_gas) {
			char nm[64];
			std::snprintf(nm, sizeof(nm), "_t%d.svg", k * (updates / slices));
			write_scene_svg(std::string(g_snap_prefix) + nm, PISTON_CX, PISTON_CY, 115.0);
		}
		if (std::fabs(last.tilt_deg) > tilt_max) tilt_max = std::fabs(last.tilt_deg);
		// The raw residual RMS is dominated by the piston's OWN thickness, so
		// report it relative to its as-built value: 1.00 = rigid, >1 = the slab
		// is being kneaded out of shape.
		const double bend_rel = (start.bend > 1e-9) ? last.bend / start.bend : 0.0;
		if (bend_rel > bend_max) bend_max = bend_rel;
		std::printf("            %8d %9.3f %9.3f %8.2f %8.2f %8d %7lld%s\n",
			k * (updates / slices), last.y, last.y - start.y, last.tilt_deg, bend_rel,
			last.gas_above, last.halves / 2, escaped ? "  <-- OUT OF BORE" : "");
	}

	if (g_snap_prefix != nullptr && with_gas) {
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_scene_svg(std::string(g_snap_prefix) + nm, PISTON_CX, PISTON_CY, 115.0);
	}

	double travel = 0.0;
	if (start.ok && last.ok) travel = last.y - start.y;
	harness::check(last.piston_n == pist.spawn.accepted,
		"piston: the piston is intact (no molecule lost)");
	harness::check(!escaped, "piston: the stroke stays inside the bore (tilt stays measurable)");
	if (out_tilt != nullptr) *out_tilt = tilt_max;
	if (out_bend != nullptr) *out_bend = bend_max;
	if (out_blowby != nullptr) *out_blowby = last.gas_above;
	SimAPI_Shutdown();
	return travel;
}

void section_piston(double gas_speed, int updates)
{
	harness::section("piston: does it ride, stay square and hold the charge (Э3)");
	std::printf("  bore %d cols, piston %d cols x %d rows, wall 12, g = -0.5, gas v = %.1f\n",
		PISTON_BORE, PISTON_COLS, PISTON_ROWS, gas_speed);
	std::printf("  lattice: VERTICAL comb (smooth bore walls); clearance solved to the "
		"pair equilibrium\n");

	double tilt_charged = 0.0, bend_charged = 0.0;
	int blowby = 0;
	const double lifted = piston_leg(true,  gas_speed, updates, "charged",
	                                 &tilt_charged, &blowby, &bend_charged);
	const double sank   = piston_leg(false, gas_speed, updates, "empty");

	// What the clearance geometrically ALLOWS: the piston can only rock until a
	// corner touches, i.e. atan(2*play / skirt height). Comparing the measured
	// tilt against this says whether we are seeing rocking or something else.
	const double skirt = (PISTON_FORM == 1)
		? engine_build::MONO_SKIRT_DEPTH
		: engine_build::patch_height(engine_build::piston_lattice_a(), PISTON_ROWS);
	// The fit is solved to equilibrium, so "play" is what the WCA core yields
	// under load rather than a machined gap — half an angstrom is the honest
	// order of magnitude for this material.
	const double tilt_allowed = std::atan(2.0 * 0.5 / skirt) * 180.0 / 3.14159265358979324;

	std::printf("\n  charged travel %+.3f A (peak tilt %.2f deg, peak shape x%.2f, blow-by %d)"
		"   empty travel %+.3f A\n", lifted, tilt_charged, bend_charged, blowby, sank);
	std::printf("  geometry allows ~%.2f deg of rock for a %.1f A skirt at this fit\n",
		tilt_allowed, skirt);
	harness::check(sank < 0.0, "piston: with no charge the piston SINKS (the bore is not gripping it)");
	harness::check(lifted > sank, "piston: the charge holds the piston higher than an empty bore");
	harness::check(blowby <= 8,
		"piston: blow-by past the crown stays marginal");
	// Squareness IS gated, now that it is measured properly. The clearance is
	// the only thing that can hold the angle of a free piston — the gudgeon pin
	// is a hinge and transmits force, not moment (owner 2026-07-28, correcting
	// my earlier claim) — so the bore has to do it, and the bar is the rock the
	// geometry admits, with slack for the crown flexing.
	harness::check(tilt_charged < 2.0 * tilt_allowed,
		"piston: rocking stays within what the clearance geometrically allows");
}

// ---------------------------------------------------------------------------
// Э4.1 — the joint stand (owner 2026-07-30): ONE mech pin, TWO hex-cell
// bearings around it — layer 0 the piston plate, layer 1 the rod. The rod is
// born ROTATED about the joint and at rest (a pendulum start): birth
// velocities are forbidden by the pin's intro-λ ghost phase — a moving part
// would drift ~1 A before the payload materializes and slam the seated fit.
// Gravity swings the rod; a free bearing shows as a clean swing with no bond
// loss and no pin drift, and the piston's angle is the friction telltale (the
// only torque path to it is the joint's corrugation).
// ---------------------------------------------------------------------------

struct JointState {
	int       mols[2]   = { 0, 0 };        // plate + bearing molecules per layer
	long long halves[2] = { 0, 0 };        // live bond half-records per layer
	double    pin_dx[2] = { 0.0, 0.0 };    // payload drift off the anchor
	double    pin_dy[2] = { 0.0, 0.0 };
	bool      pin_seen[2] = { false, false };
	double    rod_deg = 0.0;               // layer-1 COM angle from straight-down
	double    piston_deg = 0.0;            // layer-0 regression tilt
	bool      ok = false;
};

JointState measure_joint(double jx, double jy)
{
	JointState s;
	cudaDeviceSynchronize();
	for (int layer = 0; layer < 2; ++layer) {
		const std::string mp = harness::out_path(layer == 0 ? "joint_l0.lmol" : "joint_l1.lmol");
		const std::string bp = harness::out_path(layer == 0 ? "joint_l0.lbnd" : "joint_l1.lbnd");
		LmolDump d;
		if (!SimAPI_DebugDumpMolecules(mp.c_str(), layer) || !load_lmol_dump(mp.c_str(), d)) return s;
		LbndDump bd;
		const bool have_bonds = SimAPI_DebugDumpBonds(bp.c_str(), layer) && load_lbnd_dump(bp.c_str(), bd);
		double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
		int n = 0;
		size_t di = 0;
		for (const auto& dom : d.domains) {
			const LbndDomain* db = nullptr;
			if (have_bonds && di < bd.domains.size() && bd.domains[di].mol_count == dom.pos.size()) {
				db = &bd.domains[di];
			}
			++di;
			for (size_t i = 0; i < dom.pos.size(); ++i) {
				const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
				const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
				const int t = (dom.type[i] & 0x7FFF);
				if (t == engine_build::TYPE_PIN1) {
					s.pin_seen[layer] = true;
					s.pin_dx[layer] = wx - jx;
					s.pin_dy[layer] = wy - jy;
					continue;
				}
				if (t != engine_build::TYPE_PISTON && t != engine_build::TYPE_BEARING6) continue;
				++s.mols[layer];
				if (db != nullptr) {
					const LbndPair span = db->mol_to_sites[i];
					for (int r = 0; r < span.b; ++r) s.halves[layer] += db->partner_count[span.a + r];
				}
				if (t != engine_build::TYPE_PISTON) continue;
				sx += wx; sy += wy; sxx += wx * wx; sxy += wx * wy;
				++n;
			}
		}
		if (n > 0 && layer == 0) {
			const double Sxx = sxx - sx * sx / n;
			const double Sxy = sxy - sx * sy / n;
			if (Sxx > 1e-9) s.piston_deg = std::atan(Sxy / Sxx) * 180.0 / 3.14159265358979324;
		}
		if (n > 0 && layer == 1) {
			// 0 = hanging straight down from the pin, positive = toward +x.
			s.rod_deg = std::atan2(sx / n - jx, -(sy / n - jy)) * 180.0 / 3.14159265358979324;
		}
	}
	s.ok = true;
	return s;
}

// Both layers in ONE frame: layer 0 solid, layer 1 warm and translucent.
void write_joint_svg(const std::string& path, double view_cx, double view_cy, double half)
{
	cudaDeviceSynchronize();
	LmolDump d[2];
	const std::string m0 = harness::out_path("joint_snap0.lmol");
	const std::string m1 = harness::out_path("joint_snap1.lmol");
	if (!SimAPI_DebugDumpMolecules(m0.c_str(), 0) || !load_lmol_dump(m0.c_str(), d[0])) return;
	// Layer 1 is OPTIONAL: one-layer stands (spring) film through the same
	// renderer — a missing back layer just draws nothing there.
	if (!SimAPI_DebugDumpMolecules(m1.c_str(), 1) || !load_lmol_dump(m1.c_str(), d[1])) {
		d[1] = LmolDump{};
	}

	const double S = 6.0;
	const int W = static_cast<int>(2.0 * half * S);
	FILE* f = std::fopen(path.c_str(), "w");
	if (f == nullptr) return;
	std::fprintf(f, "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %d %d'>\n", W, W);
	std::fprintf(f, "<rect width='%d' height='%d' fill='#FBF6EC'/>\n", W, W);

	auto put = [&](double wx, double wy, double r, const char* fill, double opacity) {
		const double u = (wx - (view_cx - half)) * S;
		const double v = ((view_cy + half) - wy) * S;
		if (u < -30.0 || u > W + 30.0 || v < -30.0 || v > W + 30.0) return;
		std::fprintf(f, "<circle cx='%.1f' cy='%.1f' r='%.1f' fill='%s' fill-opacity='%.2f' stroke='#00000022'/>\n",
			u, v, r * S, fill, opacity);
	};

	const double ap = engine_build::piston_lattice_a();
	const double rr = 0.5 * engine_build::piston_sigma();
	for (int layer = 0; layer < 2; ++layer) {
		const double op = (layer == 0) ? 1.0 : 0.72;
		const char* c_plate   = (layer == 0) ? "#0E9AC4" : "#C77D2E";
		const char* c_bearing = (layer == 0) ? "#2F7D4F" : "#7A5EA8";
		for (const auto& dom : d[layer].domains) {
			for (size_t i = 0; i < dom.pos.size(); ++i) {
				const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
				const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
				const double th = static_cast<double>(dom.orient_raw[i])
				                * (6.283185307179586 / 4294967296.0);
				switch ((dom.type[i] & 0x7FFF)) {
				case engine_build::TYPE_PART:
					put(wx, wy, 0.5 * engine_build::PART_SIGMA, "#8FBF7F", op);
					break;
				case engine_build::TYPE_GAS:
					put(wx, wy, 0.5 * engine_build::GAS_SIGMA, "#F1655A", op);
					break;
				case engine_build::TYPE_PIN_SPLINE:
					for (int k = 0; k < 6; ++k) {
						const double t = th + k * 1.0471975511965976;
						put(wx + engine_build::lattice_a() * std::cos(t),
						    wy + engine_build::lattice_a() * std::sin(t),
						    0.5 * engine_build::PART_SIGMA, "#45403A", op);
					}
					put(wx, wy, 0.5 * engine_build::PART_SIGMA, "#45403A", op);
					break;
				case engine_build::TYPE_SPRING:
					put(wx, wy, rr, "#C079C9", op);
					break;
				case engine_build::TYPE_LOAD:
					put(wx, wy, rr, "#C77D2E", op);
					break;
				case engine_build::TYPE_SPRING_NAIL:
					for (int k = 0; k < 6; ++k) {
						const double t = th + k * 1.0471975511965976;
						put(wx + ap * std::cos(t), wy + ap * std::sin(t), rr, "#6B4E71", op);
					}
					put(wx, wy, rr, "#6B4E71", op);
					break;
				case engine_build::TYPE_SPRING_NAIL3:
					put(wx - ap * std::cos(th), wy - ap * std::sin(th), rr, "#6B4E71", op);
					put(wx, wy, rr, "#6B4E71", op);
					put(wx + ap * std::cos(th), wy + ap * std::sin(th), rr, "#6B4E71", op);
					break;
				case engine_build::TYPE_SPRING_NAIL4:
					for (int k = 0; k < 4; ++k) {
						const double o = (k - 1.5) * ap;
						put(wx + o * std::cos(th), wy + o * std::sin(th), rr, "#6B4E71", op);
					}
					break;
				case engine_build::TYPE_LOAD_BAR3:
					put(wx - ap * std::cos(th), wy - ap * std::sin(th), rr, "#C77D2E", op);
					put(wx, wy, rr, "#C77D2E", op);
					put(wx + ap * std::cos(th), wy + ap * std::sin(th), rr, "#C77D2E", op);
					break;
				case engine_build::TYPE_LOAD_BAR4:
					for (int k = 0; k < 4; ++k) {
						const double o = (k - 1.5) * ap;
						put(wx + o * std::cos(th), wy + o * std::sin(th), rr, "#C77D2E", op);
					}
					break;
				case engine_build::TYPE_LOAD_BAR2:
					put(wx - 0.5 * ap * std::cos(th), wy - 0.5 * ap * std::sin(th), rr, "#C77D2E", op);
					put(wx + 0.5 * ap * std::cos(th), wy + 0.5 * ap * std::sin(th), rr, "#C77D2E", op);
					break;
				case engine_build::TYPE_CAM_HUB:
					for (const auto& c : engine_build::CAM_HUB_CELLS) {
						const double sx = engine_build::COMB_DX * ap * c[0];
						const double sy = 0.5 * ap * c[1];
						put(wx + sx * std::cos(th) - sy * std::sin(th),
						    wy + sx * std::sin(th) + sy * std::cos(th), rr, "#2F5D34", op);
					}
					break;
				case engine_build::TYPE_CAM_NOSE_A:
				case engine_build::TYPE_CAM_NOSE_B:
				case engine_build::TYPE_CAM_NOSE_C: {
					const int t_now = dom.type[i] & 0x7FFF;
					const int (*nc)[2] = engine_build::CAM_NOSE_A_CELLS;
					int nn = 3;
					double ou = engine_build::CAM_NOSE_A_OU, ok = engine_build::CAM_NOSE_A_OK;
					if (t_now == engine_build::TYPE_CAM_NOSE_B) {
						nc = engine_build::CAM_NOSE_B_CELLS; nn = 7;
						ou = engine_build::CAM_NOSE_B_OU; ok = engine_build::CAM_NOSE_B_OK;
					} else if (t_now == engine_build::TYPE_CAM_NOSE_C) {
						nc = engine_build::CAM_NOSE_C_CELLS; nn = 6;
						ou = engine_build::CAM_NOSE_C_OU; ok = engine_build::CAM_NOSE_C_OK;
					}
					const double ox = engine_build::COMB_DX * ap * ou;
					const double oy = 0.5 * ap * ok;
					for (int kk = 0; kk < nn; ++kk) {
						const double sx = engine_build::COMB_DX * ap * nc[kk][0] - ox;
						const double sy = 0.5 * ap * nc[kk][1] - oy;
						put(wx + sx * std::cos(th) - sy * std::sin(th),
						    wy + sx * std::sin(th) + sy * std::cos(th), rr, "#2F5D34", op);
					}
					break;
				}
				case engine_build::TYPE_PLUNGER_CAP: {
					const double sx[5] = { 0.0, -engine_build::COMB_DX * ap, engine_build::COMB_DX * ap,
					                       -2.0 * engine_build::COMB_DX * ap, 2.0 * engine_build::COMB_DX * ap };
					const double sy[5] = { 0.0, -0.5 * ap, -0.5 * ap, -ap, -ap };
					for (int k = 0; k < 5; ++k) {
						put(wx + sx[k] * std::cos(th) - sy[k] * std::sin(th),
						    wy + sx[k] * std::sin(th) + sy[k] * std::cos(th), rr, "#A8CF8E", op);
					}
					break;
				}
				case engine_build::TYPE_SPRING_CORE:
					put(wx, wy, 0.5 * 2.556, "#E86FA8", op);
					break;
				case engine_build::TYPE_PISTON:
					put(wx, wy, rr, c_plate, op);
					break;
				case engine_build::TYPE_BEARING6:
					for (int k = 0; k < 6; ++k) {
						const double t = th + (30.0 + 60.0 * k) * 3.14159265358979324 / 180.0;
						put(wx + ap * std::cos(t), wy + ap * std::sin(t), rr, c_bearing, op);
					}
					break;
				case engine_build::TYPE_PIN1:
					put(wx, wy, rr, "#E8833A", (layer == 0) ? 1.0 : 0.55);
					break;
				default:
					put(wx, wy, rr, c_plate, op);
					break;
				}
			}
		}
	}
	std::fprintf(f, "</svg>\n");
	std::fclose(f);
	std::printf("  [snap] %s\n", path.c_str());
}

void section_joint(double tilt0_deg, int updates, float grav, int rod_rows)
{
	harness::section("joint: hex-cell bearing + single-site pin, two layers (Э4.1)");
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	// The monolith study form is validated even when unused — cap its width to
	// the site-radius budget (the piston_leg precedent).
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "joint: catalog accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] catalog rejected: %s\n", err);
		return;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = grav;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;   // a pin seated at 1.12 sigma is INSIDE the
	                                // birth window — formation would weld the joint
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, /*simulateTwoLayers*/1, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "joint: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "joint: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	// Layer 0: the piston plate, 13 x 4, joint cell at (6, 2) — the horizontal
	// centre column, so the plate hangs near-level on its pin.
	const engine_build::JointPlate piston = engine_build::spawn_plate_with_joint(
		75.0, 96.0, 13, 4, 6, 2, /*layer*/0);
	const double jx = piston.joint.x, jy = piston.joint.y;

	// Layer 1: the rod — 3 columns x rod_rows, joint cell at the top, centre
	// solved so its node lands on the SAME world node.
	const double ap = engine_build::piston_lattice_a();
	const int rc_i = 1, rc_j = rod_rows - 2;
	const engine_geom::Vec2 rn = engine_build::lattice_node(ap, rc_i, rc_j);
	const double rcx = jx + 0.5 * engine_build::patch_width(ap, 3) - rn.x;
	const double rcy = jy + 0.5 * engine_build::patch_height(ap, rod_rows) - rn.y;
	const double tilt0 = tilt0_deg * 3.14159265358979324 / 180.0;
	const engine_build::JointPlate rod = engine_build::spawn_plate_with_joint(
		rcx, rcy, 3, rod_rows, rc_i, rc_j, /*layer*/1, tilt0);

	harness::check(piston.spawn.ok(), "joint: piston batch accepted atomically");
	harness::check(rod.spawn.ok(), "joint: rod batch accepted atomically");
	harness::check(std::fabs(rod.joint.x - jx) + std::fabs(rod.joint.y - jy) < 1e-9,
		"joint: both bearings share one world node");

	// The pin: {X,Y} anchored for the stand (the real wrist pin will be mask
	// 0); payload Pin1 on BOTH layers = the v1 twin pair.
	const int pin_id = engine_build::add_pin(jx, jy,
		engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	harness::check(pin_id > 0, "joint: pin body created");

	// The pin payload is a TRACKED molecule; the canonical truth about its
	// existence and pose is the mech telemetry snapshot, not the dump.
	double pin_dx = 0.0, pin_dy = 0.0;
	auto pin_alive = [&]() {
		MechObjectInfo info[8]{};
		const int n = SimAPI_GetMechObjects(info, 8);
		for (int i = 0; i < n; ++i) {
			if (info[i].id == pin_id && info[i].state == 1u) {
				pin_dx = info[i].worldX - jx;
				pin_dy = info[i].worldY - jy;
				return true;
			}
		}
		return false;
	};

	run_updates(4);
	const JointState st0 = measure_joint(jx, jy);
	bool alive = pin_alive();
	std::printf("  piston %d+1 mols (13x4, cell 6,2)   rod %d+1 mols (3x%d, cell %d,%d)   pin id %d at (%.2f, %.2f)\n",
		piston.plate_mols, rod.plate_mols, rod_rows, rc_i, rc_j, pin_id, jx, jy);
	std::printf("  tilt0 %.0f deg, g %.2f, %d updates; pin matures ~33 updates (intro-lambda)\n",
		tilt0_deg, grav, updates);
	std::printf("  %8s %9s %9s %8s %8s %6s %6s\n",
		"update", "rod-deg", "pist-deg", "pin dx", "pin dy", "bonds0", "bonds1");
	auto print_row = [&](int upd, const JointState& st) {
		std::printf("  %8d %9.2f %9.2f %8.3f %8.3f %6lld %6lld\n",
			upd, st.rod_deg, st.piston_deg, pin_dx, pin_dy,
			st.halves[0] / 2, st.halves[1] / 2);
	};
	print_row(4, st0);
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_t0.svg", 75.0, 80.0, 75.0);
	}

	const int slices = (updates >= 100) ? updates / 100 : 1;
	JointState last = st0;
	double dev_max = 0.0;
	for (int k = 1; k <= slices; ++k) {
		run_updates(updates / slices);
		last = measure_joint(jx, jy);
		if (!last.ok) break;
		alive = pin_alive();
		const double dev = std::fabs(last.rod_deg - st0.rod_deg);
		if (dev > dev_max) dev_max = dev;
		print_row(k * (updates / slices), last);
		if (g_snap_prefix != nullptr) {
			char nm[64];
			std::snprintf(nm, sizeof(nm), "_t%d.svg", k * (updates / slices));
			write_joint_svg(std::string(g_snap_prefix) + nm, 75.0, 80.0, 75.0);
		}
	}

	harness::check(last.mols[0] == st0.mols[0] && last.mols[1] == st0.mols[1],
		"joint: no molecule lost on either layer");
	harness::check(last.halves[0] == st0.halves[0] && last.halves[1] == st0.halves[1],
		"joint: every weld survived on both layers");
	harness::check(alive, "joint: the pin body is alive (telemetry)");
	harness::check(std::fabs(pin_dx) < 0.2 && std::fabs(pin_dy) < 0.2,
		"joint: the pin stays on its anchor");
	harness::check(dev_max > 20.0,
		"joint: the rod actually swings (the bearing is free, not stuck)");
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// Э4.2 — the crank stand (owner 2026-07-30): the crankshaft is a ROUND BONDED
// DISC of piston material (a single rotating molecule is a dead end — the
// 2-chunk / 12.5 A site-radius cap), with TWO hex joint cells: the main axis
// at the centre ({X,Y}-anchored — it holds the crank in space; torque
// deliberately does NOT pass a smooth pin, the drive question is deferred),
// and the crank pin 3 nodes up the column (r = 3a = 14.99 A -> throw 29.97 A),
// a FREE mech pin held physically by the two bearings — disc side on layer 0,
// rod side on layer 1.
// ---------------------------------------------------------------------------

void section_crank(int updates, float grav, int rod_rows)
{
	harness::section("crank: bonded disc, two joints, rod on layer B (Э4.2)");
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "crank: catalog accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] catalog rejected: %s\n", err);
		return;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = grav;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, /*simulateTwoLayers*/1, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "crank: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "crank: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	// The disc, layer 0: centre (75, 90); cell 0 = the main axis, cell 1 = the
	// crank pin, 3 nodes up the same column.
	const int ci[2] = { 0, 0 }, cj[2] = { 0, 3 };
	const engine_build::DiscBuild disc = engine_build::spawn_disc_with_joints(
		75.0, 90.0, 25.2, ci, cj, 2, /*layer*/0);
	harness::check(disc.spawn.ok(), "crank: disc batch accepted atomically");
	const double ax = disc.joints[0].x, ay = disc.joints[0].y;
	const double cpx = disc.joints[1].x, cpy = disc.joints[1].y;

	// The rod, layer 1: 3 x rod_rows, its joint cell at the top, node solved
	// onto the crank pin node; hangs straight down (through the disc — other
	// layer, no contact except the pin).
	const double ap = engine_build::piston_lattice_a();
	const int rc_i = 1, rc_j = rod_rows - 2;
	const engine_geom::Vec2 rn = engine_build::lattice_node(ap, rc_i, rc_j);
	const double rcx = cpx + 0.5 * engine_build::patch_width(ap, 3) - rn.x;
	const double rcy = cpy + 0.5 * engine_build::patch_height(ap, rod_rows) - rn.y;
	const engine_build::JointPlate rod = engine_build::spawn_plate_with_joint(
		rcx, rcy, 3, rod_rows, rc_i, rc_j, /*layer*/1);
	harness::check(rod.spawn.ok(), "crank: rod batch accepted atomically");
	harness::check(std::fabs(rod.joint.x - cpx) + std::fabs(rod.joint.y - cpy) < 1e-9,
		"crank: the rod bearing sits on the crank pin node");

	// Main axis: {X,Y} anchored, payload on layer 0 only. Crank pin: FREE
	// (mask 0), twin payloads — held by the two bearings, nothing else.
	const int axis_id = engine_build::add_pin(ax, ay,
		engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		engine_build::TYPE_PIN1, -1, 0.0f);
	harness::check(axis_id > 0, "crank: main axis body created");
	const int pin_id = engine_build::add_pin(cpx, cpy, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	harness::check(pin_id > 0, "crank: crank pin body created");

	run_updates(4);
	std::printf("  disc %d+2 mols (R 25.2 A)   rod %d+1 (3x%d)   axis id %d (%.2f, %.2f)   pin id %d (%.2f, %.2f)\n",
		disc.disc_mols, rod.plate_mols, rod_rows, axis_id, ax, ay, pin_id, cpx, cpy);
	std::printf("  crank r %.2f A -> throw %.2f A;  g %.2f, %d updates\n",
		cpy - ay, 2.0 * (cpy - ay), grav, updates);
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_t0.svg", 75.0, 81.0, 58.0);
	}

	if (updates > 0) {
		const int slices = (updates >= 100) ? updates / 100 : 1;
		for (int k = 1; k <= slices; ++k) {
			run_updates(updates / slices);
			if (g_snap_prefix != nullptr) {
				char nm[64];
				std::snprintf(nm, sizeof(nm), "_t%d.svg", k * (updates / slices));
				write_joint_svg(std::string(g_snap_prefix) + nm, 75.0, 81.0, 58.0);
			}
		}
	}
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// Э4.3 — the FULL ASSEMBLY (owner 2026-07-30): cylinder + piston + rod +
// crank, one scene. Layer 0: the open-bottom cylinder (classic crankcase),
// the 11x4 piston with its pin cell, the crank disc below the bore. Layer 1:
// the rod with TWO cells (big end on the crank pin, small end on the piston
// pin). Mech: the main axis is {X,Y}-anchored and ONE-SIDED (payload on the
// crank layer only, typeBack -1 — the rod sweeps over that spot on layer B
// and must meet nothing there, owner 2026-07-30); the crank pin and the
// piston pin are FREE twin pairs — the only couplings between the layers.
// Bore 13 <-> piston 11 cols: the odd column count puts the pin cell on the
// exact centre column (an even piston is off-centre by half a column = 2.16 A
// of one-sided squeeze in the bore); fit gap 0.22 A per side.
// ---------------------------------------------------------------------------

// wall_rows = 4 is THE standard (owner 2026-07-30: the thin-wall test — 3 and
// 4 both survive the firing with welded nails; 4 keeps a 3x stiffness margin).
void section_assembly(int updates, float grav, int wall_rows = 4, bool weld_nails = true)
{
	harness::section("assembly: cylinder + piston + rod + crank (Э4.3)");
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "assembly: catalog accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] catalog rejected: %s\n", err);
		return;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = grav;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, /*simulateTwoLayers*/1, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "assembly: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "assembly: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	const double ap = engine_build::piston_lattice_a();
	const double aw = engine_build::lattice_a();

	// The crank, layer 0: centre (75, 38); the pin cell on node (3, 1) —
	// radius 3a at 30 deg above horizontal, i.e. the crank parked 60 deg OFF
	// TDC (owner 2026-07-30: at the dead point the engine cannot start; the
	// lattice offers exact-radius nodes at every 60 deg, so parking off-TDC
	// is free). Side bonus: the piston sits mid-stroke, which is what makes
	// room for the doubled charge at the honest gas pitch.
	// (The stack sits 2 A lower than the first assembly: the stretched
	// cylinder ceiling must stay inside the 4x4 zone's skin-free rect, 187.5.)
	const int dci[2] = { 0, 3 }, dcj[2] = { 0, 1 };
	const engine_build::DiscBuild disc = engine_build::spawn_disc_with_joints(
		75.0, 38.0, 25.2, dci, dcj, 2, /*layer*/0);
	harness::check(disc.spawn.ok(), "assembly: crank disc accepted atomically");
	const double axx = disc.joints[0].x, axy = disc.joints[0].y;
	const double cpx = disc.joints[1].x, cpy = disc.joints[1].y;

	// The rod, layer 1: 5 x 18 (owner 2026-07-30, after the first firing tore
	// the 3-column rod off its bearings: a cage in a 3-wide plate spans the
	// whole width — its side shell sites sit on the body edge with HALF the
	// weld ring). Five columns + two spare rows beyond each cell ENCLOSE both
	// bearings in material on every side — full 18-weld rings, head strength
	// equal to the piston's. Joints stay 13a = 64.94 A apart: big end (2,2),
	// small end (2,15). Born TILTED about the big end so the small end lands
	// on the bore axis x = 75 (rod obliquity, sin a = crank_dx / rod_length).
	const int ROD_COLS = 5, ROD_ROWS = 18;
	const int rci[2] = { 2, 2 }, rcj[2] = { 2, ROD_ROWS - 3 };
	const double rod_len = (rcj[1] - rcj[0]) * ap;
	const double rod_tilt = std::asin((cpx - 75.0) / rod_len);
	const engine_geom::Vec2 rb = engine_build::lattice_node(ap, rci[0], rcj[0]);
	const double rcx = cpx + 0.5 * engine_build::patch_width(ap, ROD_COLS) - rb.x;
	const double rcy = cpy + 0.5 * engine_build::patch_height(ap, ROD_ROWS) - rb.y;
	const engine_build::JointPlateN rod = engine_build::spawn_plate_with_joints(
		rcx, rcy, ROD_COLS, ROD_ROWS, rci, rcj, 2, /*layer*/1, rod_tilt);
	harness::check(rod.spawn.ok(), "assembly: rod accepted atomically");
	harness::check(std::fabs(rod.joints[0].x - cpx) + std::fabs(rod.joints[0].y - cpy) < 1e-9,
		"assembly: the big end sits on the crank pin node");
	const double ppx = rod.joints[1].x, ppy = rod.joints[1].y;
	harness::check(std::fabs(ppx - 75.0) < 1e-6,
		"assembly: the small end lands on the bore axis");

	// The piston, layer 0: 11 x 4, cell (5, 2) — the exact centre column —
	// solved so the cell lands on the piston pin node.
	const engine_geom::Vec2 pn = engine_build::lattice_node(ap, 5, 2);
	const int pci[1] = { 5 }, pcj[1] = { 2 };
	const engine_build::JointPlateN pist = engine_build::spawn_plate_with_joints(
		ppx + 0.5 * engine_build::patch_width(ap, 11) - pn.x,
		ppy + 0.5 * engine_build::patch_height(ap, 4) - pn.y,
		11, 4, pci, pcj, 1, /*layer*/0);
	harness::check(pist.spawn.ok(), "assembly: piston accepted atomically");
	harness::check(std::fabs(pist.joints[0].x - ppx) + std::fabs(pist.joints[0].y - ppy) < 1e-9,
		"assembly: the piston cell sits on the piston pin node");

	// The cylinder, layer 0: bore 13, wall 7, OPEN BOTTOM, walls down to
	// y = 53 (clear of the disc edge); +5 rows of chamber over the first
	// assembly (owner 2026-07-30: the working-gas spawn needs its 12.5 A
	// ghost inset on EVERY side — the old chamber left no spawnable strip).
	engine_build::Cylinder cyl;
	cyl.cx = 75.0;
	cyl.bore = 13;
	cyl.wall = wall_rows;
	cyl.height = 31;
	cyl.open_bottom = true;
	const double cyl_bottom = 53.0;
	cyl.cy = cyl_bottom + 0.5 * engine_build::patch_height(aw, cyl.height);
	const double w_cyl = engine_build::patch_width(aw, engine_build::cylinder_cols(cyl));
	// Nail the body to the world before any dynamics: three ring-6 pairs at
	// mid-wall thickness (the Э3 pattern — {X,Y} anchors, free THETA,
	// spawn phase 90 deg for comb registration). In a THIN wall (owner
	// 2026-07-30: 3-4 rows) the pocket eats the whole thickness — the ring is
	// then WELDED into the wall (weld_nails) and carries it as a structural
	// member instead of sitting in a mechanical spline seat.
	const int nail_i[2] = { wall_rows / 2,
	                        engine_build::cylinder_cols(cyl) - 1 - wall_rows / 2 };
	const int nail_j[3] = { 5, 15, 25 };
	for (int sidx = 0; sidx < 2; ++sidx) {
		for (int jdx = 0; jdx < 3; ++jdx) {
			const engine_geom::Vec2 n = engine_build::lattice_node(aw, nail_i[sidx], nail_j[jdx]);
			cyl.pockets.push_back({ cyl.cx - 0.5 * w_cyl + n.x, cyl_bottom + n.y, 1.05 });
		}
	}
	const engine_build::SpawnOutcome shell = engine_build::spawn_cylinder(cyl);
	harness::check(shell.ok(), "assembly: cylinder accepted atomically");
	int nails = 0;
	for (const engine_build::Pocket& k : cyl.pockets) {
		if (engine_build::add_pin(k.x, k.y,
			engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
			engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0) > 0) ++nails;
	}
	harness::check(nails == 6, "assembly: all six body nails created");

	// Mech: main axis {X,Y}-anchored, ONE-SIDED (front payload only — the rod
	// sweeps over this spot on layer B); the two pins free twin pairs.
	const int axis_id = engine_build::add_pin(axx, axy,
		engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		engine_build::TYPE_PIN1, -1, 0.0f);
	const int crank_pin_id = engine_build::add_pin(cpx, cpy, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	const int piston_pin_id = engine_build::add_pin(ppx, ppy, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	harness::check(axis_id > 0 && crank_pin_id > 0 && piston_pin_id > 0,
		"assembly: all three mech bodies created");

	// Weld the nails into the wall (owner 2026-07-30, thin-wall test): the
	// payload rings must first outlive their intro-λ ghost phase (~33 upd),
	// then one-shot BondZones around each pocket weld ring<->wall over the
	// zones' 30-update lifetime — all before the charge goes in.
	if (weld_nails) {
		run_updates(40);
		int zones = 0;
		for (const engine_build::Pocket& k : cyl.pockets) {
			if (SimAPI_AddBondZone(k.x - 8.0, k.y - 8.0, k.x + 8.0, k.y + 8.0, 0) > 0) ++zones;
		}
		harness::check(zones == 6, "assembly: all six weld zones accepted");
		run_updates(35);
	}

	// The working gas, DOUBLED (owner 2026-07-30) at the UNCHANGED pitch —
	// a tighter pitch would be born inside the WCA core and pump energy in.
	// The room comes from the mid-stroke piston; the inset returns to the
	// Э3-canonical 11 A ghost clearance (12.5 was the with-margin figure).
	const double inset = 11.0;
	const double piston_top = ppy + engine_build::patch_height(ap, 4) - pn.y;
	const double ceiling_y = cyl_bottom + (cyl.height - cyl.wall) * aw;
	const double half_face = 0.5 * engine_build::cylinder_wall_face_distance(cyl);
	const engine_build::Rect charge{ 75.0 - half_face + inset, piston_top + inset,
	                                 75.0 + half_face - inset, ceiling_y - inset };
	const engine_build::SpawnOutcome gas = engine_build::spawn_gas(
		charge, engine_build::GAS_PITCH * engine_build::GAS_SIGMA, 30.0, 11u);
	harness::check(gas.ok(), "assembly: the charge accepted");

	run_updates(4);
	std::printf("  wall %d rows, nails %s\n", wall_rows, weld_nails ? "WELDED" : "loose");
	std::printf("  crank %d+2 (R 25.2, centre %.1f,%.1f)   rod %d+2 (%dx%d)   piston %d+1 (11x4)   cylinder %d\n",
		disc.disc_mols, axx, axy, rod.plate_mols, ROD_COLS, ROD_ROWS, pist.plate_mols, shell.accepted);
	std::printf("  axis id %d ONE-SIDED   crank pin id %d (%.2f, %.2f)   piston pin id %d (%.2f, %.2f)\n",
		axis_id, crank_pin_id, cpx, cpy, piston_pin_id, ppx, ppy);
	std::printf("  crank parked 60 deg off TDC, rod tilt %.2f deg, %d nails\n",
		rod_tilt * 180.0 / 3.14159265358979324, nails);
	std::printf("  throw %.2f A, rod between joints %.2f A, bore 13 <-> piston 11 (gap 0.22 A/side)\n",
		2.0 * std::hypot(cpx - axx, cpy - axy), rod_len);
	std::printf("  chamber: piston top %.1f .. ceiling %.1f (%.1f A); charge %d mols in [%.1f..%.1f]x[%.1f..%.1f]\n",
		piston_top, ceiling_y, ceiling_y - piston_top,
		gas.accepted, charge.x0, charge.x1, charge.y0, charge.y1);
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_t0.svg", 75.0, 100.0, 90.0);
	}

	if (updates > 0) {
		std::printf("  %8s %10s %10s %10s %8s %8s\n",
			"update", "crank-deg", "pin y", "unwrapped", "pin x", "mech-n");
		const int slices = (updates >= 100) ? updates / 100 : 1;
		double prev_deg = 60.0, unwrapped = 60.0;   // parked 60 deg off... measured from +y
		bool first = true;
		for (int k = 1; k <= slices; ++k) {
			run_updates(updates / slices);
			// crank angle from the mech telemetry: pin pose vs the anchored axis
			MechObjectInfo info[16]{};
			const int n = SimAPI_GetMechObjects(info, 16);
			double deg = prev_deg, ppy_now = 0.0, ppx_now = 0.0;
			for (int i = 0; i < n; ++i) {
				if (info[i].id == crank_pin_id) {
					deg = std::atan2(info[i].worldX - axx, info[i].worldY - axy)
					    * 180.0 / 3.14159265358979324;   // 0 = TDC, positive = CW
				}
				if (info[i].id == piston_pin_id) { ppy_now = info[i].worldY; ppx_now = info[i].worldX; }
			}
			if (first) { prev_deg = deg; unwrapped = deg; first = false; }
			double d = deg - prev_deg;
			while (d > 180.0) d -= 360.0;
			while (d < -180.0) d += 360.0;
			unwrapped += d;
			prev_deg = deg;
			// pin x off the bore axis = the small end tearing out of the piston
			// (the first firing's silent failure — angles alone lied for 1000 upd)
			std::printf("  %8d %10.2f %10.2f %10.1f %8.2f %8d\n",
				k * (updates / slices), deg, ppy_now, unwrapped, ppx_now, n);
			if (g_snap_prefix != nullptr) {
				char nm[64];
				std::snprintf(nm, sizeof(nm), "_t%d.svg", k * (updates / slices));
				write_joint_svg(std::string(g_snap_prefix) + nm, 75.0, 100.0, 90.0);
			}
		}
	}
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// export (editor v1, task brief item 8 — ParticleCraft docs/editor_v1_task_brief.md):
// the Э4.3 assembly's CONSTRUCTION — nothing else: no update, no BondZone
// weld, no SVG — recorded through bp_export and written as pc-blueprint
// files for the editor: <dir>/ice_assembly.json (the whole machine, one
// group per part), <dir>/parts/{cylinder,piston,rod,crank,joint_cell}.json
// and <dir>/substances_engine.json (the stand's catalog).
//
// wall_rows = 7, nails LOOSE (owner 2026-10-24): the thin-wall-4 standard
// welds its nail rings with BondZones after 40 updates, which the blueprint
// cannot express (payloads are not blueprint molecules; BondZone is a live
// tool) — the 7-row wall seats the spline rings mechanically.
//
// Geometry is a copy of section_assembly's construction (kept in step by
// hand — the stand and the export must stay the same machine). autoBonds
// batches get their graph back from the LMOL/LBND dumps taken right after
// the build (no update needed: spawns land synchronously).
// ---------------------------------------------------------------------------
int section_export(const std::string& dir, const std::string& catalog_file)
{
	harness::section("export: ICE assembly -> pc-blueprint JSON (wall 7, nails loose, no updates)");
	if (!harness::check(bp_export::ensure_dir(dir) && bp_export::ensure_dir(dir + "/parts"),
		"export: output directories created")) return 1;

	const int wall_rows = 7;
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "export: catalog accepted")) return 1;
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	const float grav = -1.0f;
	phys.gravity             = grav;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, /*simulateTwoLayers*/1, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "export: world initialized")) return 1;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "export: zone up")) {
		SimAPI_Shutdown();
		return 1;
	}

	bp_export::Recorder rec;
	bp_export::recorder() = &rec;

	const double ap = engine_build::piston_lattice_a();
	const double aw = engine_build::lattice_a();

	// ---- the crank, layer 0 (section_assembly geometry) ----
	rec.current_label = "crank";
	const int dci[2] = { 0, 3 }, dcj[2] = { 0, 1 };
	const engine_build::DiscBuild disc = engine_build::spawn_disc_with_joints(
		75.0, 38.0, 25.2, dci, dcj, 2, /*layer*/0);
	harness::check(disc.spawn.ok(), "export: crank disc accepted atomically");
	const double axx = disc.joints[0].x, axy = disc.joints[0].y;
	const double cpx = disc.joints[1].x, cpy = disc.joints[1].y;

	// ---- the rod, layer 1 ----
	rec.current_label = "rod";
	const int ROD_COLS = 5, ROD_ROWS = 18;
	const int rci[2] = { 2, 2 }, rcj[2] = { 2, ROD_ROWS - 3 };
	const double rod_len = (rcj[1] - rcj[0]) * ap;
	const double rod_tilt = std::asin((cpx - 75.0) / rod_len);
	const engine_geom::Vec2 rb = engine_build::lattice_node(ap, rci[0], rcj[0]);
	const double rcx = cpx + 0.5 * engine_build::patch_width(ap, ROD_COLS) - rb.x;
	const double rcy = cpy + 0.5 * engine_build::patch_height(ap, ROD_ROWS) - rb.y;
	const engine_build::JointPlateN rod = engine_build::spawn_plate_with_joints(
		rcx, rcy, ROD_COLS, ROD_ROWS, rci, rcj, 2, /*layer*/1, rod_tilt);
	harness::check(rod.spawn.ok(), "export: rod accepted atomically");
	const double ppx = rod.joints[1].x, ppy = rod.joints[1].y;

	// ---- the piston, layer 0 ----
	rec.current_label = "piston";
	const engine_geom::Vec2 pn = engine_build::lattice_node(ap, 5, 2);
	const int pci[1] = { 5 }, pcj[1] = { 2 };
	const engine_build::JointPlateN pist = engine_build::spawn_plate_with_joints(
		ppx + 0.5 * engine_build::patch_width(ap, 11) - pn.x,
		ppy + 0.5 * engine_build::patch_height(ap, 4) - pn.y,
		11, 4, pci, pcj, 1, /*layer*/0);
	harness::check(pist.spawn.ok(), "export: piston accepted atomically");

	// ---- the cylinder, layer 0, wall 7, with its six nails ----
	rec.current_label = "cylinder";
	engine_build::Cylinder cyl;
	cyl.cx = 75.0;
	cyl.bore = 13;
	cyl.wall = wall_rows;
	cyl.height = 31;
	cyl.open_bottom = true;
	const double cyl_bottom = 53.0;
	cyl.cy = cyl_bottom + 0.5 * engine_build::patch_height(aw, cyl.height);
	const double w_cyl = engine_build::patch_width(aw, engine_build::cylinder_cols(cyl));
	const int nail_i[2] = { wall_rows / 2,
	                        engine_build::cylinder_cols(cyl) - 1 - wall_rows / 2 };
	const int nail_j[3] = { 5, 15, 25 };
	for (int sidx = 0; sidx < 2; ++sidx) {
		for (int jdx = 0; jdx < 3; ++jdx) {
			const engine_geom::Vec2 n = engine_build::lattice_node(aw, nail_i[sidx], nail_j[jdx]);
			cyl.pockets.push_back({ cyl.cx - 0.5 * w_cyl + n.x, cyl_bottom + n.y, 1.05 });
		}
	}
	const engine_build::SpawnOutcome shell = engine_build::spawn_cylinder(cyl);
	harness::check(shell.ok(), "export: cylinder accepted atomically");
	int nails = 0;
	for (const engine_build::Pocket& k : cyl.pockets) {
		if (engine_build::add_pin(k.x, k.y,
			engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
			engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0) > 0) ++nails;
	}
	harness::check(nails == 6, "export: all six body nails created");

	// ---- mech: the main axis + crank pin belong to the crank, the piston pin to the piston ----
	rec.current_label = "crank";
	const int axis_id = engine_build::add_pin(axx, axy,
		engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		engine_build::TYPE_PIN1, -1, 0.0f);
	const int crank_pin_id = engine_build::add_pin(cpx, cpy, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	rec.current_label = "piston";
	const int piston_pin_id = engine_build::add_pin(ppx, ppy, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	harness::check(axis_id > 0 && crank_pin_id > 0 && piston_pin_id > 0,
		"export: all three mech bodies created");

	// ---- the working gas, recorded as ONE region ----
	rec.current_label = "charge";
	const double inset = 11.0;
	const double piston_top = ppy + engine_build::patch_height(ap, 4) - pn.y;
	const double ceiling_y = cyl_bottom + (cyl.height - cyl.wall) * aw;
	const double half_face = 0.5 * engine_build::cylinder_wall_face_distance(cyl);
	const engine_build::Rect charge{ 75.0 - half_face + inset, piston_top + inset,
	                                 75.0 + half_face - inset, ceiling_y - inset };
	const double gas_speed = 30.0;
	const unsigned gas_salt = 11u;
	const engine_build::SpawnOutcome gas = engine_build::spawn_gas(
		charge, engine_build::GAS_PITCH * engine_build::GAS_SIGMA, gas_speed, gas_salt);
	harness::check(gas.ok(), "export: the charge accepted");
	bp_export::replace_last_batch_with_gas(rec, 0, charge.x0, charge.y0, charge.x1, charge.y1,
		engine_build::TYPE_GAS, gas_speed, engine_build::gas_mass_ref(), gas_salt);

	// ---- a standalone joint cell (part only): 5x5 piston plate, one bearing cell, a twin pin;
	// placed inside the zone's skin-free rect (the 4x4 zone spans -75..225, skin 37.5) ----
	rec.current_label = "joint_cell";
	const int jci[1] = { 2 }, jcj[1] = { 2 };
	const engine_build::JointPlateN cell = engine_build::spawn_plate_with_joints(
		165.0, 60.0, 5, 5, jci, jcj, 1, /*layer*/0);
	harness::check(cell.spawn.ok(), "export: joint cell accepted atomically");
	harness::check(engine_build::add_pin(cell.joints[0].x, cell.joints[0].y, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f) > 0, "export: joint cell pin created");

	bp_export::recorder() = nullptr;

	// ---- the autoBonds graphs from the live catalog, both layers ----
	char err[512] = {};
	const int r0 = bp_export::resolve_auto_bonds(rec, 0, err, sizeof(err));
	harness::check(r0 >= 0, "export: layer 0 bond graph resolved from the dumps");
	if (r0 < 0) std::printf("  [diag] %s\n", err);
	const int r1 = bp_export::resolve_auto_bonds(rec, 1, err, sizeof(err));
	harness::check(r1 >= 0, "export: layer 1 bond graph resolved from the dumps");
	if (r1 < 0) std::printf("  [diag] %s\n", err);
	bool whole = true;
	for (const bp_export::RecBatch& b : rec.batches) {
		whole = whole && b.accepted == static_cast<int>(b.mols.size());
		if (b.auto_bonds) harness::check(!b.bonds.empty(),
			"export: every bonded part carries bonds after the resolve");
	}
	harness::check(whole, "export: every recorded batch was accepted whole");
	std::printf("  bonds resolved: layer 0 %d, layer 1 %d\n", r0, r1);
	bp_export::print_summary(rec);

	// ---- write ----
	const std::vector<std::string> names = bp_export::molecule_names(catalog);
	harness::check(static_cast<int>(names.size()) > engine_build::TYPE_PIN1,
		"export: catalog names cover every type used");
	bp_export::WorldEnvelope world;
	world.gravity = grav;
	bool wrote = bp_export::write_document(dir + "/ice_assembly.json", rec, names, catalog_file, &world,
		bp_export::Selection::whole({ "joint_cell" }));
	for (const char* part : { "cylinder", "piston", "rod", "crank", "joint_cell" }) {
		wrote = bp_export::write_document(dir + "/parts/" + part + ".json", rec, names, catalog_file, nullptr,
			bp_export::Selection::part(part)) && wrote;
	}
	wrote = bp_export::write_text(dir + "/substances_engine.json", catalog) && wrote;   // this stand's own catalog, the merge input
	harness::check(wrote, "export: ice_assembly.json, parts/*.json and the catalog written");
	std::printf("  written to %s\n", dir.c_str());

	SimAPI_Shutdown();
	return 0;
}

// ---------------------------------------------------------------------------
// mechprobe (Э4.3 hunt, owner 2026-07-30): WHY does a free pin's FRONT payload
// not materialize? Three isolated cases in an empty two-layer world:
//   A: a free twin pin alone in vacuum;
//   B: a lone Bearing6 molecule + a free twin pin at its EXACT centre (the
//      assembly geometry — payload and bearing share one centre position);
//   C: an {X,Y}-anchored twin pin in vacuum (the Э4.1 control).
// Ground truth = per-layer molecule dumps + the full telemetry record.
// ---------------------------------------------------------------------------

void section_mechprobe()
{
	harness::section("mechprobe: free-pin twin payload materialization");
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "mechprobe: catalog accepted")) return;
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = 0.0f;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, /*simulateTwoLayers*/1, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "mechprobe: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "mechprobe: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	// B's bearing FIRST (the assembly order: matter, then mech).
	{
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = engine_build::TYPE_BEARING6;
		r.worldX = 100.0;
		r.worldY = 100.0;
		SpawnResult res{};
		harness::check(SimAPI_SpawnMolecules(&r, 1, &res, 0) == 1, "mechprobe: lone bearing spawned");
	}
	const int pin_a = engine_build::add_pin(50.0, 50.0, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	const int pin_b = engine_build::add_pin(100.0, 100.0, 0,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	const int pin_c = engine_build::add_pin(50.0, 100.0,
		engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		engine_build::TYPE_PIN1, engine_build::TYPE_PIN1, 0.0f);
	std::printf("  ids: A(free,vacuum)=%d  B(free,in-bearing)=%d  C(anchored,vacuum)=%d\n",
		pin_a, pin_b, pin_c);

	auto census = [&](const char* tag) {
		cudaDeviceSynchronize();
		for (int layer = 0; layer < 2; ++layer) {
			const std::string mp = harness::out_path("mechprobe.lmol");
			LmolDump d;
			if (!SimAPI_DebugDumpMolecules(mp.c_str(), layer) || !load_lmol_dump(mp.c_str(), d)) {
				std::printf("  [%s] layer %d: DUMP FAILED\n", tag, layer);
				continue;
			}
			// EVERY molecule, with type and tracked pair id — the pin hunt showed
			// counting one type hides a wrong-typed payload.
			std::string all;
			int n_mols = 0;
			for (const auto& dom : d.domains) {
				for (size_t i = 0; i < dom.pos.size(); ++i) {
					const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
					const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
					++n_mols;
					char b[96];
					const unsigned tid = (i < dom.tracked.size()) ? dom.tracked[i] : 0u;
					std::snprintf(b, sizeof(b), " [t%d tr%u (%.2f,%.2f)]",
						(dom.type[i] & 0x7FFF), tid, wx, wy);
					all += b;
				}
			}
			std::printf("  [%s] layer %d: %d molecules:%s\n", tag, layer, n_mols, all.c_str());
		}
		MechObjectInfo info[8]{};
		const int n = SimAPI_GetMechObjects(info, 8);
		for (int i = 0; i < n; ++i) {
			std::printf("  [%s] body id %d state %u mask %u typeF %d typeB %d pose (%.2f, %.2f)\n",
				tag, info[i].id, info[i].state, info[i].anchorMask,
				info[i].typeFront, info[i].typeBack, info[i].worldX, info[i].worldY);
		}
	};

	run_updates(4);
	census("t4");
	run_updates(50);
	census("t54");
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// Э5.0 — the SPRING stand (owner 2026-07-30): statics + dynamics of the
// hex-cell spring in one transient per rung. A piston-material plate is
// born 1 A above the spring top and dropped: the settle transient gives the
// equilibrium compression (stiffness), the oscillation gives the period
// (omega^2 = k/m cross-check) and the decay (the buffer exchange is the
// built-in damper). Load ladder = plate row count; eps_B(spring) is the
// stand argument — the rate must scale linearly with it.
// ---------------------------------------------------------------------------

void section_spring(double eps_b_spring, int n_cells, int updates)
{
	harness::section("spring: hex-cell spring column, statics + dynamics (Э5.0)");
	// GRAVITY ladder (cut 3): the SAME 3x2 plate at g = 1..6 — identical
	// geometry on every rung, so the two rig artifacts of the row ladder (the
	// top pair nesting ~5 A into the plate's serrated bottom; tall plates
	// ARCHING against the guide walls and shunting load) become constants and
	// drop out of the slope.
	// Elastic-range probe (owner 2026-07-30): plate weights ~200 and ~500 —
	// 960 is past the strength limit (checked: 10 of 43 bonds ruptured).
	const double g_rungs[] = { 0.69, 1.74 };
	const int N_RUNGS = 2;
	const int PLATE_ROWS = 2;
	std::printf("  eps_B(spring) %.0f, %d cells, plate 3x%d (wall material), load via g = 1..6\n",
		eps_b_spring, n_cells, PLATE_ROWS);
	std::printf("  %6s %8s %10s %10s %9s %9s %10s\n",
		"g", "load", "y_eq", "compr", "T(upd)", "A0", "A_end");

	double fit_load[N_RUNGS] = {}, fit_compr[N_RUNGS] = {};
	int n_ok = 0;

	for (int rg = 0; rg < N_RUNGS; ++rg) {
		const double g_here = g_rungs[rg];
		const int rows = PLATE_ROWS;
		engine_build::piston_sigma_ref() = PISTON_SIGMA;
		engine_build::piston_atom_mass_ref() = 12.0;
		const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
		const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
			BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA, engine_build::PART_EPS,
			eps_b_spring);
		if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "spring: catalog accepted")) {
			char err[2048]{};
			SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
			std::printf("  [diag] %s\n", err);
			return;
		}
		EmptyStrategyParameters empty{};
		const auto gen = createWorldGenSettings(empty);
		SimPhysicsSettings phys{};
		phys.gravity             = static_cast<float>(-g_here);
		phys.bond.enabled        = 1;
		phys.bond.formation      = 0;   // formation would WELD the four dropped
		                                // centre bonds back — the spring dies
		phys.energy.enabled      = 1;
		phys.energy.exchangeBeta = 0.5f;
		SimSettings s{ phys, gen, { 0, 0, 256 } };
		if (!harness::check(SimAPI_Initialize(s) != 0, "spring: world initialized")) return;
		// 4x4: the well tops out at 186.6 — the 3x3 zone's world ends at 150
		// and the out-of-world batch poisoned the whole run.
		if (!harness::check(activate_zone_no_tick(-1, 4, 16), "spring: zone up")) {
			SimAPI_Shutdown();
			return;
		}

		const double aw = engine_build::lattice_a();
		const double ap = engine_build::piston_lattice_a();
		const double r_ws = engine_geom::R_EQ_FACTOR
			* 0.5 * (engine_build::PART_SIGMA + engine_build::piston_sigma());

		// The well: bore 5 (spring outer columns +-a_s get ~1.2 A of guide
		// slack per side), floor kept, top open; two nail pairs.
		engine_build::Cylinder well;
		well.cx = 75.0;
		well.bore = 5;
		well.wall = 5;
		well.height = 34;
		well.open_top = true;
		const double well_bottom = 40.0;
		well.cy = well_bottom + 0.5 * engine_build::patch_height(aw, well.height);
		const double w_well = engine_build::patch_width(aw, engine_build::cylinder_cols(well));
		const int nail_i[2] = { 2, engine_build::cylinder_cols(well) - 3 };
		const int nail_j[2] = { 8, 24 };
		for (int sdx = 0; sdx < 2; ++sdx) {
			for (int jdx = 0; jdx < 2; ++jdx) {
				const engine_geom::Vec2 n = engine_build::lattice_node(aw, nail_i[sdx], nail_j[jdx]);
				well.pockets.push_back({ well.cx - 0.5 * w_well + n.x, well_bottom + n.y, 1.05 });
			}
		}
		const engine_build::SpawnOutcome shell = engine_build::spawn_cylinder(well);
		harness::check(shell.ok(), "spring: well accepted");
		int nails = 0;
		for (const engine_build::Pocket& k : well.pockets) {
			if (engine_build::add_pin(k.x, k.y,
				engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
				engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0) > 0) ++nails;
		}

		// The spring: bottom pair one contact above the floor's top row.
		const double floor_top = well_bottom + (well.wall - 1) * aw + 0.5 * aw;
		const double base_y = floor_top + engine_geom::R_EQ_FACTOR
			* 0.5 * (engine_build::PART_SIGMA + engine_build::piston_sigma());
		const engine_build::SpringBuild spr =
			engine_build::spawn_spring_column(75.0, base_y, n_cells, 0);
		harness::check(spr.spawn.ok(), "spring: column accepted atomically");
		// The UNLOADED close-up (owner 2026-07-30): the spring alone under its
		// own weight, BEFORE the plate exists — the reference shape.
		const int gtag = static_cast<int>(g_here * 100.0 + 0.5);
		if (g_snap_prefix != nullptr) {
			run_updates(4);
			char nm[64];
			std::snprintf(nm, sizeof(nm), "_g%d_unloaded.svg", gtag);
			write_joint_svg(std::string(g_snap_prefix) + nm,
				75.0, spr.base_y + 28.0, 34.0);
		}

		// The load plate: 3 WALL-material columns x `rows`, born 1 A above
		// contact (a bonded batch — mature at birth, no ghost clearance needed).
		const double r_wsp = engine_geom::R_EQ_FACTOR
			* 0.5 * (engine_build::PART_SIGMA + engine_build::piston_sigma());
		const double ph = engine_build::patch_height(aw, rows);
		const double touch_com = spr.top_y + r_wsp + 0.5 * ph;   // resting COM, uncompressed
		engine_build::PartRect pl;
		pl.cx = 75.0;
		pl.cy = touch_com + 1.0;
		pl.cols = 3;
		pl.rows = rows;
		const engine_build::SpawnOutcome plate =
			engine_build::spawn_part(pl, 0, engine_build::TYPE_PART);
		harness::check(plate.ok(), "spring: plate accepted");
		run_updates(4);

		// Transient: sample the plate COM every 5 updates. The plate shares the
		// well's TYPE_PART — the filter is geometric: inside the bore, above
		// the spring base.
		auto plate_com = [&]() {
			cudaDeviceSynchronize();
			const std::string mp = harness::out_path("spring_probe.lmol");
			LmolDump d;
			if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return -1.0;
			double sy = 0.0;
			int n = 0;
			for (const auto& dom : d.domains) {
				for (size_t i = 0; i < dom.pos.size(); ++i) {
					if ((dom.type[i] & 0x7FFF) != engine_build::TYPE_PART) continue;
					const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
					const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
					if (std::fabs(wx - 75.0) > 8.0 || wy < spr.base_y) continue;
					sy += wy;
					++n;
				}
			}
			return (n > 0) ? sy / n : -1.0;
		};

		std::vector<double> ys;
		ys.reserve(static_cast<size_t>(updates) / 5 + 1);
		const bool film = (g_snap_prefix != nullptr);
		for (int t = 0; t < updates; t += 5) {
			run_updates(5);
			ys.push_back(plate_com());
			if (film && ((t + 5) % 1000 == 0)) {
				char nm[64];
				std::snprintf(nm, sizeof(nm), "_g%d_t%d.svg", gtag, t + 5);
				write_joint_svg(std::string(g_snap_prefix) + nm, 75.0, 95.0, 60.0);
			}
		}

		// Equilibrium = the last-HALF mean (whole oscillation cycles average
		// out); period from amplitude-gated zero crossings over the FIRST half
		// (while the swing is loud); decay = first vs last envelope peak.
		const size_t n_s = ys.size();
		double y_eq = 0.0;
		const size_t tail = n_s / 2;
		for (size_t i = n_s - tail; i < n_s; ++i) y_eq += ys[i];
		y_eq /= tail;
		int crossings = 0;
		size_t first_c = 0, last_c = 0;
		bool loud = false;
		for (size_t i = 1; i < n_s / 2; ++i) {
			if (std::fabs(ys[i] - y_eq) > 0.2) loud = true;
			if (!loud) continue;
			if ((ys[i - 1] - y_eq) * (ys[i] - y_eq) < 0.0) {
				if (crossings == 0) first_c = i;
				last_c = i;
				++crossings;
			}
		}
		const double period = (crossings > 2)
			? 2.0 * 5.0 * static_cast<double>(last_c - first_c) / (crossings - 1) : 0.0;
		double a0 = 0.0, a_end = 0.0;
		for (size_t i = 0; i < n_s / 4; ++i) a0 = std::fmax(a0, std::fabs(ys[i] - y_eq));
		for (size_t i = 3 * n_s / 4; i < n_s; ++i) a_end = std::fmax(a_end, std::fabs(ys[i] - y_eq));

		// Effective load includes HALF the spring's own weight (the classic
		// distributed-spring correction) — it scales with g like the plate.
		const double load = (plate.accepted * 48.0 + 0.5 * spr.nodes * 12.0) * g_here;
		const double compr = touch_com - y_eq;
		std::printf("  %6.1f %8.0f %10.3f %10.3f %9.0f %9.3f %10.3f\n",
			g_here, load, y_eq, compr, period, a0, a_end);

		// RELEASE test (owner 2026-07-30), every rung: hold the load for the
		// whole transient, then REMOVE the plate and watch 1000 updates —
		// elastic return vs crush, plus the bond-rupture census.
		{
			auto spring_top = [&]() {
				cudaDeviceSynchronize();
				const std::string mp = harness::out_path("spring_probe.lmol");
				LmolDump d;
				if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return -1.0;
				double top = -1.0;
				for (const auto& dom : d.domains) {
					for (size_t i = 0; i < dom.pos.size(); ++i) {
						if ((dom.type[i] & 0x7FFF) != engine_build::TYPE_SPRING) continue;
						top = std::fmax(top, dom.offset.y * 75.0 + dom.pos[i].y);
					}
				}
				return top;
			};
			// The owner's PRIMARY metric: LIVE spring bonds (halves/2 over the
			// TYPE_SPRING molecules, the bondformation join idiom).
			auto spring_bonds = [&]() -> long long {
				cudaDeviceSynchronize();
				const std::string mp = harness::out_path("spring_probe.lmol");
				const std::string bp = harness::out_path("spring_probe.lbnd");
				LmolDump d;
				if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return -1;
				LbndDump bd;
				if (!SimAPI_DebugDumpBonds(bp.c_str(), 0) || !load_lbnd_dump(bp.c_str(), bd)) return -1;
				long long halves = 0;
				size_t di = 0;
				for (const auto& dom : d.domains) {
					const LbndDomain* db = (di < bd.domains.size()
						&& bd.domains[di].mol_count == dom.pos.size()) ? &bd.domains[di] : nullptr;
					++di;
					if (db == nullptr) continue;
					for (size_t i = 0; i < dom.pos.size(); ++i) {
						if ((dom.type[i] & 0x7FFF) != engine_build::TYPE_SPRING) continue;
						const LbndPair span = db->mol_to_sites[i];
						for (int r = 0; r < span.b; ++r) halves += db->partner_count[span.a + r];
					}
				}
				return halves / 2;
			};
			const double top_loaded = spring_top();
			const long long bonds_loaded = spring_bonds();
			if (g_snap_prefix != nullptr) {
				char nm[64];
				std::snprintf(nm, sizeof(nm), "_g%d_prerelease.svg", gtag);
				write_joint_svg(std::string(g_snap_prefix) + nm,
					75.0, spr.base_y + 28.0, 34.0);
			}
			harness::check(SimAPI_RemoveMolecules(66.5, y_eq - 4.3, 83.5, y_eq + 9.0, 0) == 1,
				"spring: plate removal enqueued");
			run_updates(1000);
			const double top_released = spring_top();
			const long long bonds_released = spring_bonds();
			if (g_snap_prefix != nullptr) {
				char nm[64];
				std::snprintf(nm, sizeof(nm), "_g%d_released.svg", gtag);
				write_joint_svg(std::string(g_snap_prefix) + nm,
					75.0, spr.base_y + 28.0, 34.0);
			}
			std::printf("  release: top as-built %.2f  loaded %.2f  released %.2f  -> recovered %.1f%% of the crush\n",
				spr.top_y, top_loaded, top_released,
				(spr.top_y - top_loaded) > 0.5
					? 100.0 * (top_released - top_loaded) / (spr.top_y - top_loaded) : 0.0);
			std::printf("  bonds: as-built %d  loaded(t%d) %lld  released %lld  -> RUPTURED %lld\n",
				spr.bonds, updates, bonds_loaded, bonds_released,
				static_cast<long long>(spr.bonds) - bonds_released);
		}
		if (compr > 1e-6) {
			fit_load[n_ok] = load;
			fit_compr[n_ok] = compr;
			++n_ok;
		}
		SimAPI_Shutdown();
	}

	// Linear fit k = d(load)/d(compression) across the ladder.
	if (n_ok >= 2) {
		double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
		for (int i = 0; i < n_ok; ++i) {
			sx += fit_compr[i]; sy += fit_load[i];
			sxx += fit_compr[i] * fit_compr[i]; sxy += fit_compr[i] * fit_load[i];
		}
		const double k = (n_ok * sxy - sx * sy) / (n_ok * sxx - sx * sx);
		std::printf("  ladder fit: k = %.1f K/A^2 (%d rungs)  k/eps_B = %.4f  per-cell k*N = %.1f\n",
			k, n_ok, k / eps_b_spring, k * n_cells);
	}
}

// ---------------------------------------------------------------------------
// Э5.0b — the owner's SINGLE-CELL spring rig (2026-07-30): one comb cell
// standing on a FLOOR of the same molecules in exact hex registry, loaded
// from above by a slab of the same molecules (uniform load). Purpose: probe
// the strength boundary of ONE cell — a bond goes soft past ~1.7-1.8 sigma of
// extension (the taper) and stops resisting, then ruptures.
// ---------------------------------------------------------------------------

void section_springcell(double eps_b_spring, int updates, double load_mass, double core_sigma,
                        int kind = 0)   // 0 = comb, 1 = tall, 2 = octa, 3 = mega rhomb
{
	const bool tall = kind == 1;
	const bool octa = kind == 2;
	const bool mega = kind == 3;
	const bool small_core = core_sigma > 0.0;
	const bool hollow = core_sigma < 0.0;   // owner 2026-07-31: no centre at all — ring of 6, 6 bonds
	harness::section("springcell: one comb cell on a same-material floor (owner rig v3)");
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA, engine_build::PART_EPS,
		eps_b_spring, (load_mass > 0.0) ? load_mass : 12.0,
		small_core ? core_sigma : 2.556);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "springcell: catalog accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] %s\n", err);
		return;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = -1.0f;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "springcell: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 3, 9), "springcell: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	const double as = engine_build::piston_lattice_a();
	const double row_h = as * engine_build::COMB_DX;

	// RIG v3 (owner 2026-07-30): the whole floor is ONE fully-anchored
	// 3-atom nail — a line of three spring atoms at the lattice pitch, mask
	// {X,Y,THETA} (rotation pinned). The comb stands directly on it, its
	// bottom pair nested in the line's two hex pockets. No floor strip, no
	// carved pockets, no welding — nothing left that can detonate.
	double floor_y = 60.0;
	if (tall) {
		// The UNEVEN floor (owner: the HEX order of the engine block's
		// horizontal surface): a VERTICAL-comb strip of spring molecules —
		// straight columns at 0.866a, odd columns half a pitch higher, the
		// serrated top face. The cell axis sits over the LOW column 0, whose
		// surface pocket (two high neighbours + the low top backing below)
		// is the lattice's own next node — a true three-point seat.
		const double y0 = 55.0;
		struct P { double x, y; };
		std::vector<P> nds;
		for (int i = -6; i <= 6; ++i) {
			for (int j = 0; j < 3; ++j) {
				nds.push_back({ 75.0 + i * engine_build::COMB_DX * as,
				                y0 + as * (j + 0.5 * (i & 1)) });
			}
		}
		const double pocket_x[2] = { 75.0 - 4.0 * engine_build::COMB_DX * as,
		                             75.0 + 4.0 * engine_build::COMB_DX * as };
		const double pocket_y = y0 + as;   // node (±4, 1), even columns
		std::vector<P> kept;
		for (const P& p : nds) {
			bool carved = false;
			for (int c = 0; c < 2; ++c) {
				if (std::hypot(p.x - pocket_x[c], p.y - pocket_y) < 1.05 * as) { carved = true; break; }
			}
			if (!carved) kept.push_back(p);
		}
		std::vector<SpawnMoleculeRequest> reqs;
		for (const P& p : kept) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = engine_build::TYPE_SPRING;
			r.worldX = p.x;
			r.worldY = p.y;
			reqs.push_back(r);
		}
		std::vector<SpawnBondRequest> fb;
		for (size_t i = 0; i < kept.size(); ++i) {
			for (size_t j = i + 1; j < kept.size(); ++j) {
				if (std::hypot(kept[i].x - kept[j].x, kept[i].y - kept[j].y) <= 1.06 * as) {
					fb.push_back({ static_cast<int>(i), 0, static_cast<int>(j), 0 });
				}
			}
		}
		std::vector<SpawnResult> res(reqs.size());
		harness::check(SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
			res.data(), 0, fb.data(), static_cast<int>(fb.size()), 0)
			== static_cast<int>(reqs.size()), "springcell: uneven floor accepted");
		for (int c = 0; c < 2; ++c) {
			// vertical comb: shell nodes at 30+60k deg — spawn phase 90.
			engine_build::add_pin(pocket_x[c], pocket_y,
				engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
				engine_build::TYPE_SPRING_NAIL, -1, engine_build::NAIL_THETA0);
		}
		floor_y = y0 + 2.5 * as;      // the serrated top face (high-column tops)
	} else {
		// mega rhomb: bottom row of 3 -> the 4-atom nail's THREE pockets.
		const int nail_id = engine_build::add_pin(75.0, floor_y, engine_build::ANCHOR_FULL,
			mega ? engine_build::TYPE_SPRING_NAIL4 : engine_build::TYPE_SPRING_NAIL3,
			-1, 0.0f);
		harness::check(nail_id > 0, "springcell: anchored nail created");
	}
	// Mech payload ghosts (~33 upd) must materialize before matter lands.
	run_updates(40);

	// ONE cell, NOT welded: comb cell nested by its bottom pair, or (tall)
	// the fallen-equilibrium cell standing on its bottom vertex in the groove.
	// tall: the vertex seat = the lattice's next node of the low column 0,
	// at y0 + 3a = floor_y + 0.5a.
	const engine_build::SpringBuild cell = tall
		? engine_build::spawn_tall_cell(75.0, floor_y + 0.5 * as, 0,
			small_core ? core_sigma : engine_build::piston_sigma())
		: octa
		? engine_build::spawn_octa_cell(75.0, floor_y + row_h, 0)
		: mega
		? engine_build::spawn_mega_rhomb(75.0, floor_y + row_h, 0)
		: engine_build::spawn_spring_column(75.0, floor_y + row_h, 1, 0,
			small_core ? engine_build::TYPE_SPRING_CORE : engine_build::TYPE_SPRING,
			small_core ? core_sigma : -1.0, /*with_core*/!hollow);
	if (!harness::check(cell.spawn.ok(), "springcell: cell accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] cell spawn %d/%d: %s\n",
			cell.spawn.accepted, cell.spawn.requested, err);
	}
	run_updates(1);     // let the spawn land
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_birth.svg", 75.0, floor_y + 12.0, 18.0);
	}
	run_updates(299);   // relax to the cell's own equilibrium

	auto cell_top = [&]() {
		cudaDeviceSynchronize();
		const std::string mp = harness::out_path("springcell.lmol");
		LmolDump d;
		if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return -1.0;
		double top = -1.0;
		for (const auto& dom : d.domains) {
			for (size_t i = 0; i < dom.pos.size(); ++i) {
				const int t = dom.type[i] & 0x7FFF;
				if (t != engine_build::TYPE_SPRING && t != engine_build::TYPE_SPRING_CORE) continue;
				const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
				if (wy > floor_y + 2.0) top = std::fmax(top, wy);
			}
		}
		return top;
	};
	const double relaxed_top = cell_top();
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_unloaded.svg", 75.0, floor_y + 12.0, 18.0);
	}

	// The load: ONE RIGID 3-site bar seated on the relaxed top (+0.3 gap).
	// load_mass <= 0 = NO load at all (owner: watch the bare relaxation).
	const double bar_born = relaxed_top + engine_geom::R_EQ_FACTOR
		* engine_build::piston_sigma() * 0.5 * 2.0 * 0.866 + 0.3;
	const int bar_sites = mega ? 2 : 3;   // mega: the 2-site dumbbell in the top row's pockets
	if (load_mass > 0.0) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = mega ? engine_build::TYPE_LOAD_BAR2 : engine_build::TYPE_LOAD_BAR3;
		r.worldX = 75.0;
		r.worldY = bar_born;
		SpawnResult res{};
		harness::check(SimAPI_SpawnMolecules(&r, 1, &res, 0) == 1,
			"springcell: rigid load bar accepted");
	}

	run_updates(4);
	std::printf("  eps_B %.0f  %s  core sigma %s  cell %d mols %d bonds  load %d x mass %.0f = %.0f weight (g=1)\n",
		eps_b_spring, tall ? "TALL" : (octa ? "OCTA" : (mega ? "MEGA-RHOMB" : "comb")),
		hollow ? "HOLLOW" : (small_core ? std::to_string(core_sigma).substr(0, 5).c_str() : "uniform"),
		cell.nodes, cell.bonds, bar_sites, load_mass, bar_sites * load_mass);
	std::printf("  relaxed top %.2f (as-built %.2f, bulge %+0.2f), bar born %.2f\n",
		relaxed_top, cell.top_y, relaxed_top - cell.top_y, bar_born);
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_t0.svg", 75.0, floor_y + 14.0, 22.0);
	}

	if (updates > 0) {
		for (int t = 0; t < updates; t += 250) {
			run_updates(250);
			if (g_snap_prefix != nullptr) {
				char nm[64];
				std::snprintf(nm, sizeof(nm), "_t%d.svg", t + 250);
				write_joint_svg(std::string(g_snap_prefix) + nm, 75.0, floor_y + 16.0, 26.0);
			}
		}
		// End census: the load's COM (its own TYPE) + the CELL's live bonds —
		// the cell is the only TYPE_SPRING matter above the floor top, and it
		// is unwelded, so all its bonds are internal: halves/2 is exact.
		cudaDeviceSynchronize();
		const std::string mp = harness::out_path("springcell.lmol");
		const std::string bp = harness::out_path("springcell.lbnd");
		LmolDump d;
		LbndDump bd;
		if (SimAPI_DebugDumpMolecules(mp.c_str(), 0) && load_lmol_dump(mp.c_str(), d)
			&& SimAPI_DebugDumpBonds(bp.c_str(), 0) && load_lbnd_dump(bp.c_str(), bd)) {
			double load_y = 0.0;
			int n_load = 0;
			long long cell_halves = 0;
			size_t di = 0;
			for (const auto& dom : d.domains) {
				const LbndDomain* db = (di < bd.domains.size()
					&& bd.domains[di].mol_count == dom.pos.size()) ? &bd.domains[di] : nullptr;
				++di;
				for (size_t i = 0; i < dom.pos.size(); ++i) {
					const int t = dom.type[i] & 0x7FFF;
					const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
					if (t == engine_build::TYPE_LOAD || t == engine_build::TYPE_LOAD_BAR3
					|| t == engine_build::TYPE_LOAD_BAR4 || t == engine_build::TYPE_LOAD_BAR2) {
						load_y += wy;
						++n_load;
					} else if ((t == engine_build::TYPE_SPRING
							|| t == engine_build::TYPE_SPRING_CORE)
						&& wy > floor_y + 2.0
						&& db != nullptr) {
						const LbndPair span = db->mol_to_sites[i];
						for (int r = 0; r < span.b; ++r) cell_halves += db->partner_count[span.a + r];
					}
				}
			}
			const long long cell_now = cell_halves / 2;
			std::printf("  end: bar y %.2f (born %.2f, drop %.2f)  cell bonds %lld of %d  RUPTURED %lld\n",
				(n_load > 0) ? load_y / n_load : -1.0, bar_born,
				bar_born - ((n_load > 0) ? load_y / n_load : 0.0),
				cell_now, cell.bonds,
				static_cast<long long>(cell.bonds) - cell_now);
		}
	}
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// Э5.1 — the GAS-SPRING WELL (owner 2026-07-31): the valve-spring candidate.
// A vertical well in the head: a closed-bottom open-top channel (wall
// material, welded, nailed), a 3-column plunger of piston material sliding in
// it at ZERO clearance (sigma solved via piston_sigma_for_fit so the outer
// plunger columns sit exactly at the LJ rest distance from the wall faces —
// owner: "зазор 0"), and a charge of gas underneath as the elastic element.
// Owner's dimensions: stroke 20 A; plunger 40 A (>= half stays in the channel
// at full extension); chamber keeps >= half its volume at full-down (force
// ratio <= 2:1 over the stroke). BUILD + PICTURE ONLY — no experiments yet.
// ---------------------------------------------------------------------------

void section_gaswell(int updates)
{
	harness::section("gaswell: gas-spring well, geometry build (Э5.1)");
	engine_build::piston_atom_mass_ref() = 12.0;   // plunger atoms: big, light
	const double aw = engine_build::lattice_a();

	engine_build::Cylinder well;
	well.cx = 75.0;
	well.bore = 3;   // bore 4 needs sigma 4.75 for the zero fit — over the
	                 // validator cap 4.4888; bore 3 fits exactly at 3.52
	well.wall = 3;   // owner 2026-07-31: 3 rows; the nail rosette spans the
	                 // full wall thickness and is anchored — no ligament worry
	well.open_top = true;
	const int interior_rows = 15;                  // ~63 A of channel above the floor
	well.height = well.wall + interior_rows;
	const double well_bottom = 40.0;
	well.cy = well_bottom + 0.5 * engine_build::patch_height(aw, well.height);

	// Zero-clearance plunger sigma from the bore.
	const double face_d = engine_build::cylinder_wall_face_distance(well);
	engine_build::piston_sigma_ref() = engine_build::piston_sigma_for_fit(face_d, 3);
	const double sig_p = engine_build::piston_sigma();
	const double ap = engine_build::piston_lattice_a();

	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA, engine_build::PART_EPS);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "gaswell: catalog accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] %s\n", err);
		return;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = -1.0f;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "gaswell: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "gaswell: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	// Nail pockets: mid-thickness of each side wall, low + high pair (the top
	// pair sits below the mouth recess), PLUS a pair at the floor-wall corners
	// (owner 2026-07-31: the most loaded part — the shell was tearing there).
	const double w_well = engine_build::patch_width(aw, engine_build::cylinder_cols(well));
	const int i_mid[2] = { 1, engine_build::cylinder_cols(well) - 2 };
	const int nail_j[2] = { 7, 13 };
	for (int sdx = 0; sdx < 2; ++sdx) {
		for (int jdx = 0; jdx < 2; ++jdx) {
			const engine_geom::Vec2 n = engine_build::lattice_node(aw, i_mid[sdx], nail_j[jdx]);
			well.pockets.push_back({ well.cx - 0.5 * w_well + n.x, well_bottom + n.y, 1.05 });
		}
	}
	const int i_corner[2] = { well.wall - 1, engine_build::cylinder_cols(well) - well.wall };
	for (int sdx = 0; sdx < 2; ++sdx) {
		const engine_geom::Vec2 n = engine_build::lattice_node(aw, i_corner[sdx], 1);
		well.pockets.push_back({ well.cx - 0.5 * w_well + n.x, well_bottom + n.y, 1.05 });
	}
	const int NAIL_POCKETS = 6;
	// The MOUTH RECESS (owner 2026-07-31, rev 2: ONE node per side — two was
	// too deep): carve the TOP node of each INNER wall column so the
	// plunger+cap assembly seats nearly flush with the housing at full-down.
	for (int sdx = 0; sdx < 2; ++sdx) {
		const engine_geom::Vec2 n = engine_build::lattice_node(aw, i_corner[sdx], well.height - 1);
		well.pockets.push_back({ well.cx - 0.5 * w_well + n.x, well_bottom + n.y, 0.55 });
	}
	const engine_build::SpawnOutcome shell = engine_build::spawn_cylinder(well);
	harness::check(shell.ok(), "gaswell: well shell accepted");
	// Pins go into the NAIL pockets only — the mouth-recess entries are pure
	// carves, not nail sockets (lesson 2026-07-31: a pin in every pocket
	// planted rosettes in the channel mouth and corked the plunger out).
	int nails = 0;
	for (int k = 0; k < NAIL_POCKETS; ++k) {
		const engine_build::Pocket& p = well.pockets[k];
		if (engine_build::add_pin(p.x, p.y,
			engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
			engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0) > 0) ++nails;
	}
	harness::check(nails == NAIL_POCKETS, "gaswell: all six nails installed");
	run_updates(40);   // nail payload ghosts materialize

	// Vertical marks (the serrated floor top face is the datum).
	const double floor_top = well_bottom + (well.wall - 1) * aw + 0.5 * aw;
	const double mouth_y = well_bottom + (well.height - 1) * aw + 0.5 * aw;
	const int p_rows = 11;                                        // ~41 A at sigma 3.52
	const int p_atoms = 3 * p_rows;
	const double plunger_h = engine_build::patch_height(ap, p_rows);
	// Design points: full-down plunger bottom at floor_top+20 (chamber half
	// volume), full-up at floor_top+40 (20 A stroke, mouth keeps half the
	// plunger). Spawn at MID-STROKE.
	const double spawn_bottom = floor_top + 30.0;
	const double cy_p = spawn_bottom + 0.5 * plunger_h;
	const engine_build::PistonBuild pl = engine_build::spawn_piston(
		well.cx, cy_p, face_d, 3, p_rows, engine_build::TYPE_PISTON);
	harness::check(pl.spawn.ok(), "gaswell: plunger slab accepted");
	// The cap: ONE free mech body (mask 0) whose payload arch nests on the
	// crown with every site at exact rest. The crown's middle column tops out
	// ap/2 above the outer ones; the cap centre rides one rest above it.
	const double crown_mid_top = spawn_bottom + (p_rows - 1) * ap + 0.5 * ap;
	const double cap_y = crown_mid_top + engine_geom::R_EQ_FACTOR * sig_p;
	const int cap_id = engine_build::add_pin(well.cx, cap_y, 0,
		engine_build::TYPE_PLUNGER_CAP, -1, 0.0f);
	harness::check(cap_id > 0, "gaswell: plunger cap body created");

	// The charge: cold-ish fill, inset from every lattice by more than the
	// intro-lambda ghost flight at this speed (v=10 -> ~3 A). Spawned right
	// away so the plunger has support while the cap ghost matures.
	const double gas_v = 10.0;
	const engine_build::Rect charge{ well.cx - 3.5, floor_top + 4.0,
	                                 well.cx + 3.5, spawn_bottom - 4.0 };
	const engine_build::SpawnOutcome gas = engine_build::spawn_gas(
		charge, engine_build::GAS_PITCH * engine_build::GAS_SIGMA, gas_v, 11u);
	harness::check(gas.ok(), "gaswell: charge accepted");
	run_updates(40);   // cap payload ghost materializes on the crown
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_birth.svg", 75.0, 85.0, 55.0);
		write_joint_svg(std::string(g_snap_prefix) + "_t0.svg", 75.0, 85.0, 55.0);
	}

	const double m_gas = engine_build::gas_mass_ref();
	const double kT_est = m_gas * 0.5 * gas_v * gas_v;   // m*<vx^2> at spawn speed
	std::printf("  well: bore %d wall %d rows %d  face_d %.2f  floor_top %.2f  mouth %.2f\n",
		well.bore, well.wall, well.height, face_d, floor_top, mouth_y);
	std::printf("  plunger: 3x%d piston lattice, sigma %.3f (zero-clearance fit), h %.1f A, "
		"weight %.0f (g=1)\n",
		p_rows, sig_p, plunger_h, p_atoms * engine_build::piston_atom_mass());
	std::printf("  stroke marks: full-down bottom %.1f  spawn (mid) %.1f  full-up %.1f\n",
		floor_top + 20.0, spawn_bottom, floor_top + 40.0);
	std::printf("  charge: %d gas mols (m %.1f, v %.0f)  kT~%.0f  F(h=30)~%.0f vs weight %.0f\n",
		gas.accepted, m_gas, gas_v, kT_est,
		gas.accepted * kT_est / 30.0, p_atoms * engine_build::piston_atom_mass());

	// Settle film + end census: plunger bottom/top and the gas census.
	auto census = [&](const char* tag) {
		cudaDeviceSynchronize();
		const std::string mp = harness::out_path("gaswell.lmol");
		LmolDump d;
		if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return;
		double p_lo = 1e9, p_hi = -1e9, cap_com = -1.0;
		int n_gas_total = 0, n_gas_chamber = 0;
		for (const auto& dom : d.domains) {
			for (size_t i = 0; i < dom.pos.size(); ++i) {
				const int t = dom.type[i] & 0x7FFF;
				const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
				const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
				if (t == engine_build::TYPE_PISTON) {
					p_lo = std::fmin(p_lo, wy);
					p_hi = std::fmax(p_hi, wy);
				} else if (t == engine_build::TYPE_PLUNGER_CAP) {
					cap_com = wy;
				} else if (t == engine_build::TYPE_GAS) {
					++n_gas_total;
					// +1.5: molecules riding the wall contact line sit AT face_d/2.
					if (std::fabs(wx - well.cx) < 0.5 * face_d + 1.5 && wy > floor_top - 1.0) ++n_gas_chamber;
				}
			}
		}
		std::printf("  [%s] plunger bottom %.2f top %.2f  cap %.2f (mouth %.1f)  "
			"gas %d total / %d in chamber\n",
			tag, p_lo, p_hi, cap_com, mouth_y, n_gas_total, n_gas_chamber);
	};
	census("t0");
	for (int t = 0; t < updates; t += 50) {
		run_updates(50);
		if (g_snap_prefix != nullptr) {
			char nm[64];
			std::snprintf(nm, sizeof(nm), "_t%d.svg", t + 50);
			write_joint_svg(std::string(g_snap_prefix) + nm, 75.0, 85.0, 55.0);
		}
	}
	census("end");
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// Э5.2 — the CAM stand (owner 2026-07-31, hex-map spec, NO improvisation):
// base + nose. The 13-site CamHub mech payload (splined hub, axis {X,Y},
// theta free) + the welded single-site disc body + the monolithic CamNose
// welded to the body root. ALL of the piston atom (owner: one potential).
// Stage 1 = geometry readback: build, short settle, frames — the owner diffs
// the birth frame against the hex map before anything moves.
// ---------------------------------------------------------------------------

void section_camstand(int updates)
{
	harness::section("camstand: base+nose cam on the splined hub (Э5.2)");
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	const double ap = engine_build::piston_lattice_a();
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA, engine_build::PART_EPS);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "camstand: catalog accepted")) {
		char err[2048]{};
		SimAPI_GetLastError(err, static_cast<int>(sizeof(err)));
		std::printf("  [diag] %s\n", err);
		return;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = -1.0f;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "camstand: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 4, 16), "camstand: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	const double cx = 75.0, cy = 95.0;
	auto cell_x = [&](const int c[2]) { return cx + engine_build::COMB_DX * ap * c[0]; };
	auto cell_y = [&](const int c[2]) { return cy + 0.5 * ap * c[1]; };

	// The hub first (mech ghost ~33 upd), the welded disc+nose after.
	const int hub_id = engine_build::add_pin(cx, cy,
		engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
		engine_build::TYPE_CAM_HUB, -1, 0.0f);
	harness::check(hub_id > 0, "camstand: hub body created");
	run_updates(40);

	{
		std::vector<SpawnMoleculeRequest> reqs;
		for (const auto& c : engine_build::CAM_BODY_CELLS) {
			SpawnMoleculeRequest q{};
			q.moleculeTypeId = engine_build::TYPE_PISTON;
			q.worldX = cell_x(c);
			q.worldY = cell_y(c);
			reqs.push_back(q);
		}
		const int nose_types[3] = { engine_build::TYPE_CAM_NOSE_A,
			engine_build::TYPE_CAM_NOSE_B, engine_build::TYPE_CAM_NOSE_C };
		const double nose_ou[3] = { engine_build::CAM_NOSE_A_OU,
			engine_build::CAM_NOSE_B_OU, engine_build::CAM_NOSE_C_OU };
		const double nose_ok[3] = { engine_build::CAM_NOSE_A_OK,
			engine_build::CAM_NOSE_B_OK, engine_build::CAM_NOSE_C_OK };
		for (int nsg = 0; nsg < 3; ++nsg) {
			SpawnMoleculeRequest nose{};
			nose.moleculeTypeId = nose_types[nsg];
			nose.worldX = cx + engine_build::COMB_DX * ap * nose_ou[nsg];
			nose.worldY = cy + 0.5 * ap * nose_ok[nsg];
			reqs.push_back(nose);
		}
		std::vector<SpawnResult> res(reqs.size());
		const int acc = SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
			res.data(), 0, nullptr, 0, /*autoBonds*/1);
		harness::check(acc == static_cast<int>(reqs.size()), "camstand: disc + nose accepted");
	}
	run_updates(4);
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_birth.svg", cx, cy, 42.0);
	}
	std::printf("  cam: hub 11 sites (mech; 2 far cells demoted to welded body)  "
		"body %d singles  nose 3 monoliths 3+7+6 (JSON exact)  atom S sigma %.2f  a %.2f\n",
		static_cast<int>(std::size(engine_build::CAM_BODY_CELLS)),
		engine_build::piston_sigma(), ap);

	for (int t = 0; t < updates; t += 50) {
		run_updates(50);
		if (g_snap_prefix != nullptr) {
			char nm[64];
			std::snprintf(nm, sizeof(nm), "_t%d.svg", t + 50);
			write_joint_svg(std::string(g_snap_prefix) + nm, cx, cy, 42.0);
		}
	}
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// hexstand (owner 2026-07-31, from the hex-map picture): two mirrored
// assemblies — a light-green NAIL ARCH (6 anchored molecules) with a
// dark-green welded block (8 molecules) hanging under it — plus a light-green
// V-cradle of 7 nails at the bottom centre. Light = nails (full-anchor
// single-site payloads), dark = ordinary spring molecules, everything welded:
// the dark batch is born fully bonded; dark<->nail seams are welded by
// SMALL per-nail BondZones with cool-down pauses (a strip-wide zone is the
// documented latent-heat bomb; a per-nail rect welds only the few wanted
// seams).
// ---------------------------------------------------------------------------

void section_hexstand(double eps_b_spring, int updates)
{
	harness::section("hexstand: nail arches + hanging welded blocks + V-cradle");
	engine_build::piston_sigma_ref() = PISTON_SIGMA;
	engine_build::piston_atom_mass_ref() = 12.0;
	const double mono_w = engine_build::mono_max_width(engine_build::MONO_SKIRT_DEPTH);
	const std::string catalog = engine_build::catalog_json(ENGINE_T_LO, ENGINE_T_HI, 10.0,
		BUILD_EPS_B, BOX_GAS_C, mono_w, PISTON_EPS_B, BOND_ALPHA, engine_build::PART_EPS,
		eps_b_spring, 12.0);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "hexstand: catalog accepted")) return;
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = -1.0f;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!harness::check(SimAPI_Initialize(s) != 0, "hexstand: world initialized")) return;
	if (!harness::check(activate_zone_no_tick(-1, 3, 9), "hexstand: zone up")) {
		SimAPI_Shutdown();
		return;
	}

	const double as = engine_build::piston_lattice_a();
	const double y0 = 70.0;
	auto hx = [&](int i) { return 75.0 + i * engine_build::COMB_DX * as; };
	auto hy = [&](int i, int j) { return y0 + as * (j + 0.5 * (i & 1)); };

	// The map (read off the owner's picture; verified by the birth frame).
	struct H { int i, j; };
	const H light[] = {
		// left arch (6)
		{-7,5},{-6,5},{-5,5},{-6,4},{-8,4},{-4,4},
		// right arch (6)
		{ 7,5},{ 6,5},{ 5,5},{ 6,4},{ 8,4},{ 4,4},
		// bottom V-cradle (7)
		{-3,2},{-2,1},{-1,1},{ 0,0},{ 1,1},{ 2,1},{ 3,2},
	};
	const H dark[] = {
		// left block (8)
		{-7,3},{-6,3},{-5,3},{-7,2},{-6,2},{-5,2},{-6,1},{-5,1},
		// right block (8)
		{ 7,3},{ 6,3},{ 5,3},{ 7,2},{ 6,2},{ 5,2},{ 6,1},{ 5,1},
	};
	const int NL = static_cast<int>(sizeof(light) / sizeof(light[0]));
	const int ND = static_cast<int>(sizeof(dark) / sizeof(dark[0]));

	// Dark: ONE fully-bonded batch (born welded).
	{
		std::vector<SpawnMoleculeRequest> reqs;
		for (int k = 0; k < ND; ++k) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = engine_build::TYPE_SPRING;
			r.worldX = hx(dark[k].i);
			r.worldY = hy(dark[k].i, dark[k].j);
			reqs.push_back(r);
		}
		std::vector<SpawnBondRequest> bonds;
		for (int a = 0; a < ND; ++a) {
			for (int b = a + 1; b < ND; ++b) {
				const double d = std::hypot(reqs[a].worldX - reqs[b].worldX,
				                            reqs[a].worldY - reqs[b].worldY);
				if (d <= 1.06 * as) bonds.push_back({ a, 0, b, 0 });
			}
		}
		std::vector<SpawnResult> res(reqs.size());
		harness::check(SimAPI_SpawnMolecules(reqs.data(), ND, res.data(), 0,
			bonds.data(), static_cast<int>(bonds.size()), 0) == ND,
			"hexstand: dark blocks accepted (born welded)");
	}
	// Light: full-anchor single-site nails.
	// Nail payload = TYPE_LOAD (same sigma, orange in frames — the map must be
	// visually checkable against the owner's picture; mass is irrelevant on a
	// full anchor).
	int nails = 0;
	for (int k = 0; k < NL; ++k) {
		if (engine_build::add_pin(hx(light[k].i), hy(light[k].i, light[k].j),
			engine_build::ANCHOR_FULL, engine_build::TYPE_LOAD, -1, 0.0f) > 0) ++nails;
	}
	harness::check(nails == NL, "hexstand: all nails created");
	run_updates(40);   // payload ghosts mature
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_birth.svg", 75.0, y0 + 15.0, 45.0);
	}

	// Weld dark<->nail seams: one SMALL zone per arch nail that has a dark
	// neighbour, 30-update lifetime + 60 updates of cool-down each.
	int zones = 0;
	for (int k = 0; k < NL; ++k) {
		const double nxp = hx(light[k].i), nyp = hy(light[k].i, light[k].j);
		bool touches_dark = false;
		for (int d = 0; d < ND && !touches_dark; ++d) {
			if (std::hypot(hx(dark[d].i) - nxp, hy(dark[d].i, dark[d].j) - nyp) <= 1.06 * as) {
				touches_dark = true;
			}
		}
		if (!touches_dark) continue;
		if (SimAPI_AddBondZone(nxp - 5.3, nyp - 5.3, nxp + 5.3, nyp + 5.3, 0) > 0) {
			++zones;
			run_updates(90);   // zone lifetime + cool-down before the next seam
		}
	}
	std::printf("  map: %d nails (%d welded to dark), %d dark molecules\n", NL, zones, ND);
	if (g_snap_prefix != nullptr) {
		write_joint_svg(std::string(g_snap_prefix) + "_welded.svg", 75.0, y0 + 15.0, 45.0);
	}

	if (updates > 0) {
		for (int t = 0; t < updates; t += 250) {
			run_updates(250);
			if (g_snap_prefix != nullptr) {
				char nm[64];
				std::snprintf(nm, sizeof(nm), "_t%d.svg", t + 250);
				write_joint_svg(std::string(g_snap_prefix) + nm, 75.0, y0 + 15.0, 45.0);
			}
		}
	}
	SimAPI_Shutdown();
}

// ---------------------------------------------------------------------------
// Э1.5 — the delivery path: a built part must survive save/load byte-faithfully
// enough that Unity can just LOAD the assembled engine. Checks the three things
// a blueprint produces: matter, the bond graph, and the mech registry.
// ---------------------------------------------------------------------------
void section_save()
{
	harness::section("save: a built part survives the save/load round trip (Э1.5)");

	const std::string dir = harness::out_path("engine_save");
	const engine_build::PartRect plate = make_plate(2);

	BodyState before;
	int mech_before = 0;
	if (harness::check(init_build_world(BUILD_GRAV), "save: world initialized")
	 && harness::check(activate_zone_no_tick(-1, 3, 9), "save: zone up")) {
		const engine_build::SpawnOutcome out = engine_build::spawn_part(plate);
		harness::check(out.ok(), "save: plate spawned whole");
		for (const engine_build::Pocket& k : plate.pockets) {
			engine_build::add_pin(k.x, k.y, engine_build::ANCHOR_X | engine_build::ANCHOR_Y,
			                      engine_build::TYPE_PIN_SPLINE, -1, engine_build::NAIL_THETA0);
		}
		run_updates(60);
		before = measure_plate("engine_save_before.lmol");

		MechObjectInfo infos[8]{};
		mech_before = SimAPI_GetMechObjects(infos, 8);

		harness::check(SimAPI_Save(dir.c_str()) != 0, "save: SimAPI_Save accepted");
		for (int i = 0; i < 200 && SimAPI_SaveInProgress(); ++i) {
			std::this_thread::sleep_for(std::chrono::milliseconds(20));
		}
		harness::check(SimAPI_SaveInProgress() == 0, "save: background write finished");
	}
	SimAPI_Shutdown();

	// Load is self-contained: it reads the catalog and settings from the folder.
	if (!harness::check(SimAPI_Load(dir.c_str()) != 0, "save: SimAPI_Load accepted")) return;
	if (!harness::check(activate_zone_no_tick(-1, 3, 9), "save: zone up after load")) {
		SimAPI_Shutdown();
		return;
	}
	const BodyState after = measure_plate("engine_save_after.lmol");
	MechObjectInfo infos2[8]{};
	const int mech_after = SimAPI_GetMechObjects(infos2, 8);

	std::printf("  molecules %d -> %d   bonds %lld -> %lld   mech bodies %d -> %d\n",
		before.count, after.count, before.halves / 2, after.halves / 2,
		mech_before, mech_after);
	std::printf("  COM (%.3f, %.3f) -> (%.3f, %.3f)\n", before.cx, before.cy, after.cx, after.cy);

	harness::check(after.count == before.count, "save: molecule count preserved");
	harness::check(after.halves == before.halves, "save: bond graph size preserved");
	harness::check(std::fabs(after.cx - before.cx) < 0.01
	            && std::fabs(after.cy - before.cy) < 0.01, "save: part pose preserved");
	SimAPI_Shutdown();
}

void section_build(float gravity_y, int n_pockets, int updates)
{
	harness::section("build: a plate nailed to the world (Э1.3/Э1.4)");

	const engine_build::PartRect probe = make_plate(n_pockets);
	const size_t nodes = engine_build::part_nodes(probe).size();
	std::printf("  plate %dx%d nodes, %d x 7-node pockets -> %zu molecules, a = %.4f A, g = %.3f\n",
		PLATE_COLS, PLATE_ROWS, n_pockets, nodes, engine_build::lattice_a(), gravity_y);

	int spawned = 0;
	double settle_nailed = 0.0, settle_free = 0.0;
	const double drop_nailed = build_leg(true,  updates, "nailed", gravity_y, n_pockets,
	                                     &spawned, &settle_nailed);
	const double drop_free   = build_leg(false, updates, "free",   gravity_y, n_pockets,
	                                     nullptr, &settle_free);

	std::printf("\n");
	harness::check(spawned == static_cast<int>(nodes),
		"build: the spawned batch matches the blueprint node count exactly");
	harness::check(std::fabs(drop_nailed) < std::fabs(drop_free),
		"build: nails hold the plate better than no nails (differential gate)");
	harness::check(std::fabs(drop_free) > 1.0,
		"build: the unrestrained plate really does fall (the control leg is live)");
	// "Settled" is primarily an ABSOLUTE statement: the plate has not gone
	// anywhere. The drift RATIO only carries meaning while the drift is large
	// enough to mean anything — on a well-nailed plate both halves are thermal
	// noise (measured 0.008 vs 0.023 A, i.e. 0.7% of a lattice step), and their
	// quotient is noise over noise. So: still, OR decelerating.
	constexpr double STILL_A = 0.25;   // < 7.5% of a lattice step
	harness::check(std::fabs(drop_nailed) < STILL_A || settle_nailed < 1.0,
		"build: the nailed plate SETTLES (stays put, or its drift decelerates)");
	harness::check(settle_free > 1.0,
		"build: the free plate keeps accelerating (second-half drift above the first)");
}

}

int RunEngine(int argc, char** argv)
{
	// Dispatcher convention (main.cpp): argv[0] is the command name itself.
	const char* mode = (argc > 1) ? argv[1] : "geom";

	std::printf("\n=== ICE stapler (engine %s) ===\n", mode);

	if (std::string(mode) == "geom") {
		section_geometry();
	} else if (std::string(mode) == "build") {
		// engine build [gravity=-1.0] [nails=2] [updates=400]
		const float g   = (argc > 2) ? static_cast<float>(std::atof(argv[2])) : BUILD_GRAV;
		const int nails = (argc > 3) ? std::atoi(argv[3]) : 2;
		const int upd   = (argc > 4) ? std::atoi(argv[4]) : 400;
		if (argc > 5) PLATE_ROWS = std::atoi(argv[5]);
		if (argc > 6) BUILD_EPS_B = std::atof(argv[6]);
		section_build(g, (nails == 4) ? 4 : 2, upd);
	} else if (std::string(mode) == "box") {
		// engine box [updates=600] [eps_B=120]
		// engine box [updates=600] [eps_B=480] [gas_c=1]
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 600;
		const double eb = (argc > 3) ? std::atof(argv[3]) : 480.0;
		if (argc > 4) BOX_GAS_C = std::atof(argv[4]);
		if (argc > 6) { BOX_COLS = std::atoi(argv[5]); BOX_ROWS = std::atoi(argv[6]); }
		section_box(upd, eb);
	} else if (std::string(mode) == "epsw") {
		// engine epsw [updates=600] [eps_B=10000] [wall=6] [gas_v=45] — the
		// containment-vs-eps_w ladder {40, 400, 4000} at the leaky corner.
		// Default eps_B MUST exceed PART_EPS (8000): the piston atom rides
		// the same catalog at epsilon = PART_EPS, and the exothermic plank
		// (eps_B > eps_M, STRICT) rejects the whole catalog otherwise.
		const int upd    = (argc > 2) ? std::atoi(argv[2]) : 600;
		const double eb  = (argc > 3) ? std::atof(argv[3]) : 10000.0;
		const int wall   = (argc > 4) ? std::atoi(argv[4]) : 6;
		const double gv  = (argc > 5) ? std::atof(argv[5]) : 45.0;
		section_epsw(upd, eb, wall, gv);
	} else if (std::string(mode) == "piston") {
		// engine piston [gas_v=30] [updates=800] [bore=14] [clear=1] [rows=4]
		const double gv = (argc > 2) ? std::atof(argv[2]) : 30.0;
		const int upd   = (argc > 3) ? std::atoi(argv[3]) : 800;
		if (argc > 4) PISTON_BORE = std::atoi(argv[4]);
		if (argc > 5) PISTON_FORM = std::atoi(argv[5]);   // 0 slab | 1 mono | 2 H-12 | 3 H-8
		if (argc > 6) PISTON_ROWS = std::atoi(argv[6]);
		section_piston(gv, upd);
	} else if (std::string(mode) == "snap") {
		// engine snap [form=5] [gas_v=30] [updates=800] — one charged leg,
		// SVG scene snapshots at update 0 and the end.
		if (argc > 2) PISTON_FORM = std::atoi(argv[2]);
		const double gv = (argc > 3) ? std::atof(argv[3]) : 30.0;
		const int upd   = (argc > 4) ? std::atoi(argv[4]) : 800;
		if (argc > 5) PISTON_GRAV = static_cast<float>(std::atof(argv[5]));
		if (argc > 6) engine_build::gas_mass_ref() = std::atof(argv[6]);
		// Frames must SURVIVE across runs (owner 2026-07-29): every run gets a
		// timestamped prefix, nothing is ever overwritten.
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix;
		prefix = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix.c_str());
		g_snap_prefix = prefix.c_str();
		piston_leg(true, gv, upd, "charged");
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "joint") {
		// engine joint [tilt0_deg=90] [updates=3000] [gravity=-1] [rod_rows=12]
		// — Э4.1: the two-layer pendulum on the hex-cell joint, filmstrip on.
		const double t0 = (argc > 2) ? std::atof(argv[2]) : 90.0;
		const int upd   = (argc > 3) ? std::atoi(argv[3]) : 3000;
		const float g   = (argc > 4) ? static_cast<float>(std::atof(argv[4])) : -1.0f;
		const int rr    = (argc > 5) ? std::atoi(argv[5]) : 12;
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix;
		prefix = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix.c_str());
		g_snap_prefix = prefix.c_str();
		section_joint(t0, upd, g, rr);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "crank") {
		// engine crank [updates=0] [gravity=-1] [rod_rows=12] — Э4.2 assembly;
		// updates 0 = build + the t0 frame only (owner inspects before any run).
		const int upd   = (argc > 2) ? std::atoi(argv[2]) : 0;
		const float g   = (argc > 3) ? static_cast<float>(std::atof(argv[3])) : -1.0f;
		const int rr    = (argc > 4) ? std::atoi(argv[4]) : 12;
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix2;
		prefix2 = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix2.c_str());
		g_snap_prefix = prefix2.c_str();
		section_crank(upd, g, rr);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "assembly") {
		// engine assembly [updates=0] [gravity=-1] [wall=7] [weld=0] — Э4.3
		// full stack; updates 0 = build + the t0 frame only.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 0;
		const float g = (argc > 3) ? static_cast<float>(std::atof(argv[3])) : -1.0f;
		const int wl  = (argc > 4) ? std::atoi(argv[4]) : 4;
		const int wd  = (argc > 5) ? std::atoi(argv[5]) : 1;
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix3;
		prefix3 = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix3.c_str());
		g_snap_prefix = prefix3.c_str();
		section_assembly(upd, g, wl, wd != 0);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "spring") {
		// engine spring [eps_B=1000] [cells=6] [updates=3000] — Э5.0 hex-cell
		// spring: load ladder + settle transient, film on the rows=8 rung.
		const double eb = (argc > 2) ? std::atof(argv[2]) : 1000.0;
		const int nc    = (argc > 3) ? std::atoi(argv[3]) : 6;
		const int upd   = (argc > 4) ? std::atoi(argv[4]) : 3000;
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix4;
		prefix4 = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix4.c_str());
		g_snap_prefix = prefix4.c_str();
		section_spring(eb, nc, upd);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "springcell") {
		// engine springcell [eps_B=500] [updates=0] [load_mass=12] [core=0] —
		// the owner's one-cell rig v3: full-anchor 3-atom nail, unwelded cell,
		// rigid 3-site load bar (mass = the weight knob); core=1 puts the
		// SIGMA_MIN centre in (variant а).
		const double eb = (argc > 2) ? std::atof(argv[2]) : 500.0;
		const int upd   = (argc > 3) ? std::atoi(argv[3]) : 0;
		const double lm = (argc > 4) ? std::atof(argv[4]) : 12.0;
		const double core = (argc > 5) ? std::atof(argv[5]) : 0.0;   // 0 = uniform, else core sigma
		const int tall  = (argc > 6) ? std::atoi(argv[6]) : 0;       // 1 = the tall (fallen-state) cell
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix5;
		prefix5 = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix5.c_str());
		g_snap_prefix = prefix5.c_str();
		section_springcell(eb, upd, lm, core, tall);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "hexstand") {
		// engine hexstand [eps_B=500] [updates=0] — the owner's hex-map rig.
		const double eb = (argc > 2) ? std::atof(argv[2]) : 500.0;
		const int upd   = (argc > 3) ? std::atoi(argv[3]) : 0;
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix6;
		prefix6 = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix6.c_str());
		g_snap_prefix = prefix6.c_str();
		section_hexstand(eb, upd);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "gaswell") {
		// engine gaswell [updates=150] — Э5.1 build + picture, no experiments.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 150;
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix7;
		prefix7 = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix7.c_str());
		g_snap_prefix = prefix7.c_str();
		section_gaswell(upd);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "camstand") {
		// engine camstand [updates=100] — Э5.2 geometry readback of the cam.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 100;
		char stamp[64];
		const std::time_t now = std::time(nullptr);
		std::strftime(stamp, sizeof(stamp), "film_%Y%m%d_%H%M%S", std::localtime(&now));
		static std::string prefix8;
		prefix8 = harness::out_path(stamp);
		std::printf("  [snap] run prefix: %s\n", prefix8.c_str());
		g_snap_prefix = prefix8.c_str();
		section_camstand(upd);
		g_snap_prefix = nullptr;
	} else if (std::string(mode) == "export") {
		// engine export [dir=test_out/export] — editor v1 item 8: the assembly's
		// construction as pc-blueprint files (whole machine + parts + catalog).
		// engine export [dir] [catalogFile=substances.json] — catalogFile is what the
		// written blueprints NAME as their catalog (the client ships ONE merged file).
		const std::string dir = (argc > 2) ? argv[2] : harness::out_path("export");
		const std::string cf = (argc > 3) ? argv[3] : "substances.json";
		section_export(dir, cf);
	} else if (std::string(mode) == "mechprobe") {
		section_mechprobe();
	} else if (std::string(mode) == "save") {
		section_save();
	} else if (std::string(mode) == "all") {
		section_geometry();
		section_build(BUILD_GRAV, 2, 400);
		section_save();
	} else {
		std::printf("unknown engine mode '%s' (known: geom, build [g] [nails] [updates] [rows])\n", mode);
		return 2;
	}

	const int rc = harness::summary();
	std::printf("  RESULT: %s\n", rc == 0 ? "PASS" : "FAIL");
	return rc;
}
