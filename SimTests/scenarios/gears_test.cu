// ============================================================================
// GEAR STAND — the scenario sections + the `gears` dispatcher.
//
// The construction docs, the substance catalog and every wheel builder live
// in gears_wheels.cuh; the census/telemetry/SVG machinery and the shared
// pair-ramp runner live in gears_measure.cuh. The three files compile as ONE
// translation unit (this .cu includes both .cuh) and share one anonymous
// namespace. Full stand reference: the project memory, gears topic.
// ============================================================================

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <map>
#include <string>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "core/configs/simulation_core_config.h"
#include "harness.h"
#include "common/engine_geometry.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "common/scenario_utils.h"
#include "scenarios/gears_test.h"
#include "scenarios/gears_wheels.cuh"
#include "scenarios/gears_measure.cuh"

namespace {

// ---- the draw section ------------------------------------------------------

// Placement: the 3x3 zone's frozen skin is 3 chunks = 37.5 A deep on the
// boundary domains, so everything must stay inside [-37.5, 112.5]^2 (measured
// the hard way: a gear centred at -32 reached x = -57.7 and its whole bonded
// batch was refused by the spawn-vs-skin rule). Three-molecule teeth push the
// outer radius to ~29.5 A — hence the 68 A centre spacing.
constexpr double GEAR_A_CX = 0.0, GEAR_B_CX = 68.0, GEAR_CY = 0.37;
constexpr double VIEW_CX = 34.0, VIEW_HALF = 68.0;

void print_passport(const char* tag, const GearBuild& g)
{
	std::printf("  %-6s hex side m=%d  sigma_hex %.4f  a_h %.4f A\n",
		tag, g.hex_side, g.sigma_hex, R_EQ * g.sigma_hex);
	std::printf("         R_ring %.3f  R_toothV %.3f  R_tip %.3f  R_corner %.3f A  (gap ring-apothem %.2f A)\n",
		g.r_ring, g.r_tooth, g.r_tip, g.r_corner,
		g.r_ring - g.r_corner * 0.86602540378443865);
	std::printf("         molecules %d (rim %d + teeth %d + hex %d)   bonds %d   corner residual %.4f A\n",
		static_cast<int>(g.reqs.size()), g.rim_n, g.teeth_n, g.hex_n,
		static_cast<int>(g.bonds.size()), g.corner_residual);
	std::printf("         nearest undesigned pair %.3f r_e (autoBonds window tops at 1.260)\n",
		undesigned_margin(g));
}

int section_draw(int updates)
{
	harness::section("gears draw: 12-tooth rim + hex core, gaps left empty");

	// Solve the core sigmas BEFORE the catalog exists.
	g_sigma_hex_a = solve_hex_sigma(HEX_M_A);
	g_sigma_hex_b = solve_hex_sigma(HEX_M_B);
	std::printf("  ring: N=%d sigma %.4f  ->  R_ring %.3f A, teeth %d at R %.3f A\n",
		N_RING, SIGMA_RING, ring_radius(), N_TEETH, nest_radius(SIGMA_RING, +1));
	std::printf("  solved core sigmas: m=%d -> %.4f, m=%d -> %.4f (floor %.3f)\n",
		HEX_M_A, g_sigma_hex_a, HEX_M_B, g_sigma_hex_b, SIGMA_MIN_CATALOG);
	REQUIRE(g_sigma_hex_a >= SIGMA_MIN_CATALOG && g_sigma_hex_a <= SIGMA_RING,
		"draw: variant A core sigma lands inside the validator range");
	REQUIRE(g_sigma_hex_b >= SIGMA_MIN_CATALOG && g_sigma_hex_b <= SIGMA_RING,
		"draw: variant B core sigma lands inside the validator range");

	REQUIRE(init_world(), "draw: world initialized (bonds on, formation OFF)");
	REQUIRE(activate_zone_no_tick(-1, 3, 9), "draw: 3x3 constant-active zone up");

	const GearBuild ga = build_gear(GEAR_A_CX, GEAR_CY, HEX_M_A, G_HEX_A);
	const GearBuild gb = build_gear(GEAR_B_CX, GEAR_CY, HEX_M_B, G_HEX_B);
	print_passport("m=3", ga);
	print_passport("m=4", gb);

	int expected_bonds = 0;
	for (const GearBuild* g : { &ga, &gb }) {
		spawn_wheel(*g, "draw: gear batch accepted whole (bonded batches are atomic)");
		expected_bonds += static_cast<int>(g->bonds.size());
	}

	run_updates(4);   // let the spawn land
	const Census birth = census();
	harness::check(birth.ok, "draw: birth census dumps readable");
	std::printf("  birth: molecules rim %d / teeth %d / hexA %d / hexB %d, bonds %lld (expected %d)\n",
		birth.mols[0], birth.mols[1], birth.mols[2], birth.mols[3],
		birth.halves / 2, expected_bonds);
	verify_graph(birth, expected_bonds,
		"draw: the live bond catalog holds exactly the designed graph");

	const std::string prefix = snap_prefix("gears");

	write_gears_svg(prefix + "_birth.svg", VIEW_CX, GEAR_CY, VIEW_HALF);

	if (updates > 0) {
		run_updates(updates);
		const Census later = census();
		harness::check(later.ok, "draw: t-end census dumps readable");
		harness::check(later.halves == birth.halves,
			"draw: no bond ruptured over the settle run (structure born at rest)");
		// Max node displacement, matched by persistent bond tag.
		double worst = 0.0;
		for (const auto& kv : birth.by_tag) {
			auto it = later.by_tag.find(kv.first);
			if (it == later.by_tag.end()) continue;
			const double dd = std::hypot(it->second.x - kv.second.x,
			                             it->second.y - kv.second.y);
			if (dd > worst) worst = dd;
		}
		std::printf("  after %d updates: bonds %lld, max node displacement %.4f A\n",
			updates, later.halves / 2, worst);
		harness::check(worst < 1.0,
			"draw: the assembly holds its shape (max drift under 1 A)");
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_gears_svg(prefix + nm, VIEW_CX, GEAR_CY, VIEW_HALF);
	}

	SimAPI_Shutdown();
	return 0;
}

// The single-gear assembly used by `fill` and `spin`.
struct AssemblyOut {
	int designed_bonds = 0;
	int rotor_id = 0;
	Census birth;
	bool ok = false;
};

AssemblyOut build_assembly(const char* tag)
{
	AssemblyOut out;
	if (!assembly_prelude()) return out;
	const OneGear g = assemble_gear(GEAR_A_CX, GEAR_CY, 0.0);
	if (!g.ok) return out;
	out.designed_bonds = g.designed_bonds;
	out.rotor_id = g.rotor_id;

	run_updates(8);   // let the batch and the payload land
	out.birth = census();
	if (!harness::check(out.birth.ok, "assembly: birth census dumps readable")) return out;
	std::printf("  [%s] birth: bonds %lld (designed %d), rotor payloads %d\n",
		tag, out.birth.halves / 2, out.designed_bonds, out.birth.mols[G_ROTOR]);
	const bool graph_ok = verify_graph(out.birth, out.designed_bonds,
		"assembly: the live bond catalog holds exactly the designed graph");
	const bool rotor_ok = harness::check(out.birth.mols[G_ROTOR] == 1,
		"assembly: the rotator payload materialized");
	out.ok = graph_ok && rotor_ok;
	return out;
}

int section_fill(int updates)
{
	harness::section("gears fill: m=3 gear + 6 supports + 3-molecule teeth + mech rotator");
	const AssemblyOut a = build_assembly("fill");
	if (!a.ok) { SimAPI_Shutdown(); return 1; }

	const std::string prefix = snap_prefix("gearfill");
	write_gears_svg(prefix + "_birth.svg", GEAR_A_CX, GEAR_CY, 34.0, 11.0);

	if (updates > 0) {
		run_updates(updates);
		const Census later = census();
		harness::check(later.ok, "fill: t-end census dumps readable");
		harness::check(later.halves == a.birth.halves, "fill: no bond ruptured over the settle run");
		double worst = 0.0;
		for (const auto& kv : a.birth.by_tag) {
			auto it = later.by_tag.find(kv.first);
			if (it == later.by_tag.end()) continue;
			const double dd = std::hypot(it->second.x - kv.second.x,
			                             it->second.y - kv.second.y);
			if (dd > worst) worst = dd;
		}
		std::printf("  after %d updates: bonds %lld, max node displacement %.4f A\n",
			updates, later.halves / 2, worst);
		harness::check(worst < 1.0, "fill: the assembly holds its shape");
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_gears_svg(prefix + nm, GEAR_A_CX, GEAR_CY, 34.0, 11.0);
	}

	SimAPI_Shutdown();
	return 0;
}

// ---- spin: the gradual ramp (owner 2026-08-06: «раскручивай постепенно») ----
//
// The drive rides the rotator's free THETA (tau = gain*(omega* - omega), the
// mech v2 regulator); omega* climbs a STAIRCASE of `steps` equal increments,
// each held `hold` updates. Every 100 updates the stand samples the rotor's
// omega (the payload's angvel), the GEAR's angle (mean angular displacement
// of the 24 rim molecules about the anchored centre, tag-matched between
// consecutive dumps — wrap-safe at these rates), and the cumulative SLIP =
// rotor angle - gear angle: the spline's scoreboard. A slipping spline shows
// unbounded slip growth; a holding one shows a bounded elastic lag.
int section_spin(double omega_max, int steps, int hold, double gain)
{
	harness::section("gears spin: staircase ramp on the rotator drive");
	const AssemblyOut a = build_assembly("spin");
	if (!a.ok) { SimAPI_Shutdown(); return 1; }
	run_updates(60);   // ride out the payload's intro-lambda before any torque

	const double update_dt =
		static_cast<double>(particle_craft::core::config::base::TIME_STEP)
		* particle_craft::core::config::base::NARROW_PHASE_ITERATIONS;

	const std::string prefix = snap_prefix("gearspin");
	write_gears_svg(prefix + "_t0.svg", GEAR_A_CX, GEAR_CY, 34.0, 11.0);

	std::printf("  ramp: omega* 0 -> %.3f rad/t in %d steps, %d updates each, gain %.0f\n",
		omega_max, steps, hold, gain);
	std::printf("  %8s %9s %11s %11s %11s %9s %7s\n",
		"omega*", "om_rotor", "om_gear", "gear_deg", "slip_deg", "maxdrift", "bonds");

	Census prev = a.birth;
	{
		const Census settled = census();
		if (settled.ok) prev = settled;
	}
	double gear_angle = 0.0, rotor_angle = 0.0;
	double prev_theta = find_rotor(prev, GEAR_A_CX, GEAR_CY).theta;
	bool intact = true;
	for (int k = 1; k <= steps; ++k) {
		const double target = omega_max * k / steps;
		harness::check(SimAPI_SetMechDrive(a.rotor_id, /*dof THETA*/3,
			static_cast<float>(target), static_cast<float>(gain)) == 1,
			"spin: drive step accepted");
		double step_gear = 0.0;
		Census cur;
		for (int h = 0; h < hold; h += 100) {
			run_updates(100);
			cur = census();
			if (!cur.ok) break;
			const double d = mean_rim_delta(prev, cur, GEAR_A_CX, GEAR_CY);
			step_gear += d;
			gear_angle += d;
			const double th = find_rotor(cur, GEAR_A_CX, GEAR_CY).theta;
			double dr = th - prev_theta;
			while (dr > PI) dr -= 2.0 * PI;
			while (dr < -PI) dr += 2.0 * PI;
			rotor_angle += dr;
			prev_theta = th;
			prev = cur;
		}
		if (!cur.ok) { intact = false; break; }
		const double om_gear = step_gear / (hold * update_dt);
		std::printf("  %8.3f %9.4f %11.4f %11.1f %11.2f %9s %7lld\n",
			target, find_rotor(cur, GEAR_A_CX, GEAR_CY).omega, om_gear,
			gear_angle * 180.0 / PI, (rotor_angle - gear_angle) * 180.0 / PI,
			"-", cur.halves / 2);
		if (cur.halves != a.birth.halves) {
			intact = false;
			std::printf("  [spin] BOND COUNT CHANGED at step %d — structure damaged\n", k);
			break;
		}
	}
	harness::check(intact, "spin: structure intact through the ramp (no ruptures)");
	// The spline verdict: after the ramp the gear must be FOLLOWING the rotor —
	// residual slip is elastic lag, not free spin. Gate loosely: less than one
	// spline period (60 deg) of total slip.
	harness::check(std::fabs(rotor_angle - gear_angle) < PI / 3.0,
		"spin: total slip stays under one spline period (the gear follows)");
	std::printf("  total: gear %.1f deg (%.2f rev), rotor %.1f deg, slip %.2f deg\n",
		gear_angle * 180.0 / PI, gear_angle / (2.0 * PI),
		rotor_angle * 180.0 / PI, (rotor_angle - gear_angle) * 180.0 / PI);
	write_gears_svg(prefix + "_end.svg", GEAR_A_CX, GEAR_CY, 34.0, 11.0);

	SimAPI_Shutdown();
	return 0;
}

// ---- pair: two gears in mesh (owner 2026-08-06) -----------------------------
//
// Gear A (driven) at phase 0; gear B (free — its rotator is a plain {X,Y}
// bearing, no drive) half a tooth pitch (15 deg) out of phase, at centre
// distance EXACTLY 2*R_tip: the valley between two teeth has the same local
// geometry as a tooth seat, so at the aligned pose A's tip rests in B's
// valley at zero force, and the mesh runs with a small natural backlash
// (contact engages only under load — cold molecules are pure WCA).
// The ramp rides A's rotator; B follows through the teeth alone.
// MESH WANDER = theta_A + theta_B (1:1 counter-rotation): bounded = the mesh
// holds; 30-deg quantum jumps = a skipped tooth.
//
// `approach` (owner 2026-08-06: «пододвинуть на 3-4 А») shortens the centre
// distance below the zero-force 2*R_tip: the mesh gains contact depth, and
// the price is INTERFERENCE at the valley-bottom pass — the tip compresses
// the valley flanks by ~0.55*approach; the passport line prints the exact
// bottom-pose overlap and WCA force. Both gears are born phase-shifted by a
// QUARTER pitch (7.5 deg) so birth happens in the backlash pose, not with a
// tooth rammed into a valley bottom.
int section_pair(double omega_max, int steps, int hold, double gain, double approach)
{
	harness::section("gears pair: driven + free gear in mesh");
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	const double D = 2.0 * tooth_tip_radius() - approach;
	const double bx = GEAR_A_CX + D;
	std::printf("  centre distance D = %.4f A (2*R_tip - %.2f), gear B phase +15 deg\n",
		D, approach);
	{
		// Bottom-of-valley pass: tip centre at u from the partner's centre,
		// against the flank V pair at R_tooth, half a rim pitch off-axis.
		const double rt = nest_radius(SIGMA_RING, +1);
		const double u = D - tooth_tip_radius();
		const double d_bot = std::sqrt(u * u + rt * rt
			- 2.0 * u * rt * std::cos(PI / N_RING));
		const double re = R_EQ * SIGMA_RING;
		std::printf("  bottom-pose tip->flank: d %.3f vs re %.3f (overlap %+.3f A), "
			"WCA %.0f K/A per flank\n",
			d_bot, re, d_bot - re,
			engine_geom::wca_force(d_bot, SIGMA_RING, ATOM_EPS));
	}
	const OneGear A = assemble_gear(GEAR_A_CX, GEAR_CY, PI / 24.0);
	const OneGear B = assemble_gear(bx, GEAR_CY, PI / 12.0 + PI / 24.0);
	if (!A.ok || !B.ok) { SimAPI_Shutdown(); return 1; }

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "pair: birth census dumps readable");
	const int designed = A.designed_bonds + B.designed_bonds;
	std::printf("  birth: bonds %lld (designed %d), rotor payloads %d\n",
		birth.halves / 2, designed, birth.mols[G_ROTOR]);
	verify_graph(birth, designed,
		"pair: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR] == 2, "pair: both rotator payloads materialized");
	run_updates(60);   // intro-lambda of the payloads

	const double view_cx = GEAR_A_CX + 0.5 * D;

	const std::string prefix = snap_prefix("gearpair");
	write_gears_svg(prefix + "_t0.svg", view_cx, GEAR_CY, 60.0, 6.5);

	RampSpec rs;
	rs.rotor_id = A.rotor_id;
	rs.cx_drv = GEAR_A_CX; rs.cx_brk = bx; rs.cy = GEAR_CY;
	rs.ratio_nom = -1.0;
	rs.omega_max = omega_max; rs.steps = steps; rs.hold = hold; rs.gain = gain;
	rs.tag = "pair";
	rs.hdr_fmt = "  %8s %9s %9s %9s %9s %8s %10s %7s\n";
	rs.row_fmt = "  %8.3f %9.4f %9.4f %9.4f %9.4f %8.2f %10.3f %7lld\n";
	rs.col_rot = "om_rotA"; rs.col_drv = "om_A"; rs.col_brk = "om_B"; rs.col_rev = "rev_A";
	rs.rupture_suffix = " — structure damaged";
	rs.birth_halves = birth.halves;
	double th_a = 0.0, th_b = 0.0;
	harness::check(run_pair_ramp(rs, th_a, th_b),
		"pair: structures intact through the ramp (no ruptures)");
	// The transmission verdict: 1:1 counter-rotation, and the mesh wander must
	// stay under one tooth pitch (30 deg) — no skipped teeth.
	harness::check(std::fabs(th_a + th_b) < PI / 6.0,
		"pair: mesh wander stays under one tooth pitch (no skip)");
	std::printf("  total: A %.1f deg (%.2f rev), B %.1f deg, mesh wander %.2f deg\n",
		th_a * 180.0 / PI, th_a / (2.0 * PI), th_b * 180.0 / PI,
		(th_a + th_b) * 180.0 / PI);
	write_gears_svg(prefix + "_end.svg", view_cx, GEAR_CY, 60.0, 6.5);

	SimAPI_Shutdown();
	return 0;
}

// ---- six: the 6-tooth wheel meshing the 12-tooth (owner 2026-08-06) --------
//
// N = 12 is the UNIQUE ring where the m=1 hex of the RING atom itself seats
// exactly (cot(pi/12)/2 - sqrt3/2 = 1), so the small wheel is ONE substance:
// rim 12 + V-belt 12 + 6 tips, and its whole core is the 7-site mech hub —
// a rim-and-hub wheel with no bonded core at all. The pair stands at
// D = R_tip24 + R_tip12, big tooth seated in the small wheel's vacant tip
// site at rest (phase: big 0, small +30 deg). Transmission ratio -2:1 —
// measured by `pair`-style ramp later; this section builds and draws.
int section_six(int updates)
{
	harness::section("gears six: the 6-tooth wheel meshing the 12-tooth");
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	const int N6 = 12;
	const double D = tooth_tip_radius() + tooth_tip_radius(N6);
	const double sx = GEAR_A_CX + D;
	std::printf("  small wheel: N=%d, R_ring %.3f, V %.3f, tip %.3f A (one atom, sigma %.2f);"
		"  D = %.4f A\n",
		N6, ring_radius(N6), nest_radius(SIGMA_RING, +1, N6), tooth_tip_radius(N6),
		SIGMA_RING, D);

	// The BIG wheel — the existing full assembly (supports, 13-site rotor).
	const OneGear big = assemble_gear(GEAR_A_CX, GEAR_CY, 0.0);
	if (!big.ok) { SimAPI_Shutdown(); return 1; }

	// The SMALL wheel: rim + teeth + 3 rim-welded cage blockers, phase +30 deg
	// (a vacant tip site faces the big wheel). The core = the TREFOIL hub
	// (centre + 3 petals at the corner nests the blockers leave free).
	GearBuild s = build_gear(sx, GEAR_CY, /*hex*/0, G_HEX_A, 0.0, PI / 6.0, N6,
		/*hub_blockers*/3);
	spawn_wheel(s, "six: small-wheel batch accepted whole",
		sx, GEAR_CY, PI / N6 + PI / 6.0, G_ROTOR3, "six: trefoil hub mech body accepted");

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "six: birth census dumps readable");
	const int designed = big.designed_bonds + static_cast<int>(s.bonds.size());
	std::printf("  birth: bonds %lld (designed %d = big %d + small %d), rotor %d, hub %d\n",
		birth.halves / 2, designed, big.designed_bonds,
		static_cast<int>(s.bonds.size()), birth.mols[G_ROTOR], birth.mols[G_ROTOR3]);
	verify_graph(birth, designed,
		"six: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR] == 1 && birth.mols[G_ROTOR3] == 1,
		"six: both hubs materialized");

	const std::string prefix = snap_prefix("gearsix");
	write_gears_svg(prefix + "_birth.svg", GEAR_A_CX + 17.0, GEAR_CY, 48.0, 8.0);

	if (updates > 0) {
		run_updates(updates);
		const Census later = census();
		harness::check(later.ok, "six: t-end census readable");
		harness::check(later.halves == birth.halves, "six: no bond ruptured over the settle");
		double worst = 0.0;
		for (const auto& kv : birth.by_tag) {
			auto it = later.by_tag.find(kv.first);
			if (it == later.by_tag.end()) continue;
			const double dd = std::hypot(it->second.x - kv.second.x,
			                             it->second.y - kv.second.y);
			if (dd > worst) worst = dd;
		}
		std::printf("  after %d updates: bonds %lld, max node displacement %.4f A\n",
			updates, later.halves / 2, worst);
		harness::check(worst < 1.0, "six: the pair holds its shape");
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_gears_svg(prefix + nm, GEAR_A_CX + 17.0, GEAR_CY, 48.0, 8.0);
	}

	SimAPI_Shutdown();
	return 0;
}

// ---- sixspin: ramp the 6x12 pair (ratio -2) ---------------------------------
int section_sixspin(double omega_max, int steps, int hold, double gain)
{
	harness::section("gears sixspin: 12-tooth drives the 6-tooth, ratio -2");
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	const int N6 = 12;
	const double D = tooth_tip_radius() + tooth_tip_radius(N6);
	const double sx = GEAR_A_CX + D;
	std::printf("  D = %.4f A;  expected ratio om_small/om_big = -2\n", D);
	const double clearance = transit_sweep(N_RING, 0.0, N6, PI / 6.0, D, true);
	harness::check(clearance > -0.5,
		"sixspin: transit interference stays under half a bond length");

	const OneGear big = assemble_gear(GEAR_A_CX, GEAR_CY, 0.0);
	if (!big.ok) { SimAPI_Shutdown(); return 1; }
	GearBuild s = build_gear(sx, GEAR_CY, 0, G_HEX_A, 0.0, PI / 6.0, N6,
		/*hub_blockers*/3);
	spawn_wheel(s, "sixspin: small-wheel batch accepted whole",
		sx, GEAR_CY, PI / N6 + PI / 6.0, G_ROTOR3, "sixspin: trefoil hub accepted");

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "sixspin: birth census dumps readable");
	const int designed = big.designed_bonds + static_cast<int>(s.bonds.size());
	verify_graph(birth, designed,
		"sixspin: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR] == 1 && birth.mols[G_ROTOR3] == 1,
		"sixspin: both hubs materialized");
	run_updates(60);   // intro-lambda

	const std::string prefix = snap_prefix("gearsixspin");
	write_gears_svg(prefix + "_t0.svg", GEAR_A_CX + 17.0, GEAR_CY, 48.0, 8.0);

	// Mesh wander for ratio -2: theta_small + 2*theta_big; a skipped tooth
	// of the small wheel would jump it by 60 deg.
	RampSpec rs;
	rs.rotor_id = big.rotor_id;
	rs.cx_drv = GEAR_A_CX; rs.cx_brk = sx; rs.cy = GEAR_CY;
	rs.ratio_nom = -2.0;
	rs.omega_max = omega_max; rs.steps = steps; rs.hold = hold; rs.gain = gain;
	rs.tag = "sixspin";
	rs.col_rot = "om_rotB"; rs.col_drv = "om_big"; rs.col_brk = "om_small"; rs.col_rev = "rev_big";
	rs.birth_halves = birth.halves;
	double th_b = 0.0, th_s = 0.0;
	harness::check(run_pair_ramp(rs, th_b, th_s),
		"sixspin: structures intact through the ramp (no ruptures)");
	harness::check(std::fabs(th_s + 2.0 * th_b) < PI / 3.0,
		"sixspin: mesh wander stays under one small-wheel pitch (no skip)");
	std::printf("  total: big %.1f deg (%.2f rev), small %.1f deg (%.2f rev), wander %.2f deg\n",
		th_b * 180.0 / PI, th_b / (2.0 * PI), th_s * 180.0 / PI, th_s / (2.0 * PI),
		(th_s + 2.0 * th_b) * 180.0 / PI);
	write_gears_svg(prefix + "_end.svg", GEAR_A_CX + 17.0, GEAR_CY, 48.0, 8.0);

	SimAPI_Shutdown();
	return 0;
}

// ---- cam: 24-tooth wheel driven by the 12-tooth pinion (ratio -1/2) ---------
//
// The camshaft need (owner 2026-08-06): the crank rides the 12-tooth wheel;
// the cams must turn at HALF crank speed -> a 24-tooth wheel, N=48, core m=7
// (its own atom D, solved ~4.34 — 97% of max). The crescent here is ~8.9 A
// deep (the ring-to-apothem gap grows as ~0.134*R + 3.8): the historic
// two-molecule axis strut (S+S, one 0.09-A-compressed bond) was superseded by
// the FOUR ARC PROPS per crescent (owner: three bonds each, struts removed) —
// rim-nested at +/-1 and +/-2 bisector steps, sigma solved so the hex-side
// contact lands exactly at rest; the far-node bond variant was computed and
// rejected (the near hex node blocks the deeper nest: -0.3..-1.0 A overlap).
// `folk` (owner 2026-08-07, the survival-mode probe): NO special-sigma arc
// atoms — the D lattice itself grows THREE nodes into each crescent (axial
// (5,3),(4,4),(3,5); the row's outer nodes (6,2)/(2,6) are geometrically
// impossible — they ram rim molecules at -1.2 A). All lattice bonds exact;
// rim links taken wherever the lattice lands near rest: |d - re| <= 0.25 A
// admits four per crescent (two born -0.19 compressed, two +0.23 stretched —
// the first deliberate TOLERANCE-fit joints of the family).
int section_cam(double omega_max, int steps, int hold, double gain, bool folk)
{
	harness::section(folk
		? "gears cam FOLK: lattice-extension arcs, no special atoms"
		: "gears cam: 12-tooth pinion drives the 24-tooth wheel, ratio -1/2");
	if (!assembly_prelude(4)) { SimAPI_Shutdown(); return 1; }

	const int N48 = 48, M_D = 7;
	const double CY = 37.37, G24X = 12.0;
	const double D = tooth_tip_radius(N48) + tooth_tip_radius();
	const double pinx = G24X + D;
	std::printf("  24T wheel: N=%d m=%d sigma_D %.4f, R_ring %.3f, V %.3f, tip %.3f;  D = %.4f\n",
		N48, M_D, g_sigma_hex_d, ring_radius(N48),
		nest_radius(SIGMA_RING, +1, N48), tooth_tip_radius(N48), D);
	REQUIRE(g_sigma_hex_d >= SIGMA_MIN_CATALOG && g_sigma_hex_d <= SIGMA_RING,
		"cam: D-core sigma lands inside the validator range");
	const double clearance = transit_sweep(N48, 0.0, N_RING, PI / 12.0, D, true);
	harness::check(clearance > -0.5,
		"cam: transit interference stays under half a bond length");

	// The 24T wheel: carved D core + six 4-prop arcs (or the folk lattice-
	// extension arcs) + the D rotor — the shared builder. (The two-molecule
	// axis struts are RETIRED — owner 2026-08-06: the four rim-nested props
	// carry the crescent alone; their hex bonds cover the same side nodes the
	// strut used to hold.)
	GearBuild g = build_cam24_wheel(G24X, CY, folk, /*verbose*/true,
		"cam: every prop anchor located");
	if (!folk) {
		std::printf("  props: sigma1 %.4f (+/-7.5 deg, rests on t3/t4), sigma2 %.4f (+/-15 deg, on t2/t5) — 3 bonds each, all at rest\n",
			g_sigma_prop1, g_sigma_prop2);
		std::printf("  centre: sigma0 %.4f at axis r %.4f — 4 bonds (2 props + t3/t4), all at rest; rim untouched\n",
			g_sigma_prop0, g_prop0_r);
	}

	spawn_wheel(g, "cam: 24T batch accepted whole",
		G24X, CY, PI / N48, G_ROTOR_D, "cam: D rotor accepted");

	// The pinion: the standard 12-tooth assembly, phase +15 deg.
	const OneGear pin = assemble_gear(pinx, CY, PI / 12.0);
	if (!pin.ok) { SimAPI_Shutdown(); return 1; }

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "cam: birth census dumps readable");
	const int designed = static_cast<int>(g.bonds.size()) + pin.designed_bonds;
	std::printf("  birth: bonds %lld (designed %d = 24T %d + pinion %d), rotors D %d / A %d\n",
		birth.halves / 2, designed, static_cast<int>(g.bonds.size()),
		pin.designed_bonds, birth.mols[G_ROTOR_D], birth.mols[G_ROTOR]);
	verify_graph(birth, designed,
		"cam: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR_D] == 1 && birth.mols[G_ROTOR] == 1,
		"cam: both rotors materialized");
	run_updates(60);

	const double view_cx = 39.3, view_half = 78.0;

	const std::string prefix = snap_prefix("gearcam");
	write_gears_svg(prefix + "_t0.svg", view_cx, CY, view_half, 5.0);

	// Mesh wander for -1/2: th_pin + 2*th_cam; a skipped pinion tooth = 30 deg.
	RampSpec rs;
	rs.rotor_id = pin.rotor_id;
	rs.cx_drv = pinx; rs.cx_brk = G24X; rs.cy = CY;
	rs.brk_rmax = 45.0;
	rs.ratio_nom = -0.5;
	rs.omega_max = omega_max; rs.steps = steps; rs.hold = hold; rs.gain = gain;
	rs.tag = "cam"; rs.who = "pinion ";
	rs.col_rot = "om_rotP"; rs.col_drv = "om_pin"; rs.col_brk = "om_cam"; rs.col_rev = "rev_pin";
	rs.birth_halves = birth.halves;
	double th_p = 0.0, th_c = 0.0;
	harness::check(run_pair_ramp(rs, th_p, th_c),
		"cam: structures intact through the ramp (no ruptures)");
	harness::check(std::fabs(th_p + 2.0 * th_c) < PI / 6.0,
		"cam: mesh wander stays under one pinion pitch (no skip)");
	std::printf("  total: pinion %.1f deg (%.2f rev), cam wheel %.1f deg (%.2f rev), wander %.2f deg\n",
		th_p * 180.0 / PI, th_p / (2.0 * PI), th_c * 180.0 / PI, th_c / (2.0 * PI),
		(th_p + 2.0 * th_c) * 180.0 / PI);
	write_gears_svg(prefix + "_end.svg", view_cx, CY, view_half, 5.0);

	SimAPI_Shutdown();
	return 0;
}

// ---- mono: ONE-substance wheels (owner 2026-08-07: «просто хочу посмотреть»)
//
// Both wheels of the cam pair rebuilt with the core at the RING sigma:
//  * 12T: hex m=3 of W — the corners land 0.34 A outside their nests, so the
//    12 corner-rim bonds are born 0.29 A COMPRESSED (legal: 4.74 > the 4.48
//    window floor). Supports removed (owner).
//  * 24T: m=7 of W is impossible (corners ram the rim at -1 A, bond births
//    below the window floor -> the batch would be refused). The honest
//    maximum is m=6 + the full extension row = «m=7 minus its corners»; the
//    folk 0.25 A threshold finds NO rim links (nearest candidate +0.94), so
//    the core is a FREE-FIT DISC — caged by shape, ~0.9 A of play, zero
//    bonds to the rim.
// Hubs: the 13-site W-lattice rotator seats the mono core exactly.
int section_mono(double omega_max, int steps, int hold, double gain)
{
	harness::section("gears mono: classic 12T drives the one-substance stretched 24T");
	if (!assembly_prelude(4)) { SimAPI_Shutdown(); return 1; }

	const int N48 = 48;
	const double CY = 37.37, G24X = 12.0;

	// The 24T mono wheel, STRETCHED-RING revision (owner 2026-08-07: «углы
	// возвращаем, опора в середину каждой грани, просто растяни кольцо») —
	// the shared builder; verbose reprints the historic solve/support lines.
	double tip48 = 0.0;
	GearBuild g = build_mono24_wheel(G24X, CY, tip48, /*verbose*/true);
	const double D = tip48 + tooth_tip_radius();
	const double pinx = G24X + D;
	spawn_wheel(g, "mono: 24T batch accepted whole",
		G24X, CY, PI / N48, G_ROTOR_W, "mono: 24T W-rotor accepted");

	// The 12T: back to the CLASSIC two-substance assembly (owner 2026-08-07:
	// «верни как была» — hex-A core, C supports, A-lattice rotor).
	const OneGear pin = assemble_gear(pinx, CY, PI / 12.0);
	if (!pin.ok) { SimAPI_Shutdown(); return 1; }

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "mono: birth census dumps readable");
	const int designed = static_cast<int>(g.bonds.size()) + pin.designed_bonds;
	std::printf("  birth: bonds %lld (designed %d = 24T %d + 12T %d), rotors W %d / A %d\n",
		birth.halves / 2, designed, static_cast<int>(g.bonds.size()),
		pin.designed_bonds, birth.mols[G_ROTOR_W], birth.mols[G_ROTOR]);
	verify_graph(birth, designed,
		"mono: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR_W] == 1 && birth.mols[G_ROTOR] == 1,
		"mono: both rotors materialized");
	run_updates(60);   // intro-lambda of the payloads

	const std::string prefix = snap_prefix("gearmono");
	write_gears_svg(prefix + "_t0.svg", 39.3, CY, 78.0, 5.0);

	RampSpec rs;
	rs.rotor_id = pin.rotor_id;
	rs.cx_drv = pinx; rs.cx_brk = G24X; rs.cy = CY;
	rs.brk_rmax = 45.0;
	rs.ratio_nom = -0.5;
	rs.omega_max = omega_max; rs.steps = steps; rs.hold = hold; rs.gain = gain;
	rs.tag = "mono"; rs.who = "pinion ";
	rs.col_rot = "om_rotP"; rs.col_drv = "om_pin"; rs.col_brk = "om_24T"; rs.col_rev = "rev_pin";
	rs.birth_halves = birth.halves;
	double th_p = 0.0, th_c = 0.0;
	harness::check(run_pair_ramp(rs, th_p, th_c),
		"mono: structures intact through the ramp (no ruptures)");
	harness::check(std::fabs(th_p + 2.0 * th_c) < PI / 6.0,
		"mono: mesh wander stays under one pinion pitch (no skip)");
	std::printf("  total: pinion %.1f deg (%.2f rev), 24T %.1f deg (%.2f rev), wander %.2f deg\n",
		th_p * 180.0 / PI, th_p / (2.0 * PI), th_c * 180.0 / PI, th_c / (2.0 * PI),
		(th_p + 2.0 * th_c) * 180.0 / PI);
	// Shape after the whole ramp: deformation of the 24T vs birth with the
	// accumulated rigid rotation removed (ownership from ITS spawn list).
	{
		const Census fin = census();
		if (fin.ok) {
			std::map<uint32_t, int> owner;
			for (const auto& kv : birth.by_tag) {
				double b24 = 1e30;
				for (const auto& r : g.reqs) {
					b24 = std::fmin(b24, std::hypot(kv.second.x - r.worldX,
					                                kv.second.y - r.worldY));
				}
				owner[kv.first] = (b24 < 0.2) ? 0 : 1;
			}
			double th = 0.0;
			const double res24 = wheel_residual(birth, fin, G24X, CY, owner, 0, th);
			std::printf("  24T shape after the ramp: deformation %.3f A (rigid rotation removed)\n",
				res24);
		}
	}
	write_gears_svg(prefix + "_end.svg", 39.3, CY, 78.0, 5.0);

	SimAPI_Shutdown();
	return 0;
}

// ---- hexa: the pure-hex wheel (owner 2026-08-07: «не будем ей мешать») ------
//
// The 12-tooth wheel fully degenerated into what it wanted to be: a hex
// patch m=4 of ONE substance with a tooth nested on every SECOND boundary
// edge (24 edges -> 12 teeth, uniform 2a arc pitch). EVERY bond in the wheel
// is born exactly at rest — the most «народная» part of the family. The
// price is kinematic, not material: a flat side's reach toward a partner
// swings as 1/cos(delta), delta up to 30 deg (+15.5% of radius), so in a
// FIXED-centre mesh the mid-side teeth pass dead — see the sweep numbers in
// the session log; hex wheels want belts/chains, round rims want gears.
int section_hexa(int updates)
{
	harness::section("gears hexa: pure-hex m=4 wheel, 2 teeth per side, one substance");
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	const int m = 4;
	const double a = R_EQ * SIGMA_RING;
	const double H = 0.86602540378443865;
	const double CX = 0.0, CY = 0.37;

	GearBuild g;
	auto add = [&](int type, double x, double y) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type;
		r.worldX = CX + x;
		r.worldY = CY + y;
		g.reqs.push_back(r);
	};
	// The patch, minus the 13-node rotor pocket.
	for (int p = -m; p <= m; ++p) {
		for (int q = -m; q <= m; ++q) {
			if (std::abs(p + q) > m) continue;
			const double lx = a * (p + 0.5 * q), ly = a * H * q;
			if (std::sqrt(lx * lx + ly * ly) < 1.8 * a) continue;
			add(G_RIM, lx, ly);
		}
	}
	// Teeth: nested apex on every second boundary edge.
	for (int k = 0; k < 6; ++k) {
		const double x0 = m * a * std::cos(PI / 3.0 * k);
		const double y0 = m * a * std::sin(PI / 3.0 * k);
		const double x1 = m * a * std::cos(PI / 3.0 * (k + 1));
		const double y1 = m * a * std::sin(PI / 3.0 * (k + 1));
		const double nx = std::cos(PI / 3.0 * k + PI / 6.0);
		const double ny = std::sin(PI / 3.0 * k + PI / 6.0);
		for (int j = 0; j < m; ++j) {
			if ((k * m + j) % 2 != 0) continue;
			add(G_TOOTH,
				x0 + (x1 - x0) * (j + 0.5) / m + H * a * nx,
				y0 + (y1 - y0) * (j + 0.5) / m + H * a * ny);
		}
	}
	// Every pair at the lattice pitch — the whole wheel is exact.
	for (size_t i = 0; i < g.reqs.size(); ++i) {
		for (size_t j = i + 1; j < g.reqs.size(); ++j) {
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[j].worldX,
			                            g.reqs[i].worldY - g.reqs[j].worldY);
			if (d <= 1.05 * a) g.bonds.push_back({ static_cast<int>(i), 0,
			                                       static_cast<int>(j), 0 });
		}
	}
	std::printf("  hexa wheel: %d molecules (%d teeth), %d bonds, ALL at rest; one atom sigma %.2f\n",
		static_cast<int>(g.reqs.size()), 12, static_cast<int>(g.bonds.size()), SIGMA_RING);

	spawn_wheel(g, "hexa: batch accepted whole",
		CX, CY, 0.0, G_ROTOR_W, "hexa: W-rotor accepted");

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "hexa: birth census readable");
	verify_graph(birth, static_cast<int>(g.bonds.size()),
		"hexa: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR_W] == 1, "hexa: rotor materialized");

	const std::string prefix = snap_prefix("gearhexa");
	write_gears_svg(prefix + "_birth.svg", CX, CY, 32.0, 12.0);

	if (updates > 0) {
		run_updates(updates);
		const Census later = census();
		harness::check(later.ok && later.halves == birth.halves,
			"hexa: no bond ruptured over the settle");
		double worst = 0.0;
		for (const auto& kv : birth.by_tag) {
			auto it = later.by_tag.find(kv.first);
			if (it == later.by_tag.end()) continue;
			const double dd = std::hypot(it->second.x - kv.second.x,
			                             it->second.y - kv.second.y);
			if (dd > worst) worst = dd;
		}
		std::printf("  after %d updates: bonds %lld, max node displacement %.4f A\n",
			updates, later.halves / 2, worst);
		harness::check(worst < 1.0, "hexa: the wheel holds its shape");
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_gears_svg(prefix + nm, CX, CY, 32.0, 12.0);
	}

	SimAPI_Shutdown();
	return 0;
}

// ---- square: the zero-strain wheel section (builder in gears_wheels.cuh) ----

int section_square(int updates)
{
	harness::section("gears square: the zero-strain wheel (hex ring + square-lattice skirt)");
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	const double CX = 0.0, CY = 0.37;
	GearBuild g = build_square_wheel(CX, CY);
	const double aW = R_EQ * SIGMA_RING;
	std::printf("  teeth v1 (default): 12 at a uniform 30-deg pitch; radii alternate %.3f / %.3f A\n",
		(3.0 + 1.7320508) * aW,
		(3.0 * 0.86602540378443865 + 1.0 + 0.86602540378443865) * aW);
	const int expect_bonds = 141;
	std::printf("  wheel: %d molecules (18 ring + 15 core + 24 skirt + %d teeth mols), %d bonds "
		"(expect %d), margin %.3f r_e\n",
		static_cast<int>(g.reqs.size()), static_cast<int>(g.reqs.size()) - 57,
		static_cast<int>(g.bonds.size()), expect_bonds, undesigned_margin(g));
	harness::check(static_cast<int>(g.bonds.size()) == expect_bonds,
		"square: the designed graph is complete");

	// The trefoil hub, FREE FIT (owner: «сваривать не будем») — its petals sit
	// on the vacant 0/120/240 nodes, every lattice contact at exactly 1.0a =
	// contact equilibrium. No BondZone -> no latent-heat bomb -> no anneal.
	spawn_wheel(g, "square: batch accepted whole",
		CX, CY, 0.0, G_ROTOR3, "square: trefoil hub accepted");

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "square: birth census readable");
	verify_graph(birth, static_cast<int>(g.bonds.size()),
		"square: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR3] == 1, "square: trefoil hub materialized");
	std::printf("  energy at birth: E_buf %.1f K (%d mols), kin %.1f K\n",
		birth.e_buf, birth.e_buf_n, birth.kin);

	const std::string prefix = snap_prefix("gearsquare");
	write_gears_svg(prefix + "_birth.svg", CX, CY, 26.0, 14.0);

	if (updates > 0) {
		run_updates(updates);
		const Census later = census();
		harness::check(later.ok && later.halves == birth.halves,
			"square: no bond ruptured over the free run");
		std::map<uint32_t, int> owner;
		for (const auto& kv : birth.by_tag) owner[kv.first] = 0;
		double thsp = 0.0;
		const double def = wheel_residual(birth, later, CX, CY, owner, 0, thsp);
		std::printf("  after %d FREE updates (no thermostat, ever): drift %.3f A (rigid %.2f deg); kin %.0f K, E_buf %.0f K (%d mols)\n",
			updates, def, thsp * 180.0 / PI, later.kin, later.e_buf, later.e_buf_n);
		harness::check(def < 0.2, "square: zero strain = zero motion (drift < 0.2 A, cold by construction)");
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_gears_svg(prefix + nm, CX, CY, 26.0, 14.0);
	}

	SimAPI_Shutdown();
	return 0;
}

// ---- hex7: the layered-ring wheel section (builder in gears_wheels.cuh) -----

int section_hex7(int updates)
{
	harness::section("gears hex7: hex of 7 + rectangular storeys = the exact N=12 ring");
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	const double a = R_EQ * SIGMA_RING, re = a;
	const double CX = 0.0, CY = 0.37;
	// The LINKED crown is the standard form (owner 2026-08-07): the closed
	// ring of exact inter-teeth bonds is the HOOP that stabilizes the whole
	// metastable square masonry — without it the ramp collapsed the layers
	// into a hex lattice (hexpair experiment A).
	GearBuild g = build_hex7_wheel(CX, CY, true);
	const double R12 = std::sqrt(2.0 + 1.7320508) * a;
	std::printf("  storey ring: 12 molecules on R = %.4f A = r_e/(2 sin 15) = %.4f A — the exact N=12 rim;\n"
		"  12 identical hollows at an exact 30-deg pitch, one nest radius\n",
		R12, re / (2.0 * std::sin(PI / 12.0)));
	std::printf("  square storey + inserts: the WAVY 18-ring, radii %.4f/%.4f A, all 18 chords r_e\n",
		2.9093129 * a, 2.7320508 * a);
	std::printf("  LAYER 4 (tooth bed): 24 nodes on the EXACT 15-deg grid, radii %.4f/%.4f A "
		"(natural R(24) = %.4f), all 24 chords r_e\n",
		3.7320508 * a, 3.8637033 * a, a / (2.0 * std::sin(PI / 24.0)));
	std::printf("  TEETH: 12 congruent 3-mol teeth, tips %.4f A EXACTLY on the 15+30k rays (one radius, 30-deg pitch)\n",
		5.2781746 * a);
	std::printf("  wheel: %d molecules (3 fillers + 12 + 18 + 24 + 36 teeth), %d bonds "
		"(expect 198 = 186 + 12 crown links), margin %.3f r_e\n",
		static_cast<int>(g.reqs.size()), static_cast<int>(g.bonds.size()),
		undesigned_margin(g));
	harness::check(static_cast<int>(g.bonds.size()) == 198, "hex7: the designed graph is 198 bonds");

	spawn_wheel(g, "hex7: batch accepted whole",
		CX, CY, 0.0, G_ROTOR3, "hex7: trefoil hub accepted");

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "hex7: birth census readable");
	verify_graph(birth, static_cast<int>(g.bonds.size()),
		"hex7: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR3] == 1, "hex7: trefoil hub materialized");
	std::printf("  energy at birth: E_buf %.1f K (%d mols), kin %.1f K\n",
		birth.e_buf, birth.e_buf_n, birth.kin);

	const std::string prefix = snap_prefix("gearhex7");
	write_gears_svg(prefix + "_birth.svg", CX, CY, 31.0, 12.0);

	if (updates > 0) {
		run_updates(updates);
		const Census later = census();
		harness::check(later.ok && later.halves == birth.halves,
			"hex7: no bond ruptured over the free run");
		// This wheel has NO mech hub — it free-floats, and the float-level
		// birth impulse slowly translates AND spins it. Shape = residual
		// after removing BOTH (COM shift + Kabsch rotation).
		const FreeShape fs = shape_residual_free(birth, later);
		std::printf("  after %d FREE updates: shape residual %.3f A (free body: COM drift %.3f A, spin %.2f deg removed); kin %.0f K, E_buf %.0f K\n",
			updates, fs.residual, fs.com_drift, fs.spin * 180.0 / PI,
			later.kin, later.e_buf);
		harness::check(fs.residual < 0.2, "hex7: zero strain = zero shape change");
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_gears_svg(prefix + nm, CX, CY, 31.0, 12.0);
	}

	SimAPI_Shutdown();
	return 0;
}

// ---- hex19: hex of 19 + rectangular storeys of 3 + one hex shell ------------
//
// Owner 2026-08-07: the hex7 recipe scaled up — base = the m=2 hex patch (19
// molecules), a row of THREE storey molecules over each face (square cells,
// corner closures exact by the 2·sin30 identity), then ONE outer shell in hex
// packing (a nest over every skirt chord). The skirt is a WAVY 18-ring — all
// 18 chords exactly r_e but radii alternate 2.7321a (over face mids) /
// 2.9093a (over corner ends), straddling the natural R(18) = 2.8794a: the
// exact regular 18-gon does not exist on hex angles, this is its zero-strain
// stand-in. The outer shell: 12 nests @3.6332a (in-face, bonded in PAIRS at
// exactly r_e) + 6 closure nests @3.7321a = (2+sqrt3)a, gaps 1.414 to their
// neighbours. 55 molecules, 120 bonds, every one at rest.
int section_hex19(int updates)
{
	harness::section("gears hex19: m=2 hex + storey rows of 3 + one hex shell");
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	const double a = R_EQ * SIGMA_RING, re = a;
	const double CX = 0.0, CY = 0.37;

	GearBuild g;
	auto add = [&](int type, double x, double y) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type;
		r.worldX = CX + x;
		r.worldY = CY + y;
		g.reqs.push_back(r);
	};
	// The m=2 hex patch: 19 molecules.
	for (int p = -2; p <= 2; ++p) {
		for (int q = -2; q <= 2; ++q) {
			if (std::abs(p + q) > 2) continue;
			add(G_RIM, a * (p + 0.5 * q), a * 0.86602540378443865 * q);
		}
	}
	// The storeys (3 per face) + the outer hex shell (nests over every skirt
	// chord: two in-face per face + one per corner closure).
	for (int k = 0; k < 6; ++k) {
		const double x0 = 2.0 * a * std::cos(PI / 3.0 * k);
		const double y0 = 2.0 * a * std::sin(PI / 3.0 * k);
		const double x1 = 2.0 * a * std::cos(PI / 3.0 * (k + 1));
		const double y1 = 2.0 * a * std::sin(PI / 3.0 * (k + 1));
		const double nx = std::cos(PI / 3.0 * k + PI / 6.0);
		const double ny = std::sin(PI / 3.0 * k + PI / 6.0);
		for (int j = 0; j < 3; ++j) {
			add(G_TOOTH, x0 + (x1 - x0) * j / 2.0 + a * nx,
			             y0 + (y1 - y0) * j / 2.0 + a * ny);
		}
		const double h1 = 1.0 + 0.86602540378443865;
		for (int j = 0; j < 2; ++j) {
			add(G_RIM, x0 + (x1 - x0) * (j + 0.5) / 2.0 + a * h1 * nx,
			           y0 + (y1 - y0) * (j + 0.5) / 2.0 + a * h1 * ny);
		}
		add(G_RIM, (2.0 + 1.7320508) * a * std::cos(PI / 3.0 * k),
		           (2.0 + 1.7320508) * a * std::sin(PI / 3.0 * k));
	}
	for (size_t i = 0; i < g.reqs.size(); ++i) {
		for (size_t j = i + 1; j < g.reqs.size(); ++j) {
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[j].worldX,
			                            g.reqs[i].worldY - g.reqs[j].worldY);
			if (d > 0.9 * re && d <= 1.05 * re) g.bonds.push_back({ static_cast<int>(i), 0,
			                                                       static_cast<int>(j), 0 });
		}
	}
	std::printf("  skirt: WAVY 18-ring, chords all r_e, radii %.4f/%.4f A (natural R(18) = %.4f);\n"
		"  outer shell: 12 nests @%.4f + 6 closures @%.4f A\n",
		2.7320508 * a, 2.9093129 * a, a / (2.0 * std::sin(PI / 18.0)),
		3.6326510 * a, 3.7320508 * a);
	std::printf("  wheel: %d molecules (19 + 18 + 18), %d bonds (expect 120), margin %.3f r_e\n",
		static_cast<int>(g.reqs.size()), static_cast<int>(g.bonds.size()),
		undesigned_margin(g));
	harness::check(static_cast<int>(g.bonds.size()) == 120, "hex19: the designed graph is 120 bonds");

	spawn_wheel(g, "hex19: batch accepted whole");

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "hex19: birth census readable");
	verify_graph(birth, static_cast<int>(g.bonds.size()),
		"hex19: the live bond catalog holds exactly the designed graph");

	const std::string prefix = snap_prefix("gearhex19");
	write_gears_svg(prefix + "_birth.svg", CX, CY, 24.0, 15.0);

	if (updates > 0) {
		run_updates(updates);
		const Census later = census();
		harness::check(later.ok && later.halves == birth.halves,
			"hex19: no bond ruptured over the free run");
		const FreeShape fs = shape_residual_free(birth, later);
		std::printf("  after %d FREE updates: shape residual %.3f A (COM drift %.3f A, spin %.2f deg removed); kin %.0f K, E_buf %.0f K\n",
			updates, fs.residual, fs.com_drift, fs.spin * 180.0 / PI,
			later.kin, later.e_buf);
		harness::check(fs.residual < 0.2, "hex19: zero strain = zero shape change");
		char nm[64];
		std::snprintf(nm, sizeof(nm), "_t%d.svg", updates);
		write_gears_svg(prefix + nm, CX, CY, 24.0, 15.0);
	}

	SimAPI_Shutdown();
	return 0;
}

// ---- hexpair: the layered hex7 12T drives the folk mono-24T (ratio -1/2) ----
//
// Owner 2026-08-07: two experiments — link_teeth 0 (independent teeth, the
// family law) vs 1 (neighbouring teeth's V molecules bonded at their exact
// r_e chord; own V pair stays free). The linked crown carries natural nests
// between the teeth for a future crank pin.
int section_hexpair(double omega_max, int steps, int hold, double gain, int link)
{
	harness::section(link != 0
		? "gears hexpair B: hex7 12T (LINKED crown) drives the folk mono-24T"
		: "gears hexpair A: hex7 12T (independent teeth) drives the folk mono-24T");
	if (!assembly_prelude(4)) { SimAPI_Shutdown(); return 1; }

	const int N48 = 48;
	const double CY = 37.37, G24X = 12.0;
	const double re = R_EQ * SIGMA_RING;

	// The folk 24T — the shared builder.
	double tip48 = 0.0;
	GearBuild g = build_mono24_wheel(G24X, CY, tip48);
	const double hex_tip = 5.2781746 * re;
	const double D = tip48 + hex_tip;
	const double hx = G24X + D;
	std::printf("  24T tip %.3f + hex7 tips %.3f -> D = %.3f, hex7 at x = %.2f (link %d)\n",
		tip48, hex_tip, D, hx, link);

	spawn_wheel(g, "hexpair: 24T batch accepted whole",
		G24X, CY, PI / N48, G_ROTOR_W, "hexpair: 24T W-rotor accepted");

	// hex7 at phase 0: its teeth sit on 15+30k — a notch faces the partner.
	GearBuild hg = build_hex7_wheel(hx, CY, link != 0);
	const int rothx = spawn_wheel(hg, "hexpair: hex7 batch accepted whole",
		hx, CY, 0.0, G_ROTOR3, "hexpair: hex7 trefoil accepted").rotor_id;

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "hexpair: birth census readable");
	const int designed = static_cast<int>(g.bonds.size() + hg.bonds.size());
	std::printf("  birth: bonds %lld (designed %d = 24T %d + hex7 %d), rotors W %d / trefoil %d\n",
		birth.halves / 2, designed, static_cast<int>(g.bonds.size()),
		static_cast<int>(hg.bonds.size()), birth.mols[G_ROTOR_W], birth.mols[G_ROTOR3]);
	verify_graph(birth, designed,
		"hexpair: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR_W] == 1 && birth.mols[G_ROTOR3] == 1,
		"hexpair: both hubs materialized");
	run_updates(60);

	const std::string prefix = snap_prefix(link != 0 ? "gearhexpairB" : "gearhexpairA");
	write_gears_svg(prefix + "_t0.svg", 0.5 * (G24X - tip48 + hx + 30.0), CY, 78.0, 5.0);

	RampSpec rs;
	rs.rotor_id = rothx;
	rs.cx_drv = hx; rs.cx_brk = G24X; rs.cy = CY;
	rs.brk_rmax = 45.0;
	rs.ratio_nom = -0.5;
	rs.omega_max = omega_max; rs.steps = steps; rs.hold = hold; rs.gain = gain;
	rs.tag = "hexpair"; rs.who = "hex7 ";
	rs.col_rot = "om_rotH"; rs.col_drv = "om_hex"; rs.col_brk = "om_24T"; rs.col_rev = "rev_hex";
	rs.birth_halves = birth.halves;
	double th_p = 0.0, th_c = 0.0;
	harness::check(run_pair_ramp(rs, th_p, th_c),
		"hexpair: structures intact through the ramp (no ruptures)");
	harness::check(std::fabs(th_p + 2.0 * th_c) < PI / 6.0,
		"hexpair: mesh wander stays under one hex7 pitch (no skip)");
	std::printf("  total: hex7 %.1f deg (%.2f rev), 24T %.1f deg (%.2f rev), wander %.2f deg\n",
		th_p * 180.0 / PI, th_p / (2.0 * PI), th_c * 180.0 / PI, th_c / (2.0 * PI),
		(th_p + 2.0 * th_c) * 180.0 / PI);

	// Tooth telemetry: the hex7 tips (r0 > 25 A from its centre; V molecules
	// sit at 23.3). No updates ran since the ramp's last census, so a fresh
	// census IS the final state.
	tooth_telemetry(birth, census(), hg.reqs, hx, CY, /*tip_rmin*/25.0,
		/*per_tooth*/false, nullptr, "tips", "hexpair: all 12 hex7 tips tracked");
	write_gears_svg(prefix + "_end.svg", 0.5 * (G24X - tip48 + hx + 30.0), CY, 78.0, 5.0);

	SimAPI_Shutdown();
	return 0;
}

// ---- dyno: the torque passport (owner 2026-08-07) ---------------------------
//
// The missing catalog column. Protocol: spin the DRIVER to a steady
// omega* = 0.15 (10 gentle steps), then put a VISCOUS BRAKE on the driven
// hub (SetMechDrive target 0, gain = the brake constant) and DOUBLE the
// brake each step. The transmitted torque at a step is tau = c*|omega_c|.
// Verdicts: OK / SLIP (the mesh invariant jumps > 10 deg in a step) /
// STALL (driver drops under 20% of target with the mesh intact — the
// DRIVE's torque budget ran out, not the teeth) / RUPTURE (bond count) /
// HUB CEILING (the brake gain hit the driven hub's stability cap).
// Passport = the largest OK tau.

// Build adapters: every non-classic wheel as `GearBuild f(cx, cy)` for the
// pair table (the classic 12T spawns through assemble_gear instead — its
// supports and rotor go in inside).
GearBuild dyno_build_mono24(double cx, double cy)
{
	double tip = 0.0;
	return build_mono24_wheel(cx, cy, tip);
}
GearBuild dyno_build_factory24(double cx, double cy) { return build_cam24_wheel(cx, cy, false); }
GearBuild dyno_build_folk24(double cx, double cy)    { return build_cam24_wheel(cx, cy, true); }
GearBuild dyno_build_six(double cx, double cy)
{
	return build_gear(cx, cy, 0, G_HEX_A, 0.0, PI / 6.0, 12, /*hub_blockers*/3);
}
GearBuild dyno_build_hex7B(double cx, double cy) { return build_hex7_wheel(cx, cy, true); }
GearBuild dyno_build_square_v1(double cx, double cy)
{
	return build_square_wheel(cx, cy, PI / 12.0);
}

// One dyno pair: the braked wheel + the driver, by passport. A null driver
// build = the classic 12T assembly (assemble_gear at `classic_phase`).
// `driver_left` reproduces the PROVEN sixspin layout of the classic x 6T pair
// (driver at x = 12, braked to its right); everything else brakes on the left.
struct DynoSide {
	WheelSpec spec;
	GearBuild (*build)(double cx, double cy);
};
struct DynoPair {
	const char* name;
	DynoSide brk, drv;
	double classic_phase;
	bool driver_left;
};

const std::array<DynoPair, 7>& dyno_pairs()
{
	static const std::array<DynoPair, 7> PAIRS = { {
		{ "hex7-B x mono24",
		  { spec_mono24(), dyno_build_mono24 },       { spec_hex7B(), dyno_build_hex7B },         0.0,       false },
		{ "square-v1 x mono24",
		  { spec_mono24(), dyno_build_mono24 },       { spec_square_v1(), dyno_build_square_v1 }, 0.0,       false },
		{ "classic x mono24",
		  { spec_mono24(), dyno_build_mono24 },       { spec_classic12(), nullptr },              PI / 12.0, false },
		{ "classic x factory24",
		  { spec_factory24(), dyno_build_factory24 }, { spec_classic12(), nullptr },              PI / 12.0, false },
		{ "classic x folk24",
		  { spec_folk24(), dyno_build_folk24 },       { spec_classic12(), nullptr },              PI / 12.0, false },
		{ "classic x 6T",
		  { spec_six(), dyno_build_six },             { spec_classic12(), nullptr },              0.0,       true },
		{ "mono24 drives hex7-B (brake on hex7)",
		  { spec_hex7B(), dyno_build_hex7B },         { spec_mono24(), dyno_build_mono24 },       0.0,       false },
	} };
	return PAIRS;
}

int section_dyno(int which)
{
	const DynoPair& P = dyno_pairs()[which];
	harness::section((std::string("gears dyno: ") + P.name).c_str());
	if (!assembly_prelude(4)) { SimAPI_Shutdown(); return 1; }

	const double CY = 37.37;

	// Geometry and regulator numbers, all by passport.
	const double tipL = P.brk.spec.tip_radius, tipR = P.drv.spec.tip_radius;
	const double D = tipL + tipR;
	const double dx_brk = P.driver_left ? 12.0 + D : 12.0;
	const double dx_drv = P.driver_left ? 12.0 : 12.0 + D;
	const double brake_rmax = P.brk.spec.rim_rmax, drv_rmax = P.drv.spec.rim_rmax;
	const double ratio_nom = -static_cast<double>(P.drv.spec.teeth) / P.brk.spec.teeth;
	const double brake_cap = P.brk.spec.hub_gain_cap;
	// The drive runs at 4M where the hub takes it; lighter hubs (the trefoil,
	// ceiling ~0.9M) get their passport cap instead.
	const double drv_gain = std::min(P.drv.spec.hub_gain_cap, 4.0e6);
	int rot_brake = 0, rot_drv = 0, designed = 0;

	// --- the BRAKED wheel ---
	{
		const GearBuild gl = P.brk.build(dx_brk, CY);
		designed += static_cast<int>(gl.bonds.size());
		rot_brake = spawn_wheel(gl, "dyno: braked batch accepted",
			dx_brk, CY, P.brk.spec.hub_theta0, P.brk.spec.hub_type,
			"dyno: braked hub accepted").rotor_id;
	}

	// --- the DRIVER ---
	if (P.drv.build != nullptr) {
		const GearBuild gr = P.drv.build(dx_drv, CY);
		designed += static_cast<int>(gr.bonds.size());
		// The driver hub's check is the COMMON rot_drv gate below — the batch
		// spawn is the only check here (the historic count).
		spawn_wheel(gr, "dyno: driver batch accepted");
		rot_drv = SimAPI_AddMechBody(dx_drv, CY,
			static_cast<float>(P.drv.spec.hub_theta0), 3, P.drv.spec.hub_type, -1, 0.0f);
	} else {
		const OneGear pin = assemble_gear(dx_drv, CY, P.classic_phase);
		if (!pin.ok) { SimAPI_Shutdown(); return 1; }
		designed += pin.designed_bonds;
		rot_drv = pin.rotor_id;
	}
	harness::check(rot_drv > 0, "dyno: driver hub accepted");
	const double px = dx_drv;
	const double DX = dx_brk;
	std::printf("  D = %.3f (braked tip %.3f + driver tip %.3f); driver gain %.0f (budget %.0f), brake cap %.0f\n",
		D, tipL, tipR, drv_gain, drv_gain * 0.15, brake_cap);

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "dyno: birth census readable");
	verify_graph(birth, designed,
		"dyno: the live bond catalog holds exactly the designed graph");
	run_updates(60);

	const std::string prefix = snap_prefix("geardyno") + "_p" + std::to_string(which);
	const double vlo = std::min(DX - tipL, px - tipR) - 4.0;
	const double vhi = std::max(DX + tipL, px + tipR) + 4.0;
	const double view_cx = 0.5 * (vlo + vhi);
	const double view_half = 0.5 * (vhi - vlo);
	write_gears_svg(prefix + "_birth.svg", view_cx, CY, view_half, 380.0 / view_half);

	const double update_dt =
		static_cast<double>(particle_craft::core::config::base::TIME_STEP)
		* particle_craft::core::config::base::NARROW_PHASE_ITERATIONS;

	// Spin-up: 10 gentle steps to omega* = 0.15.
	Census prev = census();
	double W = 0.0;   // the mesh invariant drift, rad
	for (int k = 1; k <= 10; ++k) {
		harness::check(SimAPI_SetMechDrive(rot_drv, 3, static_cast<float>(0.15 * k / 10.0),
			static_cast<float>(drv_gain)) == 1, "dyno: drive step accepted");
		for (int h = 0; h < 300; h += 150) {
			run_updates(150);
			const Census cur = census();
			if (!cur.ok) break;
			const double dp = mean_rim_delta(prev, cur, px, CY, drv_rmax);
			const double dc = mean_rim_delta(prev, cur, DX, CY, brake_rmax);
			W += dc - ratio_nom * dp;
			prev = cur;
		}
	}
	std::printf("  spin-up done: mesh invariant drift %.2f deg (baseline)\n", W * 180.0 / PI);

	// The brake ladder.
	std::printf("  %10s %9s %9s %9s %9s %12s %8s %7s  verdict\n",
		"brake c", "om_drv", "om_brk", "ratio", "dW_deg", "tau=c|om|", "tau/epsB", "bonds");
	double c = 25000.0, tau_pass = 0.0;
	const char* verdict = "LADDER END (no failure up to the last step)";
	for (int s = 0; s < 9; ++s, c *= 2.0) {
		if (c > brake_cap) { verdict = "HUB CEILING (brake gain cap reached)"; break; }
		if (SimAPI_SetMechDrive(rot_brake, 3, 0.0f, static_cast<float>(c)) != 1) {
			verdict = "BRAKE REJECTED (stability ceiling)";
			break;
		}
		double sp = 0.0, sc = 0.0;
		Census cur;
		bool okc = true;
		for (int h = 0; h < 800; h += 200) {
			run_updates(200);
			cur = census();
			if (!cur.ok) { okc = false; break; }
			sp += mean_rim_delta(prev, cur, px, CY, drv_rmax);
			sc += mean_rim_delta(prev, cur, DX, CY, brake_rmax);
			prev = cur;
		}
		if (!okc) { verdict = "CENSUS LOST"; break; }
		const double om_p = sp / (800.0 * update_dt);
		const double om_c = sc / (800.0 * update_dt);
		const double dW = (sc - ratio_nom * sp) * 180.0 / PI;
		const double tau = c * std::fabs(om_c);
		const bool rupture = (cur.halves != birth.halves);
		const bool slip = std::fabs(dW) > 10.0;
		const bool stall = std::fabs(om_p) < 0.03 && !slip;
		const char* v = rupture ? "RUPTURE" : slip ? "SLIP" : stall ? "STALL" : "ok";
		std::printf("  %10.0f %9.4f %9.4f %9.4f %9.2f %12.0f %8.4f %7lld  %s\n",
			c, om_p, om_c, (om_p != 0.0) ? om_c / om_p : 0.0, dW, tau,
			tau / RING_EPS_B, cur.halves / 2, v);
		if (rupture || slip) {
			verdict = rupture ? "RUPTURE" : "SLIP (teeth limit)";
			write_gears_svg(prefix + "_broken.svg", view_cx, CY, view_half,
				380.0 / view_half);
			break;
		}
		if (stall)   { verdict = "STALL (drive budget limit, mesh intact)"; break; }
		tau_pass = std::max(tau_pass, tau);
	}
	std::printf("  PASSPORT [%s]: max transmitted tau = %.0f = %.4f eps_B; end = %s\n",
		P.name, tau_pass, tau_pass / RING_EPS_B, verdict);

	SimAPI_Shutdown();
	return 0;
}

// ---- sqpair: the zero-strain 12T drives the folk mono-24T (ratio -1/2) ------
//
// Owner 2026-08-07: «ставь рядом 24-зубую народную и крути». The 24T is the
// PROVEN mono wheel (one substance W, corner-solved stretched ring +3%, three
// supports per side) verbatim from section_mono; the driver is the square
// wheel's FREE-FIT trefoil (no weld — the pocket cage carries the torque, the
// 6T precedent). Seat convention: D = R_tooth(square) + R_tip(24T); at phase
// 0 the square presents its WIDE corner notch (34.8 deg) to the partner and
// the 24T points a tip straight at it. The square's alternating pitch
// (25.2/34.8) against the 24T's uniform 15 deg is THE experiment here.
int section_sqpair(double omega_max, int steps, int hold, double gain)
{
	harness::section("gears sqpair: zero-strain 12T (teeth v1: uniform 30-deg pitch) drives the folk mono-24T");
	if (!assembly_prelude(4)) { SimAPI_Shutdown(); return 1; }

	const int N48 = 48;
	const double CY = 37.37, G24X = 12.0;

	// The folk 24T — the shared builder (corner-solved ring, m=7 core,
	// support triples).
	double tip48 = 0.0;
	GearBuild g = build_mono24_wheel(G24X, CY, tip48);
	// v1 seat convention: radii alternate — D rides the LARGER (corner) radius
	// so the tall teeth seat exactly and the face teeth run 1.35 A shallower
	// (never a wedge); phase pi/12 puts a notch toward the partner (teeth at
	// 15+30k).
	const double a_w = R_EQ * SIGMA_RING;
	const double rsq = (3.0 + 1.7320508) * a_w;
	const double sq_phase = PI / 12.0;
	const double D = tip48 + rsq;
	const double sqx = G24X + D;
	std::printf("  24T tip %.3f + square teeth %.3f -> D = %.3f, square at x = %.2f (teeth v1)\n",
		tip48, rsq, D, sqx);

	spawn_wheel(g, "sqpair: 24T batch accepted whole",
		G24X, CY, PI / N48, G_ROTOR_W, "sqpair: 24T W-rotor accepted");

	// The zero-strain square wheel; its trefoil is the DRIVER (free fit, no
	// weld).
	GearBuild sq = build_square_wheel(sqx, CY, sq_phase);
	const int rotsq = spawn_wheel(sq, "sqpair: square batch accepted whole",
		sqx, CY, 0.0, G_ROTOR3, "sqpair: square trefoil accepted").rotor_id;

	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "sqpair: birth census readable");
	const int designed = static_cast<int>(g.bonds.size() + sq.bonds.size());
	std::printf("  birth: bonds %lld (designed %d = 24T %d + square %d), rotors W %d / trefoil %d\n",
		birth.halves / 2, designed, static_cast<int>(g.bonds.size()),
		static_cast<int>(sq.bonds.size()), birth.mols[G_ROTOR_W], birth.mols[G_ROTOR3]);
	verify_graph(birth, designed,
		"sqpair: the live bond catalog holds exactly the designed graph");
	harness::check(birth.mols[G_ROTOR_W] == 1 && birth.mols[G_ROTOR3] == 1,
		"sqpair: both hubs materialized");
	run_updates(60);   // intro-lambda of the payloads

	const std::string prefix = snap_prefix("gearsqpair");
	write_gears_svg(prefix + "_t0.svg", 0.5 * (G24X - tip48 + sqx + 26.0), CY, 76.0, 5.0);

	// Mesh wander for -1/2: th_sq + 2*th_24; a skipped square tooth = 30 deg.
	RampSpec rs;
	rs.rotor_id = rotsq;
	rs.cx_drv = sqx; rs.cx_brk = G24X; rs.cy = CY;
	rs.brk_rmax = 45.0;
	rs.ratio_nom = -0.5;
	rs.omega_max = omega_max; rs.steps = steps; rs.hold = hold; rs.gain = gain;
	rs.tag = "sqpair"; rs.who = "square ";
	rs.col_rot = "om_rotS"; rs.col_drv = "om_sq"; rs.col_brk = "om_24T"; rs.col_rev = "rev_sq";
	rs.birth_halves = birth.halves;
	double th_p = 0.0, th_c = 0.0;
	harness::check(run_pair_ramp(rs, th_p, th_c),
		"sqpair: structures intact through the ramp (no ruptures)");
	harness::check(std::fabs(th_p + 2.0 * th_c) < PI / 6.0,
		"sqpair: mesh wander stays under one square pitch (no skip)");
	std::printf("  total: square %.1f deg (%.2f rev), 24T %.1f deg (%.2f rev), wander %.2f deg\n",
		th_p * 180.0 / PI, th_p / (2.0 * PI), th_c * 180.0 / PI, th_c / (2.0 * PI),
		(th_p + 2.0 * th_c) * 180.0 / PI);

	// TOOTH-POSITION report (owner 2026-08-07): every square tooth's final
	// polar position about the wheel centre, the mean rigid rotation removed.
	// No updates ran since the ramp's last census — a fresh one IS the final
	// state.
	tooth_telemetry(birth, census(), sq.reqs, sqx, CY, /*tip_rmin*/0.0,
		/*per_tooth*/true,
		"  square teeth at ramp end (%d found; rigid %.2f deg removed):\n",
		"SPREAD", "sqpair: all 12 square teeth tracked to the ramp end");
	write_gears_svg(prefix + "_end.svg", 0.5 * (G24X - tip48 + sqx + 26.0), CY, 76.0, 5.0);

	SimAPI_Shutdown();
	return 0;
}

}

// ---- export (editor v1, task brief item 8) -----------------------------------
//
// The classic 12-tooth pair of `pair` (A driven, B free — here neither driven)
// recorded through bp_export and written as pc-blueprint files for the editor:
// <dir>/gear_pair.json (both wheels + rotors, one group per wheel),
// <dir>/parts/gears/gear12.json (one wheel + its rotor, a part) and
// <dir>/substances_gears.json (this stand's catalog). The gear bond graph is
// EXPLICIT at spawn, so no dump resolve is needed; nothing is updated.
int section_export(const std::string& dir, const std::string& catalog_file)
{
	harness::section("gears export: 12T pair -> pc-blueprint JSON (no updates)");
	if (!harness::check(bp_export::ensure_dir(dir) && bp_export::ensure_dir(dir + "/parts/gears"),
		"gears export: output directories created")) return 1;
	if (!assembly_prelude()) { SimAPI_Shutdown(); return 1; }

	bp_export::Recorder rec;
	bp_export::recorder() = &rec;
	// SEATED mesh (editor v1, 2026-10-24): B at A's phase, so A's tooth at +7.5 deg
	// sits on the bisector of B's valley at 172.5 deg (u = R_tip -> the stand's
	// bottom-of-valley arithmetic says "at rest"). The `pair` stand's own birth
	// pose (B +15 deg) is tip-to-tip (0.47 A) and relies on intro-lambda to
	// rotate B into mesh; the editor's launch gate (born mature) refuses that.
	const double D = 2.0 * tooth_tip_radius();
	rec.current_label = "gear_a";
	const OneGear A = assemble_gear(GEAR_A_CX, GEAR_CY, PI / 24.0);
	rec.current_label = "gear_b";
	const OneGear B = assemble_gear(GEAR_A_CX + D, GEAR_CY, PI / 24.0);
	bp_export::recorder() = nullptr;
	if (!harness::check(A.ok && B.ok, "gears export: both wheels accepted")) { SimAPI_Shutdown(); return 1; }
	bp_export::print_summary(rec);

	const std::string catalog = catalog_json();
	const std::vector<std::string> names = bp_export::molecule_names(catalog);
	harness::check(static_cast<int>(names.size()) > G_ROTOR_W, "gears export: catalog names cover every type");
	bp_export::WorldEnvelope world;
	world.gravity = 0.0f;   // init_world(): no gravity on the gear stand
	bool wrote = bp_export::write_document(dir + "/gear_pair.json", rec, names, catalog_file, &world,
		bp_export::Selection::whole());
	wrote = bp_export::write_document(dir + "/parts/gears/gear12.json", rec, names, catalog_file, nullptr,
		bp_export::Selection::part("gear_a")) && wrote;
	wrote = bp_export::write_text(dir + "/substances_gears.json", catalog) && wrote;   // this stand's own catalog, the merge input
	harness::check(wrote, "gears export: gear_pair.json, parts/gears/gear12.json and the catalog written");
	std::printf("  written to %s\n", dir.c_str());
	SimAPI_Shutdown();
	return 0;
}

// ---- export23: the mono-24T and the square-v3 on Piston23 (owner 2026-11-07) -
//
// Both wheels are single-substance (W, sigma 4.48); the editor's moving-part
// material is Piston23 (S23, sigma 4.48122), so every node is re-typed and the
// geometry scaled by r_e(S23)/r_e(W) = 1.00027 about its wheel centre — the
// designed bond graph is kept and stays at exact rest (the 24T's +3 % ring
// stretch included, as designed). The hubs become S23-site mech payloads of the
// shipped catalog: Rotor13_23 (the 13-site spline of the 24T pocket) and
// Rotor3_23 (the square wheel's trefoil, free fit). The square wheel carries the
// v3 crown (classic 3-molecule teeth — the owner's pick from the dyno snapshot
// pair2, 2026-11-07). Seat: the old sqpair v3 convention — D = 24T tip + the
// in-row tip radius hypot(4.366, 3.098)·a, the square's phase centres its WIDE
// (34.1 deg) notch on the partner, the 24T hub at pi/48 points a tip at it.
int section_export23(const std::string& dir)
{
	harness::section("gears export23: classic 12T + mono-24T + square-v3 on Piston23 -> pc-blueprint parts (no updates)");
	if (!harness::check(bp_export::ensure_dir(dir) && bp_export::ensure_dir(dir + "/parts/gears"),
		"gears export23: output directories created")) return 1;
	const std::string catalog = bp_export::read_text("Sim/substances.json");
	const std::vector<std::string> names = bp_export::molecule_names(catalog);
	auto find = [&](const char* n) {
		for (size_t i = 0; i < names.size(); ++i) if (names[i] == n) return static_cast<int>(i);
		return -1;
	};
	const int T_PISTON = find("Piston23"), T_ROT13 = find("Rotor13_23"), T_ROT3 = find("Rotor3_23");
	const int T_HEX = find("GearHex23"), T_FILL = find("GearFill23"), T_ROT13H = find("Rotor13H_23");
	if (!harness::check(T_PISTON >= 0 && T_ROT13 >= 0 && T_ROT3 >= 0 && T_HEX >= 0 && T_FILL >= 0 && T_ROT13H >= 0,
		"gears export23: Piston23, Rotor13_23, Rotor3_23, GearHex23, GearFill23, Rotor13H_23 found in Sim/substances.json")) return 1;
	// The classic wheel's core and supports ride the stand's exact solves (hex
	// side 3 on the 24-ring; the crescent centre), scaled like everything else.
	g_sigma_hex_a = solve_hex_sigma(HEX_M_A);
	{
		double r_c = 0.0;
		solve_fill_centre(r_c, g_sigma_fill_c);
	}
	std::printf("  classic core sigma %.4f -> GearHex23 %.4f expected; support sigma %.4f -> GearFill23 %.4f expected\n",
		g_sigma_hex_a, g_sigma_hex_a * 4.481220 / SIGMA_RING, g_sigma_fill_c, g_sigma_fill_c * 4.481220 / SIGMA_RING);
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1,
		"gears export23: the shipped catalog accepted")) return 1;
	{
		EmptyStrategyParameters empty{};
		const auto gen = createWorldGenSettings(empty);
		SimPhysicsSettings phys{};
		phys.gravity             = 0.0f;
		phys.bond.enabled        = 1;
		phys.bond.formation      = 0;
		phys.energy.enabled      = 1;
		phys.energy.exchangeBeta = 0.5f;
		SimSettings s{ phys, gen, { 0, 0, 256 } };
		if (!harness::check(SimAPI_Initialize(s) != 0 && activate_zone_no_tick(-1, 4, 16),
			"gears export23: world up (bonds on, formation OFF), zone 4")) { SimAPI_Shutdown(); return 1; }
	}

	// Three wheels in a row: classic 12T — mono-24T — square 12T (v3). The 24T
	// sits in the middle so both 12T wheels mesh with it; 24 teeth = the same
	// presentation on both sides, 12 teeth = the same at 180 deg, so the dyno
	// seat phases hold on the left as well.
	const double CY = 37.37, G24X = 78.0;   // zone 4 usable x: -37.5..187.5 (skin 37.5 deep); classic left edge -25, square right edge 180
	const double k = 4.481220 / SIGMA_RING;   // r_e(S23) / r_e(W): same R_EQ factor, sigma ratio
	auto retype = [&](GearBuild& g, double cx, double cy) {
		for (SpawnMoleculeRequest& r : g.reqs) {
			if (r.moleculeTypeId == G_HEX_A) r.moleculeTypeId = T_HEX;
			else if (r.moleculeTypeId == G_FILL_C) r.moleculeTypeId = T_FILL;
			else r.moleculeTypeId = T_PISTON;
			r.worldX = cx + (r.worldX - cx) * k;
			r.worldY = cy + (r.worldY - cy) * k;
		}
	};
	double tip48 = 0.0;
	GearBuild g24 = build_mono24_wheel(G24X, CY, tip48);
	const double ths3 = std::atan2(0.8660254, 5.2320508);   // straddler tip
	const double thr3 = std::atan2(3.0980762, 4.3660254);   // in-row tip
	const double rsq = std::hypot(4.3660254, 3.0980762) * R_EQ * SIGMA_RING;
	const double sq_phase = PI / 6.0 - 0.5 * (ths3 + thr3);
	const double D = (tip48 + rsq) * k;
	const double sqx = G24X + D;
	GearBuild gsq = build_square_wheel(sqx, CY, sq_phase, /*crown_v3*/true);
	// The classic 12T on the LEFT of the 24T: dyno seat (D = 24T tip + classic
	// tip, classic phase pi/12 = a valley toward the partner, hub pi/24 + phase).
	const double Dc = (tip48 + tooth_tip_radius()) * k;
	const double clx = G24X - Dc;
	int loc_ok = 0, loc_want = 0;
	GearBuild gcl = build_classic_gear(clx, CY, PI / 12.0, loc_ok, loc_want);
	harness::check(loc_ok == loc_want, "gears export23: every classic support anchor located");
	retype(g24, G24X, CY);
	retype(gsq, sqx, CY);
	retype(gcl, clx, CY);
	std::printf("  classic 12T %d nodes / %d bonds at (%.2f, %.2f); Dc = %.3f\n",
		static_cast<int>(gcl.reqs.size()), static_cast<int>(gcl.bonds.size()), clx, CY, Dc);
	std::printf("  scale %.6f; mono-24T %d nodes / %d bonds at (%.2f, %.2f); square-v3 %d nodes / %d bonds at (%.2f, %.2f); D = %.3f\n",
		k, static_cast<int>(g24.reqs.size()), static_cast<int>(g24.bonds.size()), G24X, CY,
		static_cast<int>(gsq.reqs.size()), static_cast<int>(gsq.bonds.size()), sqx, CY, D);

	bp_export::Recorder rec;
	bp_export::recorder() = &rec;
	rec.current_label = "gear_mono24";
	const SpawnedWheel w24 = spawn_wheel(g24, "gears export23: 24T batch accepted whole",
		G24X, CY, PI / 48.0, T_ROT13, "gears export23: 24T Rotor13_23 hub accepted");
	rec.current_label = "gear_square12";
	// The trefoil goes in ALIGNED with its pocket (theta0 = the wheel's phase): the
	// stand seats it 15 deg off and lets intro-lambda turn it; the editor's gate is
	// born mature and reads the 3.85 A petal-filler distance as a collision.
	const SpawnedWheel wsq = spawn_wheel(gsq, "gears export23: square batch accepted whole",
		sqx, CY, sq_phase, T_ROT3, "gears export23: square Rotor3_23 hub accepted");
	rec.current_label = "gear_classic12";
	const SpawnedWheel wcl = spawn_wheel(gcl, "gears export23: classic batch accepted whole",
		clx, CY, PI / N_RING + PI / 12.0, T_ROT13H, "gears export23: classic Rotor13H_23 hub accepted");
	bp_export::recorder() = nullptr;
	if (!harness::check(w24.ok && wsq.ok && wcl.ok, "gears export23: all three wheels accepted")) { SimAPI_Shutdown(); return 1; }
	bp_export::print_summary(rec);

	// The designed graph survives a few updates (born at rest on S23 too).
	const int designed = static_cast<int>(g24.bonds.size() + gsq.bonds.size() + gcl.bonds.size());
	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "gears export23: birth census readable");
	std::printf("  live bond halves %lld vs designed %d bonds (= %lld halves)\n", birth.halves, designed, 2LL * designed);
	verify_graph(birth, designed, "gears export23: the live bond catalog holds exactly the designed graph");
	run_updates(200);
	const Census later = census();
	harness::check(later.ok && later.halves == birth.halves,
		"gears export23: no bond lost over 200 updates");
	write_gears_svg(snap_prefix("gears23") + "_birth.svg", 0.5 * (clx + sqx), CY, 0.5 * (sqx - clx) + 30.0, 760.0 / (sqx - clx + 60.0));

	bp_export::WorldEnvelope world;
	world.gravity = 0.0f;
	bool wrote = bp_export::write_document(dir + "/gear_pair23.json", rec, names, "substances.json", &world,
		bp_export::Selection::whole());
	wrote = bp_export::write_document(dir + "/parts/gears/mono24_23.json", rec, names, "substances.json", nullptr,
		bp_export::Selection::part("gear_mono24")) && wrote;
	wrote = bp_export::write_document(dir + "/parts/gears/square12_23.json", rec, names, "substances.json", nullptr,
		bp_export::Selection::part("gear_square12")) && wrote;
	wrote = bp_export::write_document(dir + "/parts/gears/classic12_23.json", rec, names, "substances.json", nullptr,
		bp_export::Selection::part("gear_classic12")) && wrote;
	harness::check(wrote, "gears export23: gear_pair23.json and parts/gears/{mono24,square12,classic12}_23.json written");
	std::printf("  written to %s\n", dir.c_str());
	SimAPI_Shutdown();
	return 0;
}

// ============================================================================
// BELT (owner 2026-11-07): is a belt/chain drive possible in this world?
// Two mono-24T wheels with every tooth removed (= two smooth 48-molecule rims
// on their hubs, the "shafts"), a closed single chain of N bonded molecules
// laid around both (two arcs + two straight runs, every link born at r_e, or
// at `stretch` * r_e for a pretensioned belt), the left hub driven by the
// dyno ramp, the right hub free (or braked: `brake` > 0 starts the dyno's
// doubling brake ladder on it after the ramp). Telemetry per slice: both rim
// angular rates, their ratio (+1 expected: a belt does not reverse), the belt's
// linear speed vs the driver's surface speed (slip), the belt's worst
// deviation from its design path (thrown?), the live bond count (torn?).
// The chain is the tooth-layer atom (G_TOOTH = W): same sigma as the rim, so
// the belt seats on the rim's hollows at the V-nest radius, link pitch 5.03 vs
// hollow pitch 2*Vr*sin(pi/48) = 5.8 — incommensurate, i.e. NOT a sprocket
// chain: grip is LJ adhesion + the scalloped surface only. That is the
// experiment.
// ============================================================================

// A wheel without its teeth: drop every G_TOOTH node, remap the bond graph.
GearBuild strip_teeth(const GearBuild& in)
{
	GearBuild g = in;
	g.reqs.clear(); g.bonds.clear();
	std::vector<int> map(in.reqs.size(), -1);
	for (size_t i = 0; i < in.reqs.size(); ++i) {
		if (in.reqs[i].moleculeTypeId == G_TOOTH) continue;
		map[i] = static_cast<int>(g.reqs.size());
		g.reqs.push_back(in.reqs[i]);
	}
	for (const SpawnBondRequest& b : in.bonds) {
		if (map[b.moleculeIndexA] < 0 || map[b.moleculeIndexB] < 0) continue;
		SpawnBondRequest nb = b;
		nb.moleculeIndexA = map[b.moleculeIndexA];
		nb.moleculeIndexB = map[b.moleculeIndexB];
		g.bonds.push_back(nb);
	}
	g.teeth_n = 0;
	return g;
}

// The belt path: top run left->right, right arc (clockwise), bottom run
// right->left, left arc. s = arc length from the top-left tangent point.
struct BeltPath {
	double xl, xr, cy, rb;
	double run() const { return xr - xl; }
	double length() const { return 2.0 * run() + 2.0 * PI * rb; }
	void at(double s, double& x, double& y) const {
		const double C = run(), A = PI * rb;
		s = std::fmod(s, length()); if (s < 0.0) s += length();
		if (s < C) { x = xl + s; y = cy + rb; return; }
		s -= C;
		if (s < A) { const double t = PI / 2.0 - s / rb; x = xr + rb * std::cos(t); y = cy + rb * std::sin(t); return; }
		s -= A;
		if (s < C) { x = xr - s; y = cy - rb; return; }
		s -= C;
		const double t = -PI / 2.0 - s / rb;
		x = xl + rb * std::cos(t); y = cy + rb * std::sin(t);
	}
	// Distance of a point from the path (radial on the arcs, vertical on the runs).
	double deviation(double x, double y) const {
		if (x >= xl && x <= xr) return std::fabs(std::fabs(y - cy) - rb);
		const double cx = (x < xl) ? xl : xr;
		return std::fabs(std::hypot(x - cx, y - cy) - rb);
	}
};

int section_belt(double omega_max, int steps, int hold, double gain, int n_belt, double stretch, double brake, int thin)
{
	harness::section("gears belt: two toothless mono-24T rims + a closed single-chain belt");
	if (!assembly_prelude(4)) { SimAPI_Shutdown(); return 1; }

	const double CY = 75.0, XL = 10.0;
	// Belt atom: W (G_TOOTH, sigma 4.48) by default; `thin` = the retired side-filler
	// atom S (G_FILL_S, sigma 2.556): link 2.87, nests deeper, two links per hollow (x1.94).
	const int belt_type = thin ? G_FILL_S : G_TOOTH;
	const double sig_b = thin ? SIGMA_MIN_CATALOG : SIGMA_RING;
	const double re = R_EQ * SIGMA_RING;           // rim link
	const double re_b = R_EQ * sig_b;              // belt link
	const double re_m = R_EQ * 0.5 * (sig_b + SIGMA_RING);   // belt-rim contact
	double tip = 0.0;
	GearBuild wl = strip_teeth(build_mono24_wheel(XL, CY, tip));
	double R = 0.0;
	for (const SpawnMoleculeRequest& r : wl.reqs)
		if (r.moleculeTypeId == G_RIM) R = std::max(R, std::hypot(r.worldX - XL, r.worldY - CY));
	const double th = PI / 48.0;
	const double Vr = R * std::cos(th) + std::sqrt(re_m * re_m - R * R * std::sin(th) * std::sin(th));
	const double Rb = Vr + 0.3;                 // between the hollow nest (Vr) and the bump (R + re_m)
	BeltPath P{ XL, 0.0, CY, Rb };
	P.xr = XL + 0.5 * (n_belt * re_b * stretch - 2.0 * PI * Rb);
	const double link = P.length() / n_belt;
	std::printf("  rim R %.3f (48 W, teeth stripped: %d nodes / %d bonds), belt atom sigma %.3f, hollow nest Vr %.3f, bump %.3f -> belt radius %.3f\n",
		R, static_cast<int>(wl.reqs.size()), static_cast<int>(wl.bonds.size()), sig_b, Vr, R + re_m, Rb);
	std::printf("  belt: %d molecules, link %.4f A = %.4f r_e(belt), path %.1f A, centre distance %.2f, pulleys at x %.1f / %.1f\n",
		n_belt, link, link / re_b, P.length(), P.run(), P.xl, P.xr);
	std::printf("  hollow pitch on the belt radius %.3f A vs link %.3f: ratio %.3f (sprocket registration needs an integer)\n",
		2.0 * Rb * std::sin(th), link, 2.0 * Rb * std::sin(th) / link);
	if (!harness::check(P.xr + Rb + 2.0 < 187.5 && XL - Rb - 2.0 > -37.5,
		"belt: the whole drive sits inside the zone's usable area")) { SimAPI_Shutdown(); return 1; }

	GearBuild wr = strip_teeth(build_mono24_wheel(P.xr, CY, tip));
	const int rot_l = spawn_wheel(wl, "belt: left rim batch accepted", XL, CY, PI / 48.0, G_ROTOR_W, "belt: left hub accepted").rotor_id;
	const int rot_r = spawn_wheel(wr, "belt: right rim batch accepted", P.xr, CY, PI / 48.0, G_ROTOR_W, "belt: right hub accepted").rotor_id;

	GearBuild belt;
	for (int i = 0; i < n_belt; ++i) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = belt_type;
		P.at(i * link, r.worldX, r.worldY);
		belt.reqs.push_back(r);
		belt.bonds.push_back({ i, 0, (i + 1) % n_belt, 0 });
	}
	// Birth clearance to the rims (the belt is NOT bonded to them).
	double dmin = 1e9;
	for (const SpawnMoleculeRequest& b : belt.reqs)
		for (const GearBuild* w : { &wl, &wr })
			for (const SpawnMoleculeRequest& r : w->reqs)
				dmin = std::min(dmin, std::hypot(b.worldX - r.worldX, b.worldY - r.worldY));
	std::printf("  belt-rim nearest pair at birth %.3f A = %.3f r_e(contact)\n", dmin, dmin / re_m);
	const bool belt_ok = spawn_wheel(belt, "belt: chain batch accepted whole").ok;
	harness::check(rot_l > 0 && rot_r > 0 && belt_ok, "belt: rims, hubs and chain all alive");
	const int designed = static_cast<int>(wl.bonds.size() + wr.bonds.size() + belt.bonds.size());

	run_updates(8);
	Census birth = census();
	harness::check(birth.ok, "belt: birth census readable");
	std::printf("  live bond halves %lld vs designed %d bonds\n", birth.halves, designed);
	verify_graph(birth, designed, "belt: the live bond catalog holds exactly the designed graph");
	const std::string prefix = snap_prefix("gearbelt");
	const double vcx = 0.5 * (P.xl + P.xr), vhalf = 0.5 * P.run() + Rb + 8.0;
	write_gears_svg(prefix + "_birth.svg", vcx, CY, vhalf, 380.0 / vhalf);

	const double update_dt =
		static_cast<double>(particle_craft::core::config::base::TIME_STEP)
		* particle_craft::core::config::base::NARROW_PHASE_ITERATIONS;
	const double rim_rmax = R + 1.0;   // rims only (the belt is G_TOOTH, excluded by mean_rim_delta)

	auto belt_stats = [&](const Census& a, const Census& b, int upd, double& v_belt, double& dev_max, int& n_on) {
		double sum = 0.0; int n = 0; dev_max = 0.0; n_on = 0;
		for (const auto& kv : b.by_tag) {
			if (kv.second.type != belt_type) continue;
			const double dev = P.deviation(kv.second.x, kv.second.y);
			dev_max = std::max(dev_max, dev);
			if (dev < 3.0) ++n_on;
			auto it = a.by_tag.find(kv.first);
			if (it == a.by_tag.end()) continue;
			sum += std::hypot(kv.second.x - it->second.x, kv.second.y - it->second.y);
			++n;
		}
		v_belt = (n > 0 && upd > 0) ? sum / n / (upd * update_dt) : 0.0;
	};

	std::printf("  ramp: omega* 0 -> %.3f in %d steps, %d updates each, gain %.0f; belt surface speed = omega*Rb\n",
		omega_max, steps, hold, gain);
	std::printf("  %8s %9s %9s %8s %9s %9s %7s %6s %7s\n",
		"omega*", "om_left", "om_right", "ratio", "v_belt", "v_rim", "dev_max", "on", "bonds");
	Census prev = birth;
	double th_l = 0.0, th_r = 0.0;
	const int slice = 150;
	for (int k = 1; k <= steps; ++k) {
		const double w = omega_max * k / steps;
		harness::check(SimAPI_SetMechDrive(rot_l, 3, static_cast<float>(w), static_cast<float>(gain)) == 1,
			"belt: drive step accepted");
		double dl = 0.0, dr = 0.0, vb = 0.0, dev = 0.0; int on = 0;
		int done = 0;
		while (done < hold) {
			const int u = std::min(slice, hold - done);
			run_updates(u);
			const Census cur = census();
			if (!cur.ok) break;
			dl += mean_rim_delta(prev, cur, XL, CY, rim_rmax);
			dr += mean_rim_delta(prev, cur, P.xr, CY, rim_rmax);
			double v, d; int o;
			belt_stats(prev, cur, u, v, d, o);
			vb = v; dev = d; on = o;
			prev = cur;
			done += u;
		}
		th_l += dl; th_r += dr;
		const double om_l = dl / (hold * update_dt), om_r = dr / (hold * update_dt);
		std::printf("  %8.3f %9.4f %9.4f %8.3f %9.3f %9.3f %7.2f %6d %7lld\n",
			w, om_l, om_r, (om_l != 0.0) ? om_r / om_l : 0.0, vb, std::fabs(om_l) * Rb, dev, on, prev.halves / 2);
	}
	std::printf("  ramp end: left %.1f deg (%.2f rev), right %.1f deg (%.2f rev), bonds %lld / %d\n",
		th_l * 180.0 / PI, th_l / (2.0 * PI), th_r * 180.0 / PI, th_r / (2.0 * PI), prev.halves / 2, designed);
	write_gears_svg(prefix + "_ramp.svg", vcx, CY, vhalf, 380.0 / vhalf);
	const bool intact = prev.halves == birth.halves;
	harness::check(intact, "belt: no bond lost through the ramp");
	{
		double v, d; int o;
		belt_stats(prev, prev, 0, v, d, o);
		harness::check(o == n_belt, "belt: every chain molecule still within 3 A of its path after the ramp");
		std::printf("  verdict so far: %s; right/left %.3f\n",
			(th_l != 0.0 && std::fabs(th_r / th_l - 1.0) < 0.1) ? "DRIVEN (ratio +1 within 10%)" :
			(th_l != 0.0 && std::fabs(th_r / th_l) < 0.1) ? "SLIPS (right rim stands)" : "PARTIAL",
			(th_l != 0.0) ? th_r / th_l : 0.0);
	}

	// Optional: load the driven shaft (the dyno's doubling viscous brake).
	if (brake > 0.0 && intact) {
		std::printf("  brake ladder on the right hub (viscous, target 0): c from %.0f, x2 per step, %d updates each\n", brake, hold);
		std::printf("  %10s %9s %9s %8s %9s %9s %7s %12s %7s\n",
			"brake c", "om_left", "om_right", "ratio", "v_belt", "v_rim", "dev_max", "tau=c|om|", "bonds");
		double c = brake;
		for (int s = 0; s < 9; ++s, c *= 2.0) {
			if (SimAPI_SetMechDrive(rot_r, 3, 0.0f, static_cast<float>(c)) != 1) { std::printf("  brake %.0f rejected (stability ceiling)\n", c); break; }
			double dl = 0.0, dr = 0.0, vb = 0.0, dev = 0.0; int on = 0, done = 0;
			while (done < hold) {
				const int u = std::min(slice, hold - done);
				run_updates(u);
				const Census cur = census();
				if (!cur.ok) break;
				dl += mean_rim_delta(prev, cur, XL, CY, rim_rmax);
				dr += mean_rim_delta(prev, cur, P.xr, CY, rim_rmax);
				double v, d; int o;
				belt_stats(prev, cur, u, v, d, o);
				vb = v; dev = d; on = o;
				prev = cur;
				done += u;
			}
			const double om_l = dl / (hold * update_dt), om_r = dr / (hold * update_dt);
			const double tau = c * std::fabs(om_r);
			const bool rupture = prev.halves != birth.halves;
			const bool slip = (om_l != 0.0) && std::fabs(om_r / om_l) < 0.5;
			std::printf("  %10.0f %9.4f %9.4f %8.3f %9.3f %9.3f %7.2f %12.0f %7lld  %s\n",
				c, om_l, om_r, (om_l != 0.0) ? om_r / om_l : 0.0, vb, std::fabs(om_l) * Rb, dev, tau, prev.halves / 2,
				rupture ? "RUPTURE" : slip ? "SLIP" : "ok");
			if (rupture || slip) { write_gears_svg(prefix + "_brake_end.svg", vcx, CY, vhalf, 380.0 / vhalf); break; }
			std::printf("  PASSPORT so far: belt transmits tau = %.0f = %.4f eps_B at c = %.0f\n", tau, tau / RING_EPS_B, c);
		}
	}
	write_gears_svg(prefix + "_end.svg", vcx, CY, vhalf, 380.0 / vhalf);
	SimAPI_Shutdown();
	return 0;
}

// ============================================================================
// TOOTHED CHAIN (owner 2026-11-09): two mono-24T sprockets + a chain whose
// teeth drop between the sprocket teeth. Geometry (all at rest by construction):
//   * a chain TOOTH = a rigid triangular-lattice cell hanging from THREE
//     backbone molecules (b-, b0, b+ one link apart): two NECKS under the
//     base gaps and the TIP under the necks (every molecule held by >= 2
//     bonds — run R1 with a single-bond tip showed the tip swinging like a
//     pendulum and the chain climbing out of the hollows). The tip seats
//     between the two V molecules that flank a sprocket hollow (r_seat ~ 47.8,
//     level with the sprocket tips, 1.2 A of play to either tip);
//   * three backbone links per tooth: two inside the rigid cell + ONE free
//     link to the next cell (the hinges are its two ends);
//   * the chain atom K: sigma SOLVED so that the free link exactly spans the
//     gap between consecutive cells on the 15-deg sprocket pitch (4.3927 for
//     this wheel); the free link then rides 3.7 A clear of the tip below it,
//     the necks 1.0 A clear of the neighbouring tips. On the straight runs
//     the same cell repeats at pitch 3 L.
// The sprockets are rotated by 7.5 deg so a hollow sits at 90 deg (the runs are
// horizontal); the chain goes anticlockwise: left arc 90 -> 270, bottom run,
// right arc 270 -> 450, top run. Centre distance = n_run * 3 L (integer teeth).
// Drive: the left hub ramp as in belt; the right hub free, or braked.
// ============================================================================
// Chain variants (owner 2026-11-09):
//   0 = R2  rigid cell: 3 bases, 2 necks, 1 tip; 1 free link           (sigma solved: span = L)
//   1 = R1  pendulum:   2 bases, apex (neck) + tip hanging on 1 bond; 2 free links + joint (span = 2L)
//   2 = R4  = R1 minus the tip: the apex itself seats in the hollow; R1's sigma kept (the free
//            pair then kinks outward over the sprocket tip — the joint is placed at rest on the bisector)
//   3 = R5  = R2 minus the tip: the two necks rest on the two sprocket tips flanking the hollow;
//            sigma re-solved for span = L (R2's 4.3927 would need a 7 % compressed free link)
struct ChainGeom { double L, h, r_seat, r_mid, half_w, pitch_deg, sigma; int variant, n_free, depth_links; };

ChainGeom solve_chain_sigma(double& R48, double& Vr, double& TipR, int variant)
{
	const double re = R_EQ * SIGMA_RING, th = PI / 48.0;
	double lo = 38.0, hi = 42.0;
	for (int it = 0; it < 80; ++it) {
		const double R = 0.5 * (lo + hi);
		const double f = R * std::cos(th) - std::sqrt(re * re - R * R * std::sin(th) * std::sin(th)) - 7.0 * re;
		(f < 0.0 ? lo : hi) = R;
	}
	R48 = 0.5 * (lo + hi);
	const double half = R48 * std::sin(th);
	Vr = R48 * std::cos(th) + std::sqrt(re * re - half * half);
	const double halfV = Vr * std::sin(th);
	TipR = Vr * std::cos(th) + std::sqrt(re * re - halfV * halfV);
	const double pitch = PI / 12.0;
	// Geometry of a variant at a given sigma.
	auto eval_geom = [&](double sc, int v, ChainGeom& g) {
		g.variant = v;
		g.sigma = sc;
		g.L = R_EQ * sc;
		g.h = std::sqrt(g.L * g.L - 0.25 * g.L * g.L);
		g.pitch_deg = 15.0;
		const double rem = R_EQ * 0.5 * (sc + SIGMA_RING);
		if (v == 3) {
			// necks at +-L/2 about the hollow axis, each resting on its flanking sprocket tip
			const double off = TipR * std::sin(0.5 * pitch) - 0.5 * g.L;
			g.r_seat = TipR * std::cos(0.5 * pitch) + std::sqrt(std::max(0.0, rem * rem - off * off));
		} else {
			g.r_seat = Vr * std::cos(th) + std::sqrt(rem * rem - halfV * halfV);   // a single molecule on the V pair
		}
		const bool rigid = (v == 0 || v == 3);
		g.depth_links = (v == 1) ? 1 : 0;
		if (rigid) { g.half_w = g.L; g.n_free = 1; g.r_mid = g.r_seat + ((v == 0) ? 2.0 : 1.0) * g.h; }
		else       { g.half_w = 0.5 * g.L; g.n_free = 2; g.r_mid = g.r_seat + g.depth_links * g.L + g.h; }
		const double rb = std::hypot(g.r_mid, g.half_w), beta = std::atan2(g.half_w, g.r_mid);
		return 2.0 * rb * std::sin(0.5 * (pitch - 2.0 * beta)) - g.n_free * g.L;   // span - free links
	};
	// sigma: bisection on span - free links (decreasing with sigma) for the variant whose
	// closure defines it (R4 keeps R1's sigma).
	const int solve_as = (variant == 2) ? 1 : variant;
	ChainGeom g{};
	lo = 3.0; hi = 4.4888 - 1e-4;   // the validator ceiling
	for (int it = 0; it < 80; ++it) {
		const double mid = 0.5 * (lo + hi);
		ChainGeom t{};
		(eval_geom(mid, solve_as, t) > 0.0 ? lo : hi) = mid;
	}
	eval_geom(0.5 * (lo + hi), variant, g);
	return g;
}

// ============================================================================
// R2 CHAIN BUILDER — the production copy of the chain that won (section_chain
// variant 0): rigid six-molecule tooth cells, one free link per tooth, laid
// around two EQUAL sprockets on a horizontal axis. Anything that wants a chain
// (the editor export below, a future engine) calls this; section_chain keeps
// its own variant code for the experiments.
//   G       — solve_chain_sigma(..., 0) for the sprocket family in use
//   type    — the chain molecule type (G_CHAIN on the stand, Chain23 shipped)
//   XL, XR  — sprocket centres (XR - XL must be n_run * 3 L), CY the axis
//   n_holl  — hollows per sprocket (24 for mono-24T); a hollow must sit at
//             90 deg on both (rotate the wheels by half a hollow pitch)
//   n_run   — tooth pitches on each straight run
// Every bond is born at r_e; worst_bond / worst_span report the construction.
// ============================================================================
struct ChainR2Build { GearBuild chain; int n_teeth = 0; double worst_bond = 0.0, worst_span = 0.0; };

ChainR2Build build_chain_r2(const ChainGeom& G, int type, double XL, double XR, double CY, int n_holl, int n_run)
{
	ChainR2Build out;
	const double L = G.L, h = G.h, P = 3.0 * L;
	const double pitch_deg = 360.0 / n_holl;
	struct Frame { double sx, sy, nx, ny, tx, ty; };
	std::vector<Frame> frames;
	auto arc = [&](double cx, double a0_deg) {
		for (int k = 0; k <= n_holl / 2; ++k) {
			const double a = (a0_deg + pitch_deg * k) * PI / 180.0;
			frames.push_back({ cx + G.r_seat * std::cos(a), CY + G.r_seat * std::sin(a),
			                   std::cos(a), std::sin(a), -std::sin(a), std::cos(a) });
		}
	};
	arc(XL, 90.0);
	for (int j = 1; j < n_run; ++j) frames.push_back({ XL + j * P, CY - G.r_seat, 0.0, -1.0, 1.0, 0.0 });
	arc(XR, 270.0);
	for (int j = 1; j < n_run; ++j) frames.push_back({ XR - j * P, CY + G.r_seat, 0.0, 1.0, -1.0, 0.0 });
	out.n_teeth = static_cast<int>(frames.size());
	GearBuild& chain = out.chain;
	auto add = [&](double x, double y) {
		SpawnMoleculeRequest r{}; r.moleculeTypeId = type; r.worldX = x; r.worldY = y;
		chain.reqs.push_back(r); return static_cast<int>(chain.reqs.size()) - 1;
	};
	std::vector<int> base_rear(out.n_teeth), base_front(out.n_teeth);
	for (int i = 0; i < out.n_teeth; ++i) {
		const Frame& F = frames[i];
		const double mx = F.sx + 2.0 * h * F.nx, my = F.sy + 2.0 * h * F.ny;   // b0
		const int br = add(mx - L * F.tx, my - L * F.ty);
		const int b0 = add(mx, my);
		const int bf = add(mx + L * F.tx, my + L * F.ty);
		const double qx = F.sx + h * F.nx, qy = F.sy + h * F.ny;             // neck row
		const int n1 = add(qx - 0.5 * L * F.tx, qy - 0.5 * L * F.ty);
		const int n2 = add(qx + 0.5 * L * F.tx, qy + 0.5 * L * F.ty);
		const int tipi = add(F.sx, F.sy);
		base_rear[i] = br; base_front[i] = bf;
		const int pairs[9][2] = { {br, b0}, {b0, bf}, {br, n1}, {b0, n1}, {b0, n2}, {bf, n2}, {n1, n2}, {n1, tipi}, {n2, tipi} };
		for (const auto& pr : pairs) chain.bonds.push_back({ pr[0], 0, pr[1], 0 });
	}
	for (int i = 0; i < out.n_teeth; ++i) {
		const int a = base_front[i], b = base_rear[(i + 1) % out.n_teeth];
		out.worst_span = std::max(out.worst_span, std::fabs(std::hypot(chain.reqs[a].worldX - chain.reqs[b].worldX,
			chain.reqs[a].worldY - chain.reqs[b].worldY) - L));
		chain.bonds.push_back({ a, 0, b, 0 });
	}
	for (const SpawnBondRequest& b : chain.bonds)
		out.worst_bond = std::max(out.worst_bond, std::fabs(std::hypot(
			chain.reqs[b.moleculeIndexA].worldX - chain.reqs[b.moleculeIndexB].worldX,
			chain.reqs[b.moleculeIndexA].worldY - chain.reqs[b.moleculeIndexB].worldY) - L));
	return out;
}

// ---- exportchain: the chain drive on the 23 materials for the editor -------
//
// Two mono-24T sprockets on Piston23 (as export23) + the R2 chain on the shipped
// atom K23 (sigma = the stand's solved 4.3927 scaled by r_e(S23)/r_e(W)), the
// whole scene scaled about the origin by that factor so every bond stays at
// rest. Writes blueprints/chain_drive23.json (sprockets + chain + hubs) and
// parts/gears/chain24x24_23.json (the chain loop alone — it fits the mono24_23
// pair at this centre distance; another pair needs another export).
int section_exportchain(const std::string& dir, int n_run)
{
	harness::section("gears exportchain: mono-24T pair + R2 chain on the 23 materials -> pc-blueprint (no updates)");
	if (!harness::check(bp_export::ensure_dir(dir) && bp_export::ensure_dir(dir + "/parts/gears"),
		"exportchain: output directories created")) return 1;
	const std::string catalog = bp_export::read_text("Sim/substances.json");
	const std::vector<std::string> names = bp_export::molecule_names(catalog);
	auto find = [&](const char* n) {
		for (size_t i = 0; i < names.size(); ++i) if (names[i] == n) return static_cast<int>(i);
		return -1;
	};
	const int T_PISTON = find("Piston23"), T_ROT13 = find("Rotor13_23"), T_CHAIN = find("Chain23");
	if (!harness::check(T_PISTON >= 0 && T_ROT13 >= 0 && T_CHAIN >= 0,
		"exportchain: Piston23, Rotor13_23 and Chain23 found in Sim/substances.json")) return 1;
	if (!harness::check(SimAPI_SetSubstances(catalog.c_str()) == 1, "exportchain: the shipped catalog accepted")) return 1;
	{
		EmptyStrategyParameters empty{};
		const auto gen = createWorldGenSettings(empty);
		SimPhysicsSettings phys{};
		phys.gravity = 0.0f; phys.bond.enabled = 1; phys.bond.formation = 0;
		phys.energy.enabled = 1; phys.energy.exchangeBeta = 0.5f;
		SimSettings s{ phys, gen, { 0, 0, 256 } };
		if (!harness::check(SimAPI_Initialize(s) != 0 && activate_zone_no_tick(-1, 5, 25),
			"exportchain: world up (bonds on, formation OFF), zone 5")) { SimAPI_Shutdown(); return 1; }
	}
	double R48 = 0.0, Vr = 0.0, TipR = 0.0;
	const ChainGeom G = solve_chain_sigma(R48, Vr, TipR, 0);
	const double k = 4.481220 / SIGMA_RING;
	std::printf("  stand geometry: chain sigma %.4f -> Chain23 %.4f; link %.3f, seat %.3f, backbone %.3f, tooth pitch %.3f (x %.6f for the 23 world)\n",
		G.sigma, G.sigma * k, G.L, G.r_seat, G.r_mid, 3.0 * G.L, k);
	const double CY = 75.0, XL = 25.0, P = 3.0 * G.L, XR = XL + n_run * P;
	const double delta = PI / 24.0;
	auto rotate = [&](GearBuild& g, double cx, double cy) {
		const double c = std::cos(delta), s = std::sin(delta);
		for (SpawnMoleculeRequest& r : g.reqs) {
			const double dx = r.worldX - cx, dy = r.worldY - cy;
			r.worldX = cx + dx * c - dy * s;
			r.worldY = cy + dx * s + dy * c;
		}
	};
	double tip = 0.0;
	GearBuild wl = build_mono24_wheel(XL, CY, tip); rotate(wl, XL, CY);
	GearBuild wr = build_mono24_wheel(XR, CY, tip); rotate(wr, XR, CY);
	ChainR2Build cb = build_chain_r2(G, T_CHAIN, XL, XR, CY, 24, n_run);
	harness::check(cb.worst_bond < 0.02 && cb.worst_span < 0.02, "exportchain: every chain link born at rest");
	// to the 23 world: retype + one global scale about the origin
	auto to23 = [&](GearBuild& g, bool wheel) {
		for (SpawnMoleculeRequest& r : g.reqs) {
			if (wheel) r.moleculeTypeId = T_PISTON;
			r.worldX *= k; r.worldY *= k;
		}
	};
	to23(wl, true); to23(wr, true); to23(cb.chain, false);
	std::printf("  chain: %d teeth, %d molecules, %d bonds; sprockets %d molecules each; centres (%.2f, %.2f) / (%.2f, %.2f)\n",
		cb.n_teeth, static_cast<int>(cb.chain.reqs.size()), static_cast<int>(cb.chain.bonds.size()),
		static_cast<int>(wl.reqs.size()), XL * k, CY * k, XR * k, CY * k);

	bp_export::Recorder rec;
	bp_export::recorder() = &rec;
	rec.current_label = "sprocket_a";
	const SpawnedWheel wa = spawn_wheel(wl, "exportchain: sprocket A accepted", XL * k, CY * k, PI / 48.0 + delta, T_ROT13, "exportchain: hub A accepted");
	rec.current_label = "sprocket_b";
	const SpawnedWheel wb = spawn_wheel(wr, "exportchain: sprocket B accepted", XR * k, CY * k, PI / 48.0 + delta, T_ROT13, "exportchain: hub B accepted");
	rec.current_label = "chain";
	const bool chain_ok = spawn_wheel(cb.chain, "exportchain: chain batch accepted whole").ok;
	bp_export::recorder() = nullptr;
	if (!harness::check(wa.ok && wb.ok && chain_ok, "exportchain: sprockets, hubs and chain alive")) { SimAPI_Shutdown(); return 1; }
	bp_export::print_summary(rec);
	const int designed = static_cast<int>(wl.bonds.size() + wr.bonds.size() + cb.chain.bonds.size());
	run_updates(8);
	const Census birth = census();
	harness::check(birth.ok, "exportchain: birth census readable");
	std::printf("  live bond halves %lld vs designed %d bonds\n", birth.halves, designed);
	verify_graph(birth, designed, "exportchain: the live bond catalog holds exactly the designed graph");
	run_updates(200);
	const Census later = census();
	harness::check(later.ok && later.halves == birth.halves, "exportchain: no bond lost over 200 updates");

	bp_export::WorldEnvelope world;
	world.gravity = 0.0f;
	bool wrote = bp_export::write_document(dir + "/chain_drive23.json", rec, names, "substances.json", &world,
		bp_export::Selection::whole());
	wrote = bp_export::write_document(dir + "/parts/gears/chain24x24_23.json", rec, names, "substances.json", nullptr,
		bp_export::Selection::part("chain")) && wrote;
	harness::check(wrote, "exportchain: chain_drive23.json and parts/gears/chain24x24_23.json written");
	std::printf("  written to %s\n", dir.c_str());
	SimAPI_Shutdown();
	return 0;
}

int section_chain(double omega_max, int steps, int hold, double gain, int n_run, double brake, int variant)
{
	static const char* VNAME[4] = { "R2 rigid cell (3 bases, 2 necks, tip)", "R1 pendulum (apex + tip on one bond)",
	                                "R4 = R1 minus the tip (apex seats)", "R5 = R2 minus the tip (necks rest on the tips)" };
	harness::section((std::string("gears chain: two mono-24T sprockets + a toothed single chain — variant ") + VNAME[variant]).c_str());
	double R48 = 0.0, Vr = 0.0, TipR = 0.0;
	const ChainGeom G = solve_chain_sigma(R48, Vr, TipR, variant);
	g_sigma_chain = G.sigma;
	const double L = G.L, h = G.h;
	const double P = 3.0 * L;                         // tooth pitch along the chain
	const double rem = R_EQ * 0.5 * (G.sigma + SIGMA_RING);
	std::printf("  sprocket: rim %.3f, V %.3f, tip %.3f; chain atom K sigma %.4f (link %.3f), tooth seat %.3f (play to the tips %.2f A), necks %.3f, backbone %.3f, tooth pitch %.3f\n",
		R48, Vr, TipR, G.sigma, L, G.r_seat, 2.0 * 0.5 * (G.r_seat + TipR) * std::sin(PI / 24.0) - rem, G.r_seat + h, G.r_mid, P);
	if (!assembly_prelude(5)) { SimAPI_Shutdown(); return 1; }

	const double CY = 75.0, XL = 25.0, C = n_run * P, XR = XL + C;
	if (!harness::check(XR + G.r_mid + 4.0 < 262.5 && XL - G.r_mid - 4.0 > -37.5,
		"chain: the drive sits inside zone 5's usable area")) { SimAPI_Shutdown(); return 1; }
	const double delta = PI / 24.0;                   // hollow at 90 deg
	auto rotate = [&](GearBuild& g, double cx, double cy) {
		const double c = std::cos(delta), s = std::sin(delta);
		for (SpawnMoleculeRequest& r : g.reqs) {
			const double dx = r.worldX - cx, dy = r.worldY - cy;
			r.worldX = cx + dx * c - dy * s;
			r.worldY = cy + dx * s + dy * c;
		}
	};
	double tip = 0.0;
	GearBuild wl = build_mono24_wheel(XL, CY, tip); rotate(wl, XL, CY);
	GearBuild wr = build_mono24_wheel(XR, CY, tip); rotate(wr, XR, CY);
	const int rot_l = spawn_wheel(wl, "chain: left sprocket batch accepted", XL, CY, PI / 48.0 + delta, G_ROTOR_W, "chain: left hub accepted").rotor_id;
	const int rot_r = spawn_wheel(wr, "chain: right sprocket batch accepted", XR, CY, PI / 48.0 + delta, G_ROTOR_W, "chain: right hub accepted").rotor_id;

	// Tooth frames along the chain: seat point, outward normal n, travel tangent t.
	struct Frame { double sx, sy, nx, ny, tx, ty; };
	std::vector<Frame> frames;
	auto arc = [&](double cx, double a0_deg) {
		for (int k = 0; k <= 12; ++k) {
			const double a = (a0_deg + 15.0 * k) * PI / 180.0;
			frames.push_back({ cx + G.r_seat * std::cos(a), CY + G.r_seat * std::sin(a),
			                   std::cos(a), std::sin(a), -std::sin(a), std::cos(a) });
		}
	};
	arc(XL, 90.0);
	for (int j = 1; j < n_run; ++j) frames.push_back({ XL + j * P, CY - G.r_seat, 0.0, -1.0, 1.0, 0.0 });
	arc(XR, 270.0);
	for (int j = 1; j < n_run; ++j) frames.push_back({ XR - j * P, CY + G.r_seat, 0.0, 1.0, -1.0, 0.0 });
	const int n_teeth = static_cast<int>(frames.size());

	GearBuild chain;
	auto add = [&](double x, double y) {
		SpawnMoleculeRequest r{}; r.moleculeTypeId = G_CHAIN; r.worldX = x; r.worldY = y;
		chain.reqs.push_back(r); return static_cast<int>(chain.reqs.size()) - 1;
	};
	// per tooth: the cell of the chosen variant; the backbone midpoint sits at r_mid
	std::vector<int> base_rear(n_teeth), base_front(n_teeth);
	double worst_span = 0.0, worst_kink = 0.0;
	const bool rigid = (variant == 0 || variant == 3);
	for (int i = 0; i < n_teeth; ++i) {
		const Frame& F = frames[i];
		const double mx = F.sx + (G.r_mid - G.r_seat) * F.nx, my = F.sy + (G.r_mid - G.r_seat) * F.ny;
		if (rigid) {
			const int br = add(mx - L * F.tx, my - L * F.ty);
			const int b0 = add(mx, my);
			const int bf = add(mx + L * F.tx, my + L * F.ty);
			const double qx = mx - h * F.nx, qy = my - h * F.ny;             // neck row
			const int n1 = add(qx - 0.5 * L * F.tx, qy - 0.5 * L * F.ty);
			const int n2 = add(qx + 0.5 * L * F.tx, qy + 0.5 * L * F.ty);
			base_rear[i] = br; base_front[i] = bf;
			const int pairs[7][2] = { {br, b0}, {b0, bf}, {br, n1}, {b0, n1}, {b0, n2}, {bf, n2}, {n1, n2} };
			for (const auto& pr : pairs) chain.bonds.push_back({ pr[0], 0, pr[1], 0 });
			if (variant == 0) {
				const int tipi = add(F.sx, F.sy);
				chain.bonds.push_back({ n1, 0, tipi, 0 });
				chain.bonds.push_back({ n2, 0, tipi, 0 });
			}
		} else {
			const int br = add(mx - 0.5 * L * F.tx, my - 0.5 * L * F.ty);
			const int bf = add(mx + 0.5 * L * F.tx, my + 0.5 * L * F.ty);
			const int apex = add(mx - h * F.nx, my - h * F.ny);
			base_rear[i] = br; base_front[i] = bf;
			chain.bonds.push_back({ br, 0, bf, 0 });
			chain.bonds.push_back({ apex, 0, br, 0 });
			chain.bonds.push_back({ apex, 0, bf, 0 });
			if (variant == 1) {
				const int tipi = add(F.sx, F.sy);
				chain.bonds.push_back({ apex, 0, tipi, 0 });
			}
		}
	}
	// the free link(s) between consecutive cells
	for (int i = 0; i < n_teeth; ++i) {
		const int a = base_front[i], b = base_rear[(i + 1) % n_teeth];
		const double ax = chain.reqs[a].worldX, ay = chain.reqs[a].worldY, bx = chain.reqs[b].worldX, by = chain.reqs[b].worldY;
		const double d = std::hypot(bx - ax, by - ay);
		if (G.n_free == 1) {
			worst_span = std::max(worst_span, std::fabs(d - L));
			chain.bonds.push_back({ a, 0, b, 0 });
		} else {
			// two links with a free joint: on the outward bisector at exactly L from both ends
			// (collinear when d = 2L; kinked outward when the span is shorter)
			const double k = std::sqrt(std::max(0.0, L * L - 0.25 * d * d));
			worst_span = std::max(worst_span, std::max(0.0, d - 2.0 * L));
			worst_kink = std::max(worst_kink, k);
			const double cx = 0.5 * (ax + bx), cy = 0.5 * (ay + by);
			// outward = away from the nearer sprocket centre (on the runs: away from the belt axis)
			double ox = cx - ((cx < 0.5 * (XL + XR)) ? XL : XR), oy = cy - CY;
			if (cx > XL && cx < XR && std::fabs(oy) > 1.0) { ox = 0.0; }
			const double on = std::hypot(ox, oy);
			const int j = add(cx + k * ox / on, cy + k * oy / on);
			chain.bonds.push_back({ a, 0, j, 0 });
			chain.bonds.push_back({ j, 0, b, 0 });
		}
	}
	if (G.n_free == 2) std::printf("  free pairs: worst outward kink of the joint %.3f A (0 = collinear)\n", worst_kink);
	// birth check: every chain bond within 1 % of r_e(K); nearest chain-sprocket pair
	double worst_bond = 0.0;
	for (const SpawnBondRequest& b : chain.bonds)
		worst_bond = std::max(worst_bond, std::fabs(std::hypot(chain.reqs[b.moleculeIndexA].worldX - chain.reqs[b.moleculeIndexB].worldX,
			chain.reqs[b.moleculeIndexA].worldY - chain.reqs[b.moleculeIndexB].worldY) - L));
	double dmin = 1e9;
	for (const SpawnMoleculeRequest& c : chain.reqs)
		for (const GearBuild* w : { &wl, &wr })
			for (const SpawnMoleculeRequest& r : w->reqs)
				dmin = std::min(dmin, std::hypot(c.worldX - r.worldX, c.worldY - r.worldY));
	std::printf("  chain: %d teeth (%d on each sprocket incl. the tangent ones, %d on each run), %d molecules, %d bonds; worst bond %+.4f A off r_e, worst free span %+.4f A; nearest chain-sprocket pair %.3f A (contact %.3f)\n",
		n_teeth, 13, n_run - 1, static_cast<int>(chain.reqs.size()), static_cast<int>(chain.bonds.size()), worst_bond, worst_span, dmin, rem);
	harness::check(worst_bond < 0.02 && worst_span < 0.02, "chain: every link and every free span born at rest");
	harness::check(dmin > rem - 0.05, "chain: no chain molecule born inside a sprocket contact");
	const bool chain_ok = spawn_wheel(chain, "chain: chain batch accepted whole").ok;
	harness::check(rot_l > 0 && rot_r > 0 && chain_ok, "chain: sprockets, hubs and chain all alive");
	const int designed = static_cast<int>(wl.bonds.size() + wr.bonds.size() + chain.bonds.size());

	run_updates(8);
	Census birth = census();
	harness::check(birth.ok, "chain: birth census readable");
	std::printf("  live bond halves %lld vs designed %d bonds\n", birth.halves, designed);
	verify_graph(birth, designed, "chain: the live bond catalog holds exactly the designed graph");
	const std::string prefix = snap_prefix("gearchain");
	const double vcx = 0.5 * (XL + XR), vhalf = 0.5 * C + G.r_mid + 8.0;
	write_gears_svg(prefix + "_birth.svg", vcx, CY, vhalf, 380.0 / vhalf);

	const double update_dt =
		static_cast<double>(particle_craft::core::config::base::TIME_STEP)
		* particle_craft::core::config::base::NARROW_PHASE_ITERATIONS;
	const double rim_rmax = R48 + 1.0;
	auto chain_speed = [&](const Census& a, const Census& b, int upd) {
		double sum = 0.0; int n = 0;
		for (const auto& kv : b.by_tag) {
			if (kv.second.type != G_CHAIN) continue;
			auto it = a.by_tag.find(kv.first);
			if (it == a.by_tag.end()) continue;
			sum += std::hypot(kv.second.x - it->second.x, kv.second.y - it->second.y); ++n;
		}
		return (n > 0 && upd > 0) ? sum / n / (upd * update_dt) : 0.0;
	};
	// teeth still seated: chain molecules within 1 A of the seat radius on each sprocket's wrap side
	auto seated = [&](const Census& c) {
		int n = 0;
		for (const auto& kv : c.by_tag) {
			if (kv.second.type != G_CHAIN) continue;
			for (double cx : { XL, XR }) {
				const double dx = kv.second.x - cx, dy = kv.second.y - CY;
				const bool wrap_side = (cx == XL) ? dx <= 0.5 : dx >= -0.5;
				if (wrap_side && std::fabs(std::hypot(dx, dy) - G.r_seat) < 1.0) ++n;
			}
		}
		return n;
	};
	std::printf("  ramp: omega* 0 -> %.3f in %d steps, %d updates each, gain %.0f; chain speed vs omega*r_seat / omega*r_backbone\n",
		omega_max, steps, hold, gain);
	std::printf("  %8s %9s %9s %8s %9s %9s %9s %6s %7s\n",
		"omega*", "om_left", "om_right", "ratio", "v_chain", "v_seat", "v_back", "seated", "bonds");
	Census prev = birth;
	double th_l = 0.0, th_r = 0.0, Wdrift = 0.0;
	const int slice = 150;
	auto run_hold = [&](double& om_l, double& om_r, double& vc, int& st) {
		double dl = 0.0, dr = 0.0; int done = 0; vc = 0.0;
		while (done < hold) {
			const int u = std::min(slice, hold - done);
			run_updates(u);
			const Census cur = census();
			if (!cur.ok) break;
			const double a = mean_rim_delta(prev, cur, XL, CY, rim_rmax);
			const double b = mean_rim_delta(prev, cur, XR, CY, rim_rmax);
			dl += a; dr += b; Wdrift += b - a;
			vc = chain_speed(prev, cur, u);
			prev = cur; done += u;
		}
		th_l += dl; th_r += dr;
		om_l = dl / (hold * update_dt); om_r = dr / (hold * update_dt);
		st = seated(prev);
	};
	for (int k = 1; k <= steps; ++k) {
		const double w = omega_max * k / steps;
		harness::check(SimAPI_SetMechDrive(rot_l, 3, static_cast<float>(w), static_cast<float>(gain)) == 1, "chain: drive step accepted");
		double om_l, om_r, vc; int st;
		run_hold(om_l, om_r, vc, st);
		std::printf("  %8.3f %9.4f %9.4f %8.3f %9.3f %9.3f %9.3f %6d %7lld\n",
			w, om_l, om_r, (om_l != 0.0) ? om_r / om_l : 0.0, vc, std::fabs(om_l) * G.r_seat, std::fabs(om_l) * G.r_mid, st, prev.halves / 2);
		if (k % 2 == 0 || k == steps) write_gears_svg(prefix + "_step" + std::to_string(k) + ".svg", vcx, CY, vhalf, 380.0 / vhalf);
	}
	std::printf("  ramp end: left %.1f deg (%.2f rev), right %.1f deg (%.2f rev), right-left drift %.2f deg, bonds %lld / %d\n",
		th_l * 180.0 / PI, th_l / (2.0 * PI), th_r * 180.0 / PI, th_r / (2.0 * PI), Wdrift * 180.0 / PI, prev.halves / 2, designed);
	const bool intact = prev.halves == birth.halves;
	harness::check(intact, "chain: no bond lost through the ramp");
	harness::check(std::fabs(Wdrift) * 180.0 / PI < 15.0, "chain: the sprockets stay in step (drift under one tooth)");
	std::printf("  verdict: %s\n",
		(th_l != 0.0 && std::fabs(th_r / th_l - 1.0) < 0.05) ? "DRIVEN 1:1" :
		(th_l != 0.0 && std::fabs(th_r / th_l) < 0.1) ? "NOT DRIVEN" : "PARTIAL / SKIPPING");

	if (brake > 0.0 && intact) {
		std::printf("  brake ladder on the right hub: c from %.0f, x2 per step, %d updates each\n", brake, hold);
		std::printf("  %10s %9s %9s %8s %9s %6s %12s %8s %7s\n", "brake c", "om_left", "om_right", "ratio", "v_chain", "seated", "tau=c|om|", "tau/epsB", "bonds");
		double c = brake, W0 = Wdrift;
		for (int s = 0; s < 9; ++s, c *= 2.0) {
			if (SimAPI_SetMechDrive(rot_r, 3, 0.0f, static_cast<float>(c)) != 1) { std::printf("  brake %.0f rejected (stability ceiling)\n", c); break; }
			double om_l, om_r, vc; int st;
			run_hold(om_l, om_r, vc, st);
			const double tau = c * std::fabs(om_r);
			const bool rupture = prev.halves != birth.halves;
			const bool skip = std::fabs(Wdrift - W0) * 180.0 / PI > 15.0;
			const bool stall = std::fabs(om_l) < 0.03 && !skip;
			std::printf("  %10.0f %9.4f %9.4f %8.3f %9.3f %6d %12.0f %8.4f %7lld  %s\n",
				c, om_l, om_r, (om_l != 0.0) ? om_r / om_l : 0.0, vc, st, tau, tau / RING_EPS_B, prev.halves / 2,
				rupture ? "RUPTURE" : skip ? "SKIP" : stall ? "STALL" : "ok");
			if (rupture || skip || stall) { write_gears_svg(prefix + "_brake_end.svg", vcx, CY, vhalf, 380.0 / vhalf); break; }
			std::printf("  PASSPORT so far: chain transmits tau = %.0f = %.4f eps_B at c = %.0f\n", tau, tau / RING_EPS_B, c);
		}
	}
	write_gears_svg(prefix + "_end.svg", vcx, CY, vhalf, 380.0 / vhalf);
	SimAPI_Shutdown();
	return 0;
}

int RunGears(int argc, char** argv)
{
	print_device_banner();
	const char* mode = (argc > 1) ? argv[1] : "draw";
	if (std::string(mode) == "draw") {
		// gears draw [updates=300]
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 300;
		if (section_draw(upd) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "fill") {
		// gears fill [updates=300] — the assembled m=3 gear: carved core,
		// 6 supports, 3-molecule teeth, mech rotator seated in the centre.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 300;
		if (section_fill(upd) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "spin") {
		// gears spin [omega=0.3] [steps=15] [hold=800] [gain=300000] — the
		// staircase ramp on the rotator drive (owner: «раскручивай постепенно»).
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.3;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 15;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 800;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 300000.0;
		if (section_spin(om, st, hold, gn) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "export") {
		// gears export [dir=test_out/export] — editor v1 item 8 (see section_export).
		// gears export [dir] [catalogFile=substances.json] — the written blueprints NAME
		// catalogFile as their catalog (the client ships ONE merged file).
		const std::string dir = (argc > 2) ? argv[2] : harness::out_path("export");
		const std::string cf = (argc > 3) ? argv[3] : "substances.json";
		if (section_export(dir, cf) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "export23") {
		// mono-24T + square-v1 re-typed to Piston23 with S23 hubs: the editor's
		// parts/gears/mono24_23.json and square12_23.json (owner 2026-11-07).
		const std::string dir = (argc > 2) ? argv[2] : harness::out_path("export23");
		if (section_export23(dir) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "belt") {
		// gears belt [omega=0.15] [steps=10] [hold=300] [gain=4e6] [N=100] [stretch=1.0] [brake=0]
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.15;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 10;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 300;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 4.0e6;
		const int nb     = (argc > 6) ? std::atoi(argv[6]) : 100;
		const double str = (argc > 7) ? std::atof(argv[7]) : 1.0;
		const double brk = (argc > 8) ? std::atof(argv[8]) : 0.0;
		const int thin   = (argc > 9) ? std::atoi(argv[9]) : 0;
		if (section_belt(om, st, hold, gn, nb, str, brk, thin) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "exportchain") {
		// gears exportchain [dir=test_out/exportchain] [n_run=8] — the editor's chain drive
		const std::string dir = (argc > 2) ? argv[2] : harness::out_path("exportchain");
		const int nr = (argc > 3) ? std::atoi(argv[3]) : 8;
		if (section_exportchain(dir, nr) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "chain") {
		// gears chain [omega=0.15] [steps=10] [hold=300] [gain=4e6] [n_run=8] [brake=0]
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.15;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 10;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 300;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 4.0e6;
		const int nr     = (argc > 6) ? std::atoi(argv[6]) : 8;
		const double brk = (argc > 7) ? std::atof(argv[7]) : 0.0;
		const int var    = (argc > 8) ? std::atoi(argv[8]) : 0;
		if (section_chain(om, st, hold, gn, nr, brk, var) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "pair") {
		// gears pair [approach=0] [omega=0.3] [steps=15] [hold=800]
		// [gain=300000] — two gears in mesh, A driven, B free; `approach`
		// shortens the centre distance below the zero-force 2*R_tip.
		const double ap  = (argc > 2) ? std::atof(argv[2]) : 0.0;
		const double om  = (argc > 3) ? std::atof(argv[3]) : 0.3;
		const int st     = (argc > 4) ? std::atoi(argv[4]) : 15;
		const int hold   = (argc > 5) ? std::atoi(argv[5]) : 800;
		const double gn  = (argc > 6) ? std::atof(argv[6]) : 300000.0;
		if (section_pair(om, st, hold, gn, ap) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "six") {
		// gears six [updates=300] — the 6-tooth wheel (N=12, one atom, 7-site
		// hub) meshing the 12-tooth; build + draw, no ramp.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 300;
		if (section_six(upd) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "sixspin") {
		// gears sixspin [omega=0.3] [steps=15] [hold=800] [gain=300000] —
		// transit sweep + staircase ramp of the 6x12 pair (ratio -2).
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.3;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 15;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 800;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 300000.0;
		if (section_sixspin(om, st, hold, gn) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "cam") {
		// gears cam [omega=0.3] [steps=15] [hold=800] [gain=1000000] [folk=0]
		// — the camshaft timing pair: 12-tooth pinion drives the 24-tooth
		// wheel at half speed (ratio -1/2). folk=1 swaps the special-atom
		// arcs for the lattice-extension (survival-mode) arcs.
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.3;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 15;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 800;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 1000000.0;
		const bool folk  = (argc > 6) ? (std::atoi(argv[6]) != 0) : false;
		if (section_cam(om, st, hold, gn, folk) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "mono") {
		// gears mono [omega=0.3] [steps=30] [hold=800] [gain=1000000] — the
		// CLASSIC 12T drives the one-substance stretched 24T (3 supports per
		// side) at ratio -1/2.
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.3;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 30;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 800;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 1000000.0;
		if (section_mono(om, st, hold, gn) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "hexa") {
		// gears hexa [updates=300] — the pure-hex m=4 wheel (12 teeth on
		// alternate boundary edges), one substance, every bond exact.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 300;
		if (section_hexa(upd) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "square") {
		// gears square [updates=1500] — the ZERO-STRAIN wheel: hex ring side 3
		// + a square-lattice row of 4 over each face + exact corner closures;
		// every bond born at rest, no thermostat needed by construction.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 1500;
		if (section_square(upd) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "hex7") {
		// gears hex7 [updates=800] — hex of 7 + rectangular storeys on every
		// face: the storey ring IS the exact regular N=12 rim (all chords
		// r_e); 12 identical hollows on an exact 30-deg pitch.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 800;
		if (section_hex7(upd) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "dyno") {
		// gears dyno [which=-1] — the torque passport: -1 = the whole catalog
		// (7 pairs), 0..6 = a single pair (0 hex7B x mono24, 1 square x mono24,
		// 2 classic x mono24, 3 classic x factory24, 4 classic x folk24,
		// 5 classic x 6T, 6 mono24 drives hex7B).
		const int which = (argc > 2) ? std::atoi(argv[2]) : -1;
		if (which >= 0 && which <= 6) {
			if (section_dyno(which) != 0) return harness::summary(), 1;
		} else {
			for (int w = 0; w < 7; ++w) {
				if (section_dyno(w) != 0) return harness::summary(), 1;
			}
		}
	} else if (std::string(mode) == "hexpair") {
		// gears hexpair [omega=0.3] [steps=30] [hold=800] [gain=300000]
		// [link=1|0] — the layered hex7 12T (trefoil drive) meshes the folk
		// mono-24T at -1/2. link=1 (DEFAULT, the hoop law): neighbouring
		// teeth's V molecules bonded; link=0 reproduces the collapse.
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.3;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 30;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 800;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 300000.0;
		const int lk     = (argc > 6) ? std::atoi(argv[6]) : 1;
		if (section_hexpair(om, st, hold, gn, lk) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "hex19") {
		// gears hex19 [updates=800] — the m=2 hex (19) + storey rows of 3 +
		// one hex shell: a wavy zero-strain 18-ring + 18 outer nests.
		const int upd = (argc > 2) ? std::atoi(argv[2]) : 800;
		if (section_hex19(upd) != 0) return harness::summary(), 1;
	} else if (std::string(mode) == "sqpair") {
		// gears sqpair [omega=0.3] [steps=30] [hold=800] [gain=300000] — the
		// zero-strain 12T (free-fit trefoil drive) meshes the folk mono-24T
		// at ratio -1/2; gentle 30-step ramp (heavy wheel). NOTE: the trefoil
		// is LIGHT (I ~ 3.6k vs the 13-site rotor's ~29k) — its drive-gain
		// stability ceiling is ~0.9M, so the heavy-pair 1e6 gain is REJECTED;
		// 3e5 sits safely under it.
		const double om  = (argc > 2) ? std::atof(argv[2]) : 0.3;
		const int st     = (argc > 3) ? std::atoi(argv[3]) : 30;
		const int hold   = (argc > 4) ? std::atoi(argv[4]) : 800;
		const double gn  = (argc > 5) ? std::atof(argv[5]) : 300000.0;
		if (section_sqpair(om, st, hold, gn) != 0) return harness::summary(), 1;
	} else {
		std::fprintf(stderr, "usage: SimTests.exe gears draw [updates=300] | "
			"fill [updates=300] | spin | pair [omega=0.3] [steps=15] [hold=800] [gain=300000] | "
			"six | sixspin | cam | mono | hexa | square | hex7 | hex19 | "
			"sqpair | hexpair | dyno [which] | export [dir] [catalog] | export23 [dir] | "
			"belt [omega] [steps] [hold] [gain] [N] [stretch] [brake] [thin] | "
			"chain [omega] [steps] [hold] [gain] [n_run] [brake] [variant 0=R2 1=R1 2=R4 3=R5] | exportchain [dir] [n_run]\n");
		return 2;
	}
	return harness::summary();
}
