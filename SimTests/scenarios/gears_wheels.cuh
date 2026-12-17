#pragma once

// Gear stand — WHEELS: the substance catalog, the exact-geometry solvers and
// every wheel builder + the WheelSpec passport registry. Internal to the
// stand: included ONLY by gears_test.cu, which composes the three stand
// files into ONE translation unit sharing one anonymous namespace.

// ============================================================================
// GEAR STAND — the ring + inscribed hex construction (owner concept 2026-08-06).
//
// A gear that cannot be cut from one hex lattice (any tooth count that is not
// 6 or 12) is assembled from THREE materials instead:
//   * RIM   — a circle of the LARGEST molecules: N_ring nodes whose chord is
//             exactly r_e, so the ring chain is born at rest;
//   * TEETH — the same large atom, nested OUTSIDE the rim between two adjacent
//             rim molecules (two bonds each, both exactly r_e);
//   * CORE  — a hexagonal patch (side m) of a SMALLER molecule whose sigma is
//             SOLVED so the hexagon's six corners nest INSIDE the rim between
//             two adjacent rim molecules — again two bonds at exact rest.
//
// Every inter-molecular bond is born at its own pair equilibrium
// r_e = 2^(1/6)*(sigma_i+sigma_j)/2 — the whole assembly is a zero-force,
// zero-velocity structure at birth. The annular gaps between the hexagon's
// sides and the rim are LEFT EMPTY at this stage (owner 2026-08-06: look at
// the gaps first, fill them later), which also means the rim arcs between
// corners are held only at the corners — floppiness is expected and is part
// of what this drawing is for.
//
// The bond graph is EXPLICIT (autoBonds would be wrong here: measured on this
// very geometry, the first off-corner boundary node of the m=5 core sits
// 4.84 A from a rim molecule — INSIDE the sigma..sqrt2*sigma birth window at
// 1.18*r_e — so autoBonds would weld a bond born stretched by 0.74 A and the
// "drawing" would twang at update one). Rule: bond every pair at
// d <= 1.05 * r_e(pair) — that keeps exactly the designed graph.
//
// `gears draw [updates=300]` — build two variants side by side, snapshot as
// SVG at birth and after `updates`, census bonds.
//
// Core-size ladder (owner 2026-08-06: bond strength budget scales with sigma —
// the smaller the core atom, the weaker its strongest admissible bond, so the
// core wants the LARGEST sigma the fit allows; m=5 was retired for exactly
// that reason at sigma 2.83):
//   m=3 -> core sigma 4.3937 (98% of the rim's 4.48 — the strength winner);
//   m=4 -> core sigma 3.4376 (kept as the comparison);
//   m=5 -> core sigma 2.8258 (RETIRED).
// The owner offered to shrink the RIM to let the core grow; not needed at
// m=3/N=24 — the fit solves with the rim still at the maximum. The branch
// that puts the CORE exactly at SIGMA_MAX solves to rim sigma 4.57 (over the
// ceiling) at N=24, or rim 2.95 at N=36 — a weak rim; both rejected.
// ============================================================================

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/engine_geometry.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/blueprint_export.h"   // spawn_call / add_mech_body: the recordable indirection (editor v1 export)

namespace {

using particle_craft::core::shared::SpawnMoleculeRequest;
using particle_craft::core::shared::SpawnResult;
using particle_craft::core::shared::SpawnBondRequest;
using particle_craft::core::shared::EmptyStrategyParameters;
using particle_craft::core::shared::SimPhysicsSettings;
using particle_craft::core::shared::SimSettings;

constexpr double PI = 3.14159265358979324;
constexpr double R_EQ = engine_geom::R_EQ_FACTOR;

// ---- catalog ---------------------------------------------------------------

// Type ids, in catalog order (order == enum, the engine stand's hard lesson).
enum GearType : int {
	G_RIM = 0, G_TOOTH = 1, G_HEX_A = 2, G_HEX_B = 3,
	G_FILL_C = 4,   // crescent SUPPORT (sigma solved exactly, 4 bonds; 6 per gear)
	G_FILL_S = 5,   // retired side-filler study atom (kept for type stability)
	G_ROTOR = 6,    // the mech rotator: ONE 13-site molecule (centre + shells a, sqrt3*a)
	G_ROTOR6 = 7,   // RETIRED 7-site hub (slip barrier measured ~65 K — a ratchet)
	G_ROTOR3 = 8,   // the TREFOIL hub: centre + 3 petals at 120 deg, caged by 3
	                // rim-welded blocker molecules — a true shape lock
	G_HEX_D = 9,    // the 24-tooth wheel's core atom (m=7 on N=48, solved)
	G_ROTOR_D = 10, // the 13-site rotator on the D lattice
	G_PROP1 = 11,   // arc prop, +/-1 bisector step off the crescent axis
	G_PROP2 = 12,   // arc prop, +/-2 steps (each: 2 rim bonds + 1 hex bond)
	G_PROP0 = 13,   // the CENTRE arc molecule: 2 bonds to the +/-1 props +
	                // 2 bonds to the hex pair (fills the retired strut's hole)
	G_ROTOR_W = 14, // the 13-site rotator on the RING-atom lattice (the
	                // one-substance «mono» wheels' hub)
	G_CHAIN = 15    // the toothed-chain atom K (owner 2026-11-09): sigma SOLVED so
	                // that a 3-link-per-tooth chain registers on the mono-24T's
	                // 15-deg pitch (see section_chain)
};

// The rim atom: the LARGEST molecule the validator admits, minus a JSON
// round-trip margin (SIGMA_MAX = 4.4888 is a strict <=; %.4f printing must
// never round past it).
constexpr double SIGMA_RING = 4.48;
constexpr double SIGMA_MIN_CATALOG = 2.556;   // validator floor

// Material numbers (owner 2026-08-06): DEEP wells, SOFT springs — alpha 1
// (legal since the 2026-08-01 owner ruling lowered ALPHA_BAR_MIN 2.5 -> 1.0;
// EPSILON_MAX 4e6 admits both wells). Bond spring k = 2*eps_B*(alpha/sigma)^2,
// so alpha 1 at eps_B 500k is about as stiff as the old alpha-6 catalog at
// eps_B 14k — but the RUPTURE energy is the full 500k. Stiffness budget
// (2*a^2*eps_B + 57*eps_M)*dt^2/(mu*sigma^2) ~ 0.004..0.005, plank 0.04.
constexpr double ATOM_EPS  = 40.0;
constexpr double ATOM_MASS = 48.0;
constexpr double RING_EPS_B    = 500000.0;   // rim + teeth + hex core (+rotor atom)
constexpr double SUPPORT_EPS_B = 100000.0;   // the 6 crescent supports
constexpr double BOND_ALPHA    = 1.0;
constexpr double MELT_T_LO = 1000.0, MELT_T_HI = 1500.0;

// The two variants drawn side by side.
constexpr int HEX_M_A = 3;
constexpr int HEX_M_B = 4;

// Solved core sigmas (filled by solve_hex_sigma before the catalog is built).
double g_sigma_hex_a = 0.0;   // side m = HEX_M_A
double g_sigma_hex_b = 0.0;   // side m = HEX_M_B
// Crescent-fill sigmas (solved by solve_fill_centre before the catalog).
double g_sigma_fill_c = 0.0;
double g_sigma_fill_s = SIGMA_MIN_CATALOG;
double g_sigma_chain = 4.4422;   // re-solved by section_chain before the catalog is built
// The 24-tooth wheel's core sigma (m=7 on N=48, solved before the catalog).
double g_sigma_hex_d = 0.0;
// Arc-prop sigmas (owner 2026-08-06): rim-nested at +/-1 and +/-2 bisector
// steps off the crescent axis, solved so the third contact — the nearest
// hex-side node — lands exactly at rest. Zero natяг by construction.
double g_sigma_prop1 = 0.0;
double g_sigma_prop2 = 0.0;
// The centre arc molecule: sigma AND its axis radius, solved as a pair (two
// free parameters vs two mirror-collapsed rest conditions).
double g_sigma_prop0 = 0.0;
double g_prop0_r = 0.0;

double type_sigma(int type)
{
	switch (type) {
	case G_HEX_A:  return g_sigma_hex_a;
	case G_HEX_B:  return g_sigma_hex_b;
	case G_FILL_C: return g_sigma_fill_c;
	case G_FILL_S: return g_sigma_fill_s;
	case G_ROTOR:  return g_sigma_hex_a;   // rotor sites are core-lattice atoms
	case G_ROTOR6: return SIGMA_RING;      // the 6-tooth hubs are ring material
	case G_ROTOR3: return SIGMA_RING;
	case G_HEX_D:  return g_sigma_hex_d;
	case G_ROTOR_D: return g_sigma_hex_d;
	case G_PROP1:  return g_sigma_prop1;
	case G_PROP2:  return g_sigma_prop2;
	case G_PROP0:  return g_sigma_prop0;
	case G_ROTOR_W: return SIGMA_RING;
	case G_CHAIN:  return g_sigma_chain;
	default:       return SIGMA_RING;
	}
}

std::string catalog_json()
{
	// The fill/D sigmas are only solved in the modes that use them; keep the
	// catalog valid (and the types dormant) when they are not.
	if (g_sigma_fill_c <= 0.0) g_sigma_fill_c = SIGMA_MIN_CATALOG;
	if (g_sigma_hex_d <= 0.0) g_sigma_hex_d = SIGMA_MIN_CATALOG;
	if (g_sigma_prop1 <= 0.0) g_sigma_prop1 = SIGMA_MIN_CATALOG;
	if (g_sigma_prop2 <= 0.0) g_sigma_prop2 = SIGMA_MIN_CATALOG;
	if (g_sigma_prop0 <= 0.0) g_sigma_prop0 = SIGMA_MIN_CATALOG;
	char buf[4096];
	std::snprintf(buf, sizeof(buf),
		"{\"version\":5,"
		"\"atoms\":["
		"{\"name\":\"W\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"6E9BD0\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"A\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"8FBF7F\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"B\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"C079C9\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"C\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"D8B24A\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"S\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"D66A6A\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"D\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"5FA8A0\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"E\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"8A6FC9\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"F\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"B65C9E\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"G\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"8C5A32\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}},"
		"{\"name\":\"K\",\"mass\":%.3f,\"sigma\":%.4f,\"epsilon\":%.3f,"
		"\"color\":\"C0392B\",\"size\":%.4f,\"bond\":{\"eps_B\":%.3f,\"alpha_bar\":%.2f}}],"
		"\"molecules\":["
		"{\"name\":\"GearRim\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"6E9BD0\",\"size\":%.4f,"
		"\"sites\":[{\"atom\":\"W\",\"x\":0.0,\"y\":0.0}]},"
		"{\"name\":\"GearTooth\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"E0963C\",\"size\":%.4f,"
		"\"sites\":[{\"atom\":\"W\",\"x\":0.0,\"y\":0.0}]},"
		"{\"name\":\"GearHexA\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"8FBF7F\",\"size\":%.4f,"
		"\"sites\":[{\"atom\":\"A\",\"x\":0.0,\"y\":0.0}]},"
		"{\"name\":\"GearHexB\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C079C9\",\"size\":%.4f,"
		"\"sites\":[{\"atom\":\"B\",\"x\":0.0,\"y\":0.0}]},"
		"{\"name\":\"GearFillC\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"D8B24A\",\"size\":%.4f,"
		"\"sites\":[{\"atom\":\"C\",\"x\":0.0,\"y\":0.0}]},"
		"{\"name\":\"GearFillS\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
		"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"D66A6A\",\"size\":%.4f,"
		"\"sites\":[{\"atom\":\"S\",\"x\":0.0,\"y\":0.0}]}",
		ATOM_MASS, SIGMA_RING, ATOM_EPS, SIGMA_RING, RING_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_hex_a, ATOM_EPS, g_sigma_hex_a, RING_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_hex_b, ATOM_EPS, g_sigma_hex_b, RING_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_fill_c, ATOM_EPS, g_sigma_fill_c, SUPPORT_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_fill_s, ATOM_EPS, g_sigma_fill_s, SUPPORT_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_hex_d, ATOM_EPS, g_sigma_hex_d, RING_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_prop1, ATOM_EPS, g_sigma_prop1, SUPPORT_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_prop2, ATOM_EPS, g_sigma_prop2, SUPPORT_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_prop0, ATOM_EPS, g_sigma_prop0, SUPPORT_EPS_B, BOND_ALPHA,
		ATOM_MASS, g_sigma_chain, ATOM_EPS, g_sigma_chain, RING_EPS_B, BOND_ALPHA,
		MELT_T_LO, MELT_T_HI, SIGMA_RING,
		MELT_T_LO, MELT_T_HI, SIGMA_RING,
		MELT_T_LO, MELT_T_HI, g_sigma_hex_a,
		MELT_T_LO, MELT_T_HI, g_sigma_hex_b,
		MELT_T_LO, MELT_T_HI, g_sigma_fill_c,
		MELT_T_LO, MELT_T_HI, g_sigma_fill_s);
	std::string json = buf;
	// The ROTATOR (owner 2026-08-06, hex-map picture): ONE molecule of the core
	// atom whose 13 sites are the core lattice's centre + first shell (r = a,
	// angles 60k) + sqrt3 shell (r = sqrt3*a, angles 30+60k) — exactly the 13
	// nodes carved out of the m=3 core. Commensurate with the pocket's 6-fold
	// wall: a SPLINE — it transmits torque, which is its whole job. Bondable
	// (the Pin1 pattern: cold contacts must run on the wall scale) but never
	// welded — formation is OFF and it spawns OUTSIDE the gear batch.
	{
		const double a = R_EQ * g_sigma_hex_a;
		char head[256];
		std::snprintf(head, sizeof(head),
			",{\"name\":\"GearRotor\",\"bondable\":true,\"c\":100.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"45403A\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"A\",\"x\":0.0,\"y\":0.0}",
			MELT_T_LO, MELT_T_HI, 2.0 * 1.7320508 * a);
		json += head;
		for (int k = 0; k < 6; ++k) {
			const double t1 = PI * (60.0 * k) / 180.0;
			const double t2 = PI * (30.0 + 60.0 * k) / 180.0;
			char b[192];
			std::snprintf(b, sizeof(b),
				",{\"atom\":\"A\",\"x\":%.6f,\"y\":%.6f},{\"atom\":\"A\",\"x\":%.6f,\"y\":%.6f}",
				a * std::cos(t1), a * std::sin(t1),
				1.7320508 * a * std::cos(t2), 1.7320508 * a * std::sin(t2));
			json += b;
		}
		json += "]}";
	}
	// The 6-tooth wheel's hub (owner 2026-08-06): at N = 12 the m=1 hex of the
	// RING atom seats exactly (cot(pi/12)/2 - sqrt3/2 = 1, unique to N=12), so
	// the whole 7-node core becomes ONE mech payload — centre + 6 sites at the
	// ring pitch a = r_e(SIGMA_RING), a spline against the 12-ring's nests.
	{
		const double a = R_EQ * SIGMA_RING;
		char head[256];
		std::snprintf(head, sizeof(head),
			",{\"name\":\"GearRotor6\",\"bondable\":true,\"c\":70.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"45403A\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"W\",\"x\":0.0,\"y\":0.0}",
			MELT_T_LO, MELT_T_HI, 2.0 * a);
		json += head;
		for (int k = 0; k < 6; ++k) {
			const double t = PI * (60.0 * k) / 180.0;
			char b[96];
			std::snprintf(b, sizeof(b), ",{\"atom\":\"W\",\"x\":%.6f,\"y\":%.6f}",
				a * std::cos(t), a * std::sin(t));
			json += b;
		}
		json += "]}";
		// The TREFOIL hub (owner 2026-08-06, superseding the 7-site hub whose
		// slip barrier measured ~65 K): centre + 3 petals at 120 deg on the
		// same nest radius. The other three nests take rim-WELDED single
		// blocker molecules, so a petal can only pass a blocker head-on
		// through its WCA core — a shape lock that needs no weld on the hub.
		char tre[512];
		std::snprintf(tre, sizeof(tre),
			",{\"name\":\"GearRotor3\",\"bondable\":true,\"c\":40.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"45403A\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"W\",\"x\":0.0,\"y\":0.0}"
			",{\"atom\":\"W\",\"x\":%.6f,\"y\":0.0}"
			",{\"atom\":\"W\",\"x\":%.6f,\"y\":%.6f}"
			",{\"atom\":\"W\",\"x\":%.6f,\"y\":%.6f}]}",
			MELT_T_LO, MELT_T_HI, 2.0 * a,
			a, -0.5 * a, 0.86602540378443865 * a, -0.5 * a, -0.86602540378443865 * a);
		json += tre;
	}
	// The 24-tooth wheel (N=48): its own core atom D (m=7 solve) and the
	// 13-site rotator on the D lattice — same shape as GearRotor, D pitch.
	{
		char hexd[384];
		std::snprintf(hexd, sizeof(hexd),
			",{\"name\":\"GearHexD\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"5FA8A0\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"D\",\"x\":0.0,\"y\":0.0}]}",
			MELT_T_LO, MELT_T_HI, g_sigma_hex_d);
		json += hexd;
		const double a = R_EQ * g_sigma_hex_d;
		char head[256];
		std::snprintf(head, sizeof(head),
			",{\"name\":\"GearRotorD\",\"bondable\":true,\"c\":100.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"45403A\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"D\",\"x\":0.0,\"y\":0.0}",
			MELT_T_LO, MELT_T_HI, 2.0 * 1.7320508 * a);
		json += head;
		for (int k = 0; k < 6; ++k) {
			const double t1 = PI * (60.0 * k) / 180.0;
			const double t2 = PI * (30.0 + 60.0 * k) / 180.0;
			char b[192];
			std::snprintf(b, sizeof(b),
				",{\"atom\":\"D\",\"x\":%.6f,\"y\":%.6f},{\"atom\":\"D\",\"x\":%.6f,\"y\":%.6f}",
				a * std::cos(t1), a * std::sin(t1),
				1.7320508 * a * std::cos(t2), 1.7320508 * a * std::sin(t2));
			json += b;
		}
		json += "]}";
		// The arc props (single-site, own atoms E/F; SUPPORT eps_B — they are
		// crescent machinery, not ring structure).
		char props[1280];
		std::snprintf(props, sizeof(props),
			",{\"name\":\"GearProp1\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"8A6FC9\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"E\",\"x\":0.0,\"y\":0.0}]},"
			"{\"name\":\"GearProp2\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"B65C9E\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"F\",\"x\":0.0,\"y\":0.0}]},"
			"{\"name\":\"GearProp0\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"8C5A32\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"G\",\"x\":0.0,\"y\":0.0}]}",
			MELT_T_LO, MELT_T_HI, g_sigma_prop1,
			MELT_T_LO, MELT_T_HI, g_sigma_prop2,
			MELT_T_LO, MELT_T_HI, g_sigma_prop0);
		json += props;
		// The 13-site rotator on the RING lattice (mono wheels: core = ring
		// substance, so the hub rides the W pitch and seats exactly).
		const double aw = R_EQ * SIGMA_RING;
		char headw[256];
		std::snprintf(headw, sizeof(headw),
			",{\"name\":\"GearRotorW\",\"bondable\":true,\"c\":100.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"45403A\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"W\",\"x\":0.0,\"y\":0.0}",
			MELT_T_LO, MELT_T_HI, 2.0 * 1.7320508 * aw);
		json += headw;
		for (int k = 0; k < 6; ++k) {
			const double t1 = PI * (60.0 * k) / 180.0;
			const double t2 = PI * (30.0 + 60.0 * k) / 180.0;
			char b[192];
			std::snprintf(b, sizeof(b),
				",{\"atom\":\"W\",\"x\":%.6f,\"y\":%.6f},{\"atom\":\"W\",\"x\":%.6f,\"y\":%.6f}",
				aw * std::cos(t1), aw * std::sin(t1),
				1.7320508 * aw * std::cos(t2), 1.7320508 * aw * std::sin(t2));
			json += b;
		}
		json += "]}";
	}
	{
		char chain[320];
		std::snprintf(chain, sizeof(chain),
			",{\"name\":\"GearChain\",\"momentOfInertia\":0.0,\"bondable\":true,\"c\":10.0,"
			"\"melt_window\":{\"T_lo\":%.2f,\"T_hi\":%.2f},\"color\":\"C0392B\",\"size\":%.4f,"
			"\"sites\":[{\"atom\":\"K\",\"x\":0.0,\"y\":0.0}]}",
			MELT_T_LO, MELT_T_HI, g_sigma_chain);
		json += chain;
	}
	json += "]}";
	return json;
}

// ---- geometry --------------------------------------------------------------

// The 12-tooth working point (the owner's picture): N_ring = 24 large
// molecules, a tooth on every SECOND inter-molecule bisector, the hexagon's
// corners on every FOURTH (24 is divisible by both 12 and 6 — the registration
// that makes this tooth count easy; the general case is the next rung).
constexpr int N_RING = 24;
constexpr int N_TEETH = 12;

// Rim radius: the chord between adjacent rim molecules is exactly r_e.
// `n` generalizes the ring size (the 12-tooth wheel rides n = 24, the
// 6-tooth wheel n = 12); sigma stays SIGMA_RING family-wide — that shared
// tooth-layer atom is what makes the seats of DIFFERENT wheels cross-exact.
double ring_radius(int n = N_RING) {
	return R_EQ * SIGMA_RING / (2.0 * std::sin(PI / n));
}

// Radius of a molecule of sigma `s` nested on an inter-molecule bisector,
// OUTSIDE (+1) or INSIDE (-1) the rim: both its bonds to the flanking rim
// molecules are exactly r_e(mix).
double nest_radius(double s, int side, int n = N_RING)
{
	const double R = ring_radius(n);
	const double re = R_EQ * 0.5 * (s + SIGMA_RING);
	const double half_chord = R * std::sin(PI / n);
	return R * std::cos(PI / n)
	     + side * std::sqrt(re * re - half_chord * half_chord);
}

// Solve the core sigma for hexagon side m on an n-molecule ring: the corner
// node (radius m*a_h) must land exactly on the INSIDE nest radius for its
// own sigma. f(s) = nest_in(s) - m*R_EQ*s is monotonically decreasing.
double solve_hex_sigma(int m, int n = N_RING)
{
	double lo = 1.0, hi = 6.0;
	for (int it = 0; it < 80; ++it) {
		const double mid = 0.5 * (lo + hi);
		const double f = nest_radius(mid, -1, n) - m * R_EQ * mid;
		if (f > 0.0) lo = mid; else hi = mid;
	}
	// Round to the catalog's %.4f so the JSON and the geometry agree.
	return std::floor(0.5 * (lo + hi) * 1e4 + 0.5) * 1e-4;
}

// A hex-side node of the N=48 wheel's m=7 core, canonical crescent (k=0),
// gear-local coordinates. (p, q) are axial lattice indices.
engine_geom::Vec2 cam_hex_node(int p, int q)
{
	const double a = R_EQ * g_sigma_hex_d;
	const double lx = a * (p + 0.5 * q);
	const double ly = a * 0.86602540378443865 * q;
	const double c = std::cos(PI / 48.0), s = std::sin(PI / 48.0);
	return { lx * c - ly * s, lx * s + ly * c };
}

// Arc-prop sigma (owner 2026-08-06): the prop nests INSIDE the rim on the
// bisector `steps` off the crescent axis; its rim-pair bonds are exact for
// ANY sigma, so sigma is solved from the THIRD contact — the given hex-side
// node must land exactly at rest. f(sigma) = d - r_e is decreasing (a bigger
// molecule nests deeper, toward the hex).
double solve_prop_sigma(int steps, int node_p, int node_q)
{
	const double bis = PI / 48.0 + PI / 6.0 - steps * PI / 24.0;
	const engine_geom::Vec2 node = cam_hex_node(node_p, node_q);
	double lo = SIGMA_MIN_CATALOG, hi = SIGMA_RING;
	for (int it = 0; it < 80; ++it) {
		const double m = 0.5 * (lo + hi);
		const double r = nest_radius(m, -1, 48);
		const double d = std::hypot(r * std::cos(bis) - node.x,
		                            r * std::sin(bis) - node.y);
		const double re = 0.5 * R_EQ * (m + g_sigma_hex_d);
		if (d - re > 0.0) lo = m; else hi = m;
	}
	return std::floor(0.5 * (lo + hi) * 1e4 + 0.5) * 1e-4;
}

// The CENTRE arc molecule (owner 2026-08-06): on the crescent axis, TWO free
// parameters (axis radius, sigma) against two mirror-collapsed rest
// conditions — bonds to the +/-1 props and to the hex pair t3/t4 — an EXACT
// solve. It fills the retired strut's hole and never touches the rim
// (clearance ~+0.94 A). Requires g_sigma_prop1 and g_sigma_hex_d solved.
void solve_prop0(double& out_r, double& out_sigma)
{
	const engine_geom::Vec2 t3 = cam_hex_node(4, 3);
	const double bis1 = PI / 48.0 + PI / 6.0 - PI / 24.0;
	const double r1 = nest_radius(g_sigma_prop1, -1, 48);
	const engine_geom::Vec2 p1{ r1 * std::cos(bis1), r1 * std::sin(bis1) };
	const double ax = PI / 48.0 + PI / 6.0;
	const double ux = std::cos(ax), uy = std::sin(ax);
	// f(r) = d(M, t3) - d(M, p1) - (re_hex - re_prop) is increasing in r.
	const double want = 0.5 * R_EQ * (g_sigma_hex_d - g_sigma_prop1);
	double lo = 30.0, hi = 36.0;
	for (int it = 0; it < 80; ++it) {
		const double r = 0.5 * (lo + hi);
		const double f = std::hypot(ux * r - t3.x, uy * r - t3.y)
		               - std::hypot(ux * r - p1.x, uy * r - p1.y) - want;
		(f < 0.0 ? lo : hi) = r;
	}
	out_r = 0.5 * (lo + hi);
	out_sigma = std::floor((2.0 * std::hypot(ux * out_r - p1.x, uy * out_r - p1.y) / R_EQ
		- g_sigma_prop1) * 1e4 + 0.5) * 1e-4;
}

struct GearBuild {
	std::vector<SpawnMoleculeRequest> reqs;
	std::vector<SpawnBondRequest> bonds;
	int hex_side = 0;
	int rim_n = 0, teeth_n = 0, hex_n = 0;
	double r_ring = 0.0, r_tooth = 0.0, r_tip = 0.0, r_corner = 0.0, sigma_hex = 0.0;
	double corner_residual = 0.0;   // max |corner-rim bond length - r_e|, A
};

// Radius of the tooth TIP: nested at rest on the V pair (V molecules sit on
// the two bisectors flanking the tooth's rim molecule).
double tooth_tip_radius(int n = N_RING)
{
	const double rt = nest_radius(SIGMA_RING, +1, n);
	const double re = R_EQ * SIGMA_RING;
	const double half_chord = rt * std::sin(PI / n);
	return rt * std::cos(PI / n) + std::sqrt(re * re - half_chord * half_chord);
}

// Build one gear: rim + teeth + hex core, explicit bond graph.
// hex rotation = one half rim pitch, so the corners sit on bisectors that
// carry teeth on the outside (every 4th bisector is also every 2nd).
// core_carve_in_a > 0 removes the core nodes closer than carve*a_h to the
// centre — 1.8 carves the 13 nodes (centre + shells a, sqrt3*a) that the
// mech ROTATOR occupies instead.
// `phase` rotates the WHOLE gear about its centre (a meshing partner stands
// half a tooth pitch out of phase). `n_ring` sets the wheel size (teeth =
// n_ring/2 always: V-belt on every bisector, tips on every even rim
// molecule). hex_side <= 0 = NO bonded core (the 6-tooth wheel's whole core
// is its 7-site rotor hub instead).
// `hub_blockers` (the trefoil cage, owner 2026-08-06): that many single
// rim-atom molecules dropped into ALTERNATE corner nests (starting one nest
// over from the hub petals' theta0) and welded to the rim by the bond
// predicate — the cage that shape-locks the 3-petal hub.
GearBuild build_gear(double cx, double cy, int hex_side, int hex_type,
                     double core_carve_in_a = 0.0, double phase = 0.0,
                     int n_ring = N_RING, int hub_blockers = 0)
{
	GearBuild g;
	g.hex_side = hex_side;
	g.sigma_hex = type_sigma(hex_type);
	g.r_ring = ring_radius(n_ring);
	g.r_tooth = nest_radius(SIGMA_RING, +1, n_ring);
	g.r_tip = tooth_tip_radius(n_ring);
	g.r_corner = nest_radius(g.sigma_hex, -1, n_ring);

	auto add = [&](int type, double x, double y) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type;
		r.worldX = x;
		r.worldY = y;
		g.reqs.push_back(r);
	};

	// Rim: molecule i at angle 2*pi*i/N.
	for (int i = 0; i < n_ring; ++i) {
		const double t = 2.0 * PI * i / n_ring;
		add(G_RIM, cx + g.r_ring * std::cos(t), cy + g.r_ring * std::sin(t));
		++g.rim_n;
	}
	// Teeth (owner 2026-08-06): THREE molecules each — a V pair nested on the
	// two bisectors flanking an EVEN rim molecule, plus a TIP nested at rest
	// on the V pair (radially over the rim molecule). Every tooth bond is
	// exact: V->rim x2 each, tip->V x2; the V-V chord (1.22 r_e at n=24,
	// 1.41 r_e at n=12) stays UNBONDED — outside the 1.05 predicate.
	for (int i = 0; i < n_ring; i += 2) {
		for (int s = -1; s <= 1; s += 2) {
			const double t = 2.0 * PI * (i + 0.5 * s) / n_ring;
			add(G_TOOTH, cx + g.r_tooth * std::cos(t), cy + g.r_tooth * std::sin(t));
			++g.teeth_n;
		}
		const double t = 2.0 * PI * i / n_ring;
		add(G_TOOTH, cx + g.r_tip * std::cos(t), cy + g.r_tip * std::sin(t));
		++g.teeth_n;
	}
	// Hex core: triangular-lattice patch of side m, rotated by half a rim
	// pitch so its corners (nodes at m*a from the centre, directions 60*k)
	// land on bisectors.
	const double a_h = R_EQ * g.sigma_hex;
	const double rot = PI / n_ring;
	const int m = (hex_side > 0) ? hex_side : -1;   // <= 0: no bonded core at all
	for (int p = -m; p <= m; ++p) {
		for (int q = -m; q <= m; ++q) {
			if (std::abs(p + q) > m) continue;
			const double lx = a_h * (p + 0.5 * q);
			const double ly = a_h * (0.86602540378443865 * q);
			if (core_carve_in_a > 0.0
				&& std::sqrt(lx * lx + ly * ly) < core_carve_in_a * a_h) continue;
			add(hex_type,
				cx + lx * std::cos(rot) - ly * std::sin(rot),
				cy + lx * std::sin(rot) + ly * std::cos(rot));
			++g.hex_n;
		}
	}

	// Hub-cage blockers: rim material in every OTHER corner nest, one nest
	// over (60 deg) from the hub petals; nested at rest, rim-welded by the
	// bond predicate below.
	for (int k = 0; k < hub_blockers; ++k) {
		const double t = PI / n_ring + PI / 3.0 + 2.0 * PI / 3.0 * k;
		const double r = nest_radius(SIGMA_RING, -1, n_ring);
		add(G_RIM, cx + r * std::cos(t), cy + r * std::sin(t));
	}

	// Global phase: rigid rotation about the gear centre.
	if (phase != 0.0) {
		const double c = std::cos(phase), s = std::sin(phase);
		for (SpawnMoleculeRequest& r : g.reqs) {
			const double dx = r.worldX - cx, dy = r.worldY - cy;
			r.worldX = cx + dx * c - dy * s;
			r.worldY = cy + dx * s + dy * c;
		}
	}

	// Explicit bond graph: every pair within 1.05 of its own r_e. All designed
	// contacts sit AT r_e; the nearest undesigned pair is >= 1.18 r_e away
	// (that margin is printed by the census below).
	for (size_t i = 0; i < g.reqs.size(); ++i) {
		for (size_t j = i + 1; j < g.reqs.size(); ++j) {
			const double re = R_EQ * 0.5 * (type_sigma(g.reqs[i].moleculeTypeId)
			                              + type_sigma(g.reqs[j].moleculeTypeId));
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[j].worldX,
			                            g.reqs[i].worldY - g.reqs[j].worldY);
			if (d <= 1.05 * re) {
				g.bonds.push_back({ static_cast<int>(i), 0, static_cast<int>(j), 0 });
				const bool corner_rim =
					(g.reqs[i].moleculeTypeId == G_RIM) != (g.reqs[j].moleculeTypeId == G_RIM)
					&& g.reqs[i].moleculeTypeId != G_TOOTH && g.reqs[j].moleculeTypeId != G_TOOTH;
				if (corner_rim && std::fabs(d - re) > g.corner_residual)
					g.corner_residual = std::fabs(d - re);
			}
		}
	}
	return g;
}

// Smallest undesigned-pair distance in units of its r_e — the safety margin
// that justifies (and once killed) autoBonds on this geometry.
double undesigned_margin(const GearBuild& g)
{
	double worst = 1e30;
	for (size_t i = 0; i < g.reqs.size(); ++i) {
		for (size_t j = i + 1; j < g.reqs.size(); ++j) {
			const double re = R_EQ * 0.5 * (type_sigma(g.reqs[i].moleculeTypeId)
			                              + type_sigma(g.reqs[j].moleculeTypeId));
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[j].worldX,
			                            g.reqs[i].worldY - g.reqs[j].worldY);
			const double rel = d / re;
			if (rel > 1.05 && rel < worst) worst = rel;
		}
	}
	return worst;
}

// ---- world -----------------------------------------------------------------

bool init_world()
{
	const std::string catalog = catalog_json();
	if (SimAPI_SetSubstances(catalog.c_str()) != 1) {
		std::printf("  SetSubstances rejected (see SimAPI_GetLastError)\n");
		return false;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity             = 0.0f;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 0;   // birth bonds only: the graph is the design
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	return SimAPI_Initialize(s) != 0;
}

void run_updates(int n) { for (int i = 0; i < n; ++i) SimAPI_Update(); }

// ---- spawn helper (Р3; lives here — assemble_gear below needs it) -----------

// Spawn a built wheel (bonded batch, layer 0) and optionally seat its mech
// hub ({X,Y} anchored, theta free). hub_type < 0 = no hub. Check messages are
// the caller's; the harness counts checks, so this runs exactly one batch
// check plus one hub check when a hub is requested — like every inline copy.
struct SpawnedWheel {
	bool ok = false;
	int rotor_id = 0;
};

SpawnedWheel spawn_wheel(const GearBuild& g, const char* batch_msg,
                         double hub_x = 0.0, double hub_y = 0.0,
                         double hub_theta0 = 0.0, int hub_type = -1,
                         const char* hub_msg = nullptr)
{
	SpawnedWheel out;
	std::vector<SpawnResult> res(g.reqs.size());
	const int accepted = bp_export::spawn_call(g.reqs.data(),
		static_cast<int>(g.reqs.size()), res.data(), /*layer*/0,
		g.bonds.data(), static_cast<int>(g.bonds.size()), /*autoBonds*/0);
	out.ok = harness::check(accepted == static_cast<int>(g.reqs.size()), batch_msg);
	if (hub_type >= 0) {
		out.rotor_id = bp_export::add_mech_body(hub_x, hub_y,
			static_cast<float>(hub_theta0), /*mask X|Y*/ 3,
			hub_type, /*back*/ -1, /*aperture*/ 0.0f);
		out.ok = harness::check(out.rotor_id > 0, hub_msg) && out.ok;
	}
	return out;
}

// ============================================================================
// CRESCENT FILL (owner 2026-08-06): three molecules per crescent of the m=3
// gear — one CENTRE on the tooth bisector (37.5 deg) and a mirror pair of
// SIDE molecules on the free inner bisectors (22.5 / 52.5 deg).
//
// The centre solves EXACTLY: on the bisector it has 2 unknowns (radius,
// sigma) against 2 distinct rest distances (rim pair, hex-side pair) — all
// four bonds (rim2, rim3, t1, t2) are born at rest.
//
// SIDE fillers were studied and RETIRED (owner 2026-08-06, after the natяг
// table): the side pocket's exact fit wants sigma ~2.0 — below the validator
// floor — and welding it at the floor costs 13000+ K of birth energy, x57 of
// the 2-bond variant. The verdict: ONE support per crescent (the centre), and
// the rim arcs otherwise carry themselves.
//
// The centre of the gear now hosts the mech ROTATOR (owner's hex-map picture):
// the 13 nodes carved from the core (centre + shells a and sqrt3*a) come back
// as ONE 13-site mech payload — commensurate with the pocket's 6-fold wall,
// i.e. a SPLINE that transmits torque. Anchored {X,Y}, theta free: the future
// SetMechDrive on it IS the gear motor.
// ============================================================================

// Canonical crescent of the m=3 gear, gear-local coordinates: corners at
// bisectors 7.5 and 67.5 deg, free rim molecules 1..4, hex-side nodes t1/t2.
struct CrescentGeom {
	engine_geom::Vec2 rim[5];          // rim molecules 0..4 (angle 15*i deg)
	engine_geom::Vec2 cornerA, t1, t2, cornerB;
};

CrescentGeom crescent_geom()
{
	CrescentGeom g;
	const double R = ring_radius();
	for (int i = 0; i < 5; ++i) {
		const double t = 2.0 * PI * i / N_RING;
		g.rim[i] = { R * std::cos(t), R * std::sin(t) };
	}
	const double a = R_EQ * g_sigma_hex_a;
	const double rot = PI / N_RING;
	auto node = [&](int p, int q) -> engine_geom::Vec2 {
		const double lx = a * (p + 0.5 * q);
		const double ly = a * 0.86602540378443865 * q;
		return { lx * std::cos(rot) - ly * std::sin(rot),
		         lx * std::sin(rot) + ly * std::cos(rot) };
	};
	g.cornerA = node(3, 0);
	g.t1      = node(2, 1);
	g.t2      = node(1, 2);
	g.cornerB = node(0, 3);
	return g;
}

// Exact centre solve: radius on the 37.5-deg bisector where the difference of
// the distances to rim2 and t1 equals the difference of the rest lengths —
// then sigma follows from either one. Returns {radius, sigma}.
void solve_fill_centre(double& out_r, double& out_sigma)
{
	const CrescentGeom g = crescent_geom();
	const double bis = 2.0 * PI * 2.5 / N_RING;   // 37.5 deg
	const double cx = std::cos(bis), sy = std::sin(bis);
	auto d_rim2 = [&](double r) {
		return std::hypot(r * cx - g.rim[2].x, r * sy - g.rim[2].y); };
	auto d_t1 = [&](double r) {
		return std::hypot(r * cx - g.t1.x, r * sy - g.t1.y); };
	const double want = 0.5 * R_EQ * (SIGMA_RING - g_sigma_hex_a);
	double lo = 13.5, hi = 18.5;   // g(r) = d_rim2 - d_t1 - want, decreasing
	for (int it = 0; it < 80; ++it) {
		const double mid = 0.5 * (lo + hi);
		((d_rim2(mid) - d_t1(mid) - want) > 0.0 ? lo : hi) = mid;
	}
	out_r = 0.5 * (lo + hi);
	out_sigma = std::floor((2.0 * d_rim2(out_r) / R_EQ - SIGMA_RING) * 1e4 + 0.5) * 1e-4;
}

// The shared prelude of every assembled mode: solve the sigmas, print the
// passport, bring the world up. `zone` = the constant-active square's side in
// domains (3 fits everything up to the 12-tooth pair; the 24x12 cam pair
// needs 4).
bool assembly_prelude(int zone = 3)
{
	g_sigma_hex_a = solve_hex_sigma(HEX_M_A);
	g_sigma_hex_b = solve_hex_sigma(HEX_M_B);
	g_sigma_hex_d = solve_hex_sigma(7, 48);
	g_sigma_prop1 = solve_prop_sigma(1, 4, 3);   // rests on t3 (mirror: t4)
	g_sigma_prop2 = solve_prop_sigma(2, 5, 2);   // rests on t2 (mirror: t5)
	solve_prop0(g_prop0_r, g_sigma_prop0);       // the axis centre, exact pair
	double r_c = 0.0;
	solve_fill_centre(r_c, g_sigma_fill_c);
	const CrescentGeom cg = crescent_geom();
	const double bis = 2.0 * PI * 2.5 / N_RING;
	const engine_geom::Vec2 cpos{ r_c * std::cos(bis), r_c * std::sin(bis) };
	const double re_c_rim = 0.5 * R_EQ * (g_sigma_fill_c + SIGMA_RING);
	const double re_c_hex = 0.5 * R_EQ * (g_sigma_fill_c + g_sigma_hex_a);
	std::printf("  bond params: ring/core eps_B %.0f, supports %.0f, alpha %.1f\n",
		RING_EPS_B, SUPPORT_EPS_B, BOND_ALPHA);
	std::printf("  SUPPORT: r %.4f A on the 37.5-deg bisector, sigma SOLVED %.4f "
		"(bond rest rim %.4f / hex %.4f, residual %.4f / %.4f)\n",
		r_c, g_sigma_fill_c, re_c_rim, re_c_hex,
		std::hypot(cpos.x - cg.rim[2].x, cpos.y - cg.rim[2].y) - re_c_rim,
		std::hypot(cpos.x - cg.t1.x, cpos.y - cg.t1.y) - re_c_hex);
	if (!harness::check(g_sigma_fill_c >= SIGMA_MIN_CATALOG && g_sigma_fill_c <= SIGMA_RING,
		"assembly: support sigma lands inside the validator range")) return false;
	std::printf("  TOOTH: V pair at R %.3f (all 24 bisectors), tip at R %.3f — all 6 bonds exact;\n"
		"         V-V chord %.3f A = %.3f r_e stays unbonded (no natяг anywhere in the tooth)\n",
		nest_radius(SIGMA_RING, +1), tooth_tip_radius(),
		2.0 * nest_radius(SIGMA_RING, +1) * std::sin(PI / N_RING),
		2.0 * nest_radius(SIGMA_RING, +1) * std::sin(PI / N_RING) / (R_EQ * SIGMA_RING));
	if (!harness::check(init_world(),
		"assembly: world initialized (bonds on, formation OFF)")) return false;
	return harness::check(activate_zone_no_tick(-1, zone, zone * zone),
		"assembly: constant-active zone up");
}

// One gear at (cx, cy) with global `phase`: carved core, 6 supports, the
// seated rotator. Requires an initialized world (assembly_prelude).
struct OneGear {
	int designed_bonds = 0;
	int rotor_id = 0;
	bool ok = false;
};

// The classic 12T as a GearBuild: carved m=3 core + 6 crescent supports with
// their four anchor bonds each (located in the batch). `located` reports the
// anchor search (24 wanted); the caller checks it. Requires the solved sigmas
// (assembly_prelude, or solve_hex_sigma + solve_fill_centre by hand).
GearBuild build_classic_gear(double cx, double cy, double phase, int& located_ok, int& located_want)
{
	const CrescentGeom cg = crescent_geom();
	double r_c = 0.0, sigma_c = 0.0;
	solve_fill_centre(r_c, sigma_c);   // deterministic: matches the catalog
	const double bis = 2.0 * PI * 2.5 / N_RING;
	const engine_geom::Vec2 cpos{ r_c * std::cos(bis), r_c * std::sin(bis) };

	// Core carved at 1.8a: the 13 nodes (centre + shells a, sqrt3*a) belong to
	// the ROTATOR payload, which seats on them exactly (theta0 = the lattice
	// rotation + phase) — a zero-force spline fit, the Э1.2 idiom two shells
	// deep.
	GearBuild g = build_gear(cx, cy, HEX_M_A, G_HEX_A, 1.8, phase);

	auto rot = [](engine_geom::Vec2 p, double ang) -> engine_geom::Vec2 {
		return { p.x * std::cos(ang) - p.y * std::sin(ang),
		         p.x * std::sin(ang) + p.y * std::cos(ang) };
	};
	auto locate = [&](engine_geom::Vec2 local) -> int {
		int best = -1;
		double bd = 1e30;
		for (size_t i = 0; i < g.reqs.size(); ++i) {
			const double d = std::hypot(g.reqs[i].worldX - (cx + local.x),
			                            g.reqs[i].worldY - (cy + local.y));
			if (d < bd) { bd = d; best = static_cast<int>(i); }
		}
		return (bd < 0.1) ? best : -1;
	};
	located_ok = 0; located_want = 0;
	for (int k = 0; k < 6; ++k) {
		const double ang = PI / 3.0 * k + phase;
		const engine_geom::Vec2 cw = rot(cpos, ang);
		const int c_idx = static_cast<int>(g.reqs.size());
		SpawnMoleculeRequest rc{};
		rc.moleculeTypeId = G_FILL_C;
		rc.worldX = cx + cw.x;
		rc.worldY = cy + cw.y;
		g.reqs.push_back(rc);
		const engine_geom::Vec2 c_anchor[4] = { cg.rim[2], cg.rim[3], cg.t1, cg.t2 };
		for (const engine_geom::Vec2& a : c_anchor) {
			const int ai = locate(rot(a, ang));
			++located_want;
			if (ai >= 0) { g.bonds.push_back({ c_idx, 0, ai, 0 }); ++located_ok; }
		}
	}
	return g;
}

OneGear assemble_gear(double cx, double cy, double phase)
{
	OneGear out;
	int located_ok = 0, located_want = 0;
	GearBuild g = build_classic_gear(cx, cy, phase, located_ok, located_want);
	harness::check(located_ok == located_want,
		"assembly: every support anchor located in the batch");

	// The ROTATOR: a mech body anchored {X,Y}, theta free (the drive DOF).
	const SpawnedWheel sw = spawn_wheel(g, "assembly: gear+support batch accepted whole",
		cx, cy, PI / N_RING + phase, G_ROTOR, "assembly: rotator mech body accepted");
	if (!sw.ok) return out;
	out.rotor_id = sw.rotor_id;
	out.designed_bonds = static_cast<int>(g.bonds.size());
	out.ok = true;
	return out;
}

// ---- the 6x12 TRANSIT SWEEP (host arithmetic) -------------------------------
//
// The seated poses are exact by construction; what symmetry does NOT
// guarantee for unequal wheels is the TRANSIT between them: the foreign tip's
// path in the partner frame is an epicycloid and could clip the V-layer
// mid-pitch. Rigid sweep: big rotates by phi, small by -2*phi from the seated
// pose; minimum cross-gear (d - r_e) over all rim/V/tip pairs, one big pitch
// (30 deg) = full mesh period. Negative = interference at that pose.
double transit_sweep(int nA, double phA, int nB, double phB, double D,
                     bool print_profile)
{
	struct Pt { double r, ang; };
	auto layers = [](int n, double ph) {
		std::vector<Pt> out;
		const double R = ring_radius(n), V = nest_radius(SIGMA_RING, +1, n),
		             T = tooth_tip_radius(n);
		for (int i = 0; i < n; ++i) out.push_back({ R, 2.0 * PI * i / n + ph });
		for (int i = 0; i < n; ++i) out.push_back({ V, 2.0 * PI * (i + 0.5) / n + ph });
		for (int i = 0; i < n; i += 2) out.push_back({ T, 2.0 * PI * i / n + ph });
		return out;
	};
	const std::vector<Pt> A = layers(nA, phA), B = layers(nB, phB);
	const double ratio = -static_cast<double>(nA) / nB;
	const double period = 720.0 / nA;   // one tooth pitch of wheel A, deg

	const double re = R_EQ * SIGMA_RING;
	double worst = 1e30, worst_phi = 0.0;
	if (print_profile) {
		std::printf("  transit sweep (phi = wheel-A angle over one pitch %.1f deg, "
			"wheel B at %.2f*phi):\n", period, ratio);
	}
	for (int s = 0; s <= 600; ++s) {
		const double phi = period * s / 600.0;
		const double a = phi * PI / 180.0, b = ratio * a;
		double m = 1e30;
		for (const Pt& p : A) {
			const double px = p.r * std::cos(p.ang + a);
			const double py = p.r * std::sin(p.ang + a);
			for (const Pt& q : B) {
				const double qx = D + q.r * std::cos(q.ang + b);
				const double qy = q.r * std::sin(q.ang + b);
				const double d = std::hypot(px - qx, py - qy) - re;
				if (d < m) m = d;
			}
		}
		if (m < worst) { worst = m; worst_phi = phi; }
		if (print_profile && s % 50 == 0) {
			std::printf("    phi %5.2f deg  min clearance %+7.3f A\n", phi, m);
		}
	}
	if (print_profile) {
		std::printf("  transit worst: %+7.4f A at phi %.2f deg (negative = interference)\n",
			worst, worst_phi);
	}
	return worst;
}

// ---- the shared 24T builders + wheel passports (Р1) -------------------------
//
// The mono-24T and the cam-24T used to be built inline in every section that
// needed them (mono/sqpair/hexpair; cam) plus once more for the dyno — ONE
// copy of each lives here now. `verbose` reprints the historic in-section
// solve lines (mono's stretch/support lines, cam's folk rim links) so those
// sections' outputs stay verbatim.

// The folk mono-24T: one substance W, corner-solved stretched ring (+3% per
// chord), full m=7 core minus the rotor pocket, THREE supports per side — the
// central (4,4) node's rim links go in by hand (1.066 re, outside the
// predicate), the side (5,3)/(3,5) pair rides the predicate at -0.22/+0.22.
GearBuild build_mono24_wheel(double cx, double cy, double& tip_out, bool verbose = false)
{
	const int N48 = 48;
	const double re = R_EQ * SIGMA_RING;
	const double th = PI / N48;
	const double a = re;
	GearBuild g;
	// Solve R: corner (7a) sits exactly on the inner nest of the ring.
	double lo = 38.0, hi = 42.0;
	for (int it = 0; it < 80; ++it) {
		const double R = 0.5 * (lo + hi);
		const double f = R * std::cos(th)
			- std::sqrt(re * re - R * R * std::sin(th) * std::sin(th))
			- 7.0 * a;
		(f < 0.0 ? lo : hi) = R;
	}
	const double R48 = 0.5 * (lo + hi);
	const double half = R48 * std::sin(th);
	const double Vr = R48 * std::cos(th) + std::sqrt(re * re - half * half);
	const double halfV = Vr * std::sin(th);
	const double TipR = Vr * std::cos(th) + std::sqrt(re * re - halfV * halfV);
	tip_out = TipR;
	if (verbose) {
		std::printf("  24T stretched: R %.4f (chord %+0.3f A per rim bond), V %.3f, tip %.3f\n",
			R48, 2.0 * half - re, Vr, TipR);
	}
	auto add = [&](int type, double x, double y) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type;
		r.worldX = cx + x;
		r.worldY = cy + y;
		g.reqs.push_back(r);
	};
	for (int i = 0; i < N48; ++i) {
		const double t = 2.0 * PI * i / N48;
		add(G_RIM, R48 * std::cos(t), R48 * std::sin(t));
	}
	for (int i = 0; i < N48; ++i) {
		const double t = 2.0 * PI * (i + 0.5) / N48;
		add(G_TOOTH, Vr * std::cos(t), Vr * std::sin(t));
	}
	for (int i = 0; i < N48; i += 2) {
		const double t = 2.0 * PI * i / N48;
		add(G_TOOTH, TipR * std::cos(t), TipR * std::sin(t));
	}
	// Full m=7 core (rot pi/48) minus the rotor pocket, plus the six support
	// triples = the (4,4) node of the next lattice row and its neighbours
	// (5,3)/(3,5).
	const double c0 = std::cos(th), s0 = std::sin(th);
	for (int p = -7; p <= 7; ++p) {
		for (int q = -7; q <= 7; ++q) {
			if (std::abs(p + q) > 7) continue;
			const double lx = a * (p + 0.5 * q), ly = a * 0.86602540378443865 * q;
			if (std::sqrt(lx * lx + ly * ly) < 1.8 * a) continue;
			add(G_RIM, lx * c0 - ly * s0, lx * s0 + ly * c0);
		}
	}
	int sup_first = static_cast<int>(g.reqs.size());
	const int sup_nodes[3][2] = { {4, 4}, {5, 3}, {3, 5} };
	for (int k = 0; k < 6; ++k) {
		const double ck = std::cos(th + PI / 3.0 * k), sk = std::sin(th + PI / 3.0 * k);
		for (const auto& sn : sup_nodes) {
			const double lx = a * (sn[0] + 0.5 * sn[1]);
			const double ly = a * 0.86602540378443865 * sn[1];
			add(G_RIM, lx * ck - ly * sk, lx * sk + ly * ck);
		}
	}
	// One generic predicate builds the whole graph: the stretched rim chain
	// (1.03 re), the exact nests and the lattice — then the twelve central-
	// support rim links (1.066 re, outside the predicate) go in by hand.
	for (size_t i = 0; i < g.reqs.size(); ++i) {
		for (size_t j = i + 1; j < g.reqs.size(); ++j) {
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[j].worldX,
			                            g.reqs[i].worldY - g.reqs[j].worldY);
			if (d <= 1.05 * re) g.bonds.push_back({ static_cast<int>(i), 0,
			                                        static_cast<int>(j), 0 });
		}
	}
	double sup_link = 0.0;
	for (int k = 0; k < 6; ++k) {
		const int sidx = sup_first + 3 * k;   // the CENTRAL (4,4) support
		for (size_t i = 0; i < static_cast<size_t>(N48); ++i) {   // rim molecules
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[sidx].worldX,
			                            g.reqs[i].worldY - g.reqs[sidx].worldY);
			if (d > 1.05 * re && d <= 1.12 * re) {
				g.bonds.push_back({ sidx, 0, static_cast<int>(i), 0 });
				sup_link = d - re;
			}
		}
	}
	if (verbose) {
		std::printf("  supports x3 per side: central (4,4) rim links %+0.3f A (manual); "
			"side (5,3)/(3,5) rim links -0.22/+0.22 (predicate)\n", sup_link);
	}
	return g;
}

// The 24T factory/folk wheel: carved D core + per-crescent machinery — four
// exact-sigma arc props + the centre molecule (factory) or three lattice-
// extension molecules with tolerance rim links (folk). `verbose` prints the
// folk rim links of the canonical crescent (k = 0); the located-anchors check
// message is the caller's (cam and dyno word it differently).
GearBuild build_cam24_wheel(double cx, double cy, bool folk, bool verbose = false,
                            const char* locate_msg = "dyno: every 24T prop anchor located")
{
	const int N48 = 48;
	GearBuild g = build_gear(cx, cy, 7, G_HEX_D, 1.8, 0.0, N48);
	auto locate = [&](double wx, double wy) -> int {
		int best = -1;
		double bd = 1e30;
		for (size_t i = 0; i < g.reqs.size(); ++i) {
			const double d = std::hypot(g.reqs[i].worldX - wx, g.reqs[i].worldY - wy);
			if (d < bd) { bd = d; best = static_cast<int>(i); }
		}
		return (bd < 0.1) ? best : -1;
	};
	const double aD = R_EQ * g_sigma_hex_d;
	int located_ok = 0, located_want = 0;
	for (int k = 0; k < 6; ++k) {
		auto axial = [&](int p, int q) -> engine_geom::Vec2 {
			const double lx = aD * (p + 0.5 * q), ly = aD * 0.86602540378443865 * q;
			const double c = std::cos(PI / N48 + PI / 3.0 * k);
			const double s = std::sin(PI / N48 + PI / 3.0 * k);
			return { lx * c - ly * s, lx * s + ly * c };
		};
		const engine_geom::Vec2 p3 = axial(4, 3), p4 = axial(3, 4);
		const double ax = std::atan2(0.5 * (p3.y + p4.y), 0.5 * (p3.x + p4.x));
		if (folk) {
			// FOLK arc: three standard D molecules on the lattice's next row.
			// Lattice bonds (exact) to every earlier D molecule one pitch away;
			// TOLERANCE links to rim molecules within 0.25 A of rest.
			const int ext_nodes[3][2] = { {5, 3}, {4, 4}, {3, 5} };
			for (int e = 0; e < 3; ++e) {
				const engine_geom::Vec2 p = axial(ext_nodes[e][0], ext_nodes[e][1]);
				const int e_idx = static_cast<int>(g.reqs.size());
				SpawnMoleculeRequest eq{};
				eq.moleculeTypeId = G_HEX_D;
				eq.worldX = cx + p.x;
				eq.worldY = cy + p.y;
				g.reqs.push_back(eq);
				const double re_dw = 0.5 * R_EQ * (g_sigma_hex_d + SIGMA_RING);
				for (int i = 0; i < e_idx; ++i) {
					const double d = std::hypot(g.reqs[i].worldX - eq.worldX,
					                            g.reqs[i].worldY - eq.worldY);
					const int ty = g.reqs[i].moleculeTypeId;
					if (ty == G_HEX_D && d <= 1.05 * aD) {
						g.bonds.push_back({ e_idx, 0, i, 0 });
					} else if (ty == G_RIM && std::fabs(d - re_dw) <= 0.25) {
						g.bonds.push_back({ e_idx, 0, i, 0 });
						if (verbose && k == 0) {
							std::printf("  folk rim link: ext(%d,%d) <-> rim, d %.3f re %.3f (born %+.3f)\n",
								ext_nodes[e][0], ext_nodes[e][1], d, re_dw, d - re_dw);
						}
					}
				}
			}
			continue;   // no special-atom props in the folk wheel
		}
		// Arc props (owner 2026-08-06): rim-nested at +/-1 (E) and +/-2 (F)
		// bisector steps off the axis, THREE bonds each — the rim pair (exact
		// by nest) + the hex-side node the sigma was solved against (exact by
		// the solve). Zero natяг: every bond of the four is born at rest.
		struct PropDef { int type; double sig; int off; int hp, hq; };
		const PropDef props[4] = {
			{ G_PROP1, g_sigma_prop1, -1, 4, 3 }, { G_PROP1, g_sigma_prop1, +1, 3, 4 },
			{ G_PROP2, g_sigma_prop2, -2, 5, 2 }, { G_PROP2, g_sigma_prop2, +2, 2, 5 } };
		for (const PropDef& pd : props) {
			const double t = ax + pd.off * PI / 24.0;
			const double r = nest_radius(pd.sig, -1, N48);
			const int p_idx = static_cast<int>(g.reqs.size());
			SpawnMoleculeRequest pq{};
			pq.moleculeTypeId = pd.type;
			pq.worldX = cx + r * std::cos(t);
			pq.worldY = cy + r * std::sin(t);
			g.reqs.push_back(pq);
			for (int s3 = -1; s3 <= 1; s3 += 2) {
				const double tr = t + s3 * PI / N48;
				const int ai = locate(cx + ring_radius(N48) * std::cos(tr),
				                      cy + ring_radius(N48) * std::sin(tr));
				++located_want;
				if (ai >= 0) { g.bonds.push_back({ p_idx, 0, ai, 0 }); ++located_ok; }
			}
			const engine_geom::Vec2 hn = axial(pd.hp, pd.hq);
			const int hidx = locate(cx + hn.x, cy + hn.y);
			++located_want;
			if (hidx >= 0) { g.bonds.push_back({ p_idx, 0, hidx, 0 }); ++located_ok; }
		}
		// The CENTRE arc molecule: fills the strut hole with FOUR bonds — the
		// +/-1 props and the hex pair t3/t4 — every one born at rest.
		{
			const int c_idx = static_cast<int>(g.reqs.size());
			SpawnMoleculeRequest cq{};
			cq.moleculeTypeId = G_PROP0;
			cq.worldX = cx + g_prop0_r * std::cos(ax);
			cq.worldY = cy + g_prop0_r * std::sin(ax);
			g.reqs.push_back(cq);
			const double r1 = nest_radius(g_sigma_prop1, -1, N48);
			for (int s3 = -1; s3 <= 1; s3 += 2) {
				const double t = ax + s3 * PI / 24.0;
				const int ai = locate(cx + r1 * std::cos(t), cy + r1 * std::sin(t));
				++located_want;
				if (ai >= 0) { g.bonds.push_back({ c_idx, 0, ai, 0 }); ++located_ok; }
			}
			for (const engine_geom::Vec2& hp : { p3, p4 }) {
				const int ai = locate(cx + hp.x, cy + hp.y);
				++located_want;
				if (ai >= 0) { g.bonds.push_back({ c_idx, 0, ai, 0 }); ++located_ok; }
			}
		}
	}
	harness::check(located_ok == located_want, locate_msg);
	return g;
}

// The wheel passport registry: one WheelSpec per catalog wheel. Functions, not
// static constants — kept next to the builders they describe, and free to use
// the geometry helpers at call time.
struct WheelSpec {
	const char* name;
	double tip_radius;        // A; посадочное D = tipA + tipB
	int    teeth;
	int    hub_type;          // G_ROTOR / G_ROTOR3 / G_ROTOR_W / G_ROTOR_D
	double hub_theta0;
	double hub_gain_cap;      // потолок стабильности привода/тормоза
	double rim_rmax;          // r_max для mean_rim_delta (свой обод)
};

WheelSpec spec_classic12() { return { "classic",   tooth_tip_radius(),   12, G_ROTOR,   PI / 24.0,            7.0e6, 22.0 }; }
WheelSpec spec_six()       { return { "6T",        tooth_tip_radius(12),  6, G_ROTOR3,  PI / 12.0 + PI / 6.0, 8.0e5, 10.5 }; }
WheelSpec spec_mono24()    { return { "mono24",    47.860304,            24, G_ROTOR_W, PI / 48.0,            6.5e6, 45.0 }; }
WheelSpec spec_factory24() { return { "factory24", tooth_tip_radius(48), 24, G_ROTOR_D, PI / 48.0,            6.5e6, 45.0 }; }
WheelSpec spec_folk24()    { return { "folk24",    tooth_tip_radius(48), 24, G_ROTOR_D, PI / 48.0,            6.5e6, 45.0 }; }
WheelSpec spec_hex7B()     { return { "hex7-B",    5.2781746 * R_EQ * SIGMA_RING,          12, G_ROTOR3, 0.0, 8.0e5, 22.0 }; }
WheelSpec spec_square_v1() { return { "square-v1", (3.0 + 1.7320508) * R_EQ * SIGMA_RING,  12, G_ROTOR3, 0.0, 8.0e5, 22.0 }; }

// ---- square: the ZERO-STRAIN wheel (owner 2026-08-07) -----------------------
//
// «Шестерёнка, которой не нужно охлаждение»: no hub molecule yet, no rotor,
// and NOT ONE strained bond. Construction (owner's recipe):
//   * a hex RING of side 3 (18 molecules, every chain bond exactly r_e);
//   * over each FACE, a row of FOUR molecules — each exactly r_e above its
//     face node, spaced r_e along the row: the face + row form a strip of
//     SQUARE lattice cells (diagonals 1.414 r_e stay unbonded — far outside
//     the birth window, so even the graph is trivially clean);
//   * the corner CLOSURE is the beautiful part: adjacent rows' end molecules
//     stand on their faces' normals, 60 deg apart, off the SHARED corner —
//     their chord is 2·sin(30°)·r_e = EXACTLY r_e. Bond them: zero natяг.
// Completed per the owner (same message thread): this IS the lat12 gear done
// RIGHT — the skirt is the rim, the hex is the core. Interior = the m=3
// patch's inner shells minus the trefoil pocket (petals only; fillers spawn);
// TEETH = 12 singles on the skirt's exact chords (v1 default: corners + face
// middles, uniform 30-deg pitch, radii alternate 22.45/23.80 A — the owner's
// pick after the A/B ramp held both to ±1 deg / ±0.5 A); hub = the trefoil,
// FREE FIT, no weld. 69 molecules + hub, 141 bonds, every one born at rest.
// Nothing stores energy, nothing is released, no thermostat needed — the
// birth state IS the equilibrium.

// The whole zero-strain wheel as a reusable builder (section_square draws it
// alone; sqpair meshes it with the folk 24T). Crown v1 (the stand's default,
// owner ruling Р5): corner + face-middle single teeth, pitch uniformly 30 deg,
// radii alternate 4.732/4.464a (held to ±1 deg under load). Crown v3 is BACK
// as an option for the editor export only (owner 2026-11-07 picked it from the
// dyno snapshot; dyno: v3 0.078 eps_B vs v1 0.003): the classic 3-molecule
// tooth — a V pair seated in the skirt's hollows + a tip nested on the pair,
// 12 teeth at pitch 25.9/34.1 deg, tips at 5.303a/5.353a, 93 molecules, 189
// bonds, all at rest. The stand's square/sqpair/dyno sections stay on v1.
GearBuild build_square_wheel(double cx, double cy, double phase = 0.0, bool crown_v3 = false)
{
	const double a = R_EQ * SIGMA_RING, re = a;
	GearBuild g;
	auto add = [&](int type, double x, double y) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type;
		r.worldX = cx + x;
		r.worldY = cy + y;
		g.reqs.push_back(r);
	};
	// The hex ring, side 3: three nodes per side (corner counted once).
	for (int k = 0; k < 6; ++k) {
		const double x0 = 3.0 * a * std::cos(PI / 3.0 * k);
		const double y0 = 3.0 * a * std::sin(PI / 3.0 * k);
		const double x1 = 3.0 * a * std::cos(PI / 3.0 * (k + 1));
		const double y1 = 3.0 * a * std::sin(PI / 3.0 * (k + 1));
		for (int j = 0; j < 3; ++j) {
			add(G_RIM, x0 + (x1 - x0) * j / 3.0, y0 + (y1 - y0) * j / 3.0);
		}
	}
	// The skirt (four molecules over each face) + the v1 teeth.
	for (int k = 0; k < 6; ++k) {
		const double x0 = 3.0 * a * std::cos(PI / 3.0 * k);
		const double y0 = 3.0 * a * std::sin(PI / 3.0 * k);
		const double x1 = 3.0 * a * std::cos(PI / 3.0 * (k + 1));
		const double y1 = 3.0 * a * std::sin(PI / 3.0 * (k + 1));
		const double nx = std::cos(PI / 3.0 * k + PI / 6.0);
		const double ny = std::sin(PI / 3.0 * k + PI / 6.0);
		for (int j = 0; j < 4; ++j) {
			add(G_RIM,
				x0 + (x1 - x0) * j / 3.0 + a * nx,
				y0 + (y1 - y0) * j / 3.0 + a * ny);
		}
		const double h = 1.0 + 0.86602540378443865;
		if (crown_v3) {
			// v3 (owner 2026-08-07, the CLASSIC family pattern on the straight
			// skirt): tooth = V pair seated in the HOLLOWS flanking a skirt
			// molecule + a tip nested on the V pair. Centres are row molecules
			// m = 0 and m = 2 — the m=0 tooth STRADDLES the corner (its left
			// hollow is the closure gap; V-V = 1.414, unbonded), the m=2 tooth
			// sits in-row (V-V exactly 1.0). Each V takes 2 skirt bonds; the
			// tip nest is exact for ANY V-V chord. Tip bonds are explicit, and
			// NOTHING is bonded between V molecules (see the predicate below).
			for (int m = 0; m <= 2; m += 2) {
				const double rgx = x0 + (x1 - x0) * (m + 0.5) / 3.0 + a * h * nx;
				const double rgy = y0 + (y1 - y0) * (m + 0.5) / 3.0 + a * h * ny;
				double lgx, lgy;
				if (m == 0) {
					lgx = (3.0 + 1.7320508) * a * std::cos(PI / 3.0 * k);
					lgy = (3.0 + 1.7320508) * a * std::sin(PI / 3.0 * k);
				} else {
					lgx = x0 + (x1 - x0) * (m - 0.5) / 3.0 + a * h * nx;
					lgy = y0 + (y1 - y0) * (m - 0.5) / 3.0 + a * h * ny;
				}
				const int vl = static_cast<int>(g.reqs.size());
				add(G_TOOTH, lgx, lgy);
				const int vr = static_cast<int>(g.reqs.size());
				add(G_TOOTH, rgx, rgy);
				const double mx = 0.5 * (lgx + rgx), my = 0.5 * (lgy + rgy);
				const double dx = rgx - lgx, dy = rgy - lgy;
				const double dd = std::hypot(dx, dy);
				const double hh = std::sqrt(a * a - 0.25 * dd * dd);
				double ux = dy / dd, uy = -dx / dd;
				if (ux * mx + uy * my < 0.0) { ux = -ux; uy = -uy; }
				const int tp = static_cast<int>(g.reqs.size());
				add(G_TOOTH, mx + hh * ux, my + hh * uy);
				g.bonds.push_back({ tp, 0, vl, 0 });
				g.bonds.push_back({ tp, 0, vr, 0 });
			}
			continue;
		}
		// v1: one tooth over this face's start CORNER (its two bonds are
		// the corner-closure pair) + one over the face MIDDLE gap.
		add(G_TOOTH, (3.0 + 1.7320508) * a * std::cos(PI / 3.0 * k),
		             (3.0 + 1.7320508) * a * std::sin(PI / 3.0 * k));
		add(G_TOOTH, 0.5 * (x0 + x1) + a * h * nx,
		             0.5 * (y0 + y1) + a * h * ny);
	}
	// The hex INTERIOR: the m=3 patch's inner shells (r <= 2a), minus the
	// trefoil pocket — the centre and the three PETAL nodes (0/120/240 deg;
	// cos(3*theta) > 0 picks them); the fillers between the petals spawn as
	// matter. Every lattice bond is exact — the wheel stays zero-strain.
	for (int p = -3; p <= 3; ++p) {
		for (int q = -3; q <= 3; ++q) {
			if (std::abs(p + q) > 3) continue;
			const double lx = a * (p + 0.5 * q), ly = a * 0.86602540378443865 * q;
			const double r = std::sqrt(lx * lx + ly * ly);
			if (r < 0.5 * a || r > 2.4 * a) continue;   // centre + boundary out
			if (r < 1.5 * a && std::cos(3.0 * std::atan2(ly, lx)) > 0.0) continue;
			add(G_RIM, lx, ly);
		}
	}
	// Global phase (a meshing partner wants a NOTCH toward it).
	if (phase != 0.0) {
		const double c = std::cos(phase), s = std::sin(phase);
		for (SpawnMoleculeRequest& r : g.reqs) {
			const double dx = r.worldX - cx, dy = r.worldY - cy;
			r.worldX = cx + dx * c - dy * s;
			r.worldY = cy + dx * s + dy * c;
		}
	}
	// Every designed bond is exactly r_e; nothing else is nearer than the
	// square diagonal (1.414 r_e). One predicate — except tooth-tooth pairs
	// of the v3 crown, ALL excluded (the tip bonds went in explicitly above;
	// V molecules stay mutually unbonded by the owner's ruling).
	for (size_t i = 0; i < g.reqs.size(); ++i) {
		for (size_t j = i + 1; j < g.reqs.size(); ++j) {
			if (crown_v3 && g.reqs[i].moleculeTypeId == G_TOOTH
				&& g.reqs[j].moleculeTypeId == G_TOOTH) continue;
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[j].worldX,
			                            g.reqs[i].worldY - g.reqs[j].worldY);
			if (d > 0.9 * re && d <= 1.05 * re) g.bonds.push_back({ static_cast<int>(i), 0,
			                                                       static_cast<int>(j), 0 });
		}
	}
	return g;
}

// ---- hex7: hex of 7 + a rectangular storey on every face (owner 2026-08-07) -
//
// «Берем гекс из 7 молекул, на каждой грани надстраиваем по две молекулы с
// прямоугольными связями». The two storey molecules stand r_e above the
// face's two corners (square cells, right-angle bonds); adjacent faces' ends
// close over the shared corner at 2·sin(30°)·r_e = EXACTLY r_e — and the 12
// storey molecules land on radius sqrt(2+sqrt3)·a = 1.9319a = r_e/(2 sin 15°):
// the EXACT regular dodecagon ring R(12). All 12 chords are exactly r_e, so
// the skirt is a perfect circular N=12 rim with 12 IDENTICAL hollows on an
// exact 30-deg pitch — the первое zero-strain wheel whose tooth grid is both
// uniform in ANGLE and uniform in RADIUS. 19 molecules, 36 bonds, all at
// rest.
// The whole layered wheel as a reusable builder. link_teeth: bond the V
// molecules of NEIGHBOURING teeth (their chord is exactly r_e) while each
// tooth's own V pair stays unbonded — the linked crown carries natural
// outward NESTS between the teeth, ready to seat a crank pin.
GearBuild build_hex7_wheel(double cx, double cy, bool link_teeth)
{
	const double a = R_EQ * SIGMA_RING, re = a;
	GearBuild g;
	auto add = [&](int type, double x, double y) {
		SpawnMoleculeRequest r{};
		r.moleculeTypeId = type;
		r.worldX = cx + x;
		r.worldY = cy + y;
		g.reqs.push_back(r);
	};
	// The hub carve (owner 2026-08-07: «в центр мех-лепесток»): the centre
	// and the three PETAL hex nodes (0/120/240) stay vacant for the trefoil;
	// the odd hex nodes (60/180/300) spawn as FILLERS, each held by its two
	// skirt verticals. The trefoil is a FREE FIT (no weld): its contacts to
	// the fillers and the skirt pairs above the petals are all exactly 1.0a.
	for (int k = 1; k < 6; k += 2) {
		add(G_RIM, a * std::cos(PI / 3.0 * k), a * std::sin(PI / 3.0 * k));
	}
	for (int k = 0; k < 6; ++k) {               // the storeys: 2 per face
		const double nx = std::cos(PI / 3.0 * k + PI / 6.0);
		const double ny = std::sin(PI / 3.0 * k + PI / 6.0);
		add(G_RIM, a * (std::cos(PI / 3.0 * k) + nx),
		           a * (std::sin(PI / 3.0 * k) + ny));
		add(G_RIM, a * (std::cos(PI / 3.0 * (k + 1)) + nx),
		           a * (std::sin(PI / 3.0 * (k + 1)) + ny));
	}
	// ONE SQUARE storey over the dodecagon, the owner's way (2026-08-07,
	// fixing the radial-pillar misread): COPY each face PAIR of the skirt and
	// set it one r_e FARTHER along its own face normal, no tangential shift —
	// the square-lattice columns keep growing. Every hexagon corner molecule
	// then carries TWO projections in the outer layer, one per adjacent face.
	// The 12 outer molecules land on ONE radius sqrt(5+2*sqrt3)a = 2.9093a,
	// bonded in 6 pairs (chord exactly r_e, square cells with the skirt);
	// the corner gaps between pairs are 2.0a.
	// STAGGER (owner 2026-08-07: «поверни внешнее кольцо, не хочу двух
	// соседних квадратов — так крепче»). The literal 2-node turn (~40 deg)
	// RAMS (outer nodes land 0.83a from the skirt, below sigma); the one
	// other EXACT phase is 30 deg — the down-bond identities are phase-free
	// on the regular dodecagon: pair ends bond ONE skirt molecule at a 5.1-deg
	// skew, inserts bond TWO at +-15 deg, all exactly r_e. No square sits on
	// a square: the upper cells are skewed parallelograms — brick bonding.
	const double cR = std::cos(PI / 6.0), sR = std::sin(PI / 6.0);
	auto add_rot = [&](int type, double x, double y) {
		add(type, cR * x - sR * y, sR * x + cR * y);
	};
	for (int k = 0; k < 6; ++k) {
		const double nx = std::cos(PI / 3.0 * k + PI / 6.0);
		const double ny = std::sin(PI / 3.0 * k + PI / 6.0);
		add_rot(G_RIM, a * (std::cos(PI / 3.0 * k) + 2.0 * nx),
		               a * (std::sin(PI / 3.0 * k) + 2.0 * ny));
		add_rot(G_RIM, a * (std::cos(PI / 3.0 * (k + 1)) + 2.0 * nx),
		               a * (std::sin(PI / 3.0 * (k + 1)) + 2.0 * ny));
	}
	// The 6 gap INSERTS: the adjacent pairs' ends sit exactly 2a apart, so
	// the midpoint — (1+sqrt3)a = 2.7321a on the (rotated) corner ray — bonds
	// BOTH at exactly r_e, plus BOTH skirt molecules under it (|sqrt3*c - n|
	// = 1 identically): FOUR exact bonds each. The outer layer is the WAVY
	// 18-ring (radii 2.909/2.732a, all 18 chords r_e) — hex19's skirt ring.
	for (int k = 0; k < 6; ++k) {
		add_rot(G_RIM, (1.0 + 1.7320508) * a * std::cos(PI / 3.0 * k),
		               (1.0 + 1.7320508) * a * std::sin(PI / 3.0 * k));
	}
	// LAYER 4, the 24-molecule tooth bed (owner 2026-08-07): the wavy-18 is
	// really a TRUNCATED HEXAGON — its E-I-E triples are COLLINEAR straight
	// faces perpendicular to the corner rays — so the square method carries
	// on: COPY each straight 3-face one r_e out along its normal (18) and
	// INSERT into the 6 corner gaps (exactly 2a wide again; 4 exact bonds
	// each). Result: 24 nodes on a PERFECT 15-deg grid (tan 15 = 1/(2+sqrt3)
	// identically), radii alternating 3.7321a/3.8637a around the natural
	// R(24) = 3.8306a, ALL 24 chords exactly r_e. Square cells sit at L3-L4
	// while L2-L3 stays the skewed tier — the owner's brick rule holds with
	// no extra stagger.
	for (int k = 0; k < 6; ++k) {
		const double ck = std::cos(PI / 3.0 * k), sk = std::sin(PI / 3.0 * k);
		for (int j = -1; j <= 1; ++j) {
			const double x = 3.7320508 * a, y = j * a;
			add_rot(G_RIM, x * ck - y * sk, x * sk + y * ck);
		}
		const double ix = 3.2320508 * a, iy = 1.8660254 * a;
		add_rot(G_RIM, ix * ck - iy * sk, ix * sk + iy * ck);
	}
	// TEETH (owner 2026-08-07): 12 classic 3-molecule teeth on every OTHER
	// bed node — centred on the copy-END class (15+30k deg). The identities
	// align perfectly: all 12 teeth are CONGRUENT (a 30-deg rotation maps
	// tooth to tooth even though the bed itself is only 60-deg symmetric),
	// V pairs at 4.6252a with 2 exact bed bonds each, tips at 5.2782a EXACTLY
	// on the 15+30k rays — a uniform-pitch, single-radius, zero-strain crown.
	// Neighbouring teeth's V molecules sit at exactly 1.0a — NOT bonded (the
	// independent-teeth law): tooth-tooth pairs are excluded from the
	// predicate below and the tip bonds go in explicitly.
	{
		const double VLx = 4.5980762, VLy = 0.5;
		const double VRx = 4.2320508, VRy = 1.8660254;
		const double TPx = 5.0980762, TPy = 1.3660254;
		const int first = static_cast<int>(g.reqs.size());
		for (int t = 0; t < 12; ++t) {
			const double c2 = std::cos(PI / 6.0 * t), s2 = std::sin(PI / 6.0 * t);
			add_rot(G_TOOTH, a * (VLx * c2 - VLy * s2), a * (VLx * s2 + VLy * c2));
			add_rot(G_TOOTH, a * (VRx * c2 - VRy * s2), a * (VRx * s2 + VRy * c2));
			const int tp = static_cast<int>(g.reqs.size());
			add_rot(G_TOOTH, a * (TPx * c2 - TPy * s2), a * (TPx * s2 + TPy * c2));
			g.bonds.push_back({ tp, 0, tp - 2, 0 });
			g.bonds.push_back({ tp, 0, tp - 1, 0 });
		}
		if (link_teeth) {
			// Owner 2026-08-07, experiment B: VR(t) <-> VL(t+1) — the chord
			// is exactly r_e; each tooth's own V pair stays unbonded. The
			// linked crown forms outward nests between the teeth (crank-pin
			// seats on the outer circumference).
			for (int t = 0; t < 12; ++t) {
				g.bonds.push_back({ first + 3 * t + 1, 0,
				                    first + 3 * ((t + 1) % 12), 0 });
			}
		}
	}
	for (size_t i = 0; i < g.reqs.size(); ++i) {
		for (size_t j = i + 1; j < g.reqs.size(); ++j) {
			if (g.reqs[i].moleculeTypeId == G_TOOTH
				&& g.reqs[j].moleculeTypeId == G_TOOTH) continue;   // teeth independent
			const double d = std::hypot(g.reqs[i].worldX - g.reqs[j].worldX,
			                            g.reqs[i].worldY - g.reqs[j].worldY);
			if (d > 0.9 * re && d <= 1.05 * re) g.bonds.push_back({ static_cast<int>(i), 0,
			                                                       static_cast<int>(j), 0 });
		}
	}
	return g;
}

}
