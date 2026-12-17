#include "coulomb_test.h"
#include "harness.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "physics/fields/field_kernel_table.h"
#include "core/configs/fields_config.h"
#include "core/configs/simulation_core_config.h"
#include "data_set/structures/base_types_declaration.h"

using namespace particle_craft::core::shared;
namespace fields = particle_craft::physics_engine::fields;
namespace fcfg = particle_craft::core::config::fields;

namespace {

constexpr double DOMAIN_EDGE = 75.0;
constexpr int ZONE_MIN_DOM = 20;
constexpr int ZONE_SIZE = 3;

// Test catalog: single-site cation/anion (|q| = 1, mass 20) + a 2-site polar
// "Dipole" (±1 at x = ±1). Types: 0 = CatIon, 1 = AnIon, 2 = Dipole.
static const char* CHARGED_CATALOG = R"json({
  "version": 5,
  "atoms": [
    { "name": "IonCore", "mass": 20.0, "sigma": 3.0, "epsilon": 60.0, "color": "FFFFFF", "size": 3.0 }
  ],
  "molecules": [
    { "name": "CatIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ],
      "charges": [ { "q": 1.0, "x": 0.0, "y": 0.0 } ] },
    { "name": "AnIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "0000FF", "size": 3.0,
      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ],
      "charges": [ { "q": -1.0, "x": 0.0, "y": 0.0 } ] },
    { "name": "Dipole", "momentOfInertia": 40.0, "bondable": false, "c": 1, "color": "00FF00", "size": 5.0,
      "sites": [ { "atom": "IonCore", "x": -1.0, "y": 0.0 },
                 { "atom": "IonCore", "x":  1.0, "y": 0.0 } ],
      "charges": [ { "q": 1.0, "x": 1.0, "y": 0.0 },
                   { "q": -1.0, "x": -1.0, "y": 0.0 } ] }
  ]
})json";

constexpr int TYPE_CATION = 0;
constexpr int TYPE_ANION  = 1;
constexpr int TYPE_DIPOLE = 2;
constexpr double ION_MASS = 20.0;
constexpr double DIPOLE_MASS = 40.0;
constexpr double DIPOLE_MOI = 40.0;

static bool init_charged_world() {
	if (SimAPI_SetSubstances(CHARGED_CATALOG) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::fprintf(stderr, "SetSubstances(charged) failed: %s\n", buf);
		return false;
	}
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	phys.coulomb.enabled = 1;
	phys.coulomb.rPair   = fcfg::COULOMB_R_PAIR_DEFAULT;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 0, 256 } };   // single layer, capacity-sane (the VRAM-budget lesson)
	return SimAPI_Initialize(s);
}

static bool make_zone3() {
	const double z1 = ZONE_MIN_DOM * DOMAIN_EDGE + 0.5;
	const double z2 = (ZONE_MIN_DOM + ZONE_SIZE) * DOMAIN_EDGE - 0.5;
	if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != ZONE_SIZE * ZONE_SIZE) return false;
	for (int i = 0; i < 8; ++i) {
		SimAPI_Update();
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	return true;
}

struct FoundMol {
	bool found = false;
	float2 pos{}, vel{};
	float ang_vel = 0.0f;
	float2 coul_lin{};
	float coul_ang = 0.0f;
};

static FoundMol find_molecule(const LmolDump& mol, const LfldDump& fld,
                              double wx, double wy, double tol = 1.5) {
	FoundMol out;
	for (size_t d = 0; d < mol.domains.size(); ++d) {
		const LmolDomain& dom = mol.domains[d];
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			const double mwx = dom.offset.x * DOMAIN_EDGE + dom.pos[i].x;
			const double mwy = dom.offset.y * DOMAIN_EDGE + dom.pos[i].y;
			if (std::abs(mwx - wx) < tol && std::abs(mwy - wy) < tol) {
				out.found = true;
				out.pos = dom.pos[i];
				out.vel = dom.vel[i];
				out.ang_vel = f32_bits_to_float(dom.angvel_raw[i]);
				if (d < fld.domains.size() && i < fld.domains[d].coul_lin.size()) {
					out.coul_lin = fld.domains[d].coul_lin[i];
					out.coul_ang = fld.domains[d].coul_ang[i];
				}
				return out;
			}
		}
	}
	return out;
}

// Host mirror of the Coulomb GRID tier: signed CIC splat -> coulomb table ->
// bilinear per-site sampling. Double precision.
struct HostCoulombGrid {
	int k, cells;
	double cell;
	std::vector<double> rho;
	std::vector<float2> table;

	HostCoulombGrid()
		: k(fcfg::CELLS_PER_DOMAIN_DEFAULT)
		, cells(ZONE_SIZE * fcfg::CELLS_PER_DOMAIN_DEFAULT)
		, cell(DOMAIN_EDGE / fcfg::CELLS_PER_DOMAIN_DEFAULT)
		, rho(static_cast<size_t>(ZONE_SIZE * fcfg::CELLS_PER_DOMAIN_DEFAULT)
			* (ZONE_SIZE * fcfg::CELLS_PER_DOMAIN_DEFAULT), 0.0)
		, table(fields::build_coulomb_kernel_table(
			fcfg::CELLS_PER_DOMAIN_DEFAULT, fcfg::COULOMB_R_PAIR_DEFAULT))
	{}

	static double rel(double w) { return w - ZONE_MIN_DOM * DOMAIN_EDGE; }

	void splat(double wx, double wy, double q) {
		const double gx = rel(wx) / cell - 0.5;
		const double gy = rel(wy) / cell - 0.5;
		const int cx = static_cast<int>(std::floor(gx));
		const int cy = static_cast<int>(std::floor(gy));
		const double fx = gx - cx, fy = gy - cy;
		const double w[4] = { (1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy };
		for (int corner = 0; corner < 4; ++corner) {
			const int x = cx + (corner & 1), y = cy + (corner >> 1);
			if (x < 0 || x >= cells || y < 0 || y >= cells) continue;
			rho[static_cast<size_t>(y) * cells + x] += q * w[corner];
		}
	}

	void field_at(int tx, int ty, double& ex, double& ey) const {
		const int span = 2 * k + 1;
		ex = 0.0; ey = 0.0;
		for (int oy = -k; oy <= k; ++oy) {
			const int sy = ty + oy;
			if (sy < 0 || sy >= cells) continue;
			for (int ox = -k; ox <= k; ++ox) {
				const int sx = tx + ox;
				if (sx < 0 || sx >= cells) continue;
				const double r = rho[static_cast<size_t>(sy) * cells + sx];
				if (r == 0.0) continue;
				const float2 w = table[static_cast<size_t>(k - oy) * span + (k - ox)];
				ex += r * w.x;
				ey += r * w.y;
			}
		}
	}

	void sample(double wx, double wy, double& ex, double& ey) const {
		const double gx = rel(wx) / cell - 0.5;
		const double gy = rel(wy) / cell - 0.5;
		const int cx = static_cast<int>(std::floor(gx));
		const int cy = static_cast<int>(std::floor(gy));
		const double fx = gx - cx, fy = gy - cy;
		auto cl = [this](int c) { return (c < 0) ? 0 : (c >= cells ? cells - 1 : c); };
		const int x0 = cl(cx), x1 = cl(cx + 1), y0 = cl(cy), y1 = cl(cy + 1);
		double e[4][2];
		field_at(x0, y0, e[0][0], e[0][1]);
		field_at(x1, y0, e[1][0], e[1][1]);
		field_at(x0, y1, e[2][0], e[2][1]);
		field_at(x1, y1, e[3][0], e[3][1]);
		const double w[4] = { (1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy };
		ex = e[0][0] * w[0] + e[1][0] * w[1] + e[2][0] * w[2] + e[3][0] * w[3];
		ey = e[0][1] * w[0] + e[1][1] * w[1] + e[2][1] * w[2] + e[3][1] * w[3];
	}
};

} // namespace

int RunCoulombDirected()
{
	std::printf("\n=== Coulomb directed tests (coulomb) ===\n");
	if (!init_charged_world()) return 1;
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) {
		std::printf("  %-52s : %s\n", what, cond ? "OK" : "FAIL");
		if (!cond) ok = false;
	};

	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	if (!make_zone3()) { SimAPI_Shutdown(); return 1; }

	// D8: this world has intermolecular gravity DISABLED (coulomb-only), so the
	// runtime G slider must be rejected (feature statically dead).
	expect("SetGravityG rejected when gravity disabled", SimAPI_SetGravityG(1.0f) == 0);

	// ---- Phase 1: pair-zone force (LJ off, 3 A separation — full switch).
	// λ-lifecycle (2026-07-16): the Coulomb pair force now carries the SAME
	// min(λᵢ,λⱼ) intro-ramp as LJ, and spawned molecules start at intro-λ —
	// so the force is measured AFTER the ramp completes: Δv over ONE update
	// against the full switched/capped law at the actual (dumped, midpoint)
	// separation. The pre-λ measurement (one update after spawn) would now
	// correctly read ~zero force.
	SimAPI_DebugSetLJInteraction(0);
	const double p1_ax = 1610.0, p1_bx = 1613.0, p1_y = 1610.0;
	{
		SpawnMoleculeRequest req[2] = {
			{ TYPE_CATION, p1_ax, p1_y, 0.0f, 0.0f, 0.0f, 0.0f },
			{ TYPE_ANION,  p1_bx, p1_y, 0.0f, 0.0f, 0.0f, 0.0f } };
		SpawnResult res[2] = {};
		expect("phase1 spawn", SimAPI_SpawnMolecules(req, 2, res, 0) == 2);
		// Ride out the intro-λ ramp (lambda_t decays one step per update).
		const int ramp_updates =
			static_cast<int>(particle_craft::data_set::lambda_t::TOTAL_STEPS) + 1;
		for (int i = 0; i < ramp_updates; ++i) SimAPI_Update();
		expect("phase1 dump (before)",
			SimAPI_DebugDumpMolecules(harness::out_path("coul1_mol_b.bin").c_str()) == 1);
		SimAPI_Update();
		expect("phase1 dumps (after)",
			SimAPI_DebugDumpMolecules(harness::out_path("coul1_mol_a.bin").c_str()) == 1
			&& SimAPI_DebugDumpFieldAccel(harness::out_path("coul1_e.bin").c_str()) == 1);
		LmolDump mol_b, mol_a; LfldDump fld;
		if (!load_lmol_dump(harness::out_path("coul1_mol_b.bin").c_str(), mol_b)
			|| !load_lmol_dump(harness::out_path("coul1_mol_a.bin").c_str(), mol_a)
			|| !load_lfld_dump(harness::out_path("coul1_e.bin").c_str(), fld)) {
			SimAPI_Shutdown(); return 1;
		}
		const FoundMol cat_b = find_molecule(mol_b, fld, p1_ax, p1_y);
		const FoundMol an_b  = find_molecule(mol_b, fld, p1_bx, p1_y);
		const FoundMol cat_a = find_molecule(mol_a, fld, p1_ax, p1_y);
		const FoundMol an_a  = find_molecule(mol_a, fld, p1_bx, p1_y);
		expect("phase1 ions found", cat_b.found && an_b.found && cat_a.found && an_a.found);
		if (cat_b.found && an_b.found && cat_a.found && an_a.found) {
			const double n_dt = 10.0 * particle_craft::core::config::base::TIME_STEP;
			// Pair-zone part of the measured kick: Δv over the one update,
			// minus the grid-tier cache (dumped, applied every iteration).
			const double a_total = (static_cast<double>(cat_a.vel.x) - cat_b.vel.x) / n_dt;
			const double a_pair = a_total - cat_a.coul_lin.x;
			// Actual separation (both ions share the domain -> local deltas),
			// midpoint of the measured update.
			const double r_b = an_b.pos.x - cat_b.pos.x;
			const double r_a = an_a.pos.x - cat_a.pos.x;
			const double r_mid = 0.5 * (r_b + r_a);
			// The full switched/capped pair law (device mirror, double).
			const double r_pair = fcfg::COULOMB_R_PAIR_DEFAULT;
			const double r0 = fcfg::COULOMB_SWITCH_START_FRACTION * r_pair;
			double s = 1.0;
			if (r_mid >= r_pair) s = 0.0;
			else if (r_mid > r0) {
				const double t = (r_mid - r0) / (r_pair - r0);
				s = 1.0 - t * t * (3.0 - 2.0 * t);
			}
			const double r_eff = std::max(r_mid, static_cast<double>(fcfg::MIN_COULOMB_DISTANCE));
			const double a_want = fcfg::COULOMB_PREFACTOR * s / (r_eff * r_eff) / ION_MASS;
			std::printf("  pair accel (post-ramp, r_mid %.3f): measured %.5f, analytic %.5f (grid part %.5f)\n",
				r_mid, a_pair, a_want, static_cast<double>(cat_a.coul_lin.x));
			expect("opposite ions attract (cation -> +x)", cat_a.vel.x > cat_b.vel.x
				&& an_a.vel.x < an_b.vel.x);
			expect("pair force matches capped/switched law (<2%)",
				std::abs(a_pair - a_want) / a_want < 0.02);
		}
		SimAPI_RemoveMolecules(p1_ax - 5, p1_y - 5, p1_bx + 5, p1_y + 5, 0);
		SimAPI_Update();
	}

	// ---- Phase 2: grid tier force + torque on a dipole (20 A separation) ----
	const double d_x = 1612.5, d_y = 1612.5;
	const double ion_x = d_x + 20.0, ion_y = d_y;
	{
		const float quarter_pi2 = 1.5707964f;   // dipole axis -> +y (charges at ±y)
		SpawnMoleculeRequest req[2] = {
			{ TYPE_DIPOLE, d_x, d_y, 0.0f, 0.0f, quarter_pi2, 0.0f },
			{ TYPE_CATION, ion_x, ion_y, 0.0f, 0.0f, 0.0f, 0.0f } };
		SpawnResult res[2] = {};
		expect("phase2 spawn", SimAPI_SpawnMolecules(req, 2, res, 0) == 2);
		SimAPI_Update();
		expect("phase2 dumps", SimAPI_DebugDumpMolecules(harness::out_path("coul2_mol.bin").c_str()) == 1
			&& SimAPI_DebugDumpFieldAccel(harness::out_path("coul2_e.bin").c_str()) == 1);
		LmolDump mol; LfldDump fld;
		if (!load_lmol_dump(harness::out_path("coul2_mol.bin").c_str(), mol) || !load_lfld_dump(harness::out_path("coul2_e.bin").c_str(), fld)) {
			SimAPI_Shutdown(); return 1;
		}
		const FoundMol dip = find_molecule(mol, fld, d_x, d_y);
		expect("phase2 dipole found", dip.found);
		if (dip.found) {
			// Host mirror: all four charges splat; sample at the dipole's two
			// (rotated) site positions.
			HostCoulombGrid host;
			host.splat(d_x + 0.0, d_y + 1.0, 1.0);    // +q rotated to +y
			host.splat(d_x - 0.0, d_y - 1.0, -1.0);   // -q rotated to -y
			host.splat(ion_x, ion_y, 1.0);
			double e1x, e1y, e2x, e2y;
			host.sample(d_x + 0.0, d_y + 1.0, e1x, e1y);
			host.sample(d_x - 0.0, d_y - 1.0, e2x, e2y);
			const double f1x = 1.0 * e1x, f1y = 1.0 * e1y;
			const double f2x = -1.0 * e2x, f2y = -1.0 * e2y;
			const double want_ax = (f1x + f2x) / DIPOLE_MASS;
			const double want_ay = (f1y + f2y) / DIPOLE_MASS;
			// r x F with r = rotated rel: (0,±1)
			const double want_ang = ((0.0) * f1y - (1.0) * f1x
			                       + (0.0) * f2y - (-1.0) * f2x) / DIPOLE_MOI;
			std::printf("  dipole grid accel: gpu (%.5e, %.5e, ang %.5e)\n",
				(double)dip.coul_lin.x, (double)dip.coul_lin.y, (double)dip.coul_ang);
			std::printf("                    host (%.5e, %.5e, ang %.5e)\n",
				want_ax, want_ay, want_ang);
			// Scale = the dominant force component (x is symmetric-zero here).
			const double scale = std::max({ std::abs(want_ax), std::abs(want_ay), 1e-12 });
			expect("dipole grid force matches host (<2%)",
				std::abs(dip.coul_lin.x - want_ax) < 0.02 * scale
				&& std::abs(dip.coul_lin.y - want_ay) < 0.02 * scale);
			const double ang_scale = std::max(std::abs(want_ang), 1e-12);
			expect("dipole grid torque matches host (<3%)",
				std::abs(dip.coul_ang - want_ang) / ang_scale < 0.03);
		}
		SimAPI_RemoveMolecules(d_x - 6, d_y - 6, ion_x + 6, ion_y + 6, 0);
		SimAPI_Update();
	}

	// ---- Phase 3: binding with LJ on — dimer forms and stays bounded ----
	SimAPI_DebugSetLJInteraction(1);
	{
		const double bx = 1650.0, by = 1650.0;
		SpawnMoleculeRequest req[2] = {
			{ TYPE_CATION, bx, by, 0.0f, 0.0f, 0.0f, 0.0f },
			{ TYPE_ANION,  bx + 5.0, by, 0.0f, 0.0f, 0.0f, 0.0f } };
		SpawnResult res[2] = {};
		expect("phase3 spawn", SimAPI_SpawnMolecules(req, 2, res, 0) == 2);
		for (int i = 0; i < 500; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		expect("phase3 no CUDA error", cudaGetLastError() == cudaSuccess);
		LmolDump mol; LfldDump fld;
		expect("phase3 dumps", SimAPI_DebugDumpMolecules(harness::out_path("coul3_mol.bin").c_str()) == 1
			&& load_lmol_dump(harness::out_path("coul3_mol.bin").c_str(), mol)
			&& SimAPI_DebugDumpFieldAccel(harness::out_path("coul3_e.bin").c_str()) == 1
			&& load_lfld_dump(harness::out_path("coul3_e.bin").c_str(), fld));
		// Locate the two ions anywhere near the spawn area.
		double px[2], py[2];
		int n = 0;
		for (const auto& d : mol.domains) {
			for (size_t i = 0; i < d.pos.size(); ++i) {
				const double wx = d.offset.x * DOMAIN_EDGE + d.pos[i].x;
				const double wy = d.offset.y * DOMAIN_EDGE + d.pos[i].y;
				if (std::abs(wx - bx) < 40 && std::abs(wy - by) < 40 && n < 2) {
					px[n] = wx; py[n] = wy; ++n;
				}
			}
		}
		expect("phase3 both ions present", n == 2);
		if (n == 2) {
			// The dimer oscillates around the LJ+Coulomb equilibrium
			// (~2^(1/6)·σ = 3.37 A); the snapshot may catch an outer swing.
			const double sep = std::hypot(px[1] - px[0], py[1] - py[0]);
			std::printf("  dimer separation after 500 updates: %.3f A\n", sep);
			expect("bound dimer (2 A < sep < 6 A)", sep > 2.0 && sep < 6.0);
		}
	}

	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	SimAPI_Shutdown();
	return ok ? 0 : 1;
}

// ============================================================================
// coulombbudget — G10: the all-ion scene must run <= 2x slower end-to-end
// than the identical scene with an uncharged twin catalog.
// ============================================================================
int RunCoulombBudget(int nmol, int updates)
{
	std::printf("\n=== Coulomb all-ion budget (N=%d, %d updates) ===\n", nmol, updates);

	// Twin catalogs: identical physics, one with charges, one without.
	static const char* UNCHARGED_TWIN = R"json({
	  "version": 5,
	  "atoms": [
	    { "name": "IonCore", "mass": 20.0, "sigma": 3.0, "epsilon": 60.0, "color": "FFFFFF", "size": 3.0 }
	  ],
	  "molecules": [
	    { "name": "CatIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
	      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ] },
	    { "name": "AnIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "0000FF", "size": 3.0,
	      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ] }
	  ]
	})json";

	auto run_scene = [&](const char* catalog, const char* label, double& ms_out) -> bool {
		if (SimAPI_SetSubstances(catalog) == 0) {
			std::fprintf(stderr, "SetSubstances failed (%s)\n", label);
			return false;
		}
		SimPhysicsSettings phys{};
		phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
		phys.coulomb.enabled = 1;
		phys.coulomb.rPair   = fcfg::COULOMB_R_PAIR_DEFAULT;
		const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
		SimSettings s{ phys, gen, { 0, 0, 256 } };   // single layer, capacity-sane (the VRAM-budget lesson)
		if (!SimAPI_Initialize(s)) return false;
		SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
		const int zone = 10;
		const double z1 = ZONE_MIN_DOM * DOMAIN_EDGE + 0.5;
		const double z2 = (ZONE_MIN_DOM + zone) * DOMAIN_EDGE - 0.5;
		if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != zone * zone) return false;
		for (int i = 0; i < 8; ++i) {
			SimAPI_Update();
			std::this_thread::sleep_for(std::chrono::milliseconds(10));
		}
		// SAME-SIGN ion gas (owner 2026-07-16): a repulsive gas stays uniform
		// and stationary — the old alternating cation/anion spawn measured a
		// scene that evolves (ionic condensation heats and reshapes it), so
		// per-update costs drifted with time. Uniform random in the zone interior.
		std::mt19937 rng(999u);
		std::uniform_real_distribution<double> uni(
			ZONE_MIN_DOM * DOMAIN_EDGE + 10.0,
			(ZONE_MIN_DOM + zone) * DOMAIN_EDGE - 10.0);
		std::vector<SpawnMoleculeRequest> reqs;
		reqs.reserve(nmol);
		for (int i = 0; i < nmol; ++i) {
			reqs.push_back({ TYPE_CATION, uni(rng), uni(rng), 0.0f, 0.0f, 0.0f, 0.0f });
		}
		std::vector<SpawnResult> res(reqs.size());
		int accepted = 0;
		for (size_t at = 0; at < reqs.size(); at += 50000) {
			const int nn = static_cast<int>(std::min<size_t>(50000, reqs.size() - at));
			accepted += SimAPI_SpawnMolecules(reqs.data() + at, nn, res.data(), 0);
		}
		std::printf("  [%s] spawned %d/%d\n", label, accepted, nmol);
		for (int i = 0; i < 40; ++i) SimAPI_Update();   // settle + the intro-lambda ramp (33) + first builds
		const auto t0 = std::chrono::high_resolution_clock::now();
		for (int i = 0; i < updates; ++i) SimAPI_Update();
		const auto t1 = std::chrono::high_resolution_clock::now();
		cudaDeviceSynchronize();
		if (cudaGetLastError() != cudaSuccess) {
			std::fprintf(stderr, "  [%s] CUDA error\n", label);
			return false;
		}
		ms_out = std::chrono::duration<double, std::milli>(t1 - t0).count() / updates;
		std::printf("  [%s] %.3f ms/update\n", label, ms_out);
		SimAPI_Shutdown();
		return true;
	};

	double ms_ion = 0.0, ms_plain = 0.0;
	if (!run_scene(CHARGED_CATALOG, "all-ion", ms_ion)) return 1;
	if (!run_scene(UNCHARGED_TWIN, "uncharged twin", ms_plain)) return 1;
	// Informational report (the F12-G10 <=2x budget VERDICT was retired by the
	// owner 2026-07-16: wall-clock on a display/WDDM GPU carries 10-20 ms
	// preemption outliers, so a hard ratio gate here only produced noise-FAILs;
	// per-kernel truth comes from ncu over the bench contour). The Coulomb
	// pipeline cost is the charged-vs-twin difference: both scenes share the
	// identical LJ/molecule load by construction.
	std::printf("  coulomb pipeline: %.3f ms/update (all-ion %.3f - twin %.3f, ratio %.2fx)\n",
		ms_ion - ms_plain, ms_ion, ms_plain, ms_ion / ms_plain);
	std::printf("  RESULT: PASS\n");
	return 0;
}

// ============================================================================
// Ion scene distribution profile (BuildLJScatter anomaly hunt, 2026-07-16):
// run the coulombbudget charged scene for `updates`, dump the molecules and
// print the domain-occupancy distribution + the hottest domain's 6x6 chunk
// histogram + speed stats — the direct observation behind the "clusters
// concentrate into hot domains" kernel-cost signature.
// ============================================================================
int RunIonProfile(int nmol, int updates, int coulomb_on)
{
	std::printf("\n=== Ion scene distribution profile (N=%d, %d updates, coulomb=%d) ===\n",
		nmol, updates, coulomb_on);
	if (SimAPI_SetSubstances(CHARGED_CATALOG) == 0) return 1;
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	phys.coulomb.enabled = coulomb_on ? 1 : 0;
	phys.coulomb.rPair   = fcfg::COULOMB_R_PAIR_DEFAULT;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 0, 256 } };   // single layer, capacity-sane (the VRAM-budget lesson)
	if (!SimAPI_Initialize(s)) return 1;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const int zone = 10;
	const double z1 = ZONE_MIN_DOM * DOMAIN_EDGE + 0.5;
	const double z2 = (ZONE_MIN_DOM + zone) * DOMAIN_EDGE - 0.5;
	if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != zone * zone) {
		SimAPI_Shutdown(); return 1;
	}
	for (int i = 0; i < 8; ++i) {
		SimAPI_Update();
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	std::mt19937 rng(999u);
	std::uniform_real_distribution<double> uni(
		ZONE_MIN_DOM * DOMAIN_EDGE + 10.0,
		(ZONE_MIN_DOM + zone) * DOMAIN_EDGE - 10.0);
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(nmol);
	for (int i = 0; i < nmol; ++i) {
		reqs.push_back({ (i & 1) ? 1 : 0, uni(rng), uni(rng), 0.0f, 0.0f, 0.0f, 0.0f });
	}
	std::vector<SpawnResult> res(reqs.size());
	int accepted = 0;
	for (size_t at = 0; at < reqs.size(); at += 50000) {
		const int nn = static_cast<int>(std::min<size_t>(50000, reqs.size() - at));
		accepted += SimAPI_SpawnMolecules(reqs.data() + at, nn, res.data(), 0);
	}
	std::printf("  spawned %d/%d\n", accepted, nmol);
	for (int i = 0; i < updates; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	const std::string dump = harness::out_path("ionprofile_mol.bin");
	if (SimAPI_DebugDumpMolecules(dump.c_str()) != 1) { SimAPI_Shutdown(); return 1; }
	LmolDump mol;
	if (!load_lmol_dump(dump.c_str(), mol)) { SimAPI_Shutdown(); return 1; }

	// Per-domain occupancy, sorted.
	struct DomStat { int2 off; int count; };
	std::vector<DomStat> stats;
	size_t total = 0;
	for (const auto& d : mol.domains) {
		stats.push_back({ d.offset, static_cast<int>(d.pos.size()) });
		total += d.pos.size();
	}
	std::sort(stats.begin(), stats.end(),
		[](const DomStat& a, const DomStat& b) { return a.count > b.count; });
	std::printf("  domains=%zu, molecules=%zu\n", stats.size(), total);
	std::printf("  top-10 domains by occupancy:\n");
	for (int i = 0; i < 10 && i < static_cast<int>(stats.size()); ++i) {
		std::printf("    dom(%d,%d): %d molecules\n",
			stats[i].off.x, stats[i].off.y, stats[i].count);
	}
	int over400 = 0, over800 = 0, over1200 = 0;
	for (const auto& st : stats) {
		if (st.count > 400) ++over400;
		if (st.count > 800) ++over800;
		if (st.count > 1200) ++over1200;
	}
	std::printf("  domains >400: %d, >800: %d, >1200: %d\n", over400, over800, over1200);

	// Hottest domain: 6x6 chunk histogram + speed stats.
	for (const auto& d : mol.domains) {
		if (d.offset.x != stats[0].off.x || d.offset.y != stats[0].off.y) continue;
		int chunks[36] = {};
		double v_sum = 0.0, v_max = 0.0;
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const int cx = std::min(5, std::max(0, static_cast<int>(d.pos[i].x / 12.5f)));
			const int cy = std::min(5, std::max(0, static_cast<int>(d.pos[i].y / 12.5f)));
			chunks[cy * 6 + cx]++;
			const double v = std::sqrt(static_cast<double>(d.vel[i].x) * d.vel[i].x
			                          + static_cast<double>(d.vel[i].y) * d.vel[i].y);
			v_sum += v; v_max = (v > v_max) ? v : v_max;
		}
		std::printf("  hottest dom(%d,%d) 6x6 chunk occupancy (y rows):\n",
			d.offset.x, d.offset.y);
		for (int y = 5; y >= 0; --y) {
			std::printf("    ");
			for (int x = 0; x < 6; ++x) std::printf("%5d", chunks[y * 6 + x]);
			std::printf("\n");
		}
		std::printf("  hottest dom speeds: mean %.3f, max %.3f\n",
			(d.pos.empty() ? 0.0 : v_sum / d.pos.size()), v_max);
		break;
	}
	std::printf("  RESULT: PASS\n");
	SimAPI_Shutdown();
	return 0;
}

// ============================================================================
// LJ twin bench scene (near-Coulomb comparison, owner 2026-07-16): the EXACT
// coulombbudget geometry (10x10 constant-active zone, same spawn RNG/count)
// with single-site sigma-2.6 LJ molecules and NO Coulomb — the LJ cut
// 2.5 x 2.6 = 6.5 mirrors the Coulomb r_pair 6.0, so the LJ prep/pairlist/
// force kernels are directly comparable with the charge window/pairlist/
// interaction kernels under ncu. Informational: prints ms/update, exits 0.
// ============================================================================
int RunLJTwin(int nmol, int updates)
{
	std::printf("\n=== LJ twin scene (N=%d, %d updates, sigma 2.6 -> cut 6.5) ===\n",
		nmol, updates);

	static const char* LJ_TWIN_CATALOG = R"json({
	  "version": 5,
	  "atoms": [
	    { "name": "LjCore", "mass": 20.0, "sigma": 2.6, "epsilon": 60.0, "color": "FFFFFF", "size": 2.6 }
	  ],
	  "molecules": [
	    { "name": "LjBall", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "00FF00", "size": 2.6,
	      "sites": [ { "atom": "LjCore", "x": 0.0, "y": 0.0 } ] }
	  ]
	})json";

	if (SimAPI_SetSubstances(LJ_TWIN_CATALOG) == 0) {
		std::fprintf(stderr, "SetSubstances failed (ljtwin)\n");
		return 1;
	}
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 0, 256 } };   // single layer, capacity-sane (the VRAM-budget lesson)
	if (!SimAPI_Initialize(s)) return 1;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const int zone = 10;
	const double z1 = ZONE_MIN_DOM * DOMAIN_EDGE + 0.5;
	const double z2 = (ZONE_MIN_DOM + zone) * DOMAIN_EDGE - 0.5;
	if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != zone * zone) {
		SimAPI_Shutdown(); return 1;
	}
	for (int i = 0; i < 8; ++i) {
		SimAPI_Update();
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	// The coulombbudget spawn, verbatim (same RNG -> same positions).
	std::mt19937 rng(999u);
	std::uniform_real_distribution<double> uni(
		ZONE_MIN_DOM * DOMAIN_EDGE + 10.0,
		(ZONE_MIN_DOM + zone) * DOMAIN_EDGE - 10.0);
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(nmol);
	for (int i = 0; i < nmol; ++i) {
		reqs.push_back({ 0, uni(rng), uni(rng), 0.0f, 0.0f, 0.0f, 0.0f });
	}
	std::vector<SpawnResult> res(reqs.size());
	int accepted = 0;
	for (size_t at = 0; at < reqs.size(); at += 50000) {
		const int nn = static_cast<int>(std::min<size_t>(50000, reqs.size() - at));
		accepted += SimAPI_SpawnMolecules(reqs.data() + at, nn, res.data(), 0);
	}
	std::printf("  spawned %d/%d\n", accepted, nmol);
	for (int i = 0; i < 40; ++i) SimAPI_Update();   // settle + the intro-lambda ramp (33) + first builds
	const auto t0 = std::chrono::high_resolution_clock::now();
	for (int i = 0; i < updates; ++i) SimAPI_Update();
	const auto t1 = std::chrono::high_resolution_clock::now();
	cudaDeviceSynchronize();
	if (cudaGetLastError() != cudaSuccess) {
		std::fprintf(stderr, "  CUDA error\n");
		return 1;
	}
	const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / updates;
	std::printf("  %.3f ms/update\n  RESULT: PASS\n", ms);
	SimAPI_Shutdown();
	return 0;
}
