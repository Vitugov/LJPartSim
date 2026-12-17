#include "scenarios/energymeter_test.h"
#include "harness.h"

#include <cstdio>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <string>
#include <vector>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/dump_formats.h"
#include "common/lmol_compare.h"
#include "common/meter_file.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "scenarios/determinism_test.h"
#include "physics/fields/field_kernel_table.h"
// coulomb_pair_potential_unit — host-callable device mirror (v1.5c): the phi
// host unit cross-checks the closed form against independent integration.
#include "physics/fields/coulomb/coulomb_pair.cuh"
// Melt-probe limits (the condensation-runaway diagnostic).
#include "core/configs/physics_config.h"
#include "core/configs/lj_config.h"
#include "core/configs/molecules_config.h"

using namespace particle_craft::core::shared;

namespace {

constexpr int METER_UPDATES = 20;
constexpr unsigned E_INT_SALT = 0x5EEDu;   // deterministic position-hash seeding

// Single-charge ion catalog (no same-molecule pairs): 0 = CatIon(+1),
// 1 = AnIon(−1). Shared by the u_coulomb floor scene and the coulomb NVE.
// The v1-stable pair physics, single-site (the DetMono twin) — shared by the
// grav/grav0 NVE scenes and the v2 thermostat-flow scene.
static const char* GRAV_NVE_CATALOG = R"json({
  "version": 5,
  "atoms": [
    { "name": "NveCore", "mass": 12.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF8800", "size": 3.0 }
  ],
  "molecules": [
    { "name": "NveMono", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF8800", "size": 3.0,
      "sites": [ { "atom": "NveCore", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

static const char* ION_CATALOG = R"json({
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
      "charges": [ { "q": -1.0, "x": 0.0, "y": 0.0 } ] }
  ]
})json";

using Col = MeterRecord;   // column-name shorthand (MeterRecord::E_BUF, …)

bool files_byte_identical(const std::string& a, const std::string& b) {
	std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
	if (!fa || !fb) return false;
	std::string sa((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
	std::string sb((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
	return !sa.empty() && sa == sb;
}

// One metered run on the determinism scene: seed e_int (deterministic hash of
// position bits — the plain pipeline never writes the column, so the meter's
// e_buf has a nonzero exact CPU cross-check) -> enable -> N stepped updates ->
// molecule dump (optional) -> disable (final channel flush) -> shutdown.
bool run_metered(const std::string& meter_path, const char* dump_path) {
	if (!SetupDeterminismScene()) return false;
	bool ok = SimAPI_DebugSeedEInt(0, E_INT_SALT) > 0;
	if (!ok) std::fprintf(stderr, "energymeter: SeedEInt failed\n");
	if (ok) ok = SimAPI_SetEnergyMeter(1, 0, meter_path.c_str()) == 1;
	if (!ok) { std::fprintf(stderr, "energymeter: SetEnergyMeter failed\n"); }
	for (int i = 0; ok && i < METER_UPDATES; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	if (ok && dump_path != nullptr) {
		ok = SimAPI_DebugDumpMolecules(dump_path) == 1;
	}
	if (ok) ok = SimAPI_SetEnergyMeter(0, 0, nullptr) == 1;   // flush + close
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	return ok;
}

// ----------------------------------------------------------------------------
// v1.5 φ-tables host unit (plan §C 1.5a): the potential twins must be the
// exact primitives of the force tables — «φ == −∫F». All checks run in host
// double against INDEPENDENT integration (plain trapezoid at a different
// step), so a law restated wrongly in either builder cannot cancel out.
// ----------------------------------------------------------------------------
namespace phi_unit {

namespace pf  = particle_craft::physics_engine::fields;
namespace cfg = particle_craft::core::config::fields;

constexpr int    K       = 24;      // grid resolution under test
constexpr double CUTOFF  = cfg::GRID_CUT_RADIUS;
constexpr float  EPS     = cfg::GRAVITY_EPS_SOFT_DEFAULT;
constexpr float  R_PAIR  = cfg::COULOMB_R_PAIR_DEFAULT;
constexpr double R_REF   = 2000.0;  // stand-in rect diagonal for the far tier

// Independent integrator: plain trapezoid, step deliberately different from
// the builder's Simpson mesh.
template<typename F>
double trapz(F f, double a, double b) {
	if (b <= a) return 0.0;
	const int n = std::max(2000, static_cast<int>((b - a) / 0.0007));
	const double h = (b - a) / n;
	double sum = 0.5 * (f(a) + f(b));
	for (int i = 1; i < n; ++i) sum += f(a + i * h);
	return sum * h;
}

double grav_f_windowed(double s, int p) {   // the grid-tier integrand
	return pf::gravity_force_soft(s, p, EPS) * pf::table_outer_taper(s, CUTOFF);
}
double grav_f_far(double s, int p) {        // the far-tier integrand
	return pf::gravity_force_soft(s, p, EPS) * (1.0 - pf::table_outer_taper(s, CUTOFF));
}

int run() {   // 0 = success (REQUIRE-compatible; CHECKs feed the summary)
	bool all = true;

	for (int p = 1; p <= 2; ++p) {
		SECTION((p == 1) ? "phi tables: gravity p=1" : "phi tables: gravity p=2");
		const auto force = pf::build_gravity_kernel_table(K, p, EPS);
		const auto phi   = pf::build_gravity_phi_table(K, p, EPS);
		const int span = 2 * K + 1;
		REQUIRE(force.size() == phi.size() &&
			phi.size() == static_cast<size_t>(span) * span, "table sizes");

		// Structure: self-cell 0, central symmetry, non-positive, 0 at cutoff.
		CHECK(phi[static_cast<size_t>(K) * span + K] == 0.0f, "self-cell == 0");
		bool sym = true, sign = true, ring = true;
		const double cell = 75.0 / K;
		for (int dy = -K; dy <= K; ++dy)
			for (int dx = -K; dx <= K; ++dx) {
				const float v = phi[static_cast<size_t>(dy + K) * span + (dx + K)];
				sym  &= (v == phi[static_cast<size_t>(K - dy) * span + (K - dx)]);
				sign &= (v <= 0.0f);
				const double r = std::sqrt(double(dx) * dx + double(dy) * dy) * cell;
				if (r >= CUTOFF) ring &= (v == 0.0f);
			}
		CHECK(sym, "phi(D) == phi(-D)");
		CHECK(sign, "phi <= 0 (bound pair)");
		CHECK(ring, "phi == 0 beyond the ring clip");

		// «φ == −∫F» against the independent trapezoid.
		bool integ = true;
		for (const double r : { 0.5, 3.0, 10.0, 40.0, 60.0, 70.0, 74.0 }) {
			const double got = pf::gravity_phi_at(r, p, EPS);
			const double ref = -trapz([&](double s) { return grav_f_windowed(s, p); },
				r, CUTOFF);
			integ &= (std::abs(got - ref) <= 1e-6 * std::abs(ref) + 1e-12);
		}
		CHECK(integ, "phi(r) == -int F (independent integration)");

		// Mirror derivative: dφ/dr == +f·T (radial force toward the source).
		bool deriv = true;
		for (const double r : { 2.0, 15.0, 50.0, 66.0, 72.0 }) {   // away from kinks
			const double h = 1e-3;
			const double d = (pf::gravity_phi_at(r + h, p, EPS)
				- pf::gravity_phi_at(r - h, p, EPS)) / (2.0 * h);
			const double f = grav_f_windowed(r, p);
			deriv &= (std::abs(d - f) <= 1e-4 * std::abs(f) + 1e-10);
		}
		CHECK(deriv, "dphi/dr == f*T (mirror)");

		// The φ builder restates the law — prove it matches the FORCE table's
		// baked magnitudes (the builders share no code by design).
		bool law = true;
		{
			const int probes[][2] = { {3, 0}, {5, 7}, {0, 12}, {15, 15}, {20, 4} };
			for (const auto& pr : probes) {
				const int dx = pr[0], dy = pr[1];
				const float2 e = force[static_cast<size_t>(dy + K) * span + (dx + K)];
				const double mag = std::sqrt(double(e.x) * e.x + double(e.y) * e.y);
				const double r = std::sqrt(double(dx) * dx + double(dy) * dy) * cell;
				const double ref = grav_f_windowed(r, p);
				law &= (std::abs(mag - ref) <= 1e-5 * std::abs(ref) + 1e-12);
			}
		}
		CHECK(law, "restated law == force-table magnitudes");

		// Far tier: profile == independent integral, plateau below the taper
		// start, zero at R_ref, and SEAM COMPLEMENTARITY — grid φ + far φ is
		// the primitive of the UNWINDOWED law (the anti-double-count proof).
		const auto prof = pf::build_gravity_phi_far_profile(
			p, EPS, R_REF, cfg::PHI_FAR_PROFILE_SAMPLES);
		const double step = R_REF / (cfg::PHI_FAR_PROFILE_SAMPLES - 1);
		CHECK(prof.back() == 0.0f, "phi_far(R_ref) == 0");
		const double t0 = CUTOFF * cfg::TAPER_START_FRACTION;
		CHECK(prof[0] == prof[static_cast<int>(t0 / step) - 1],
			"phi_far plateau below the taper start");
		bool far_ok = true, seam = true;
		for (const double r : { 10.0, 64.5, 70.0, 100.0, 500.0, 1500.0 }) {
			const double ref = -trapz([&](double s) { return grav_f_far(s, p); },
				std::max(r, t0), R_REF);
			// linear interp of the profile (the device eval)
			const double x = r / step;
			const int i = std::min(static_cast<int>(x),
				cfg::PHI_FAR_PROFILE_SAMPLES - 2);
			const double got = prof[i] + (prof[i + 1] - prof[i]) * (x - i);
			far_ok &= (std::abs(got - ref) <= 1e-4 * std::abs(ref) + 1e-9);
		}
		CHECK(far_ok, "phi_far profile == -int f*(1-T) (independent)");
		for (const double r : { 40.0, 63.75, 68.0, 74.0 }) {
			const double total = pf::gravity_phi_at(r, p, EPS)
				+ pf::gravity_phi_far_at(r, p, EPS, R_REF);
			const double ref = -trapz([&](double s) {
				return pf::gravity_force_soft(s, p, EPS); }, r, R_REF);
			seam &= (std::abs(total - ref) <= 1e-6 * std::abs(ref) + 1e-9);
		}
		CHECK(seam, "grid phi + far phi == primitive of the unwindowed law");
		all &= sym && sign && ring && integ && deriv && law && far_ok && seam;
	}

	SECTION("phi tables: coulomb");
	{
		const auto force = pf::build_coulomb_kernel_table(K, R_PAIR);
		const auto phi   = pf::build_coulomb_phi_table(K, R_PAIR);
		const int span = 2 * K + 1;
		const double cell = 75.0 / K;
		const double r0 = R_PAIR * cfg::COULOMB_SWITCH_START_FRACTION;

		CHECK(phi[static_cast<size_t>(K) * span + K] == 0.0f, "self-cell == 0");

		// Plateau: below r_switch the grid share of the FORCE is zero, but the
		// accumulated potential is a nonzero CONSTANT (the force table zeroes
		// these cells; the φ table must NOT).
		const double at_1 = pf::coulomb_phi_at(1.0, R_PAIR);
		const double at_r0 = pf::coulomb_phi_at(r0, R_PAIR);
		CHECK(at_1 > 0.0 && std::abs(at_1 - at_r0) <= 1e-9 * at_r0,
			"plateau below r_switch (constant, nonzero)");
		const float inner_cell = phi[static_cast<size_t>(K) * span + (K + 1)];
		CHECK(inner_cell > 0.0f, "inner cells carry the plateau (not zeroed)");

		// «φ == −∫F» + mirror derivative (dφ_c/dr == −f_c, repulsive).
		bool integ = true, deriv = true;
		for (const double r : { 4.0, 5.0, 5.9, 10.0, 40.0, 70.0 }) {
			const double got = pf::coulomb_phi_at(r, R_PAIR);
			const double ref = trapz([&](double s) {
				return pf::coulomb_grid_force(s, R_PAIR); }, r, CUTOFF);
			integ &= (std::abs(got - ref) <= 1e-6 * std::abs(ref) + 1e-12);
			const double h = 1e-3;
			const double d = (pf::coulomb_phi_at(r + h, R_PAIR)
				- pf::coulomb_phi_at(r - h, R_PAIR)) / (2.0 * h);
			deriv &= (std::abs(d + pf::coulomb_grid_force(r, R_PAIR))
				<= 1e-4 * pf::coulomb_grid_force(r, R_PAIR) + 1e-10);
		}
		CHECK(integ, "phi_c(r) == int f_c (independent integration)");
		CHECK(deriv, "dphi_c/dr == -f_c (mirror)");

		// Restated law == force-table magnitudes (cells beyond r_switch).
		bool law = true;
		const int probes[][2] = { {2, 0}, {3, 3}, {0, 8}, {12, 9}, {20, 20} };
		for (const auto& pr : probes) {
			const int dx = pr[0], dy = pr[1];
			const double r = std::sqrt(double(dx) * dx + double(dy) * dy) * cell;
			if (r <= r0 || r >= CUTOFF) continue;
			const float2 e = force[static_cast<size_t>(dy + K) * span + (dx + K)];
			const double mag = std::sqrt(double(e.x) * e.x + double(e.y) * e.y);
			const double ref = pf::coulomb_grid_force(r, R_PAIR);
			law &= (std::abs(mag - ref) <= 1e-5 * std::abs(ref) + 1e-12);
		}
		CHECK(law, "restated law == force-table magnitudes");

		// Pair-primitive mirror (v1.5c): the closed-form device/host
		// coulomb_pair_potential_unit vs independent integration of the
		// APPLIED pair law S(s)/max(s,cap)² — cap zone, switch zone and the
		// plain-1/s² stretch all probed.
		bool pair_prim = true;
		const double cap = cfg::MIN_COULOMB_DISTANCE;
		for (const double r : { 0.3, 1.0, 1.5, 2.5, 3.0, 3.8, 4.5, 5.5, 5.95 }) {
			const double got = pf::coulomb_pair_potential_unit(
				static_cast<float>(r), R_PAIR);
			const double ref = trapz([&](double s) {
				const double se = (s < cap) ? cap : s;
				return pf::coulomb_pair_switch(s, R_PAIR) / (se * se);
			}, r, R_PAIR);
			// Absolute slack 5e-6: near r_pair the closed form is a small
			// difference of ~10-magnitude float terms (log/rational pieces) —
			// honest to ~1 ulp of those, i.e. ~1e-6 absolute (sub-quantum in
			// energy units after the PREF·q·q scaling).
			if (std::abs(got - ref) > 1e-4 * std::abs(ref) + 5e-6) {
				std::printf("  pair primitive mismatch at r=%.3f: got %.9g ref %.9g\n",
					r, got, ref);
				pair_prim = false;
			}
		}
		CHECK(pair_prim, "pair primitive == int S/max(s,cap)^2 (independent)");
		CHECK(pf::coulomb_pair_potential_unit(R_PAIR, R_PAIR) == 0.0f
			&& pf::coulomb_pair_potential_unit(R_PAIR + 1.0f, R_PAIR) == 0.0f,
			"pair primitive == 0 at and beyond r_pair");
		all &= integ && deriv && law && pair_prim;
	}

	return all ? 0 : 1;
}

}

// ----------------------------------------------------------------------------
// v1.5b floor test (plan §C, owner requirement): the u_grav column vs the CPU
// pair IDEAL — «знать насколько грешим». Scene: gravity-enabled empty world
// (p=2, default softening), a 4×4 const-active zone, 6 Water molecules at
// CELL CENTERS (CIC drops each mass into ONE cell -> the grid self-term hits
// the zero self-cell; every molecule alone in its quarter -> quarter COM ==
// position, no lumping error on the far pairs), pairwise LJ-inert distances
// spanning both tiers. The first record with all 6 molecules measures the
// exact spawn positions (the Stage point precedes any integration of that
// update). Ideal = Σ_pairs G·m²·(φ_grid + φ_far)(r_ij) + the far self-plateau
// the lumped tier books by construction. The printed difference IS the grid
// sin (CIC + bilinear + cell-offset table + profile interp).
// ----------------------------------------------------------------------------
void run_grav_floor_scene(const double off_x, const double off_y,
	const double rel_bar, const char* label) {
	namespace pf   = particle_craft::physics_engine::fields;
	namespace fcfg = particle_craft::core::config::fields;

	constexpr int    ZONE_MIN = 20, ZONE_N = 4;
	constexpr double EDGE   = 75.0;
	constexpr int    TYPE   = 3;        // Water: single site, mass 18
	constexpr double MASS   = 18.0;
	constexpr float  G      = 1.0f;
	constexpr int    LAW_P  = 2;
	const float EPS = fcfg::GRAVITY_EPS_SOFT_DEFAULT;
	constexpr int N = 6;

	const double cellsz = EDGE / fcfg::CELLS_PER_DOMAIN_DEFAULT;   // 3.125
	const int ci[N][2] = { {12,12}, {30,14}, {70,20}, {16,60}, {60,68}, {32,32} };
	double px[N], py[N];
	for (int i = 0; i < N; ++i) {
		px[i] = ZONE_MIN * EDGE + (ci[i][0] + 0.5) * cellsz + off_x;
		py[i] = ZONE_MIN * EDGE + (ci[i][1] + 0.5) * cellsz + off_y;
	}

	if (!CHECK(load_substances_file("substances.json"), "substances loaded")) return;
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	phys.intermolecularGravity.enabled  = 1;
	phys.intermolecularGravity.initialG = G;
	phys.intermolecularGravity.epsSoft  = EPS;
	phys.intermolecularGravity.lawP     = LAW_P;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!CHECK(SimAPI_Initialize(s) != 0, "gravity world init")) return;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const double z1 = ZONE_MIN * EDGE + 0.5;
	const double z2 = (ZONE_MIN + ZONE_N) * EDGE - 0.5;
	CHECK(SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) == ZONE_N * ZONE_N,
		"const-active zone 4x4 marked");
	for (int i = 0; i < 5; ++i) SimAPI_Update();   // activation rebuild lands

	std::string meter = harness::out_path("energymeter_grav_");
	meter += label;
	meter += ".txt";
	bool ok = SimAPI_SetEnergyMeter(1, 0, meter.c_str()) == 1;
	SpawnMoleculeRequest req[N] = {};
	SpawnResult res[N] = {};
	for (int i = 0; i < N; ++i) {
		req[i] = { TYPE, px[i], py[i], 0.0f, 0.0f, 0.0f, 0.0f };
	}
	ok = ok && SimAPI_SpawnMolecules(req, N, res, 0) == N;
	for (int i = 0; ok && i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	ok = ok && SimAPI_SetEnergyMeter(0, 0, nullptr) == 1;   // flush + close
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!CHECK(ok, "metered gravity run")) return;

	MeterFileData mf;
	if (!CHECK(load_meter_file(meter, mf) && !mf.records.empty(),
		"parse gravity meter file")) return;
	const MeterRecord* w = nullptr;
	for (const MeterRecord& r : mf.records) {
		if (r.v[Col::N_MOLECULES] == N) { w = &r; break; }
	}
	if (!CHECK(w != nullptr, "record at the spawn update found")) return;
	CHECK((w->v[Col::SYS_FLAGS] & 0x4) != 0, "WFLAG_GRAVITY set");
	CHECK(w->v[Col::U_LJ] == 0, "LJ-inert placement (u_lj == 0)");

	const double r_ref = std::sqrt(2.0) * ZONE_N * EDGE;   // rect diagonal
	double ideal = 0.0;
	for (int i = 0; i < N; ++i) {
		for (int j = i + 1; j < N; ++j) {
			const double dx = px[i] - px[j], dy = py[i] - py[j];
			const double r = std::sqrt(dx * dx + dy * dy);
			ideal += G * MASS * MASS * (pf::gravity_phi_at(r, LAW_P, EPS)
				+ pf::gravity_phi_far_at(r, LAW_P, EPS, r_ref));
		}
	}
	// The far tier books the self-quarter plateau by construction (see the
	// meter_phi_far_kernel comment) — a computable constant.
	ideal += N * 0.5 * G * MASS * MASS
		* pf::gravity_phi_far_at(0.0, LAW_P, EPS, r_ref);

	// The GRID self-interaction of a CIC-spread splat (an off-centre molecule
	// occupies 4 cells; its own corners interact through the ±1-cell table
	// entries — only the exact self-cell is zero). A real discretization
	// artifact with no continuous counterpart, EXACTLY computable on the host
	// with the same table and corner weights; booked into the ideal so the
	// residual is the honest pair-level grid sin. (Cell-centred molecules:
	// one corner, weight 1, self-cell 0 -> this term vanishes.)
	static const std::vector<float> phi_tbl = pf::build_gravity_phi_table(
		fcfg::CELLS_PER_DOMAIN_DEFAULT, LAW_P, EPS);
	const int K = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	const int span = 2 * K + 1;
	double self_grid = 0.0;
	for (int i = 0; i < N; ++i) {
		const double gx = (px[i] - ZONE_MIN * EDGE) / cellsz - 0.5;
		const double gy = (py[i] - ZONE_MIN * EDGE) / cellsz - 0.5;
		const double fx = gx - std::floor(gx);
		const double fy = gy - std::floor(gy);
		const double wq[4] = { (1 - fx) * (1 - fy), fx * (1 - fy),
		                       (1 - fx) * fy, fx * fy };
		static constexpr int CX[4] = { 0, 1, 0, 1 };
		static constexpr int CY[4] = { 0, 0, 1, 1 };
		double u = 0.0;
		for (int a = 0; a < 4; ++a) {
			for (int b = 0; b < 4; ++b) {
				const int dx = CX[b] - CX[a];
				const int dy = CY[b] - CY[a];
				u += wq[a] * wq[b]
				   * phi_tbl[static_cast<size_t>(dy + K) * span + (dx + K)];
			}
		}
		self_grid += 0.5 * G * MASS * MASS * u;
	}
	ideal += self_grid;

	const double measured = w->meter(Col::U_GRAV);
	const double diff = measured - ideal;
	std::printf("  u_grav floor [%s]: measured %.6f, ideal %.6f (CIC self %.6f), "
		"diff %+.6f (%.4f%% of ideal)\n",
		label, measured, ideal, self_grid, diff,
		100.0 * std::fabs(diff) / std::fabs(ideal));
	CHECK(std::fabs(ideal) > 1.0, "scene carries a solid signal (|ideal| > 1 unit)");
	CHECK(std::fabs(diff) < rel_bar * std::fabs(ideal), "grid sin under the bar");
}

// ----------------------------------------------------------------------------
// v2 flow test: the w_thermostat column (owner scheme 2026-07-16 — the flow
// slot lives in the DOMAIN, the gate is a workspace FIELD, one inline hook at
// the rescale site). Scene: the stable mono gas cooled by a thermostat zone
// over the const-active island. The LEDGER CLOSURE is the gate: between any
// two records, Δ(E_total) must equal Δ(w_thermostat) up to the plain-scene
// conservative noise — the booking mirrors the APPLIED rescale (caps
// included), so the thermostat stops being a leak and becomes a source.
// ----------------------------------------------------------------------------
void run_thermostat_flow() {
	SECTION("w_thermostat flow (NVT cooling zone: dE_total == w_thermostat)");
	constexpr double EDGE = 75.0;
	constexpr int ZONE_MIN = 20, ZONE_N = 3;

	if (!CHECK(SimAPI_SetSubstances(GRAV_NVE_CATALOG) != 0, "mono catalog")) return;
	SimPhysicsSettings phys{};
	UniformFillStrategyParameters up{ 0, 0.85f, 2.0f, 42 };
	const auto gen = createWorldGenSettings(up);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!CHECK(SimAPI_Initialize(s) != 0, "plain world init")) return;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const double z1 = ZONE_MIN * EDGE + 0.5;
	const double z2 = (ZONE_MIN + ZONE_N) * EDGE - 0.5;
	CHECK(SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) == ZONE_N * ZONE_N,
		"const-active zone 3x3 marked");
	// EQUILIBRATE before metering: the uniform fill relaxes violently for the
	// first ~200 updates (lattice placement unwinds, kin/u_lj swing by 100k+)
	// — the leapfrog O(dt²) conservative noise scales with that violence and
	// would drown the ledger residual (diagnosed 2026-07-16: 90% of the raw
	// residual sat in the first 100 metered records of an unequilibrated run).
	for (int i = 0; i < 300; ++i) SimAPI_Update();

	const std::string meter = harness::out_path("energymeter_thermo.txt");
	bool ok = SimAPI_SetEnergyMeter(1, 0, meter.c_str()) == 1;
	for (int i = 0; ok && i < 5; ++i) SimAPI_Update();   // baseline records
	// Moderate cooling (a fraction of the thermal energy, gentle coupling):
	// the ledger gate measures the BOOKING, not the scene's own dt-noise.
	const int stamped = SimAPI_AddThermoZone(z1, z1, z2, z2,
		/*target*/1.4f, /*coupling*/0.02f, /*layer*/0);
	CHECK(stamped == ZONE_N * ZONE_N, "thermo zone stamped 3x3");
	for (int i = 0; ok && i < 600; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	ok = ok && SimAPI_SetEnergyMeter(0, 0, nullptr) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!CHECK(ok, "metered NVT run")) return;

	MeterFileData mf;
	if (!CHECK(load_meter_file(meter, mf) && mf.records.size() > 100,
		"parse thermo meter file")) return;

	// Baseline: no thermostat ran yet -> the flow column is exactly zero.
	const MeterRecord& base = mf.records.front();
	CHECK(base.v[Col::W_THERMOSTAT] == 0, "flow == 0 before the zone exists");
	CHECK((base.v[Col::SYS_FLAGS] & 0x1) == 0, "thermostat flag clear at baseline");

	// Steady state: the zone cools -> cumulative work is NEGATIVE and the
	// thermostat fingerprint bit is set.
	const MeterRecord& last = mf.records.back();
	CHECK((last.v[Col::SYS_FLAGS] & 0x1) != 0, "WFLAG_THERMOSTAT set");
	CHECK(last.meter(Col::W_THERMOSTAT) < -50.0,
		"cooling extracted a solid signal (w_thermostat < -50 units)");

	// THE LEDGER CLOSURE: over the whole run, the E_total change equals the
	// booked thermostat work up to the plain conservative noise.
	const double d_e = last.e_total() - base.e_total();
	const double d_w = last.meter(Col::W_THERMOSTAT) - base.meter(Col::W_THERMOSTAT);
	std::printf("  thermostat ledger: dE_total %+.3f vs w_thermostat %+.3f "
		"(residual %+.3f over %zu records)\n",
		d_e, d_w, d_e - d_w, mf.records.size());
	// Time profile of the residual (diagnostic): does the closure error track
	// the extraction rate (a systematic fraction of the work) or accumulate
	// at a constant rate (an unbooked scene channel)?
	for (size_t i = 0; i + 100 < mf.records.size(); i += 100) {
		const MeterRecord& a = mf.records[i];
		const MeterRecord& b = mf.records[i + 100];
		const double de = b.e_total() - a.e_total();
		const double dw = b.meter(Col::W_THERMOSTAT) - a.meter(Col::W_THERMOSTAT);
		std::printf("  seg %4zu..%4zu: dE %+10.3f  dW %+10.3f  resid %+8.3f  "
			"(kin %+.1f, ulj %+.1f)\n",
			i, i + 100, de, dw, de - dw,
			b.meter(Col::E_KIN_TRANS) - a.meter(Col::E_KIN_TRANS),
			b.meter(Col::U_LJ) - a.meter(Col::U_LJ));
	}
	CHECK(std::fabs(d_e - d_w) < 100.0,
		"ledger closes: |dE_total - w_thermostat| < 100 units");
	// And the worst WINDOWED drift of (E_total - sources) stays sane. The bar
	// is THIS scene's class, not the plain one: the gas condenses while it
	// cools (u_lj slides by ~10k per 100 updates) and the leapfrog O(dt²)
	// conservative noise scales with that churn — measured worst window ~250
	// on a healthy run; 400 = ×1.6 headroom. The strict primary gate is the
	// full-run closure above.
	CHECK(energy_drift_gate(mf.records, 200, 400.0),
		"energy_drift_gate over 200-record windows (<400, condensing-scene class)");
}

// Two floors: cell-centred placement is COMMENSURATE with the cell-offset
// table (CIC drops into single cells, pair offsets are exact table entries) —
// it proves the machinery chain exactly (tight 0.1% bar). The offset run
// measures the REAL generic-position floor (CIC spread + bilinear + off-table
// radii + the grid self-interaction of a spread splat) under the coarse bar.
void run_grav_floor() {
	SECTION("u_grav floor (grid + far vs CPU pair ideal, p=2)");
	run_grav_floor_scene(0.0, 0.0, 0.001, "centred");
	run_grav_floor_scene(1.3, 0.7, 0.10, "generic");
}

// ----------------------------------------------------------------------------
// v1.5c floor test: the u_coulomb column on a live ion scene. Ions spawn,
// warm up past the intro-λ ramp (bound dimers form), a molecule dump pins the
// exact state, ONE more update measures it (the Stage point of update N+1
// sees the end-of-N positions bit-exactly). Two references from the dump:
// - DISCRETE mirror (tight bar): pair tier = Σ λ·PREF·q_iq_j·U_unit(r) over
//   in-range pairs, grid tier = q_iq_j·Σ_ab w_a·w_b·φc_tbl[Δ_ab] (bilinear
//   sample weights == CIC weights -> the convolve+sample chain reduces to the
//   cross-CIC table sum) + the CIC self-terms — proves the kernels compute
//   exactly what they are designed to compute;
// - CONTINUOUS ideal (printed + sanity bar): PREF·qq·U_unit(r) + qq·φ_c(r)
//   per pair. The dominant gap is FUNDAMENTAL: the grid share of a sub-cell
//   pair should be the plateau constant φ_c(r<r_switch), but a discrete grid
//   books the cross-CIC mixture (the Δ=0 self-cell is ZERO) — a bound dimer
//   under-books up to the plateau; the printed number IS that floor.
// ----------------------------------------------------------------------------
void run_coulomb_floor() {
	SECTION("u_coulomb floor (pair + grid vs discrete mirror + CPU ideal)");
	namespace pf   = particle_craft::physics_engine::fields;
	namespace fcfg = particle_craft::core::config::fields;

	constexpr int    ZONE_MIN = 20, ZONE_N = 3;
	constexpr double EDGE   = 75.0;
	constexpr float  R_PAIR = fcfg::COULOMB_R_PAIR_DEFAULT;
	constexpr int    N      = 8;
	constexpr int    WARMUP = 60;   // intro-λ ramp (33 ticks) fully behind

	if (!CHECK(SimAPI_SetSubstances(ION_CATALOG) != 0, "charged catalog")) return;
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	phys.coulomb.enabled = 1;
	phys.coulomb.rPair   = R_PAIR;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!CHECK(SimAPI_Initialize(s) != 0, "coulomb world init")) return;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const double z1 = ZONE_MIN * EDGE + 0.5;
	const double z2 = (ZONE_MIN + ZONE_N) * EDGE - 0.5;
	CHECK(SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) == ZONE_N * ZONE_N,
		"const-active zone 3x3 marked");
	for (int i = 0; i < 5; ++i) SimAPI_Update();

	// Two dimers at r = 5 (the coulomb phase-3 proven-stable spawn: they
	// settle around the LJ+Coulomb equilibrium ~3.4 Å) + grid-range singles;
	// everything deep inside the zone, clear of the 37.5-unit frozen skin.
	const double sx[N] = { 1600.0, 1605.0, 1650.0, 1650.0, 1560.0, 1680.0, 1550.0, 1620.0 };
	const double sy[N] = { 1575.0, 1575.0, 1650.0, 1655.0, 1620.0, 1565.0, 1560.0, 1685.0 };
	const int    st[N] = { 0, 1, 0, 1, 0, 1, 0, 1 };

	const std::string meter = harness::out_path("energymeter_coulomb.txt");
	bool ok = SimAPI_SetEnergyMeter(1, 0, meter.c_str()) == 1;
	SpawnMoleculeRequest req[N] = {};
	SpawnResult res[N] = {};
	for (int i = 0; i < N; ++i) {
		req[i] = { st[i], sx[i], sy[i], 0.0f, 0.0f, 0.0f, 0.0f };
	}
	ok = ok && SimAPI_SpawnMolecules(req, N, res, 0) == N;
	for (int i = 0; ok && i < WARMUP; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	const std::string dump = harness::out_path("energymeter_coulomb_state.bin");
	ok = ok && SimAPI_DebugDumpMolecules(dump.c_str()) == 1;
	SimAPI_Update();   // this update's record measures the dumped state
	cudaDeviceSynchronize();
	ok = ok && SimAPI_SetEnergyMeter(0, 0, nullptr) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!CHECK(ok, "metered coulomb run")) return;

	LmolDump state;
	if (!CHECK(load_lmol_dump(dump.c_str(), state), "load state dump")) return;
	struct Ion { double x, y, q; };
	std::vector<Ion> ions;
	for (const auto& d : state.domains) {
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const double q = (d.type[i] == 0) ? 1.0 : ((d.type[i] == 1) ? -1.0 : 0.0);
			ions.push_back({ d.offset.x * EDGE + d.pos[i].x,
			                 d.offset.y * EDGE + d.pos[i].y, q });
		}
	}
	std::printf("  dump: %zu molecules across %zu domains\n",
		ions.size(), state.domains.size());
	if (!CHECK(static_cast<int>(ions.size()) == N, "all 8 ions present")) return;

	MeterFileData mf;
	if (!CHECK(load_meter_file(meter, mf) && !mf.records.empty(),
		"parse coulomb meter file")) return;
	const MeterRecord& w = mf.records.back();
	CHECK(w.v[Col::N_MOLECULES] == N, "last record sees 8 ions");
	CHECK((w.v[Col::SYS_FLAGS] & 0x8) != 0, "WFLAG_COULOMB set");
	// WFLAG_LAMBDA_RAMP is a one-way MAY-exist latch (any spawn sets it for
	// the instance lifetime) — expected SET here. Actual λ maturity is proven
	// by the discrete mirror below: its pair terms assume λ == 1.
	CHECK((w.v[Col::SYS_FLAGS] & 0x200) != 0, "lambda MAY-latch set (spawn happened)");
	CHECK(w.v[Col::U_COULOMB] != 0, "u_coulomb column live");

	// CIC corner weights of a world position on the zone grid.
	const double cellsz = EDGE / fcfg::CELLS_PER_DOMAIN_DEFAULT;
	const int K = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	const int span = 2 * K + 1;
	static const std::vector<float> phic_tbl = pf::build_coulomb_phi_table(
		fcfg::CELLS_PER_DOMAIN_DEFAULT, R_PAIR);
	struct Cic { int cx, cy; double w[4]; };
	auto cic_of = [&](const Ion& ion) {
		const double gx = (ion.x - ZONE_MIN * EDGE) / cellsz - 0.5;
		const double gy = (ion.y - ZONE_MIN * EDGE) / cellsz - 0.5;
		Cic c;
		c.cx = static_cast<int>(std::floor(gx));
		c.cy = static_cast<int>(std::floor(gy));
		const double fx = gx - c.cx, fy = gy - c.cy;
		c.w[0] = (1 - fx) * (1 - fy); c.w[1] = fx * (1 - fy);
		c.w[2] = (1 - fx) * fy;       c.w[3] = fx * fy;
		return c;
	};
	static constexpr int CDX[4] = { 0, 1, 0, 1 };
	static constexpr int CDY[4] = { 0, 0, 1, 1 };
	auto cross_cic = [&](const Cic& a, const Cic& b) {
		double u = 0.0;
		for (int i = 0; i < 4; ++i) {
			for (int j = 0; j < 4; ++j) {
				const int dx = (b.cx + CDX[j]) - (a.cx + CDX[i]);
				const int dy = (b.cy + CDY[j]) - (a.cy + CDY[i]);
				if (dx < -K || dx > K || dy < -K || dy > K) continue;
				u += a.w[i] * b.w[j]
				   * phic_tbl[static_cast<size_t>(dy + K) * span + (dx + K)];
			}
		}
		return u;
	};

	const double PREF = fcfg::COULOMB_PREFACTOR;
	double mirror = 0.0, ideal = 0.0, scale = 0.0;
	std::vector<Cic> cic(ions.size());
	for (size_t i = 0; i < ions.size(); ++i) cic[i] = cic_of(ions[i]);
	for (size_t i = 0; i < ions.size(); ++i) {
		// CIC self-term (both references book it — the splat is spread).
		const double u_self = 0.5 * ions[i].q * ions[i].q
			* cross_cic(cic[i], cic[i]);
		mirror += u_self;
		ideal  += u_self;
		scale  += std::fabs(u_self);
		for (size_t j = i + 1; j < ions.size(); ++j) {
			const double dx = ions[i].x - ions[j].x;
			const double dy = ions[i].y - ions[j].y;
			const double r = std::sqrt(dx * dx + dy * dy);
			const double qq = ions[i].q * ions[j].q;
			const double u_pair = PREF * qq
				* pf::coulomb_pair_potential_unit(static_cast<float>(r), R_PAIR);
			mirror += u_pair + qq * cross_cic(cic[i], cic[j]);
			ideal  += u_pair + qq * pf::coulomb_phi_at(r, R_PAIR);
			scale  += std::fabs(u_pair) + std::fabs(qq * pf::coulomb_phi_at(r, R_PAIR));
		}
	}

	const double measured = w.meter(Col::U_COULOMB);
	std::printf("  u_coulomb: measured %.6f | discrete mirror %.6f (diff %+.6f, %.4f%% of scale %.1f)\n",
		measured, mirror, measured - mirror,
		100.0 * std::fabs(measured - mirror) / scale, scale);
	std::printf("  u_coulomb floor vs continuous ideal %.6f: diff %+.6f (%.2f%% of scale; "
		"dominant term = the sub-cell plateau gap of bound pairs)\n",
		ideal, measured - ideal, 100.0 * std::fabs(measured - ideal) / scale);
	CHECK(scale > 10.0, "scene carries a solid signal");
	CHECK(std::fabs(measured - mirror) < 0.005 * scale,
		"discrete mirror exact (machinery chain, 0.5% of scale)");
	CHECK(std::fabs(measured - ideal) < 0.50 * scale,
		"continuous floor within the sanity band (printed above)");
}

// The same run WITHOUT the meter — the invisibility reference.
bool run_plain(const char* dump_path) {
	if (!SetupDeterminismScene()) return false;
	if (SimAPI_DebugSeedEInt(0, E_INT_SALT) <= 0) { SimAPI_Shutdown(); return false; }
	for (int i = 0; i < METER_UPDATES; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	const bool ok = SimAPI_DebugDumpMolecules(dump_path) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	return ok;
}

}

int RunEnergymeterTest() {
	std::printf("\n=== Energymeter smoke (design 10.1: M/P columns, flow, balance sanity) ===\n");

	// v1.5a host unit: the φ tables are the exact primitives of the force
	// tables (no GPU, no world — pure builder math). Failures are recorded in
	// the shared summary; the GPU sections below run regardless.
	phi_unit::run();

	const std::string dump_plain = harness::out_path("energymeter_plain.bin");
	const std::string dump_meter = harness::out_path("energymeter_metered.bin");
	const std::string meter_a = harness::out_path("energymeter_a.txt");
	const std::string meter_b = harness::out_path("energymeter_b.txt");

	SECTION("run A: metered (stride=1, front)");
	REQUIRE(run_metered(meter_a, dump_meter.c_str()), "metered run A");

	SECTION("observer invisible (plain vs metered trajectories)");
	REQUIRE(run_plain(dump_plain.c_str()), "plain reference run");
	{
		LmolDump a, b;
		REQUIRE(load_lmol_dump(dump_plain.c_str(), a), "load plain dump");
		REQUIRE(load_lmol_dump(dump_meter.c_str(), b), "load metered dump");
		const LmolCompareStats st = compare_lmol_dumps(a, b);
		CHECK(st.bit_exact(), "trajectory bit-exact with the meter enabled");
	}

	SECTION("file contract (header + W records: M/P columns + context)");
	MeterFileData mf;
	{
		REQUIRE(load_meter_file(meter_a, mf), "parse meter file A");
		CHECK(mf.header.size() == 2, "two header lines");
		CHECK(!mf.header.empty() &&
			mf.header[0].find("schema=2") != std::string::npos,
			"header carries schema=2 (Ф′: += u_fade_shortfall)");
		CHECK(mf.other.empty(), "no unexpected lines (overflow/decode markers)");
		CHECK(static_cast<int>(mf.records.size()) == METER_UPDATES,
			"one W record per update at stride=1");
		bool updates_ok = true, layer_ok = true, context_ok = true;
		bool kin_ok = true, rot_ok = true, uext_ok = true, tail_zero_ok = true;
		long long prev_update = -1;
		for (const MeterRecord& w : mf.records) {
			updates_ok &= (w.v[Col::UPDATE] > prev_update);
			prev_update = w.v[Col::UPDATE];
			layer_ok   &= (w.v[Col::LAYER] == 0);
			// context: sys_flags==0 (plain), stride==1, layers mask==1 (front),
			// n_domains>0, zone rect 4x4 (the determinism scene zone).
			context_ok &= (w.v[Col::SYS_FLAGS] == 0) && (w.v[Col::STRIDE] == 1)
			           && (w.v[Col::LAYERS] == 1) && (w.v[Col::N_DOMAINS] > 0)
			           && (w.v[Col::ZONE_X1] - w.v[Col::ZONE_X0] == 3)
			           && (w.v[Col::ZONE_Y1] - w.v[Col::ZONE_Y0] == 3);
			kin_ok     &= (w.v[Col::E_KIN_TRANS] > 0);   // thermal fill
			rot_ok     &= (w.v[Col::E_KIN_ROT] >= 0);    // torque paths live
			uext_ok    &= (w.v[Col::U_EXT] == 0);        // g == 0
			kin_ok     &= (w.v[Col::U_LJ] != 0);         // P-pass live (dense scene)
			// e_chem == 0 (no declared formation energies in the plain scene);
			// u_grav/u_coulomb + v2 slots stay zero (v1.5/v2); no clips.
			tail_zero_ok &= (w.v[Col::E_CHEM] == 0)
			             && (w.v[Col::U_GRAV] == 0) && (w.v[Col::U_COULOMB] == 0)
			             && (w.v[Col::N_EVENTS] == 0)
			             && (w.v[Col::SATURATIONS] == 0)
			             && (w.v[Col::W_THERMOSTAT] == 0) && (w.v[Col::W_FORCEHAND] == 0)
			             && (w.v[Col::W_MECH] == 0) && (w.v[Col::DE_TUNNEL] == 0)
			             && (w.v[Col::U_FADE_SHORTFALL] == 0);
		}
		CHECK(updates_ok, "update column strictly increasing");
		CHECK(layer_ok, "layer column == 0 (front only)");
		CHECK(context_ok, "context fields (flags/stride/layers/domains/zone)");
		CHECK(kin_ok, "e_kin_trans > 0 and u_lj != 0 (M/P passes live)");
		CHECK(rot_ok, "e_kin_rot >= 0");
		CHECK(uext_ok, "u_ext == 0 with no directed gravity");
		CHECK(tail_zero_ok, "v1.5/v2/flow columns zero in the plain scene");
	}

	SECTION("e_buf exact vs the CPU sum from the dump (integer cross-check)");
	{
		// e_int has NO writers in the plain pipeline -> the seeded column is
		// static: every W record's e_buf equals the dump's exact integer sum
		// (native 2^-7 quanta on both sides), and n_molecules matches.
		LmolDump d;
		REQUIRE(load_lmol_dump(dump_meter.c_str(), d), "load metered dump");
		long long cpu_e_buf = 0;
		for (const auto& dom : d.domains) {
			for (const uint32_t e : dom.e_int) cpu_e_buf += e;
		}
		const long long n_total = static_cast<long long>(d.total_molecules());
		CHECK(cpu_e_buf > 0, "seeded e_int sum nonzero");
		bool ebuf_ok = true, nmol_ok = true;
		for (const MeterRecord& w : mf.records) {
			ebuf_ok &= (w.v[Col::E_BUF] == cpu_e_buf);
			nmol_ok &= (w.v[Col::N_MOLECULES] == n_total);
		}
		CHECK(ebuf_ok, "e_buf column == CPU integer sum (exact, every record)");
		CHECK(nmol_ok, "n_molecules == dump molecule count");
	}

	SECTION("balance sanity (coarse energy_drift_gate on the plain NVE window)");
	{
		// Sanity, NOT the calibrated drift gate (that is the nightly NVE run,
		// step 6): over the 20-update window the source-corrected stock drift
		// must stay within a coarse relative bar.
		const double e0 = std::fabs(mf.records.front().e_total());
		const double tolerance = 0.02 * ((e0 > 100.0) ? e0 : 100.0);
		std::printf("  E_total(0) = %.3f, sanity tolerance = %.3f\n",
			mf.records.front().e_total(), tolerance);
		CHECK(energy_drift_gate(mf.records, METER_UPDATES, tolerance),
			"coarse drift gate over the smoke window");
	}

	SECTION("byte-identical files across two identical runs");
	REQUIRE(run_metered(meter_b, nullptr), "metered run B");
	CHECK(files_byte_identical(meter_a, meter_b), "meter files byte-identical");

	SECTION("u_lj analytic micro-scene (two molecules at the LJ minimum)");
	{
		// One single-site type (sigma 3, eps 40), EMPTY worldgen, a static pair
		// at r = 2^(1/6)*sigma inside the const-active zone. At the minimum
		// U = -eps exactly and dU/dr = 0, so the int8 sigma quantization only
		// shifts U upward second-order — a tight analytic band is valid.
		// Expected (truncated-SHIFTED book, design §4.1):
		//   u = -eps - 4*eps*(s12c - s6c) = -40 + 0.6527 = -39.35 (lambda = 1
		//   after the warmup matures the spawn intro-lambda ramp).
		static const char* METER_SUBSTANCES = R"json({
		  "version": 5,
		  "atoms": [ { "name": "MeterCore", "mass": 12.0, "sigma": 3.0,
		               "epsilon": 40.0, "color": "FF8800", "size": 3.0 } ],
		  "molecules": [ { "name": "MeterMono", "momentOfInertia": 0.0,
		                   "bondable": false, "c": 1,
		                   "color": "FF8800", "size": 3.0,
		                   "sites": [ { "atom": "MeterCore", "x": 0.0, "y": 0.0 } ] } ]
		})json";
		REQUIRE(SimAPI_SetSubstances(METER_SUBSTANCES) == 1, "micro SetSubstances");
		SimPhysicsSettings phys{}; phys.gravity = 0.0f;
		EmptyStrategyParameters ep{};
		const auto gen = createWorldGenSettings(ep);
		SimSettings s{ phys, gen, { 0, 1, 8192 } };
		REQUIRE(SimAPI_Initialize(s) == 1, "micro Initialize");
		SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
		REQUIRE(activate_zone_no_tick(20, 4, 36 + 16), "micro zone activation");

		const double r_min = 3.0 * std::pow(2.0, 1.0 / 6.0);
		const double cx = 21.5 * 75.0, cy = 21.5 * 75.0;   // deep inside the zone
		SpawnMoleculeRequest reqs[2] = {};
		SpawnResult results[2] = {};
		reqs[0] = { 0, cx - r_min * 0.5, cy, 0.0f, 0.0f, 0.0f, 0.0f };
		reqs[1] = { 0, cx + r_min * 0.5, cy, 0.0f, 0.0f, 0.0f, 0.0f };
		REQUIRE(SimAPI_SpawnMolecules(reqs, 2, results, 0) == 2, "micro spawn pair");

		// Warmup: the intro-lambda ramp matures (>= 33 lambda ticks); the pair
		// sits at the force minimum -> the scene is (near-)static.
		for (int i = 0; i < 60; ++i) SimAPI_Update();
		const std::string micro = harness::out_path("energymeter_micro.txt");
		REQUIRE(SimAPI_SetEnergyMeter(1, 0, micro.c_str()) == 1, "micro meter on");
		for (int i = 0; i < 3; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		REQUIRE(SimAPI_SetEnergyMeter(0, 0, nullptr) == 1, "micro meter off");
		cudaDeviceSynchronize();
		SimAPI_Shutdown();

		MeterFileData micro_mf;
		REQUIRE(load_meter_file(micro, micro_mf), "parse micro meter file");
		REQUIRE(micro_mf.records.size() == 3, "3 micro W records");
		const double s6c = std::pow(2.5, -6.0), s12c = s6c * s6c;
		const double expected = -40.0 - 4.0 * 40.0 * (s12c - s6c);   // -39.347
		bool nmol_ok = true, band_ok = true, stable_ok = true, sat_ok = true;
		bool ramp_bit_ok = true;
		const double u0 = micro_mf.records[0].meter(Col::U_LJ);
		for (const MeterRecord& w : micro_mf.records) {
			nmol_ok  &= (w.v[Col::N_MOLECULES] == 2);
			const double u = w.meter(Col::U_LJ);
			band_ok  &= (u > expected - 0.8) && (u < expected + 0.8);
			stable_ok &= (std::fabs(u - u0) < 0.01);
			sat_ok   &= (w.v[Col::SATURATIONS] == 0);
			// The spawn ignited the λ-ramp latch — the fingerprint must say
			// so (records may drift for maturation reasons alone).
			ramp_bit_ok &= ((w.v[Col::SYS_FLAGS] & (1 << 9)) != 0);
		}
		std::printf("  micro u_lj = %.4f (expected %.3f +- 0.8)\n", u0, expected);
		CHECK(nmol_ok, "micro n_molecules == 2");
		CHECK(band_ok, "u_lj within the analytic band of the shifted book");
		CHECK(stable_ok, "u_lj stable across static-scene records");
		CHECK(sat_ok, "no clipped pairs");
		CHECK(ramp_bit_ok, "sys_flags carry the lambda-ramp bit after a spawn");
	}

	SECTION("stock chemistry (E1 fusion scene: e_chem + R_composition)");
	{
		// One fusion rule A+B -> C with deltaE = 5 (declared as A's formation
		// energy), E1 energy mode. Reaction energy is STATE: e_chem reads
		// 16*5 = 80 units EXACTLY before the fusions and 0 after; the E_total
		// jump across the reaction window is the R_COMPOSITION residual — the
		// pairs' LJ potential (~ -39.35 each) vanishing at the composition
		// change (design §6) — here measured for the first time.
		static const char* FLOW_SUBSTANCES = R"json({
		  "version": 5,
		  "atoms": [
		    { "name": "FlowA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0 },
		    { "name": "FlowB", "mass": 20.0, "sigma": 3.0, "epsilon": 40.0, "color": "00FF00", "size": 3.0 },
		    { "name": "FlowC", "mass": 30.0, "sigma": 3.4, "epsilon": 40.0, "color": "0000FF", "size": 3.4 }
		  ],
		  "molecules": [
		    { "name": "A", "momentOfInertia": 0.0, "chemicalEnergy": 5.0, "bondable": false, "c": 0.5, "color": "FF0000", "size": 3.0,
		      "sites": [ { "atom": "FlowA", "x": 0.0, "y": 0.0 } ] },
		    { "name": "B", "momentOfInertia": 0.0, "bondable": false, "c": 0.5, "color": "00FF00", "size": 3.0,
		      "sites": [ { "atom": "FlowB", "x": 0.0, "y": 0.0 } ] },
		    { "name": "C", "momentOfInertia": 0.0, "bondable": false, "c": 0.5, "color": "0000FF", "size": 3.4,
		      "sites": [ { "atom": "FlowC", "x": 0.0, "y": 0.0 } ] }
		  ]
		})json";
		static const char* FLOW_RULES = R"json({
		  "version": 1,
		  "reactions": [
		    { "name": "make-c", "fusion": { "a": "A", "b": "B", "products": ["C"] },
		      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0,
		      "deltaE": 5.0 }
		  ]
		})json";
		constexpr double DELTA_E = 5.0;
		const long long e_chem_full =
			static_cast<long long>(16.0 * DELTA_E * 16777216.0 + 0.5);   // 80·2^24

		REQUIRE(SimAPI_SetSubstances(FLOW_SUBSTANCES) == 1, "flow SetSubstances");
		REQUIRE(SimAPI_SetReactions(FLOW_RULES) == 1, "flow SetReactions");
		SimPhysicsSettings phys{};
		phys.energy.enabled = 1;          // E1 mode: de_rules is a real source
		                                  // (c = 0.5 rides the FLOW catalog, v3)
		phys.energy.exchangeBeta = 0.5f;  // validator: beta in (0, 1]
		EmptyStrategyParameters ep{};
		const auto gen = createWorldGenSettings(ep);
		SimSettings s{ phys, gen, { 0, 1, 8192 } };
		REQUIRE(SimAPI_Initialize(s) == 1, "flow Initialize");
		SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
		REQUIRE(activate_zone_no_tick(20, 4, 36 + 16), "flow zone activation");

		// 16 A+B pairs at the LJ minimum (r = 2^(1/6)*3 = 3.37 — a BOUND pair,
		// inside reactionRadius 4) on a coarse grid deep inside the zone.
		// Spawned molecules are IMMATURE (intro-lambda) and immature molecules
		// do not react — the pairs sit at the minimum until the ramp matures
		// (~35 updates), then fuse; the meter runs from update 0, so the flow
		// counters see every commit.
		std::vector<SpawnMoleculeRequest> reqs;
		std::vector<SpawnResult> results(32);
		for (int p = 0; p < 16; ++p) {
			const double px = 21.0 * 75.0 + 10.0 + (p % 4) * 14.0;
			const double py = 21.0 * 75.0 + 10.0 + (p / 4) * 14.0;
			reqs.push_back({ 0, px - 1.685, py, 0.0f, 0.0f, 0.0f, 0.0f });   // A
			reqs.push_back({ 1, px + 1.685, py, 0.0f, 0.0f, 0.0f, 0.0f });   // B
		}
		REQUIRE(SimAPI_SpawnMolecules(reqs.data(), 32, results.data(), 0) == 32,
			"flow spawn 16 pairs");

		const std::string flow = harness::out_path("energymeter_flow.txt");
		REQUIRE(SimAPI_SetEnergyMeter(1, 0, flow.c_str()) == 1, "flow meter on");
		for (int i = 0; i < 60; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		int committed = 0, dropped = 0;
		REQUIRE(SimAPI_DebugGetCollisionCounters(&committed, &dropped) == 1,
			"flow collision counters");
		REQUIRE(SimAPI_SetEnergyMeter(0, 0, nullptr) == 1, "flow meter off");
		cudaDeviceSynchronize();
		SimAPI_Shutdown();

		MeterFileData flow_mf;
		REQUIRE(load_meter_file(flow, flow_mf), "parse flow meter file");
		REQUIRE(flow_mf.records.size() == 60, "60 flow W records");
		bool chem_monotone_ok = true, flags_ok = true, v2_zero_ok = true;
		long long prev_chem = flow_mf.records.front().v[Col::E_CHEM];
		for (const MeterRecord& w : flow_mf.records) {
			chem_monotone_ok &= (w.v[Col::E_CHEM] <= prev_chem);   // fusions only release
			prev_chem = w.v[Col::E_CHEM];
			flags_ok    &= ((w.v[Col::SYS_FLAGS] & (1 << 4)) != 0)
			            && ((w.v[Col::SYS_FLAGS] & (1 << 5)) != 0)
			            && ((w.v[Col::SYS_FLAGS] & (1 << 6)) != 0);
			v2_zero_ok  &= (w.v[Col::N_EVENTS] == 0);   // v2 slot until the flows land
		}
		const MeterRecord& first = flow_mf.records.front();
		const MeterRecord& last = flow_mf.records.back();
		// R_composition must be read ACROSS THE REACTION MOMENT (the e_chem
		// drop), not first-to-last: the intro-λ ramp is a designed
		// non-conservative mechanism — while λ matures, the pair potential
		// deepens "for free" (u_lj slides 0 -> -629.6), and the fusion then
		// returns exactly that depth. First-to-last nets to ~0; the adjacent
		// records around the composition change isolate the §6 residual:
		// 16 pairs at the LJ minimum vanish at -39.35 each.
		int i_pre = -1;
		for (size_t i = 0; i + 1 < flow_mf.records.size(); ++i) {
			if (flow_mf.records[i].v[Col::E_CHEM] == e_chem_full
				&& flow_mf.records[i + 1].v[Col::E_CHEM] == 0) {
				i_pre = static_cast<int>(i);
				break;
			}
		}
		REQUIRE(i_pre >= 0, "one-step e_chem drop found (all fusions in one update)");
		const double r_comp_expected = 16.0 * 39.347;
		const double e_total_jump = flow_mf.records[i_pre + 1].e_total()
		                          - flow_mf.records[i_pre].e_total();
		std::printf("  stock chemistry: committed=%d, e_chem %lld -> %lld quanta,"
			" R_comp jump %.3f at update %lld (expected %.1f);"
			" first-to-last net %.3f (lambda-ramp compensated)\n",
			committed, first.v[Col::E_CHEM], last.v[Col::E_CHEM],
			e_total_jump, flow_mf.records[i_pre].v[Col::UPDATE], r_comp_expected,
			last.e_total() - first.e_total());
		CHECK(committed == 16, "all 16 pairs fused (collision counter)");
		CHECK(dropped == 0, "no capacity drops");
		CHECK(first.v[Col::E_CHEM] == e_chem_full,
			"e_chem before fusions == 16 x deltaE EXACTLY (80 * 2^24 quanta)");
		CHECK(last.v[Col::E_CHEM] == 0, "e_chem after fusions == 0 (products carry none)");
		CHECK(chem_monotone_ok, "e_chem non-increasing (fusions only)");
		CHECK(std::fabs(last.e_buf_units() - 16.0 * DELTA_E) < 1.0,
			"released deltaE banked into the buffers (E1 pool)");
		CHECK(std::fabs(e_total_jump - r_comp_expected) < 10.0,
			"E_total jump == R_composition (the vanished pair potential)");
		CHECK(flags_ok, "sys_flags carry reactions/E1/exchange bits");
		CHECK(v2_zero_ok, "n_events stays a zeroed v2 slot");
	}

	// v1.5b/c: the field-potential columns against their references.
	run_grav_floor();
	run_coulomb_floor();

	// v2: the thermostat-work flow (ledger closure on an NVT cooling zone).
	run_thermostat_flow();

	return harness::summary();
}

namespace {

// v1.5d field NVE scenes. Both are const-active-island gases (frozen-skin
// walls); the meter goes on AFTER a warmup so the measured window starts
// past the intro-λ ramp and the initial relaxation.
//
// SCENE-CLASS LESSON (calibration forensics, 2026-07-16): the first attempt
// filled with substances.json type 1 at 0.5/1.0 — the G=0 CONTROL heated
// +222k units / 2000 updates with the field module fully dormant. That gas
// condenses below its boiling point and the dense LJ clusters are
// dt-unstable — a scene sin, not a meter one. The gate scenes below build on
// the determinism-catalog physics (ε=40/σ=3 at 0.85/2.0 — the v1-proven
// stable base), single-site mono so the mass column is clean.

// Self-gravitating LJ gas on the stable base. `g == 0` = the control
// (gravity dormant, zero field launches — isolates the LJ-scene baseline).
bool setup_grav_nve(const float g) {
	if (SimAPI_SetSubstances(GRAV_NVE_CATALOG) == 0) return false;
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis =
		particle_craft::core::config::fields::CELLS_PER_DOMAIN_DEFAULT;
	phys.intermolecularGravity.enabled  = 1;
	phys.intermolecularGravity.initialG = g;
	phys.intermolecularGravity.epsSoft  =
		particle_craft::core::config::fields::GRAVITY_EPS_SOFT_DEFAULT;
	phys.intermolecularGravity.lawP     = 2;
	UniformFillStrategyParameters up{ 0, 0.85f, 2.0f, 42 };
	const auto gen = createWorldGenSettings(up);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) return false;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const double z1 = 20 * 75.0 + 0.5, z2 = 23 * 75.0 - 0.5;
	if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != 9) {
		SimAPI_Shutdown();
		return false;
	}
	for (int i = 0; i < 10; ++i) SimAPI_Update();
	return true;
}

// Gentle mixed ion gas: |q| = 0.3 keeps the Coulomb pair well (~PREF·q² ≈ 90
// × U_unit) comparable to the ε=60 LJ well — bound pairs stay dt-stable while
// still exercising the pair tier, the grid tier and the plateau-step noise
// class (close pairs crossing cells).
static const char* ION_NVE_CATALOG = R"json({
  "version": 5,
  "atoms": [
    { "name": "IonCore", "mass": 20.0, "sigma": 3.0, "epsilon": 60.0, "color": "FFFFFF", "size": 3.0 }
  ],
  "molecules": [
    { "name": "CatIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ],
      "charges": [ { "q": 0.3, "x": 0.0, "y": 0.0 } ] },
    { "name": "AnIon", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "0000FF", "size": 3.0,
      "sites": [ { "atom": "IonCore", "x": 0.0, "y": 0.0 } ],
      "charges": [ { "q": -0.3, "x": 0.0, "y": 0.0 } ] }
  ]
})json";

// Mixed ion gas (salt): alternating ± on a 6 Å grid in the zone center —
// binding, crystallization, close pairs crossing cells = the plateau-step
// noise class the coulomb gate must cover.
bool setup_coulomb_nve() {
	namespace fcfg = particle_craft::core::config::fields;
	if (SimAPI_SetSubstances(ION_NVE_CATALOG) == 0) return false;
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	phys.coulomb.enabled = 1;
	phys.coulomb.rPair   = fcfg::COULOMB_R_PAIR_DEFAULT;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (!SimAPI_Initialize(s)) return false;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const double z1 = 20 * 75.0 + 0.5, z2 = 23 * 75.0 - 0.5;
	if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != 9) {
		SimAPI_Shutdown();
		return false;
	}
	for (int i = 0; i < 5; ++i) SimAPI_Update();
	// 15x15 alternating grid, 6 Å spacing, centered in the 3x3 zone.
	constexpr int SIDE = 15;
	std::vector<SpawnMoleculeRequest> req;
	req.reserve(SIDE * SIDE);
	const double base = 20 * 75.0 + (225.0 - (SIDE - 1) * 6.0) * 0.5;
	for (int iy = 0; iy < SIDE; ++iy) {
		for (int ix = 0; ix < SIDE; ++ix) {
			req.push_back({ (ix + iy) & 1, base + ix * 6.0, base + iy * 6.0,
			                0.0f, 0.0f, 0.0f, 0.0f });
		}
	}
	std::vector<SpawnResult> res(req.size());
	if (SimAPI_SpawnMolecules(req.data(), static_cast<int>(req.size()),
		res.data(), 0) != static_cast<int>(req.size())) {
		SimAPI_Shutdown();
		return false;
	}
	return true;
}

}

int RunEnergymeterNve(int updates, const char* scene) {
	// The NVE calibration/nightly driver (design §10.2): a scene metered at
	// stride 1 for `updates`, decoded into a CSV of E_total(t) + components
	// (raw arrays always persisted — owner rule). The verdict stays with the
	// consumer: this mode only produces the data.
	std::printf("\n=== Energymeter NVE run (updates=%d, scene=%s) ===\n",
		updates, scene);
	const bool plain = std::strcmp(scene, "plain") == 0;
	const std::string suffix = plain ? "" : (std::string("_") + scene);
	const std::string meter = harness::out_path("energymeter_nve" + suffix + ".txt");

	int warmup = 0;
	bool ok;
	if (plain) {
		ok = SetupDeterminismScene();
	} else if (std::strcmp(scene, "grav") == 0) {
		ok = setup_grav_nve(0.02f);
		warmup = 100;   // initial relaxation of the fill under G
	} else if (std::strcmp(scene, "grav0") == 0) {
		// Control: same fill, gravity DORMANT (G = 0 -> zero field launches)
		// — the LJ-scene drift baseline the grav gate subtracts.
		ok = setup_grav_nve(0.0f);
		warmup = 100;
	} else if (std::strcmp(scene, "coulomb") == 0) {
		ok = setup_coulomb_nve();
		warmup = 100;   // intro-λ ramp (33) + salt-lattice relaxation
	} else {
		std::fprintf(stderr, "energymeter nve: unknown scene '%s'\n", scene);
		return 2;
	}
	if (!ok) return 2;
	for (int i = 0; i < warmup; ++i) SimAPI_Update();
	if (SimAPI_SetEnergyMeter(1, 0, meter.c_str()) != 1) { SimAPI_Shutdown(); return 2; }
	for (int i = 0; i < updates; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	SimAPI_SetEnergyMeter(0, 0, nullptr);
	cudaDeviceSynchronize();
	SimAPI_Shutdown();

	MeterFileData mf;
	if (!load_meter_file(meter, mf) || mf.records.empty()) {
		std::fprintf(stderr, "energymeter nve: no records\n");
		return 2;
	}
	const std::string csv_path = harness::out_path("energymeter_nve" + suffix + ".csv");
	std::ofstream csv(csv_path, std::ios::binary);
	csv << "update,e_total,e_kin_trans,e_kin_rot,e_buf,u_ext,u_lj,"
	       "u_grav,u_coulomb,n_molecules,saturations\n";
	for (const MeterRecord& w : mf.records) {
		char line[320];
		std::snprintf(line, sizeof(line),
			"%lld,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%lld,%lld\n",
			w.v[Col::UPDATE], w.e_total(),
			w.meter(Col::E_KIN_TRANS), w.meter(Col::E_KIN_ROT),
			w.e_buf_units(), w.meter(Col::U_EXT), w.meter(Col::U_LJ),
			w.meter(Col::U_GRAV), w.meter(Col::U_COULOMB),
			w.v[Col::N_MOLECULES], w.v[Col::SATURATIONS]);
		csv << line;
	}
	const double e0 = mf.records.front().e_total();
	const double e1 = mf.records.back().e_total();
	double worst = 0.0;
	for (const MeterRecord& w : mf.records) {
		const double d = w.e_total() - e0;
		if (std::fabs(d) > std::fabs(worst)) worst = d;
	}
	std::printf("  records=%zu, E_total %.6f -> %.6f (drift %.6f, %.4g%%), "
		"max excursion %.6f\n",
		mf.records.size(), e0, e1, e1 - e0,
		(e0 != 0.0) ? 100.0 * (e1 - e0) / std::fabs(e0) : 0.0, worst);
	std::printf("  CSV: %s\n", csv_path.c_str());
	return 0;
}

int RunEnergymeterMelt(int updates, int fill_type) {
	// Condensation-runaway probe (owner 2026-07-16): reproduce the unstable
	// Propane gas and watch the STRUCTURAL suspects while it heats. Suspects:
	// (a) Dom LJ-site cap (a condensed cluster's sites beyond the cap stop
	// being force targets -> molecules interpenetrate freely -> the rebuilt
	// list re-sees the pair at r << sigma -> repulsive kick -> runaway);
	// (b) genuine stiffness (dt too large at deep contacts).
	// Signatures printed per checkpoint: max molecules/domain (site count =
	// x3 for Propane vs the Dom limit), min center pair distance, deep-
	// overlap pair count, max speed vs VELOCITY_LIMIT, total KE.
	// Types 0..3 = the substances.json catalog (0 = Ethane 2-site rotor,
	// 1 = Propane 3-site rotor, 2 = Methane single-site, 3 = Water
	// single-site) — the rotor-vs-non-rotor discriminator. Types 10..12 =
	// the ARM catalog below (owner hypothesis 2026-07-16, INVERTED by the
	// experiment: the SHORT arm heats hardest — contact α = F/(2·m_site·arm);
	// same total mass 16, same site physics ε=40/σ=3, ONLY the arm varies;
	// momentOfInertia = 2·m_site·arm², the physically consistent value).
	static const char* ARM_CATALOG = R"json({
	  "version": 5,
	  "atoms": [
	    { "name": "ArmCore", "mass": 8.0, "sigma": 3.0, "epsilon": 40.0, "color": "CCCCCC", "size": 3.0 }
	  ],
	  "molecules": [
	    { "name": "Arm075", "momentOfInertia": 9.0, "bondable": false, "c": 1, "color": "FF0000", "size": 4.5,
	      "sites": [ { "atom": "ArmCore", "x": -0.75, "y": 0.0 },
	                 { "atom": "ArmCore", "x":  0.75, "y": 0.0 } ] },
	    { "name": "Arm200", "momentOfInertia": 64.0, "bondable": false, "c": 1, "color": "00FF00", "size": 7.0,
	      "sites": [ { "atom": "ArmCore", "x": -2.0, "y": 0.0 },
	                 { "atom": "ArmCore", "x":  2.0, "y": 0.0 } ] },
	    { "name": "Arm400", "momentOfInertia": 256.0, "bondable": false, "c": 1, "color": "0000FF", "size": 11.0,
	      "sites": [ { "atom": "ArmCore", "x": -4.0, "y": 0.0 },
	                 { "atom": "ArmCore", "x":  4.0, "y": 0.0 } ] }
	  ]
	})json";
	static const double MASS[4] = { 30.048, 44.064, 16.032, 18.0 };
	static const double MOI [4] = { 17.82, 56.88, 0.0, 0.0 };
	static const int    SITES[4] = { 2, 3, 1, 1 };
	const bool arm_mode = (fill_type >= 10 && fill_type <= 12);
	if (!arm_mode && (fill_type < 0 || fill_type > 3)) fill_type = 1;
	const int arm_idx = arm_mode ? (fill_type - 10) : -1;
	std::printf("\n=== Energymeter MELT probe (type %d%s, 0.5/1.0, plain, updates=%d) ===\n",
		fill_type, arm_mode ? " [ARM catalog]" : "", updates);
	const bool loaded = arm_mode
		? (SimAPI_SetSubstances(ARM_CATALOG) != 0)
		: load_substances_file("substances.json");
	if (!loaded) return 2;
	SimPhysicsSettings phys{};
	UniformFillStrategyParameters up{ arm_mode ? arm_idx : fill_type, 0.5f, 1.0f, 42 };
	const auto gen = createWorldGenSettings(up);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) return 2;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	const double z1 = 20 * 75.0 + 0.5, z2 = 23 * 75.0 - 0.5;
	if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != 9) {
		SimAPI_Shutdown();
		return 2;
	}
	for (int i = 0; i < 10; ++i) SimAPI_Update();

	const double mol_mass = arm_mode ? 16.0 : MASS[fill_type];
	const double mol_moi = arm_mode
		? (arm_idx == 0 ? 9.0 : arm_idx == 1 ? 64.0 : 256.0) : MOI[fill_type];
	const int sites_v = arm_mode ? 2 : SITES[fill_type];
	const float v_limit = particle_craft::core::config::physics::VELOCITY_LIMIT;
	std::printf("  VELOCITY_LIMIT = %.4f; Dom molecule limit = %d; "
		"Dom LJ-site limit = %d (= %d molecules of %d sites); Win LJ limit = %d\n",
		v_limit,
		particle_craft::core::config::molecules::PER_DOMAIN_LIMIT,
		particle_craft::core::config::lj::PER_DOMAIN_LIMIT,
		particle_craft::core::config::lj::PER_DOMAIN_LIMIT / sites_v,
		sites_v,
		particle_craft::physics_engine::WinH1Ops::Cfg::LJ_LIMIT);

	// THE instrument (owner 2026-07-16: measure with the meter, not by hand):
	// the meter runs for the whole probe; the energy verdict below comes from
	// its W records — the dump-based stats stay only as the STRUCTURAL
	// innocence check (caps/overlaps/velocity ceiling).
	const std::string meter = harness::out_path("energymeter_melt.txt");
	if (SimAPI_SetEnergyMeter(1, 0, meter.c_str()) != 1) {
		SimAPI_Shutdown();
		return 2;
	}
	std::printf("  %7s %6s %8s %10s %10s %10s %12s %12s %8s\n",
		"update", "n", "max/dom", "min_r", "pairs<2", "max|v|", "KE_trans", "KE_rot", "at_vcap");

	const std::string dump = harness::out_path("energymeter_melt.bin");
	int done = 0;
	for (int step = 0; done <= updates; done += step) {
		if (step > 0) for (int i = 0; i < step; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		if (SimAPI_DebugDumpMolecules(dump.c_str()) != 1) break;
		LmolDump mol;
		if (!load_lmol_dump(dump.c_str(), mol)) break;

		std::vector<double> wx, wy;
		size_t max_per_dom = 0;
		double max_v2 = 0.0, ke = 0.0, ke_rot = 0.0;
		int at_vcap = 0;
		for (const auto& d : mol.domains) {
			max_per_dom = std::max(max_per_dom, d.pos.size());
			for (size_t i = 0; i < d.pos.size(); ++i) {
				wx.push_back(d.offset.x * 75.0 + d.pos[i].x);
				wy.push_back(d.offset.y * 75.0 + d.pos[i].y);
				const double v2 = static_cast<double>(d.vel[i].x) * d.vel[i].x
				                + static_cast<double>(d.vel[i].y) * d.vel[i].y;
				max_v2 = std::max(max_v2, v2);
				ke += 0.5 * mol_mass * v2;
				const double w = f32_bits_to_float(d.angvel_raw[i]);
				ke_rot += 0.5 * mol_moi * w * w;
				if (v2 > 0.98 * static_cast<double>(v_limit) * v_limit) ++at_vcap;
			}
		}
		double min_r2 = 1e30;
		long long close_pairs = 0;
		for (size_t i = 0; i < wx.size(); ++i) {
			for (size_t j = i + 1; j < wx.size(); ++j) {
				const double dx = wx[i] - wx[j], dy = wy[i] - wy[j];
				const double r2 = dx * dx + dy * dy;
				if (r2 < min_r2) min_r2 = r2;
				if (r2 < 4.0) ++close_pairs;   // centers under 2 A = deep overlap
			}
		}
		std::printf("  %7d %6zu %8zu %10.4f %10lld %10.4f %12.1f %12.1f %8d\n",
			done, wx.size(), max_per_dom, std::sqrt(min_r2), close_pairs,
			std::sqrt(max_v2), ke, ke_rot, at_vcap);
		step = 500;
	}
	SimAPI_SetEnergyMeter(0, 0, nullptr);   // flush + close
	cudaDeviceSynchronize();
	SimAPI_Shutdown();

	// The meter's verdict: E_total(t) + components at the checkpoints, the
	// end-to-end drift and the tail heating rate (per 1000 updates).
	MeterFileData mf;
	if (!load_meter_file(meter, mf) || mf.records.empty()) {
		std::fprintf(stderr, "melt: no meter records\n");
		return 2;
	}
	std::printf("  meter: %7s %14s %12s %12s %14s %12s\n",
		"update", "E_total", "e_kin_trans", "e_kin_rot", "u_lj", "drift");
	const double e0 = mf.records.front().e_total();
	for (size_t i = 0; i < mf.records.size(); i += 500) {
		const MeterRecord& w = mf.records[i];
		std::printf("  meter: %7lld %14.1f %12.1f %12.1f %14.1f %+12.1f\n",
			w.v[Col::UPDATE], w.e_total(), w.meter(Col::E_KIN_TRANS),
			w.meter(Col::E_KIN_ROT), w.meter(Col::U_LJ), w.e_total() - e0);
	}
	const MeterRecord& last = mf.records.back();
	std::printf("  meter: %7lld %14.1f %12.1f %12.1f %14.1f %+12.1f\n",
		last.v[Col::UPDATE], last.e_total(), last.meter(Col::E_KIN_TRANS),
		last.meter(Col::E_KIN_ROT), last.meter(Col::U_LJ), last.e_total() - e0);
	const size_t half = mf.records.size() / 2;
	const double tail_rate = (last.e_total() - mf.records[half].e_total())
		/ (static_cast<double>(mf.records.size() - half)) * 1000.0;
	std::printf("  meter: drift %+.1f over %zu records; tail rate %+.1f units / 1000 updates\n",
		last.e_total() - e0, mf.records.size(), tail_rate);
	return 0;
}
