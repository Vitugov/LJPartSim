#include "scenarios/betascan_test.h"

// ============================================================================
// beta-scan (speed/scale doctrine, 2026-07-11) — does the exchange machinery
// (X1/X2) pump numerical heat, and how fast per hour?
//
// Protocol: a single-site LJ-ON scene runs 800 updates of SELF-equilibration
// (kinetics settle AND buffers charge naturally to their stationary share —
// no thermostat, no seeding: the state is self-consistent by construction;
// cf. energyledger leg B). Then the FULL ledger S = Σ(T + V + E_int) is
// sampled every 20 updates over a long window, and its least-squares slope is
// the product. Four points share one seed:
//     OFF (energy disabled)  -> integrator + non-exchange baseline
//     beta = 0.25 / 0.5 / 1.0
// slope(beta) decomposes the drift: the beta-linear part is the FIRST-order
// impulse pump (impulses into half-step velocities correlated with the
// contact force via the sign rule; curable by a synchronized half-kick
// frame), curvature is the second-order residual. rel/hour = rel slope x
// 360000 updates (1 h at 1000 steps/s, 10 steps per update).
//
// V is a HOST mirror of the engine pair law (lj_force_math.cuh): the plain
// 12-6 gradient hard-truncated at 2.5*sigma -> the consistent potential is
// U(r) - U(rc) inside, 0 outside; below the engine's tech_min_distance
// (0.3*sigma) the force magnitude is frozen -> the potential continues
// linearly. LJPotential quantization (sigma-half / eps24-sqrt) makes host V
// a fixed near-1 multiple of the true engine integral — harmless for a SLOPE
// (V has no trend at equilibrium), it only feeds the oscillation floor.
//
// Single-site substance (moi = 0): R === 0, molecule position == site
// position — the whole ledger is computable from the LMOL dump alone. The
// sum runs over the WHOLE active set including the frozen skin (pinned
// molecules = a static external potential: T/E frozen, skin-interior pair V
// is honest potential energy — the sum stays closed; energyledger leg A).
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "harness.h"

using namespace particle_craft::core::shared;

namespace {

static const char* BETASCAN_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreG", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "888888", "size": 3.0 }
  ],
  "molecules": [
    { "name": "G", "momentOfInertia": 0.0, "bondable": false, "c": 3, "color": "888888", "size": 3.0,
      "sites": [ { "atom": "CoreG", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

static constexpr double MASS   = 10.0;
static constexpr double SIGMA  = 3.0;
static constexpr double EPS    = 40.0;
static constexpr double RC     = 2.5 * SIGMA;    // engine force cutoff
static constexpr double RCLAMP = 0.3 * SIGMA;    // engine tech_min_distance

static double u_raw(double r) {
	const double s6 = std::pow(SIGMA / r, 6.0);
	return 4.0 * EPS * (s6 * s6 - s6);
}

static double f_mag(double r) {   // -dU/dr (repulsive > 0)
	const double s6 = std::pow(SIGMA / r, 6.0);
	return 24.0 * EPS * (2.0 * s6 * s6 - s6) / r;
}

static double pair_u(double r) {
	static const double U_SHIFT = u_raw(RC);
	if (r >= RC) return 0.0;
	if (r < RCLAMP)
		return (u_raw(RCLAMP) - U_SHIFT) + f_mag(RCLAMP) * (RCLAMP - r);
	return u_raw(r) - U_SHIFT;
}

struct Ledger {
	double t = 0.0, v = 0.0, e = 0.0;
	size_t n = 0, immature = 0;
};

static bool measure(Ledger& out) {
	const std::string path = harness::out_path("betascan_probe.bin");
	cudaDeviceSynchronize();
	if (SimAPI_DebugDumpMolecules(path.c_str(), 0) != 1) return false;
	LmolDump dump;
	if (!load_lmol_dump(path.c_str(), dump)) return false;
	out = Ledger{};
	std::vector<double> xs, ys;
	for (const auto& d : dump.domains)
		for (size_t i = 0; i < d.pos.size(); ++i) {
			out.t += 0.5 * MASS
				* ((double)d.vel[i].x * d.vel[i].x
				 + (double)d.vel[i].y * d.vel[i].y);
			out.e += d.e_int[i] / 128.0;
			out.immature += (d.lambda_raw[i] != 0);
			xs.push_back(d.offset.x * 75.0 + d.pos[i].x);
			ys.push_back(d.offset.y * 75.0 + d.pos[i].y);
			out.n++;
		}
	if (xs.empty()) return true;
	// Cell list at RC over world positions; half-neighborhood enumeration.
	double minx = xs[0], miny = ys[0], maxx = xs[0], maxy = ys[0];
	for (size_t i = 1; i < xs.size(); ++i) {
		minx = std::min(minx, xs[i]); maxx = std::max(maxx, xs[i]);
		miny = std::min(miny, ys[i]); maxy = std::max(maxy, ys[i]);
	}
	const int nx = (int)((maxx - minx) / RC) + 1;
	const int ny = (int)((maxy - miny) / RC) + 1;
	std::vector<std::vector<int>> cells((size_t)nx * ny);
	for (size_t i = 0; i < xs.size(); ++i) {
		const int cx = (int)((xs[i] - minx) / RC);
		const int cy = (int)((ys[i] - miny) / RC);
		cells[(size_t)cy * nx + cx].push_back((int)i);
	}
	const int off[5][2] = { {0,0},{1,0},{1,1},{0,1},{-1,1} };
	for (int cy = 0; cy < ny; ++cy)
		for (int cx = 0; cx < nx; ++cx) {
			const auto& a = cells[(size_t)cy * nx + cx];
			if (a.empty()) continue;
			for (const auto& o : off) {
				const int ox = cx + o[0], oy = cy + o[1];
				if (ox < 0 || ox >= nx || oy >= ny) continue;
				const bool self = (o[0] == 0 && o[1] == 0);
				const auto& b = cells[(size_t)oy * nx + ox];
				for (size_t ia = 0; ia < a.size(); ++ia)
					for (size_t ib = self ? ia + 1 : 0; ib < b.size(); ++ib) {
						const double dx = xs[a[ia]] - xs[b[ib]];
						const double dy = ys[a[ia]] - ys[b[ib]];
						const double r2 = dx * dx + dy * dy;
						if (r2 < RC * RC) out.v += pair_u(std::sqrt(r2));
					}
			}
		}
	return true;
}

static bool init_world(const EnergySettings& energy, unsigned seed) {
	if (SimAPI_SetSubstances(BETASCAN_SUBSTANCES) == 0) {
		std::fprintf(stderr, "betascan: SetSubstances failed\n");
		return false;
	}
	UniformFillStrategyParameters fill{ /*G*/0, 0.5f, 1.0f, seed };
	SimPhysicsSettings phys{};
	phys.gravity = 0.0f;
	phys.energy = energy;
	const auto gen = createWorldGenSettings(fill);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) {
		std::fprintf(stderr, "betascan: Initialize failed\n");
		return false;
	}
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	return true;
}

struct PointResult {
	double s0 = 0, t0 = 0, slope = 0, rms = 0;
	size_t n0 = 0, n1 = 0, immature = 0;
	bool ok = false;
};

static PointResult run_point(const char* tag, const EnergySettings& energy,
                             int sync_frame, int narrow_placement,
                             int settle, int meas, int every) {
	PointResult r{};
	if (!init_world(energy, 42)) return r;
	SimAPI_DebugSetExchangeSyncFrame(sync_frame);
	SimAPI_DebugSetExchangeNarrowPlacement(narrow_placement);
	for (int i = 0; i < settle; ++i) SimAPI_Update();
	std::ofstream csv(harness::out_path(std::string("betascan_") + tag + ".csv"));
	csv << "update,T,V,E,S\n";
	std::vector<double> tu, su;
	const int samples = meas / every;
	for (int k = 0; k <= samples; ++k) {
		Ledger m{};
		if (!measure(m)) { SimAPI_Shutdown(); return r; }
		if (k == 0) { r.s0 = m.t + m.v + m.e; r.t0 = m.t; r.n0 = m.n; }
		tu.push_back((double)k * every);
		su.push_back(m.t + m.v + m.e);
		csv << k * every << ',' << m.t << ',' << m.v << ',' << m.e << ','
			<< (m.t + m.v + m.e) << '\n';
		r.n1 = m.n; r.immature = m.immature;
		if (k < samples)
			for (int i = 0; i < every; ++i) SimAPI_Update();
	}
	SimAPI_DebugSetExchangeSyncFrame(1);       // restore the PRODUCTION default
	SimAPI_DebugSetExchangeNarrowPlacement(0); // prototype flag off
	SimAPI_Shutdown();
	const size_t n = tu.size();
	double mt = 0, ms = 0;
	for (size_t i = 0; i < n; ++i) { mt += tu[i]; ms += su[i]; }
	mt /= n; ms /= n;
	double num = 0, den = 0;
	for (size_t i = 0; i < n; ++i) {
		num += (tu[i] - mt) * (su[i] - ms);
		den += (tu[i] - mt) * (tu[i] - mt);
	}
	r.slope = num / den;
	double rr = 0;
	for (size_t i = 0; i < n; ++i) {
		const double e = su[i] - (ms + r.slope * (tu[i] - mt));
		rr += e * e;
	}
	r.rms = std::sqrt(rr / n);
	r.ok = true;
	return r;
}

}  // namespace

int RunBetaScan(int measure_updates, int narrow)
{
	std::printf("\n=== beta-scan: full-ledger slope vs exchangeBeta "
		"(X1/X2 heating audit)%s ===\n",
		narrow ? " [NARROW placement: X1/X2 inside iteration 0]" : "");
	std::printf("  settle 800 upd (self-equilibration), then S = Sigma(T+V+E) "
		"every 20 upd over %d upd; V = host mirror\n", measure_updates);
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) { ok &= CHECK(cond, what); };

	if (narrow) {
		// Remedy-1 hypothesis check: the same three sync points, but X1/X2
		// runs inside narrow iteration 0 with the EXACT a(x_t) — the
		// stale-accumulator O(dt^2) residual should collapse. Reference
		// (head placement, d2048fc, 4000-upd window): +4.3% / +8.7% / +19%
		// per hour at beta 0.25 / 0.5 / 1.0.
		// (catalog v3: c = 3 lives on the substance card above — the former
		// C_BUF settings knob is gone.)
		struct NPoint { const char* tag; EnergySettings energy; };
		const NPoint pts[3] = {
			{ "n025", { 1, 0.25f } },
			{ "n050", { 1, 0.5f  } },
			{ "n100", { 1, 1.0f  } },
		};
		std::printf("  %-5s %6s %14s %14s %14s %12s %10s\n",
			"point", "mols", "S0", "slope/upd", "rel(T0)/upd", "rel/hour", "oscRMS");
		for (int p = 0; p < 3; ++p) {
			const PointResult r = run_point(pts[p].tag, pts[p].energy,
				/*sync*/1, /*narrow*/1, 800, measure_updates, 20);
			expect("point ran", r.ok);
			if (!r.ok) continue;
			expect("molecules conserved", r.n0 == r.n1);
			expect("finite", std::isfinite(r.slope) && std::isfinite(r.s0));
			const double rel = r.slope / r.t0;
			std::printf("  %-5s %6zu %14.1f %+14.5e %+14.3e %+12.4f %10.3f\n",
				pts[p].tag, r.n1, r.s0, r.slope, rel,
				rel * 360000.0, r.rms);
		}
		std::printf("  INFO: head-placement reference (d2048fc): "
			"+0.043 / +0.087 / +0.190 rel/hour\n");
		cudaDeviceSynchronize();
		expect("no CUDA error at the end", cudaGetLastError() == cudaSuccess);
		harness::summary();
		std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
		return ok ? 0 : 1;
	}

	// (catalog v3: c = 3 lives on the substance card — no settings knob.)
	struct Point { const char* tag; EnergySettings energy; int sync; };
	const Point points[9] = {
		{ "off",   { 0, 0.5f  }, 0 },
		// LA rate-matched candidates (2026-07-13): LA thermalizes ~5-10x
		// harder per event than the impulse beta-step, so the strength-
		// equivalent of the old working point beta=0.5 sits at p ~ 0.05-0.1.
		{ "b005",  { 1, 0.05f }, 0 },
		{ "b010",  { 1, 0.10f }, 0 },
		{ "b025",  { 1, 0.25f }, 0 },
		{ "b050",  { 1, 0.5f  }, 0 },
		{ "b100",  { 1, 1.0f  }, 0 },
		{ "b025s", { 1, 0.25f }, 1 },   // synchronized-frame prototype
		{ "b050s", { 1, 0.5f  }, 1 },
		{ "b100s", { 1, 1.0f  }, 1 },
	};
	double rel[9] = {};
	std::printf("  %-5s %6s %14s %14s %14s %12s %10s\n",
		"point", "mols", "S0", "slope/upd", "rel(T0)/upd", "rel/hour", "oscRMS");
	for (int p = 0; p < 9; ++p) {
		const PointResult r = run_point(points[p].tag, points[p].energy,
			points[p].sync, /*narrow*/0, 800, measure_updates, 20);
		expect("point ran", r.ok);
		if (!r.ok) continue;
		expect("molecules conserved", r.n0 == r.n1);
		expect("finite", std::isfinite(r.slope) && std::isfinite(r.s0));
		rel[p] = r.slope / r.t0;
		std::printf("  %-5s %6zu %14.1f %+14.5e %+14.3e %+12.4f %10.3f\n",
			points[p].tag, r.n1, r.s0, r.slope, rel[p],
			rel[p] * 360000.0, r.rms);
		if (r.immature)
			std::printf("        (INFO: %zu immature molecules in the set — "
				"host V assumes lambda = 1)\n", r.immature);
	}
	// INFO decomposition: baseline / beta-linear / curvature at beta = 0.5
	// (indices: 0 off, 1 b005, 2 b010, 3 b025, 4 b050, 5 b100, 6-8 sync).
	const double d_beta = (rel[5] - rel[3]) / 0.75;
	const double curvature = rel[4] - (rel[3] + d_beta * 0.25);
	std::printf("  INFO: baseline (exchange off) %+.3e/upd; d(rel)/d(beta) "
		"%+.3e; curvature residual @0.5 %+.3e\n", rel[0], d_beta, curvature);
	// INFO sync-frame effect: how much of the pump the sync frame kills
	// (pump = slope above the exchange-off baseline).
	for (int b = 0; b < 3; ++b) {
		const double pump = rel[3 + b] - rel[0];
		const double pump_s = rel[6 + b] - rel[0];
		std::printf("  INFO: sync frame pump kill @beta=%s: %+.3e -> %+.3e (x%.1f)\n",
			(b == 0) ? "0.25" : (b == 1) ? "0.5" : "1.0",
			pump, pump_s,
			pump / ((pump_s != 0.0) ? std::abs(pump_s) : 1e-300));
	}
	std::printf("  (rel/hour = rel slope x 360000 upd = 1 h at 1000 steps/s, "
		"10 steps/upd; curves -> test_out/betascan_*.csv)\n");

	cudaDeviceSynchronize();
	expect("no CUDA error at the end", cudaGetLastError() == cudaSuccess);
	harness::summary();
	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	return ok ? 0 : 1;
}

// ============================================================================
// `betascan c` — the catalog-v3 per-species c stand (У3; see betascan_test.h).
// Catalog: three sorts on ONE atom (σ=3, ε=40, mass 10) differing ONLY in c —
// the single-variable experiment. Types: 0 = CLow(0.5), 1 = CMid(3),
// 2 = CHigh(6).
// ============================================================================

namespace cscan {

static const char* CATALOG = R"json({
  "version": 5,
  "atoms": [
    { "name": "Core", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "888888", "size": 3.0 }
  ],
  "molecules": [
    { "name": "CLow",  "momentOfInertia": 0.0, "bondable": false, "c": 0.5, "color": "FF6060", "size": 3.0,
      "sites": [ { "atom": "Core", "x": 0.0, "y": 0.0 } ] },
    { "name": "CMid",  "momentOfInertia": 0.0, "bondable": false, "c": 3,   "color": "60FF60", "size": 3.0,
      "sites": [ { "atom": "Core", "x": 0.0, "y": 0.0 } ] },
    { "name": "CHigh", "momentOfInertia": 0.0, "bondable": false, "c": 6,   "color": "6060FF", "size": 3.0,
      "sites": [ { "atom": "Core", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

static const double C_OF[3] = { 0.5, 3.0, 6.0 };

// Per-type inner-domain sums (the energyledger inner-bbox rule: boundary
// domains carry the frozen skin — excluded).
struct Species {
	double t[3] = { 0, 0, 0 };
	double e[3] = { 0, 0, 0 };
	size_t n[3] = { 0, 0, 0 };
};

static bool measure_species(Species& out) {
	const std::string path = harness::out_path("cscan_probe.bin");
	cudaDeviceSynchronize();
	if (SimAPI_DebugDumpMolecules(path.c_str(), 0) != 1) return false;
	LmolDump dump;
	if (!load_lmol_dump(path.c_str(), dump)) return false;
	int minx = 1 << 30, maxx = -(1 << 30), miny = 1 << 30, maxy = -(1 << 30);
	for (const auto& d : dump.domains) {
		minx = std::min(minx, d.offset.x); maxx = std::max(maxx, d.offset.x);
		miny = std::min(miny, d.offset.y); maxy = std::max(maxy, d.offset.y);
	}
	out = Species{};
	for (const auto& d : dump.domains) {
		const bool inner = d.offset.x > minx && d.offset.x < maxx
			&& d.offset.y > miny && d.offset.y < maxy;
		if (!inner) continue;
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const int ty = d.type[i];
			if (ty < 0 || ty > 2) continue;
			out.t[ty] += 0.5 * MASS
				* ((double)d.vel[i].x * d.vel[i].x + (double)d.vel[i].y * d.vel[i].y);
			out.e[ty] += d.e_int[i] / 128.0;
			out.n[ty]++;
		}
	}
	return true;
}

}   // namespace cscan

int RunCScan(int time_scale)
{
	using namespace cscan;
	const int ts = (time_scale > 0) ? time_scale : 1;
	std::printf("\n=== c-scan: per-species heat capacity stand (catalog v3, У3)"
		"%s ===\n", (ts > 1) ? " [time-scaled]" : "");
	if (ts > 1) std::printf("  time scale x%d (equil AND window)\n", ts);
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) { ok &= CHECK(cond, what); };

	// ---- 1. the f(c) curve: singles c in {0.5, 3, 6} -----------------------
	// UniformFill of ONE sort, thermostat OFF, exchange ON (β = 0.5): buffers
	// charge from thermal motion toward the 1 : c : c equipartition; the
	// stationary INNER share E/(T+E) must track the ideal c/(2+c).
	SECTION("f(c) singles");
	double share[3] = { 0, 0, 0 };
	{
		std::ofstream csv(harness::out_path("cscan_singles.csv"));
		csv << "type,c,sample_update,T,E,share\n";
		for (int ty = 0; ty < 3; ++ty) {
			if (SimAPI_SetSubstances(CATALOG) == 0) { expect("SetSubstances", false); break; }
			UniformFillStrategyParameters fill{ ty, 0.5f, 1.0f, 42 };
			SimPhysicsSettings phys{};
			phys.gravity = 0.0f;
			phys.energy = EnergySettings{ 1, 0.5f };
			const auto gen = createWorldGenSettings(fill);
			SimSettings s{ phys, gen, { 0, 1, 8192 } };
			if (!SimAPI_Initialize(s)) { expect("Initialize", false); break; }
			SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
			for (int i = 0; i < 1500 * ts; ++i) SimAPI_Update();   // equilibrate
			double t_acc = 0, e_acc = 0;
			int samples = 0;
			for (int k = 0; k < 80 * ts; ++k) {                    // 800·ts window
				Species m{};
				if (!measure_species(m)) { expect("measure", false); break; }
				t_acc += m.t[ty]; e_acc += m.e[ty]; ++samples;
				csv << ty << ',' << C_OF[ty] << ',' << 1500 * ts + k * 10 << ','
					<< m.t[ty] << ',' << m.e[ty] << ','
					<< (m.e[ty] / (m.t[ty] + m.e[ty])) << '\n';
				for (int i = 0; i < 10; ++i) SimAPI_Update();
			}
			SimAPI_Shutdown();
			if (samples == 0) break;
			share[ty] = e_acc / (t_acc + e_acc);
			const double ideal = C_OF[ty] / (2.0 + C_OF[ty]);
			std::printf("  f(c): c=%.1f  share=%.4f  (ideal c/(2+c)=%.4f, diff %+0.4f)\n",
				C_OF[ty], share[ty], ideal, share[ty] - ideal);
			char msg[128];
			std::snprintf(msg, sizeof(msg),
				"f(c): c=%.1f share within +-0.08 of ideal", C_OF[ty]);
			expect(msg, std::fabs(share[ty] - ideal) < 0.08);
		}
		expect("f(c) strictly monotone in c", share[0] < share[1] && share[1] < share[2]);
	}

	// ---- 2. the MIXED scene: c = 0.5 x 6 -----------------------------------
	// Checkerboard spawn (the ION_NVE pattern) of CLow/CHigh on a 24x24 grid,
	// 6 A spacing, deterministic golden-angle velocity directions at speed
	// 2.0 (KE/mol = 20 — safely gaseous at ε = 40). Thermostat OFF, exchange
	// ON: kinetic temperatures must CONVERGE while the buffer means split as
	// 0.5 : 6.
	SECTION("mixed 0.5 x 6");
	{
		if (SimAPI_SetSubstances(CATALOG) == 0) { expect("mixed SetSubstances", false); }
		SimPhysicsSettings phys{};
		phys.gravity = 0.0f;
		phys.energy = EnergySettings{ 1, 0.5f };
		const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
		SimSettings s{ phys, gen, { 0, 1, 8192 } };
		if (!SimAPI_Initialize(s)) { expect("mixed Initialize", false); return 1; }
		SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
		// Poll the empty-world activation without ticking (the ledger pattern).
		bool active = false;
		for (int i = 0; i < 200 && !active; ++i) {
			std::this_thread::sleep_for(std::chrono::milliseconds(25));
			LmolDump d;
			active = SimAPI_DebugDumpMolecules(
					harness::out_path("cscan_poll.bin").c_str(), 0) == 1
				&& load_lmol_dump(harness::out_path("cscan_poll.bin").c_str(), d)
				&& d.domains.size() >= 36;
		}
		expect("mixed world active", active);

		constexpr int SIDE = 24;
		constexpr double SPACING = 6.0;
		std::vector<SpawnMoleculeRequest> req;
		req.reserve(SIDE * SIDE);
		const double base = -(SIDE - 1) * SPACING * 0.5;
		for (int iy = 0; iy < SIDE; ++iy) {
			for (int ix = 0; ix < SIDE; ++ix) {
				const int i = iy * SIDE + ix;
				const double theta = 2.399963229728653 * i;   // golden angle
				SpawnMoleculeRequest q{};
				q.moleculeTypeId = ((ix + iy) & 1) ? 2 : 0;   // CHigh : CLow
				q.worldX = base + ix * SPACING;
				q.worldY = base + iy * SPACING;
				q.velocityX = static_cast<float>(2.0 * std::cos(theta));
				q.velocityY = static_cast<float>(2.0 * std::sin(theta));
				req.push_back(q);
			}
		}
		std::vector<SpawnResult> res(req.size());
		const int spawned = SimAPI_SpawnMolecules(req.data(),
			static_cast<int>(req.size()), res.data(), 0);
		char msg[160];
		std::snprintf(msg, sizeof(msg), "mixed spawn accepted (%d of %d)",
			spawned, SIDE * SIDE);
		expect(msg, spawned == SIDE * SIDE);
		SimAPI_Update();   // flush the content edit

		for (int i = 0; i < 2500 * ts; ++i) SimAPI_Update();   // equilibrate (slow c=6 pool)

		std::ofstream csv(harness::out_path("cscan_mixed.csv"));
		csv << "sample_update,n_low,n_high,T_low,T_high,e_low,e_high,ratio\n";
		double tl_acc = 0, th_acc = 0, el_acc = 0, eh_acc = 0;
		int samples = 0;
		for (int k = 0; k < 150 * ts; ++k) {                   // 1500·ts window
			Species m{};
			if (!measure_species(m)) { expect("mixed measure", false); break; }
			if (m.n[0] == 0 || m.n[2] == 0) continue;
			const double t_low = m.t[0] / m.n[0], t_high = m.t[2] / m.n[2];
			const double e_low = m.e[0] / m.n[0], e_high = m.e[2] / m.n[2];
			tl_acc += t_low; th_acc += t_high;
			el_acc += e_low; eh_acc += e_high;
			++samples;
			csv << 2500 * ts + k * 10 << ',' << m.n[0] << ',' << m.n[2] << ','
				<< t_low << ',' << t_high << ',' << e_low << ',' << e_high << ','
				<< ((e_high > 0) ? e_low / e_high : 0.0) << '\n';
			for (int i = 0; i < 10; ++i) SimAPI_Update();
		}
		SimAPI_Shutdown();
		expect("mixed window sampled", samples > 100 * ts);
		if (samples > 0) {
			const double t_low = tl_acc / samples, t_high = th_acc / samples;
			const double e_low = el_acc / samples, e_high = eh_acc / samples;
			const double t_gap = std::fabs(t_low - t_high) / (0.5 * (t_low + t_high));
			const double ratio = (e_high > 0) ? e_low / e_high : 0.0;
			std::printf("  mixed: T_low=%.4f T_high=%.4f (gap %.2f%%)\n",
				t_low, t_high, 100.0 * t_gap);
			std::printf("  mixed: <e>_low=%.4f <e>_high=%.4f  ratio=%.5f "
				"(ideal 1/12=%.5f; the OLD global-c convention -> 1.0)\n",
				e_low, e_high, ratio, 1.0 / 12.0);
			expect("(а) kinetic temperatures converge (gap < 15%)", t_gap < 0.15);
			expect("(б) buffer ratio in 1/12 x [0.5, 1.5]",
				ratio > 1.0 / 24.0 && ratio < 1.0 / 8.0);
			expect("buffers actually charged (e_high > 1)", e_high > 1.0);
		}
	}

	cudaDeviceSynchronize();
	expect("no CUDA error at the end", cudaGetLastError() == cudaSuccess);
	harness::summary();
	std::printf("  RESULT: %s  (raw series -> test_out/cscan_*.csv)\n",
		ok ? "PASS" : "FAIL");
	return ok ? 0 : 1;
}
