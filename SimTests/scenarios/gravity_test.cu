#include "gravity_test.h"
#include "harness.h"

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
#include "core/configs/fields_config.h"
#include "core/configs/simulation_core_config.h"

using namespace particle_craft::core::shared;
namespace fcfg = particle_craft::core::config::fields;

namespace {

constexpr double DOMAIN_EDGE = 75.0;
constexpr int    WATER_TYPE  = 3;
constexpr double WATER_MASS  = 18.0;

static bool set_substances_from_file() {
	std::ifstream file("substances.json", std::ios::binary);
	if (!file.is_open()) { std::fprintf(stderr, "cannot open substances.json\n"); return false; }
	std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
	return SimAPI_SetSubstances(text.c_str()) != 0;
}

static bool init_empty_world(float g, int law_p, int cells_per_domain = 0) {
	if (!set_substances_from_file()) return false;
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = (cells_per_domain > 0)
		? cells_per_domain : fcfg::CELLS_PER_DOMAIN_DEFAULT;
	phys.intermolecularGravity.enabled  = 1;
	phys.intermolecularGravity.initialG = g;
	phys.intermolecularGravity.epsSoft  = fcfg::GRAVITY_EPS_SOFT_DEFAULT;
	phys.intermolecularGravity.lawP     = law_p;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	return SimAPI_Initialize(s);
}

// Mark a const-active zone [min_dom, min_dom+size)² and let the activation
// rebuild land (paused owner polls; a few make_steps push it through).
static bool make_zone(int min_dom, int size) {
	const double z1 = min_dom * DOMAIN_EDGE + 0.5;
	const double z2 = (min_dom + size) * DOMAIN_EDGE - 0.5;
	const int marked = SimAPI_SetDomainsConstantActive(z1, z1, z2, z2);
	if (marked != size * size) {
		std::fprintf(stderr, "zone: marked %d, expected %d\n", marked, size * size);
		return false;
	}
	for (int i = 0; i < 8; ++i) {
		SimAPI_Update();
		std::this_thread::sleep_for(std::chrono::milliseconds(10));
	}
	return true;
}

static int spawn_all(std::vector<SpawnMoleculeRequest>& reqs) {
	int accepted = 0;
	std::vector<SpawnResult> res;
	constexpr int BATCH = 50000;
	for (size_t at = 0; at < reqs.size(); at += BATCH) {
		const int n = static_cast<int>(std::min<size_t>(BATCH, reqs.size() - at));
		res.resize(n);
		accepted += SimAPI_SpawnMolecules(reqs.data() + at, n, res.data(), 0);
	}
	return accepted;
}

// Scene metrics from an LMOL dump (Water-only scenes; velocities on the
// half step — fine for drift METRICS, both endpoints carry the same offset).
struct SceneMetrics {
	double n = 0;
	double px = 0, py = 0;          // Σ m v
	double sum_m_speed = 0;         // Σ m |v| (the R7 momentum scale)
	double com_x = 0, com_y = 0;    // mass-weighted COM (world coords)
	double l_z = 0;                 // Σ m (r−Rc)×(v−Vc)
	double inertia = 0;             // Σ m |r−Rc|²
};

static SceneMetrics compute_metrics(const LmolDump& dump) {
	SceneMetrics m;
	double mass_total = 0;
	for (const auto& d : dump.domains) {
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const double wx = d.offset.x * DOMAIN_EDGE + d.pos[i].x;
			const double wy = d.offset.y * DOMAIN_EDGE + d.pos[i].y;
			m.n += 1;
			mass_total += WATER_MASS;
			m.px += WATER_MASS * d.vel[i].x;
			m.py += WATER_MASS * d.vel[i].y;
			m.sum_m_speed += WATER_MASS * std::hypot(d.vel[i].x, d.vel[i].y);
			m.com_x += WATER_MASS * wx;
			m.com_y += WATER_MASS * wy;
		}
	}
	if (mass_total <= 0) return m;
	m.com_x /= mass_total;
	m.com_y /= mass_total;
	const double vcx = m.px / mass_total;
	const double vcy = m.py / mass_total;
	for (const auto& d : dump.domains) {
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const double rx = d.offset.x * DOMAIN_EDGE + d.pos[i].x - m.com_x;
			const double ry = d.offset.y * DOMAIN_EDGE + d.pos[i].y - m.com_y;
			m.l_z += WATER_MASS * (rx * (d.vel[i].y - vcy) - ry * (d.vel[i].x - vcx));
			m.inertia += WATER_MASS * (rx * rx + ry * ry);
		}
	}
	return m;
}

// COM of molecules within a world-space disk (cluster tracking).
static bool disk_com(const LmolDump& dump, double cx, double cy, double r,
                     double& out_x, double& out_y) {
	double sx = 0, sy = 0;
	int n = 0;
	for (const auto& d : dump.domains) {
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const double wx = d.offset.x * DOMAIN_EDGE + d.pos[i].x;
			const double wy = d.offset.y * DOMAIN_EDGE + d.pos[i].y;
			if (std::hypot(wx - cx, wy - cy) <= r) { sx += wx; sy += wy; ++n; }
		}
	}
	if (n == 0) return false;
	out_x = sx / n;
	out_y = sy / n;
	return true;
}

} // namespace

// ============================================================================
// selfgrav — Gravity-1 smoke: G=0 control (nothing moves at all), then two
// clusters attract under G (LJ off for a clean gravity signal).
// ============================================================================
int RunSelfGravitySmoke()
{
	std::printf("\n=== Self-gravity smoke (selfgrav) ===\n");
	if (!init_empty_world(50.0f, 2)) return 1;
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) {
		std::printf("  %-52s : %s\n", what, cond ? "OK" : "FAIL");
		if (!cond) ok = false;
	};

	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	SimAPI_DebugSetLJInteraction(0);
	if (!make_zone(20, 5)) { SimAPI_Shutdown(); return 1; }

	// Two 10x10 clusters, 4 A spacing, centers 150 A apart.
	const double c1x = 1612.5, c2x = 1762.5, cy = 1687.5;
	std::vector<SpawnMoleculeRequest> reqs;
	for (int cluster = 0; cluster < 2; ++cluster) {
		const double cx = (cluster == 0) ? c1x : c2x;
		for (int iy = 0; iy < 10; ++iy) {
			for (int ix = 0; ix < 10; ++ix) {
				reqs.push_back({ WATER_TYPE,
					cx + (ix - 4.5) * 4.0, cy + (iy - 4.5) * 4.0,
					0.0f, 0.0f, 0.0f, 0.0f });
			}
		}
	}
	expect("spawned 200", spawn_all(reqs) == 200);

	// Phase 1 — G=0 control: with LJ off and zero velocities NOTHING moves.
	SimAPI_SetGravityG(0.0f);
	SimAPI_Update();   // applies the spawn (dormant fields)
	for (int i = 0; i < 50; ++i) SimAPI_Update();
	LmolDump d0;
	expect("dump (control)", SimAPI_DebugDumpMolecules(harness::out_path("selfgrav_0.bin").c_str()) == 1
		&& load_lmol_dump(harness::out_path("selfgrav_0.bin").c_str(), d0));
	{
		double max_speed = 0;
		for (const auto& d : d0.domains)
			for (const auto& v : d.vel)
				max_speed = std::max(max_speed, (double)std::hypot(v.x, v.y));
		expect("G=0 control: all velocities exactly 0", max_speed == 0.0);
	}
	double a0x, a0y, b0x, b0y;
	expect("clusters found (t0)",
		disk_com(d0, c1x, cy, 40.0, a0x, a0y) && disk_com(d0, c2x, cy, 40.0, b0x, b0y));
	const double dist0 = std::hypot(b0x - a0x, b0y - a0y);

	// Phase 2 — G on: clusters must approach.
	SimAPI_SetGravityG(50.0f);
	for (int i = 0; i < 300; ++i) SimAPI_Update();
	LmolDump d1;
	expect("dump (after G)", SimAPI_DebugDumpMolecules(harness::out_path("selfgrav_1.bin").c_str()) == 1
		&& load_lmol_dump(harness::out_path("selfgrav_1.bin").c_str(), d1));
	double a1x, a1y, b1x, b1y;
	expect("clusters found (t1)",
		disk_com(d1, a0x, a0y, 60.0, a1x, a1y) && disk_com(d1, b0x, b0y, 60.0, b1x, b1y));
	const double dist1 = std::hypot(b1x - a1x, b1y - a1y);
	std::printf("  cluster distance: %.3f -> %.3f (%.1f%%)\n",
		dist0, dist1, 100.0 * (dist1 - dist0) / dist0);
	expect("clusters approached (> 3%)", dist1 < dist0 * 0.97);

	// Momentum drift of the whole scene stays tiny.
	const SceneMetrics m1 = compute_metrics(d1);
	const double p_mag = std::hypot(m1.px, m1.py);
	std::printf("  |P| = %.4e, scale sum m|v| = %.4e\n", p_mag, m1.sum_m_speed);
	expect("momentum drift < 1% of scale", p_mag < 0.01 * std::max(m1.sum_m_speed, 1e-12));

	SimAPI_DebugSetLJInteraction(1);
	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	SimAPI_Shutdown();
	return ok ? 0 : 1;
}

// ============================================================================
// Shared rotating-cloud builder (collapse prototype + gravmeasure).
// Uniform disk of Water, solid-body-fraction rotation against the p=2
// self-gravity of the enclosed mass.
// ============================================================================
namespace {
	struct CloudSpec {
		int    zone_min_dom;
		int    zone_size;
		double radius;
		int    nmol;
		float  g;
		double rot_fraction;   // v = rot_fraction * v_circ(edge) * (r/R)
		double thermal;        // isotropic velocity dispersion (absolute units)
		unsigned seed;
		int    law_p = 2;      // force law (edge acceleration = G·M/R^p)
	};

	static bool spawn_cloud(const CloudSpec& c) {
		const double cx = (c.zone_min_dom + c.zone_size * 0.5) * DOMAIN_EDGE;
		const double cy = cx;
		const double total_mass = c.nmol * WATER_MASS;
		const double a_edge = c.g * total_mass / std::pow(c.radius, (double)c.law_p);
		const double v_edge = c.rot_fraction * std::sqrt(std::max(a_edge * c.radius, 0.0));
		std::printf("  cloud: N=%d R=%.0f G=%.3f a_edge=%.3f v_edge=%.2f\n",
			c.nmol, c.radius, c.g, a_edge, v_edge);

		// Jittered-grid placement: random-uniform sampling creates arbitrarily
		// close LJ overlaps, and the violent first-updates relaxation bleeds
		// angular momentum through the clamps (measured L/L0 -> 0.37 within
		// 300 updates). A grid at the disk's mean pitch with sub-pitch jitter
		// keeps the density profile while starting overlap-free.
		std::mt19937 rng(c.seed);
		std::uniform_real_distribution<double> uni(0.0, 1.0);
		std::normal_distribution<double> gauss(0.0, c.thermal);
		const double pitch = std::sqrt(3.14159265358979 * c.radius * c.radius
			/ std::max(c.nmol, 1));
		std::vector<SpawnMoleculeRequest> reqs;
		reqs.reserve(c.nmol);
		const int half_cells = static_cast<int>(c.radius / pitch) + 1;
		for (int gy = -half_cells; gy <= half_cells && static_cast<int>(reqs.size()) < c.nmol; ++gy) {
			for (int gx = -half_cells; gx <= half_cells && static_cast<int>(reqs.size()) < c.nmol; ++gx) {
				const double x = cx + gx * pitch + (uni(rng) - 0.5) * pitch * 0.5;
				const double y = cy + gy * pitch + (uni(rng) - 0.5) * pitch * 0.5;
				const double r = std::hypot(x - cx, y - cy);
				if (r > c.radius) continue;
				const double v = v_edge * (r / c.radius);
				const double phi = std::atan2(y - cy, x - cx);
				const float vx = static_cast<float>(-v * std::sin(phi)
					+ (c.thermal > 0.0 ? gauss(rng) : 0.0));
				const float vy = static_cast<float>( v * std::cos(phi)
					+ (c.thermal > 0.0 ? gauss(rng) : 0.0));
				reqs.push_back({ WATER_TYPE, x, y, vx, vy, 0.0f, 0.0f });
			}
		}
		const int accepted = spawn_all(reqs);
		std::printf("  spawned %d (target %d)\n", accepted, c.nmol);
		return accepted == static_cast<int>(reqs.size()) && accepted > 0;
	}
}

// ============================================================================
// collapse [p] — §4.1 prototype: run with p=1 and p=2, the owner picks the
// default BY LOOK (the numeric trace here is a sanity companion). Also
// measures the F11-R10 overhead: timed G-on vs G-off segments at the end.
// ============================================================================
int RunCollapsePrototype(int law_p, int nmol, int updates, int cells_per_domain)
{
	std::printf("\n=== Collapse prototype (p=%d, N=%d, %d updates, cells=%d) ===\n",
		law_p, nmol, updates, cells_per_domain);
	// Match the edge acceleration across the two laws (a = G·M/R^p): the same
	// G under p=1 is ~R× stronger at range — the first p=1 run at the p=2 G
	// collapsed into cap-overflow storms within one metric interval.
	const double R = 1000.0;
	const double a_edge_target = 1.6;
	const double total_mass = static_cast<double>(nmol) * WATER_MASS;
	const float G = static_cast<float>(a_edge_target
		* std::pow(R, static_cast<double>(law_p)) / total_mass);
	if (!init_empty_world(G, law_p, cells_per_domain)) return 1;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	if (!make_zone(20, 30)) { SimAPI_Shutdown(); return 1; }

	CloudSpec cloud{ 20, 30, R, nmol, G, 0.7, 1.0, 12345u, law_p };
	if (!spawn_cloud(cloud)) { SimAPI_Shutdown(); return 1; }
	SimAPI_Update();   // apply spawn

	LmolDump d0;
	if (SimAPI_DebugDumpMolecules(harness::out_path("collapse_0.bin").c_str()) != 1
		|| !load_lmol_dump(harness::out_path("collapse_0.bin").c_str(), d0)) { SimAPI_Shutdown(); return 1; }
	const SceneMetrics m0 = compute_metrics(d0);
	std::printf("  t0: N=%.0f  I=%.4e  L=%.4e  |P|=%.3e\n",
		m0.n, m0.inertia, m0.l_z, std::hypot(m0.px, m0.py));

	const int interval = (updates >= 1000) ? updates / 5 : updates;
	int done = 0;
	while (done < updates) {
		const int chunk = std::min(interval, updates - done);
		for (int i = 0; i < chunk; ++i) SimAPI_Update();
		done += chunk;
		LmolDump di;
		if (SimAPI_DebugDumpMolecules(harness::out_path("collapse_i.bin").c_str()) == 1
			&& load_lmol_dump(harness::out_path("collapse_i.bin").c_str(), di)) {
			const SceneMetrics mi = compute_metrics(di);
			std::printf("  t=%5d: N=%.0f  I/I0=%.4f  L/L0=%.4f  |dP|/scale=%.3e\n",
				done, mi.n, mi.inertia / m0.inertia, mi.l_z / m0.l_z,
				std::hypot(mi.px - m0.px, mi.py - m0.py) / std::max(m0.sum_m_speed, 1e-12));
		}
	}

	// F11-R10 overhead on THIS scene: timed segments, G on vs G off.
	auto time_updates = [](int n) {
		const auto t0 = std::chrono::high_resolution_clock::now();
		for (int i = 0; i < n; ++i) SimAPI_Update();
		const auto t1 = std::chrono::high_resolution_clock::now();
		return std::chrono::duration<double, std::milli>(t1 - t0).count() / n;
	};
	for (int i = 0; i < 20; ++i) SimAPI_Update();   // settle
	const double ms_on = time_updates(200);
	SimAPI_SetGravityG(0.0f);
	for (int i = 0; i < 20; ++i) SimAPI_Update();
	const double ms_off = time_updates(200);
	std::printf("  wall-clock: G-on %.3f ms/update, G-off %.3f ms/update, overhead %.1f%%\n",
		ms_on, ms_off, 100.0 * (ms_on - ms_off) / ms_off);

	cudaDeviceSynchronize();
	const bool clean = (cudaGetLastError() == cudaSuccess);
	std::printf("  RESULT: %s (owner picks the default p BY LOOK — run both)\n",
		clean ? "COMPLETED" : "CUDA ERROR");
	SimAPI_Shutdown();
	return clean ? 0 : 1;
}

// ============================================================================
// gravmeasure — F11-R7/R8 over a gravity-only rotating cloud (LJ off).
// ============================================================================
int RunGravityMeasure(int updates)
{
	// Scene note: gravity-only (no LJ pressure) — a cold disk clumps into
	// runaway densities and the run degrades into cap-overflow storms. The
	// measurement scene is kept DYNAMICALLY MILD (small G + full rotational
	// support + thermal dispersion): R7/R8 measure SOLVER momentum leaks,
	// not collapse physics.
	std::printf("\n=== Gravity ΔP/ΔL measurement (%d updates, LJ off) ===\n", updates);
	const float G = 0.02f;
	if (!init_empty_world(G, 2)) return 1;
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) {
		std::printf("  %-52s : %s\n", what, cond ? "OK" : "FAIL");
		if (!cond) ok = false;
	};

	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	SimAPI_DebugSetLJInteraction(0);
	if (!make_zone(20, 16)) { SimAPI_Shutdown(); return 1; }

	CloudSpec cloud{ 20, 16, 500.0, 50000, G, 1.0, 2.0, 777u };
	if (!spawn_cloud(cloud)) { SimAPI_Shutdown(); return 1; }
	SimAPI_Update();

	LmolDump d0;
	expect("dump t0", SimAPI_DebugDumpMolecules(harness::out_path("gravmeasure_0.bin").c_str()) == 1
		&& load_lmol_dump(harness::out_path("gravmeasure_0.bin").c_str(), d0));
	const SceneMetrics m0 = compute_metrics(d0);

	const auto t_start = std::chrono::high_resolution_clock::now();
	for (int i = 0; i < updates; ++i) SimAPI_Update();
	const auto t_end = std::chrono::high_resolution_clock::now();

	LmolDump d1;
	expect("dump t1", SimAPI_DebugDumpMolecules(harness::out_path("gravmeasure_1.bin").c_str()) == 1
		&& load_lmol_dump(harness::out_path("gravmeasure_1.bin").c_str(), d1));
	const SceneMetrics m1 = compute_metrics(d1);

	const double dp = std::hypot(m1.px - m0.px, m1.py - m0.py);
	const double p_scale = std::max(m0.sum_m_speed, 1e-12);
	const double dl_rel = std::abs(m1.l_z - m0.l_z) / std::max(std::abs(m0.l_z), 1e-12);
	std::printf("  N: %.0f -> %.0f\n", m0.n, m1.n);
	std::printf("  |ΔP| = %.4e, scale = %.4e -> %.3f%% (limit 1%%)\n",
		dp, p_scale, 100.0 * dp / p_scale);
	std::printf("  L: %.6e -> %.6e -> |ΔL/L| = %.3f%% (limit 5%%)\n",
		m0.l_z, m1.l_z, 100.0 * dl_rel);
	std::printf("  wall: %.1f s (%.3f ms/update)\n",
		std::chrono::duration<double>(t_end - t_start).count(),
		std::chrono::duration<double, std::milli>(t_end - t_start).count() / updates);

	expect("molecule count conserved", m0.n == m1.n);
	expect("F11-R7 |ΔP| <= 1% of Σm|v|", dp <= 0.01 * p_scale);
	expect("F11-R8 |ΔL/L| <= 5%", dl_rel <= 0.05);

	SimAPI_DebugSetLJInteraction(1);
	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	SimAPI_Shutdown();
	return ok ? 0 : 1;
}

// ============================================================================
// gravrms — F11-R9: module (grid + COM tier) vs exact pairwise softened
// forces on a frozen random configuration. The LFLD dump re-runs the fields
// prep on the current canonical arrays, so it is index-aligned with LMOL.
// ============================================================================
int RunGravityRms(int n, int cells_per_domain)
{
	std::printf("\n=== Gravity RMS force error (N=%d, cells=%d) ===\n", n, cells_per_domain);
	if (!init_empty_world(1.0f, 2, cells_per_domain)) return 1;
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) {
		std::printf("  %-52s : %s\n", what, cond ? "OK" : "FAIL");
		if (!cond) ok = false;
	};

	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	SimAPI_DebugSetLJInteraction(0);
	if (!make_zone(20, 10)) { SimAPI_Shutdown(); return 1; }

	// Random uniform square, margin one domain inside the zone.
	std::mt19937 rng(4242u);
	const double lo = 21 * DOMAIN_EDGE, hi = 29 * DOMAIN_EDGE;
	std::uniform_real_distribution<double> uni(lo, hi);
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(n);
	for (int i = 0; i < n; ++i) {
		reqs.push_back({ WATER_TYPE, uni(rng), uni(rng), 0.0f, 0.0f, 0.0f, 0.0f });
	}
	expect("spawned all", spawn_all(reqs) == n);
	SimAPI_Update();

	expect("dumps", SimAPI_DebugDumpMolecules(harness::out_path("gravrms_mol.bin").c_str()) == 1
		&& SimAPI_DebugDumpFieldAccel(harness::out_path("gravrms_e.bin").c_str()) == 1);
	LmolDump mol;
	LfldDump fld;
	if (!load_lmol_dump(harness::out_path("gravrms_mol.bin").c_str(), mol) || !load_lfld_dump(harness::out_path("gravrms_e.bin").c_str(), fld)) {
		SimAPI_Shutdown();
		return 1;
	}

	// Flatten (world position, module E) pairs, index-aligned per domain.
	std::vector<double> px, py;
	std::vector<float2> e_mod;
	for (size_t d = 0; d < mol.domains.size(); ++d) {
		const auto& dm = mol.domains[d];
		if (dm.pos.empty()) continue;
		if (d >= fld.domains.size() || fld.domains[d].e.size() != dm.pos.size()) {
			continue;   // outside the field rect (empty camera domains)
		}
		for (size_t i = 0; i < dm.pos.size(); ++i) {
			px.push_back(dm.offset.x * DOMAIN_EDGE + dm.pos[i].x);
			py.push_back(dm.offset.y * DOMAIN_EDGE + dm.pos[i].y);
			e_mod.push_back(fld.domains[d].e[i]);
		}
	}
	expect("all molecules inside the field rect",
		static_cast<int>(px.size()) == n);

	// Exact pairwise reference (double, same law + softening, no cutoffs).
	const double eps = fcfg::GRAVITY_EPS_SOFT_DEFAULT;
	const double eps_sq = eps * eps;
	double num = 0.0, den = 0.0;
	const int count = static_cast<int>(px.size());
	for (int i = 0; i < count; ++i) {
		double ex = 0.0, ey = 0.0;
		for (int j = 0; j < count; ++j) {
			if (j == i) continue;
			const double rx = px[j] - px[i];
			const double ry = py[j] - py[i];
			const double soft = rx * rx + ry * ry + eps_sq;
			const double inv = 1.0 / (soft * std::sqrt(soft));
			ex += WATER_MASS * rx * inv;
			ey += WATER_MASS * ry * inv;
		}
		const double dx = e_mod[i].x - ex;
		const double dy = e_mod[i].y - ey;
		num += dx * dx + dy * dy;
		den += ex * ex + ey * ey;
	}
	const double rms_rel = std::sqrt(num / std::max(den, 1e-30));
	std::printf("  RMS relative force error = %.3f%% (anchor: <= 8%%)\n", 100.0 * rms_rel);
	expect("F11-R9 RMS <= 8% (regression anchor)", rms_rel <= 0.08);

	SimAPI_DebugSetLJInteraction(1);
	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	SimAPI_Shutdown();
	return ok ? 0 : 1;
}
