#include "scenarios/energyledger_test.h"

// ============================================================================
// energyledger (E3, energy design §7) — the observability & calibration
// scenario of the E_int machinery. Four legs:
//
//   A. EXACT LEDGER (LJ off, exchange on, seeded): with no forces the world
//      Σ(T + E_int) is closed — drift over 300 updates gates the float
//      bookkeeping of X1/X2 (the integer buffer side is exact by design).
//   B. THERMOMETER (LJ on, exchange on): the MEASURED stationary buffer
//      share E/(T+E) over a grid of c, vs the ideal c/(2+c) (single-site
//      substance: two translational modes + the buffer). The table is the
//      product; sanity gates only (§6: scenes calibrate by the table, not
//      the formula).
//   C. RELAXATION TIME (LJ on): hot-seeded buffers decay to equilibrium;
//      per-update relaxation factor k(β, c) from a log-linear fit; τ = 1/k.
//      k/β estimates the effective matched-event rate per molecule (§5.1
//      β_eff) — measured from the fit, no kernel counters needed.
//   D. REACTIONS + λ (INFO, not gated per §7.5): an exothermic A+A→C world
//      with deposits + exchange; the ledger drift line includes the intro-λ
//      ramp contribution and is REPORTED, not gated.
//
// Substance: own single-site catalog (moi = 0 ⇒ R ≡ 0) — the ledger is
// computable test-side from the LMOL dump alone.
// Analysis excludes boundary domains of the active set (the frozen skin
// holds seeded buffers forever); leg A sums the WHOLE set (the skin holds
// both T and E constant, the sum stays closed).
// ============================================================================

#include <chrono>
#include <cmath>
#include <cstdio>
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

// Types: G = 0 (inert gas), A = 1 (fuel), C = 2 (product, mass-balanced 2xA).
static const char* LEDGER_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreG", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "888888", "size": 3.0 },
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0 },
    { "name": "CoreC", "mass": 20.0, "sigma": 3.4, "epsilon": 40.0, "color": "0000FF", "size": 3.4 }
  ],
  "molecules": [
    { "name": "G", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "888888", "size": 3.0,
      "sites": [ { "atom": "CoreG", "x": 0.0, "y": 0.0 } ] },
    { "name": "A", "momentOfInertia": 0.0, "chemicalEnergy": 25.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "C", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "0000FF", "size": 3.4,
      "sites": [ { "atom": "CoreC", "x": 0.0, "y": 0.0 } ] }
  ]
})json";
static const double LEDGER_MASS[3] = { 10.0, 10.0, 20.0 };

static const char* AA_RULES = R"json({
  "version": 1,
  "reactions": [
    { "name": "aa-fuse",
      "fusion": { "a": "A", "b": "A", "products": ["C"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 0.05, "deltaE": 50.0 }
  ]
})json";

struct WorldMetrics {
	double t_whole = 0.0, e_whole = 0.0;      // kinetic / buffer energy, units
	double t_inner = 0.0, e_inner = 0.0;
	size_t n_whole = 0, n_inner = 0;
};

static bool measure(const char* tag, WorldMetrics& out) {
	const std::string path = harness::out_path(tag);
	cudaDeviceSynchronize();
	if (SimAPI_DebugDumpMolecules(path.c_str(), 0) != 1) return false;
	LmolDump dump;
	if (!load_lmol_dump(path.c_str(), dump)) return false;
	int minx = 1 << 30, maxx = -(1 << 30), miny = 1 << 30, maxy = -(1 << 30);
	for (const auto& d : dump.domains) {
		if (d.offset.x < minx) minx = d.offset.x;
		if (d.offset.x > maxx) maxx = d.offset.x;
		if (d.offset.y < miny) miny = d.offset.y;
		if (d.offset.y > maxy) maxy = d.offset.y;
	}
	out = WorldMetrics{};
	for (const auto& d : dump.domains) {
		const bool inner = d.offset.x > minx && d.offset.x < maxx
			&& d.offset.y > miny && d.offset.y < maxy;
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const int ty = d.type[i];
			const double m = (ty >= 0 && ty < 3) ? LEDGER_MASS[ty] : 0.0;
			const double t = 0.5 * m
				* (d.vel[i].x * d.vel[i].x + d.vel[i].y * d.vel[i].y);
			const double e = d.e_int[i] / 128.0;
			out.t_whole += t; out.e_whole += e; out.n_whole++;
			if (inner) { out.t_inner += t; out.e_inner += e; out.n_inner++; }
		}
	}
	return true;
}

// Catalog v3: c is a per-molecule catalog column — the B/C grids vary it by
// re-composing the catalog per point (uniform c across the three types keeps
// the pre-v3 physics: 1 + c_i + c_j == 1 + 2c bit-exactly).
static std::string ledger_substances(float c) {
	char buf[32];
	std::snprintf(buf, sizeof(buf), "%g", c);
	std::string s = LEDGER_SUBSTANCES;
	const std::string from = "\"c\": 1,";
	const std::string to = std::string("\"c\": ") + buf + ",";
	size_t pos = 0;
	while ((pos = s.find(from, pos)) != std::string::npos) {
		s.replace(pos, from.size(), to);
		pos += to.size();
	}
	return s;
}

static bool init_world(int fill_type, const char* rules_json,
                       const EnergySettings& energy, unsigned seed,
                       float c = 1.0f) {
	if (SimAPI_SetSubstances(ledger_substances(c).c_str()) == 0) {
		std::fprintf(stderr, "energyledger: SetSubstances failed\n");
		return false;
	}
	if (rules_json != nullptr && SimAPI_SetReactions(rules_json) == 0) {
		std::fprintf(stderr, "energyledger: SetReactions failed\n");
		return false;
	}
	UniformFillStrategyParameters fill{ fill_type, 0.5f, 1.0f, seed };
	SimPhysicsSettings phys{};
	phys.gravity = 0.0f;
	phys.energy = energy;
	const auto gen = createWorldGenSettings(fill);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) {
		std::fprintf(stderr, "energyledger: Initialize failed\n");
		return false;
	}
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	return true;
}

// Empty world for the seam leg: camera-activated set around the origin —
// the x = 0 domain boundary sits in the middle of the active rect.
static bool init_empty_world(const EnergySettings& energy) {
	if (SimAPI_SetSubstances(ledger_substances(1.0f).c_str()) == 0) return false;
	SimPhysicsSettings phys{};
	phys.energy = energy;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) return false;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	// Poll the activation without ticking (the reactions-test zone pattern).
	for (int i = 0; i < 200; ++i) {
		std::this_thread::sleep_for(std::chrono::milliseconds(25));
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(
				harness::out_path("eledger_poll.bin").c_str()) == 1
			&& load_lmol_dump(harness::out_path("eledger_poll.bin").c_str(), d)
			&& d.domains.size() >= 36) {
			return true;
		}
	}
	return false;
}

}  // namespace

int RunEnergyLedger(bool smoke_only)
{
	std::printf("\n=== Energy ledger / thermometer / relaxation (E3)%s ===\n",
		smoke_only ? " [smoke: legs A+E]" : "");
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) { ok &= CHECK(cond, what); };

	// ---- A. exact ledger: LJ off, no reactions, seeded buffers ------------
	SECTION("A: exact ledger (LJ off)");
	{
		EnergySettings energy{ 1, 0.5f };
		if (!init_world(/*G*/0, nullptr, energy, 42)) return 1;
		SimAPI_DebugSetLJInteraction(0);
		const int seeded = SimAPI_DebugSeedEInt(0, (9u << 16) | 0xE3Au);
		std::printf("  seeded = %d molecules\n", seeded);
		expect("A seeded", seeded > 0);
		WorldMetrics m0{}, m1{};
		expect("A measure 0", measure("eledger_a0.bin", m0));
		for (int i = 0; i < 300; ++i) SimAPI_Update();
		expect("A measure 1", measure("eledger_a1.bin", m1));
		const double s0 = m0.t_whole + m0.e_whole;
		const double s1 = m1.t_whole + m1.e_whole;
		const double drift = std::abs(s1 - s0) / s0;
		std::printf("  A: Σ(T+E) %.6f -> %.6f  (T %.2f->%.2f, E %.2f->%.2f), "
			"drift %.3e, molecules %zu -> %zu\n",
			s0, s1, m0.t_whole, m1.t_whole, m0.e_whole, m1.e_whole,
			drift, m0.n_whole, m1.n_whole);
		expect("A molecules conserved", m0.n_whole == m1.n_whole);
		// PASS threshold: float bookkeeping of ~1e6 exchange events; the
		// integer buffer side is exact — drift is the velocity-write rounding
		// random walk. Measured ~1e-6..1e-5; gate with x10+ margin.
		expect("A ledger drift < 1e-4 relative", drift < 1e-4);
		SimAPI_DebugSetLJInteraction(1);
		SimAPI_Shutdown();
	}

	// ---- E. seam bit-identity tripwire (owner request, 2026-07-10) --------
	// The cross-domain transaction contract (phase contracts §6: the X1 axis
	// grouping) tested DIRECTLY: a same-type pair with EQUAL seeded buffers
	// straddles the x = 0 domain boundary. Both owners must compute the
	// bit-identical transaction, so after EVERY update the pair's buffers
	// stay equal INTEGERS and the velocities stay exact float mirrors — one
	// diverged truncation on either side of the seam splits them for good.
	// Two sub-cases cover both transfer directions: a hot pair at rest
	// (release series) and a cold approaching pair (absorption series).
	SECTION("E: seam bit-identity (X1 axis grouping)");
	{
		EnergySettings energy{ 1, 0.5f };
		auto seam_case = [&](const char* tag, float u, unsigned salt,
		                     bool expect_release) {
			if (!init_empty_world(energy)) { ok = false; return; }
			// LJ OFF: the leg isolates the EXCHANGE contract — the LJ
			// pipeline's window-local int16 quantization has no mirror
			// guarantee and would break the velocity mirror on its own.
			SimAPI_DebugSetLJInteraction(0);
			// Mirror pair about the x = 0 seam, mid-domain in y.
			SpawnMoleculeRequest req[2] = {
				{ /*G*/0, -1.6, 37.5,  u, 0.0f, 0.0f, 0.0f },
				{ /*G*/0,  1.6, 37.5, -u, 0.0f, 0.0f, 0.0f } };
			SpawnResult res[2] = {};
			expect("E spawn", SimAPI_SpawnMolecules(req, 2, res, 0) == 2);
			expect("E seeded", SimAPI_DebugSeedEInt(0, salt) == 2);
			long long e0 = -1, e_a = -1, e_b = -1;
			bool mirror_ok = true;
			int broke_at = -1;
			for (int t = 0; t < 120 && mirror_ok; ++t) {
				SimAPI_Update();
				LmolDump d;
				if (SimAPI_DebugDumpMolecules(
						harness::out_path("eledger_e.bin").c_str()) != 1
					|| !load_lmol_dump(
						harness::out_path("eledger_e.bin").c_str(), d)) {
					ok = false; return;
				}
				float2 va{}, vb{};
				e_a = -1; e_b = -1;
				for (const auto& dom : d.domains)
					for (size_t i = 0; i < dom.pos.size(); ++i) {
						const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
						if (wx < 0.0) { e_a = dom.e_int[i]; va = dom.vel[i]; }
						else          { e_b = dom.e_int[i]; vb = dom.vel[i]; }
					}
				if (e0 < 0) e0 = e_a;
				if (e_a != e_b || va.x != -vb.x || va.y != -vb.y) {
					mirror_ok = false;
					broke_at = t + 1;
				}
			}
			std::printf("  E %s: e %lld -> %lld quanta (seed %lld), mirror %s%s\n",
				tag, e0, e_a, e0, mirror_ok ? "HELD" : "BROKE",
				mirror_ok ? "" : (std::string(" at update ")
					+ std::to_string(broke_at)).c_str());
			expect("E mirror held (bit-identical transactions)", mirror_ok);
			// The tripwire must actually EXERCISE the seam: events happened.
			expect("E exchange events fired",
				expect_release ? (e_a < e0) : (e_a > e0));
			SimAPI_DebugSetLJInteraction(1);
			SimAPI_Shutdown();
		};
		// Hot pair at rest: uniform 8000*64 quanta = 4000 units each ->
		// release series until the v-cap ceiling.
		seam_case("hot/rest (release)", 0.0f, (8000u << 16) | 0x8000u | 0xE5u, true);
		// Cold approaching pair: uniform 64 quanta = 0.5 units each,
		// v_n = -1 -> absorption series while closing.
		seam_case("cold/approach (absorb)", 0.5f, (1u << 16) | 0x8000u | 0xE5u, false);
	}

	if (smoke_only) {
		cudaDeviceSynchronize();
		expect("no CUDA error at the end", cudaGetLastError() == cudaSuccess);
		harness::summary();
		std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
		return ok ? 0 : 1;
	}

	// ---- B. thermometer: stationary buffer share over a c grid ------------
	SECTION("B: thermometer (grid of c)");
	{
		const float c_grid[3] = { 0.5f, 1.0f, 3.0f };
		double frac[3] = { 0, 0, 0 };
		for (int ci = 0; ci < 3; ++ci) {
			EnergySettings energy{ 1, 0.5f };
			if (!init_world(/*G*/0, nullptr, energy, 42, c_grid[ci])) return 1;
			for (int i = 0; i < 600; ++i) SimAPI_Update();
			WorldMetrics mid{};
			expect("B measure mid", measure("eledger_b_mid.bin", mid));
			for (int i = 0; i < 600; ++i) SimAPI_Update();
			WorldMetrics fin{};
			expect("B measure fin", measure("eledger_b_fin.bin", fin));
			const double f_mid = mid.e_inner / (mid.t_inner + mid.e_inner);
			const double f_fin = fin.e_inner / (fin.t_inner + fin.e_inner);
			frac[ci] = f_fin;
			const double ideal = c_grid[ci] / (2.0 + c_grid[ci]);
			std::printf("  B: c=%.1f  share@600=%.4f  share@1200=%.4f  "
				"(ideal c/(2+c)=%.4f)  <E>=%.4f u/mol\n",
				c_grid[ci], f_mid, f_fin, ideal,
				fin.e_inner / (fin.n_inner ? fin.n_inner : 1));
			SimAPI_Shutdown();
		}
		expect("B buffers charge from thermal motion", frac[0] > 0.01);
		expect("B share monotone in c", frac[0] < frac[1] && frac[1] < frac[2]);
	}

	// ---- C. relaxation time over a (β, c) grid ----------------------------
	SECTION("C: relaxation tau (grid of beta, c)");
	{
		const float betas[2] = { 0.25f, 1.0f };
		const float cs[2] = { 1.0f, 3.0f };
		double k_table[2][2] = { { 0, 0 }, { 0, 0 } };
		for (int bi = 0; bi < 2; ++bi) {
			for (int ci = 0; ci < 2; ++ci) {
				EnergySettings energy{ 1, betas[bi] };
				if (!init_world(/*G*/0, nullptr, energy, 42, cs[ci])) return 1;
				for (int i = 0; i < 400; ++i) SimAPI_Update();   // equilibrate
				const int seeded = SimAPI_DebugSeedEInt(0, (49u << 16) | 0xE3Cu);
				expect("C seeded", seeded > 0);
				// Sample the interior buffer excess every 10 updates.
				std::vector<double> e_curve;
				for (int t = 0; t < 60; ++t) {
					WorldMetrics m{};
					if (!measure("eledger_c.bin", m)) { ok = false; break; }
					e_curve.push_back(m.e_inner);
					for (int i = 0; i < 10; ++i) SimAPI_Update();
				}
				SimAPI_Shutdown();
				if (e_curve.size() < 60) continue;
				// Asymptote from the tail; per-update k from a log-linear fit
				// over the early strong-signal segment.
				double e_inf = 0.0;
				for (int t = 50; t < 60; ++t) e_inf += e_curve[t];
				e_inf /= 10.0;
				double sum_t = 0, sum_y = 0, sum_tt = 0, sum_ty = 0;
				int n_fit = 0;
				for (int t = 0; t < 30; ++t) {
					const double ex = e_curve[t] - e_inf;
					if (ex <= 0.05 * (e_curve[0] - e_inf)) break;
					const double yl = std::log(ex);
					const double tu = t * 10.0;
					sum_t += tu; sum_y += yl; sum_tt += tu * tu; sum_ty += tu * yl;
					++n_fit;
				}
				double k = 0.0;
				if (n_fit >= 3) {
					const double slope = (n_fit * sum_ty - sum_t * sum_y)
						/ (n_fit * sum_tt - sum_t * sum_t);
					k = -slope;
				}
				k_table[bi][ci] = k;
				std::printf("  C: beta=%.2f c=%.1f  k=%.5f/upd  tau=%.0f upd  "
					"k/beta=%.5f  (excess %.1f -> inf %.1f, fit n=%d)\n",
					betas[bi], cs[ci], k, (k > 0) ? 1.0 / k : -1.0,
					k / betas[bi], e_curve[0] - e_inf, e_inf, n_fit);
			}
		}
		expect("C relaxation happens for all grid points",
			k_table[0][0] > 0 && k_table[0][1] > 0
			&& k_table[1][0] > 0 && k_table[1][1] > 0);
		// (The k-monotone-in-beta gate died with the sign rule, 2026-07-14:
		// without the rule the relaxation is ~2x faster at small beta and the
		// k(beta) curve sags toward beta = 1 — large per-event steps thrash
		// against the cross-mode transport bottleneck. The table is INFO for
		// the owner-ordered recalibration; only positivity is load-bearing.)
	}

	// ---- D. reactions + λ contribution (INFO, not gated, §7.5) ------------
	// The gate-OFF control isolates the pre-existing merge-at-distance /
	// intro-λ pump (a product placed at the pair COM lands on neighbors; the
	// λ ramp injects the overlap potential over ~33 updates) from the buffer
	// machinery's own contribution — both lines are INFO.
	SECTION("D: reactions leg (info)");
	{
		double s_drift[2] = { 0, 0 };   // [0] = gate on, [1] = gate off
		int events[2] = { 0, 0 };
		for (int off = 0; off < 2; ++off) {
			EnergySettings energy{ off ? 0 : 1, 0.5f };
			if (!init_world(/*A*/1, AA_RULES, energy, 42)) return 1;
			WorldMetrics m0{};
			expect("D measure 0", measure("eledger_d0.bin", m0));
			for (int i = 0; i < 300; ++i) SimAPI_Update();
			WorldMetrics m1{};
			expect("D measure 1", measure("eledger_d1.bin", m1));
			int committed = 0, dropped = 0;
			SimAPI_DebugGetCollisionCounters(&committed, &dropped);
			const double s0 = m0.t_whole + m0.e_whole;
			const double s1 = m1.t_whole + m1.e_whole;
			s_drift[off] = s1 - s0 - committed * 50.0;
			events[off] = committed;
			std::printf("  D(gate %s): committed=%d dropped=%d; Σ(T+E) %.1f -> %.1f "
				"(ΔE ideal %d); Σe %.1f -> %.1f; molecules %zu -> %zu\n",
				off ? "OFF" : "ON", committed, dropped, s0, s1,
				committed * 50, m0.e_whole, m1.e_whole, m0.n_whole, m1.n_whole);
			expect("D reactions fired", committed > 0);
			expect("D no capacity drops", dropped == 0);
			SimAPI_Shutdown();
		}
		// λ/V pump per event (INFO): the OFF line is the pre-existing R7-era
		// physics; ON minus OFF (per event) is the buffer machinery's own
		// footprint on the drift.
		std::printf("  D: lambda/V pump per event: gate ON %.1f u/ev, "
			"gate OFF %.1f u/ev (INFO, not gated - design §7.5)\n",
			s_drift[0] / (events[0] ? events[0] : 1),
			s_drift[1] / (events[1] ? events[1] : 1));
	}

	cudaDeviceSynchronize();
	expect("no CUDA error at the end", cudaGetLastError() == cudaSuccess);
	harness::summary();
	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	return ok ? 0 : 1;
}
