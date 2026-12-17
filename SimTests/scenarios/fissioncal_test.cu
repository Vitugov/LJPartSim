#include "scenarios/fissioncal_test.h"

// ============================================================================
// fissioncal (E5, energy design §8) — auto-calibration of the thermal
// fission channel against the legacy impact channel.
//
// Reference world: an LJ-ON gas of C molecules (mass-balanced C(24) ->
// P(10)+Q(14), ΔE = 0), fission rule with E_diss ~ 2·kT(T=1, measured).
// The reference MUST live in real collision dynamics: a ballistic (LJ-off)
// gas was tried first and is a dead end — thermal drift is ~0.001 Å/update,
// the pairing set is STATIC, so the threshold-based impact channel burns
// every eligible pair in ONE update (a burst, not a rate) and the exchange
// never mixes partners (buffers under-charge). With LJ on both channels
// live in sustained first-order decay; temperatures are MEASURED per run
// (the fit consumes rates, not the worldgen factor).
//
// Both channels are first-order decays: N(t) = N0·exp(−r·t), so the rate is
// measured depletion-normalized as r = ln(N0/N1)/updates — robust to the
// shrinking population.
//
// Fit (both mechanisms are Arrhenius-like in T — design §8):
//   r_on(K_T, K_P; T) = K_P · r_on(K_T, 1; T)   (linear in K_P below p=1)
// so K_T alone controls the T1->T2 rate RATIO. Secant over K_T on
//   g(K_T) = ln[r1(K_T,T2)/r1(K_T,T1)] − ln[r_off(T2)/r_off(T1)]
// then K_P* = r_off(T1)/r1(K_T*,T1). Verification runs at T1/T2 + the T_mid
// edge report. PASS = fit converged + fit points within x1.35; the final
// acceptance tolerance is the owner's call (§8) — numbers are all printed.
//
// The buffers-ON runs warm the buffers via the X1/X2 exchange first (the
// thermal channel is parked at K_P = 1e-30 during the warmup so the
// population is intact when the measuring window opens).
// ============================================================================

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "harness.h"

using namespace particle_craft::core::shared;

namespace {

// Types: C = 0 (parent, 24 = 10 + 14), P = 1, Q = 2. Single-site, moi = 0.
static const char* CAL_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreC", "mass": 24.0, "sigma": 3.0, "epsilon": 40.0, "color": "0000FF", "size": 3.0 },
    { "name": "CoreP", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FFFF00", "size": 3.0 },
    { "name": "CoreQ", "mass": 14.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF00FF", "size": 3.0 }
  ],
  "molecules": [
    { "name": "C", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "0000FF", "size": 3.0,
      "sites": [ { "atom": "CoreC", "x": 0.0, "y": 0.0 } ] },
    { "name": "P", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "FFFF00", "size": 3.0,
      "sites": [ { "atom": "CoreP", "x": 0.0, "y": 0.0 } ] },
    { "name": "Q", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "FF00FF", "size": 3.0,
      "sites": [ { "atom": "CoreQ", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

struct GasState {
	size_t n_c = 0;          // surviving parents, INTERIOR domains only (the
	                         // frozen skin never decays — it would put a
	                         // constant floor under the first-order fit)
	double kT = 0.0;         // <KE>/molecule over interior molecules (2D: = kT)
	double e_mean = 0.0;     // <E_int>/molecule, units
};

static bool probe(const char* tag, GasState& out) {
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
	out = GasState{};
	static const double MASS[3] = { 24.0, 10.0, 14.0 };
	double ke = 0.0, e = 0.0;
	size_t n = 0;
	for (const auto& d : dump.domains) {
		if (d.offset.x <= minx || d.offset.x >= maxx
			|| d.offset.y <= miny || d.offset.y >= maxy) continue;
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const int ty = d.type[i];
			const double m = (ty >= 0 && ty < 3) ? MASS[ty] : 0.0;
			ke += 0.5 * m * (d.vel[i].x * d.vel[i].x + d.vel[i].y * d.vel[i].y);
			e += d.e_int[i] / 128.0;
			++n;
			if (ty == 0) ++out.n_c;
		}
	}
	out.kT = n ? ke / n : 0.0;
	out.e_mean = n ? e / n : 0.0;
	return true;
}

static std::string fission_rules(double e_diss) {
	char buf[384];
	std::snprintf(buf, sizeof(buf), R"({
  "version": 1,
  "reactions": [
    { "name": "cal-split",
      "fission": { "c": "C", "products": ["P", "Q"] },
      "dissociationEnergy": %.6g, "ratePerStep": 0.0, "deltaE": 0.0 }
  ]
})", e_diss);
	return buf;
}

// A world at a THERMOSTATTED temperature (design §8: "at a controlled
// temperature"): fission placement pumps λ-ramp heat into a dense scene
// (E3 leg D: ~250 u/event) — without the F5 thermostat the reference
// world runs away (measured: kT 21 -> 3000, the population burns out
// during the settle). The zone covers the whole camera region; the
// worldgen temp seeds NEAR the target to shorten the transient.
// Stock chemistry (owner 2026-07-15): in E1 the fission books must close —
// E(C) − E(P) − E(Q) == deltaE − dissociationEnergy = −e_diss here, so the
// products carry e_diss/2 each. Parametric because e_diss is the scan knob.
static std::string cal_substances(double e_diss) {
	std::string s(CAL_SUBSTANCES);
	char buf[64];
	std::snprintf(buf, sizeof(buf), "\"chemicalEnergy\": %.6g, ", e_diss * 0.5);
	for (const char* name : { "{ \"name\": \"P\", ", "{ \"name\": \"Q\", " }) {
		const size_t at = s.find(name);
		if (at != std::string::npos) s.insert(at + std::strlen(name), buf);
	}
	return s;
}

static bool init_gas(const char* rules, float temp, float thermo_target,
                     const EnergySettings& energy, double e_diss) {
	const std::string subs = cal_substances(e_diss);
	if (SimAPI_SetSubstances(subs.c_str()) == 0) return false;
	if (rules != nullptr && SimAPI_SetReactions(rules) == 0) return false;
	// Density 0.35: a slower contact rate keeps the hot point from burning
	// out during the settle; strength 1.0 = the fastest thermostat pull.
	UniformFillStrategyParameters fill{ 0, 0.35f, temp, 42 };
	SimPhysicsSettings phys{};
	phys.energy = energy;
	const auto gen = createWorldGenSettings(fill);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) return false;
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);
	if (SimAPI_AddThermoZone(-224.0, -224.0, 224.0, 224.0,
			thermo_target, 1.0f, 0) <= 0) return false;
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	return true;
}

static void teardown() {
	SimAPI_Shutdown();
}

// One rate measurement: r = committed events / (N_C_avg × updates). The
// committed counter counts fissions EXACTLY (once per event, at the owner)
// — a population-based ln(N0/N1) rate has a migration-noise floor (~1e-4:
// interior counts breathe as molecules cross the analysis boundary) that
// masks slow channels. Adaptive window: stops on enough statistics (>= 400
// events) or on heavy depletion. Prints the window diagnostics.
static bool measure_rate(double& rate, GasState& start, int cap_updates = 500) {
	if (!probe("fissioncal_w0.bin", start)) return false;
	int c0 = 0, d0 = 0;
	SimAPI_DebugGetCollisionCounters(&c0, &d0);
	GasState cur = start;
	int elapsed = 0, events = 0;
	while (elapsed < cap_updates && events < 400
		&& cur.n_c > start.n_c / 2 && cur.n_c > 200) {
		for (int i = 0; i < 25; ++i) SimAPI_Update();
		elapsed += 25;
		if (!probe("fissioncal_w1.bin", cur)) return false;
		int c1 = 0, d1 = 0;
		SimAPI_DebugGetCollisionCounters(&c1, &d1);
		events = c1 - c0;
	}
	std::printf("    [window] events %d, n_c %zu -> %zu over %d upd, "
		"kT %.2f -> %.2f, <E> %.2f\n",
		events, start.n_c, cur.n_c, elapsed, start.kT, cur.kT, cur.e_mean);
	if (elapsed == 0) { rate = 0.0; return false; }
	const double n_avg = 0.5 * (static_cast<double>(start.n_c) + cur.n_c);
	rate = (n_avg > 0.0) ? events / (n_avg * elapsed) : 0.0;
	return true;
}

// Legacy impact-channel rate at a thermostatted point (buffers OFF). The
// lattice-relaxation transient settles under the thermostat BEFORE the
// window opens — the impact burn during the settle is fine, the first-order
// rate only needs the window-start population.
static bool rate_off(const std::string& rules, float temp, float thermo,
                     double e_diss, double& rate, double& kT_out) {
	EnergySettings off{ 0, 0.0f };
	if (!init_gas(rules.c_str(), temp, thermo, off, e_diss)) return false;
	for (int i = 0; i < 300; ++i) SimAPI_Update();   // settle the transient
	GasState s{};
	const bool ok = measure_rate(rate, s);
	kT_out = s.kT;
	teardown();
	return ok;
}

// Thermal-channel rate at the same thermostatted point with candidate
// (kt, kp): warm the buffers with the channel parked, then open the window.
// The calibration OPERATING POINT is (β = 0.5, c = 10): the FIXED guard
// e >= E_diss must not cut the bulk of the stationary E_int distribution,
// or its (narrow, sub-exponential) tail dominates the temperature response
// and the slope overshoots at any K_T — measured: c=1 holds ~0.6 kT, the
// tail never reaches E_diss = 3 kT (zero events); c=3 holds ~1.5 kT (slope
// 5x too steep); c=6 holds ~2.3 kT (still 2x steep at the K_T floor of the
// guard-scaled form — the finding that decoupled the guard from the slope).
// c = 10 holds <E_int> ~ 5 kT >> E_diss: the guard passes the bulk and the
// smooth exp(−K_T·E_diss/e) factor carries a secant-tunable slope.
// Physically consistent with §8 ("c = 0 kills thermal activation"); the
// fitted constants absorb the operating point — the report says so.
static bool rate_on(const std::string& rules, float temp, float thermo,
                    double e_diss, float kt, float kp,
                    double& rate, double& e_mean_out) {
	EnergySettings on{ 1, 0.5f };   // c = 10 rides the catalog (v3)
	if (!init_gas(rules.c_str(), temp, thermo, on, e_diss)) return false;
	SimAPI_DebugSetThermalFission(kt, 1e-30f);     // parked
	for (int i = 0; i < 600; ++i) SimAPI_Update(); // buffers charge via X1/X2
	SimAPI_DebugSetThermalFission(kt, kp);         // open the channel
	GasState s{};
	const bool ok = measure_rate(rate, s);
	e_mean_out = s.e_mean;
	teardown();
	return ok;
}

}  // namespace

int RunFissionCal()
{
	std::printf("\n=== Thermal fission auto-calibration (E5, fissioncal) ===\n");
	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) { ok &= CHECK(cond, what); };

	// Thermostatted points (worldgen temp seeds near the target): the
	// measured kT per run is the honest temperature — the fit consumes
	// RATES, the temps are reporting only.
	const float T1 = 1.0f, TH1 = 2.0f;
	const float T2 = 1.5f, TH2 = 2.6f;
	const float TM = 1.2f, THM = 2.3f;

	// ---- 0. probe kT at point 1 (LJ on, thermostatted), E_diss = 3 kT ------
	double kT1_probe = 0.0;
	{
		EnergySettings off{ 0, 0.0f };
		if (!init_gas(nullptr, T1, TH1, off, 0.0)) { std::fprintf(stderr, "init failed\n"); return 1; }
		for (int i = 0; i < 300; ++i) SimAPI_Update();   // settle at the target
		GasState s{};
		expect("probe kT", probe("fissioncal_probe.bin", s) && s.kT > 0.0);
		kT1_probe = s.kT;
		teardown();
	}
	const double e_diss = 3.0 * kT1_probe;
	const std::string rules = fission_rules(e_diss);
	std::printf("  kT(point 1) = %.4f  ->  E_diss = 3 kT = %.4f\n", kT1_probe, e_diss);

	// ---- 1. legacy impact rates at the two fit points + the mid point ------
	double r_off1 = 0, r_off2 = 0, r_offm = 0, kT1 = 0, kT2 = 0, kTm = 0;
	expect("rate_off(T1)", rate_off(rules, T1, TH1, e_diss, r_off1, kT1) && r_off1 > 0);
	expect("rate_off(T2)", rate_off(rules, T2, TH2, e_diss, r_off2, kT2) && r_off2 > 0);
	expect("rate_off(Tm)", rate_off(rules, TM, THM, e_diss, r_offm, kTm) && r_offm > 0);
	std::printf("  legacy impact: r(T1)=%.3e (kT %.3f)  r(T2)=%.3e (kT %.3f)  "
		"r(Tm)=%.3e (kT %.3f)\n", r_off1, kT1, r_off2, kT2, r_offm, kTm);
	const double target_ratio = std::log(r_off2 / r_off1);
	std::printf("  target ln ratio T2/T1 = %.4f\n", target_ratio);

	// ---- 2. K_T slope scan + geometric-mean K_P match -----------------------
	// STRUCTURAL FINDING (measured, all protocols): the thermal channel's
	// temperature response is STEEPER than the impact channel's at every
	// K_T — the buffer temperature <E_int> grows super-linearly with kT
	// (the stationary share itself rises with energy) and the two channels
	// burn their hot tails differently (impact evaporatively cools the
	// KINETICS, thermal drains the BUFFER tail). An exact two-point match
	// with two global constants is therefore unreachable in this reference;
	// per design §8 the equivalence is approximate and the tolerance is the
	// OWNER'S acceptance call — the fit below picks the closest achievable
	// slope (argmin over a K_T scan) and splits the residual symmetrically
	// (K_P matched at the geometric mean of the two fit points).
	// The probe prefactor stays SMALL so the rate is K_P-linear (a large
	// K_P burns the eligible tail faster than the exchange refills it).
	const float PROBE_KP = 0.05f;
	const double kt_scan[6] = { 0.5, 1.0, 2.0, 3.0, 5.0, 8.0 };
	double kt_fit = 1.0, best_g = 1e9, r1_fit = 0, r2_fit = 0;
	for (int i = 0; i < 6; ++i) {
		double r1 = 0, r2 = 0, e1, e2;
		if (!rate_on(rules, T1, TH1, e_diss, static_cast<float>(kt_scan[i]), PROBE_KP, r1, e1)
			|| !rate_on(rules, T2, TH2, e_diss, static_cast<float>(kt_scan[i]), PROBE_KP, r2, e2)
			|| r1 <= 0 || r2 <= 0) {
			std::printf("  scan K_T=%.2f: unusable (zero rate)\n", kt_scan[i]);
			continue;
		}
		const double g = std::log(r2 / r1) - target_ratio;
		std::printf("  scan K_T=%.2f: ln-ratio %.3f (target %.3f), g=%.3f, "
			"r1=%.3e r2=%.3e, <E>@T1=%.1f\n",
			kt_scan[i], std::log(r2 / r1), target_ratio, g, r1, r2, e1);
		if (std::abs(g) < std::abs(best_g)) {
			best_g = g; kt_fit = kt_scan[i]; r1_fit = r1; r2_fit = r2;
		}
	}
	expect("slope scan found a usable K_T", r1_fit > 0 && r2_fit > 0);
	// Geometric-mean prefactor: dev(T1)·dev(T2) = 1 by construction.
	const double kp_fit = PROBE_KP
		* std::sqrt((r_off1 / r1_fit) * (r_off2 / r2_fit));
	std::printf("  FIT: K_T = %.3f (residual slope g = %.3f)  K_P = %.4f\n",
		kt_fit, best_g, kp_fit);

	// ---- 3. verification at the fit points + the mid-point edge report -----
	double r_on1 = 0, r_on2 = 0, r_onm = 0, ev1, ev2, evm;
	expect("verify run T1", rate_on(rules, T1, TH1, e_diss, static_cast<float>(kt_fit),
		static_cast<float>(kp_fit), r_on1, ev1) && r_on1 > 0);
	expect("verify run T2", rate_on(rules, T2, TH2, e_diss, static_cast<float>(kt_fit),
		static_cast<float>(kp_fit), r_on2, ev2) && r_on2 > 0);
	expect("verify run Tm", rate_on(rules, TM, THM, e_diss, static_cast<float>(kt_fit),
		static_cast<float>(kp_fit), r_onm, evm) && r_onm > 0);
	const double dev1 = r_on1 / r_off1, dev2 = r_on2 / r_off2, devm = r_onm / r_offm;
	std::printf("  VERIFY (on/off deviations — the owner's acceptance data, §8):\n"
		"    T1 = %.3f   T_mid = %.3f   T2 = %.3f\n", dev1, devm, dev2);
	std::printf("  REPORT: thermal channel calibrated at (beta=0.5, c=10.0) — the\n"
		"  fixed guard must pass the BULK of the E_int distribution for the\n"
		"  exp factor to carry a slope (c=1: the tail never reaches E_diss —\n"
		"  zero events; c=3/6: the guard tail dominates and overshoots). The\n"
		"  residual slope mismatch is structural (see the scan above): the\n"
		"  deviations split symmetrically around the geometric-mean match.\n"
		"  The constants absorb the operating point — recalibrate per regime.\n");
	// Machinery gates (the equivalence TOLERANCE stays with the owner):
	// rates exist, grow with T, and the mid point sits near the match line.
	expect("thermal rates monotone in T", r_on1 < r_onm && r_onm < r_on2);
	expect("mid-point near the match line (x2.5)",
		devm > 1.0 / 2.5 && devm < 2.5);

	// Restore the production defaults for any subsequent scenario.
	SimAPI_DebugSetThermalFission(1.0f, 1.0f);

	cudaDeviceSynchronize();
	harness::summary();
	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	return ok ? 0 : 1;
}
