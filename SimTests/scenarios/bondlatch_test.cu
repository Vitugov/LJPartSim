// ============================================================================
// bondlatch_test.cu — the LATCH stationarity gate (schema Б′ Ф4, plan §6)
//
// The discriminating scene for the latch vs the old explicit bake. World: a
// bonded hex solid (bondLatticeFill, latticeBonds=1, temp 0, density 1 — the
// lattice sits at the blend minimum r_e, nothing moves), EVERY external
// energy door closed: exchange β = 0, no thermo zones, formation OFF, fields
// off. Then e_int is seeded UNIFORMLY into the middle of the melt window
// (DebugSeedEInt uniform mode) — a pure step stimulus for the bake.
//
// What must happen (the latch): every molecule fronts once, books the
// self-consistent step (liq := f(e_after_payment) — the integer-first
// identity), and the system FREEZES: with no external door moving e, f(e)
// equals the stored liq exactly, no molecule fronts again, liq and e_int are
// byte-identical across any number of further updates.
//
// What the OLD explicit bake did on this exact stimulus (why this scene
// exists): it stored f(e BEFORE the payment), the payment moved e away, the
// next update re-fronted — the λ = −St ringing; liq/e would keep moving for
// many updates (worse with larger St). The freeze gate is therefore run at
// three price scales, St ≈ 4 / 15 / 74 (ε_B = 80 / 160 / 600 at the Ф5 ramp
// span (1−BAND)·c·ΔT = 22.4): ringing amplitude grows with St, the latch is
// St-invariant.
//
// Gates per leg:
//   L1: the transit is REAL — ≥ 50% of molecules sit strictly inside the
//       window (0 < liq < LIQ_FULL) after the step response;
//   L2: FREEZE — liq[] and e_int[] byte-identical between update 3 and
//       update 23 after the seed (no buzz, no drift, no stalls re-firing);
//   L3: determinism ×2 — the whole leg re-run in-process lands the
//       byte-identical (liq, e_int) state (the empirical-D1 class).
// Not in the smoke set (Ф6 owns the scene roster); run manually as the Ф4
// latch gate and on latch-adjacent changes.
// ============================================================================

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <chrono>
#include <iostream>
#include <map>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "data_set/structures/base_types_declaration.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "common/meter_file.h"
#include "scenarios/bondlatch_test.h"

using namespace particle_craft::core::shared;

namespace bondlatch_test {

constexpr double VIEW = 150.0;            // 2x2 domains + halo — small and fast
constexpr unsigned FILL_SEED = 0x1A7C4A11u;
constexpr uint16_t LIQ_FULL_REPLICA = 65535;

// One leg's catalog: single-site A (mass 12, σ 3, ε 40, ᾱ 6), bondable,
// melt window {4, 8} × c = 8 → c·ΔT = 32 units; the window in raw quanta is
// [4096, 8192], mid = 6144 = 96·64 — EXACTLY representable by the uniform
// seeding mode (salt high16 = 96). Mid-window p16 ≈ 32767 sits BELOW the
// band base (45875) — the whole stand lives on the RAMP, where the latch
// books. The interior price of the hex lattice is S ≈ 3(ε_B − ε̃_M) +
// (outer LJ shells) → St = S/((1−BAND)·c·ΔT) = S/22.4 lands near the
// nominal below (Ф5 rescale: the ramp owns (1−BAND) of the window); the
// gates do not depend on its exact value.
struct Leg {
	const char* name;
	double eps_B;
	double st_nominal;
};
constexpr Leg LEGS[] = {
	{ "St4",  80.0,  4.0 },
	{ "St15", 160.0, 15.0 },
	{ "St74", 600.0, 74.0 },
};

// Uniform seed: bit 15 = uniform mode, high 16 = 96 → e = 6144 quanta.
constexpr unsigned SEED_SALT = (96u << 16) | 0x8000u;

std::string make_leg_json(double eps_B)
{
	char buf[1024];
	std::snprintf(buf, sizeof(buf),
		R"({"version":5,
		    "atoms":[{"name":"A","mass":12.0,"sigma":3.0,"epsilon":40.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":%.1f,"alpha_bar":6.0}}],
		    "molecules":[{"name":"Lat","momentOfInertia":0.0,"bondable":true,"c":8.0,
		                  "melt_window":{"T_lo":4.0,"T_hi":8.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		eps_B);
	return std::string(buf);
}

bool init_world(const std::string& json)
{
	if (SimAPI_SetSubstances(json.c_str()) == 0) {
		char err[512] = {};
		SimAPI_GetLastError(err, sizeof(err));
		std::cerr << "  SetSubstances failed: " << err << std::endl;
		return false;
	}
	BondLatticeFillStrategyParameters p{};
	p.particleType      = 0;
	p.densityFactor     = 1.0f;    // lattice at the blend minimum = at rest
	p.temperatureFactor = 0.0f;    // no thermal motion, no relative drift
	p.seed              = FILL_SEED;
	p.latticeBonds      = 1;       // the full 6-neighbour solid
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled   = 1;
	phys.bond.formation = 0;       // no births — the composition is static
	phys.energy.enabled = 1;       // О10: bonds ⇒ energy
	// The last external door, closed the legal way: β = 0 is rejected at
	// init (validator: β ∈ (0, 1]), so use a β whose per-update transfer is
	// SUB-QUANTUM on this scene's energy scale (~48 units seeded: 1e-6·48 ≈
	// 5e-5 units ≈ 0.006 e-quanta) — the integer X2 door rounds it to zero,
	// e_int does not move. The freeze gate L2 stands on exactly that.
	phys.energy.exchangeBeta = 1e-6f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (SimAPI_Initialize(s) == 0) {
		char err[512] = {};
		SimAPI_GetLastError(err, sizeof(err));
		std::cerr << "  Initialize failed: " << err << std::endl;
		return false;
	}
	return true;
}

int settle_fill(const char* poll_name)
{
	const std::string path = harness::out_path(poll_name);
	int prev = -1, stable = 0;
	for (int round = 0; round < 200; ++round) {
		SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
		cudaDeviceSynchronize();
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(path.c_str(), 0) && load_lmol_dump(path.c_str(), d)) {
			const int n = static_cast<int>(d.total_molecules());
			stable = (n > 0 && n == prev) ? stable + 1 : 0;
			if (stable >= 2) return n;
			prev = n;
		}
		std::this_thread::sleep_for(std::chrono::milliseconds(50));
	}
	return prev;
}

// The (liq, e_int) state keyed by MOLECULE IDENTITY (bond_tag), not by slot
// index: the chunk sort legally re-ranks molecules whose position bits creep
// (float lattice imperfections at the domain seams), and an index-keyed
// compare reads that permutation as a spurious "change". Sorted triples are
// robust to any permutation AND to rare birth-hash collisions.
struct LegState {
	std::vector<std::array<uint32_t, 3>> triples;   // {tag, liq, e_int}, sorted
	size_t molecules = 0;
	size_t in_window = 0;
};

bool capture_state(const char* tag, LegState& out)
{
	const std::string bpath = harness::out_path(std::string("latch_") + tag + ".lbnd");
	const std::string mpath = harness::out_path(std::string("latch_") + tag + ".lmol");
	LbndDump bonds; LmolDump mols;
	if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0) || !SimAPI_DebugDumpMolecules(mpath.c_str(), 0)
		|| !load_lbnd_dump(bpath.c_str(), bonds) || !load_lmol_dump(mpath.c_str(), mols)) {
		return false;
	}
	std::map<std::pair<int, int>, size_t> mol_by_offset;
	for (size_t i = 0; i < mols.domains.size(); ++i)
		mol_by_offset[{mols.domains[i].offset.x, mols.domains[i].offset.y}] = i;

	out.triples.clear();
	out.molecules = 0;
	out.in_window = 0;
	for (const LbndDomain& bd : bonds.domains) {
		const auto it = mol_by_offset.find({bd.offset.x, bd.offset.y});
		if (it == mol_by_offset.end()) return false;
		const LmolDomain& md = mols.domains[it->second];
		if (bd.liq.size() != md.e_int.size() || bd.liq.size() != bd.bond_tag.size()) {
			return false;
		}
		out.molecules += bd.liq.size();
		for (size_t i = 0; i < bd.liq.size(); ++i) {
			if (bd.liq[i] > 0 && bd.liq[i] < LIQ_FULL_REPLICA) ++out.in_window;
			out.triples.push_back(std::array<uint32_t, 3>{ bd.bond_tag[i],
				static_cast<uint32_t>(bd.liq[i]), md.e_int[i] });
		}
	}
	std::sort(out.triples.begin(), out.triples.end());
	return true;
}

bool states_identical(const LegState& a, const LegState& b)
{
	return a.triples == b.triples;
}

// Diff diagnostics for a failed freeze: who moved (by IDENTITY), how much.
void diff_report(const char* tag, const LegState& a, const LegState& b)
{
	std::map<uint32_t, std::pair<uint32_t, uint32_t>> bm;
	for (const auto& t : b.triples) bm[t[0]] = { t[1], t[2] };
	size_t liq_diff = 0, e_diff = 0, missing = 0;
	long long max_dliq = 0, max_de = 0;
	uint32_t e_a_at_max = 0, e_b_at_max = 0;
	for (const auto& t : a.triples) {
		const auto it = bm.find(t[0]);
		if (it == bm.end()) { ++missing; continue; }
		const long long dl = static_cast<long long>(it->second.first) - t[1];
		const long long de = static_cast<long long>(it->second.second) - t[2];
		if (dl != 0) ++liq_diff;
		if (de != 0) ++e_diff;
		if (std::abs(dl) > std::abs(max_dliq)) max_dliq = dl;
		if (std::abs(de) > std::abs(max_de)) {
			max_de = de; e_a_at_max = t[2]; e_b_at_max = it->second.second;
		}
	}
	std::printf("  %s diff: %zu mols, liq moved %zu (max %+lld), e moved %zu "
		"(max %+lld, %u -> %u), %zu tags missing\n",
		tag, a.triples.size(), liq_diff, max_dliq, e_diff, max_de,
		e_a_at_max, e_b_at_max, missing);
}

void run_updates(int n)
{
	for (int i = 0; i < n; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
}

// One leg run: init → settle → seed mid-window → 3 updates → A → 20 → B.
// Fills `after` with state B; returns false on infrastructure failure.
bool run_leg(const Leg& leg, int run_idx, LegState& a_state, LegState& b_state,
	char* msg, size_t msg_n)
{
	const std::string json = make_leg_json(leg.eps_B);
	std::snprintf(msg, msg_n, "%s run %d: world initialized", leg.name, run_idx);
	if (!harness::check(init_world(json), msg)) return false;

	const std::string poll = std::string("latch_settle_") + leg.name + ".lmol";
	const int n0 = settle_fill(poll.c_str());
	std::snprintf(msg, msg_n, "%s run %d: fill settled (%d molecules)",
		leg.name, run_idx, n0);
	if (!harness::check(n0 > 0, msg)) { SimAPI_Shutdown(); return false; }

	// Let the lattice + catalogs canonicalize (dust: liq = 0, e = 0).
	run_updates(3);

	const int seeded = SimAPI_DebugSeedEInt(0, SEED_SALT);
	std::snprintf(msg, msg_n, "%s run %d: e_int seeded mid-window (%d molecules)",
		leg.name, run_idx, seeded);
	if (!harness::check(seeded > 0, msg)) { SimAPI_Shutdown(); return false; }

	// The step response: the latch books the transit within these updates.
	run_updates(3);
	const std::string atag = std::string(leg.name) + "_A" + std::to_string(run_idx);
	if (!harness::check(capture_state(atag.c_str(), a_state),
		"state A captured")) { SimAPI_Shutdown(); return false; }

	run_updates(20);
	const std::string btag = std::string(leg.name) + "_B" + std::to_string(run_idx);
	if (!harness::check(capture_state(btag.c_str(), b_state),
		"state B captured")) { SimAPI_Shutdown(); return false; }

	SimAPI_Shutdown();
	return true;
}

} // namespace bondlatch_test

int RunBondLatch()
{
	using namespace bondlatch_test;
	std::cout << "\n=== Bond latch stationarity gate (bondlatch) ===" << std::endl;
	char msg[192];

	for (const Leg& leg : LEGS) {
		SECTION((std::string("leg ") + leg.name + " (St nominal ~"
			+ std::to_string(static_cast<int>(leg.st_nominal)) + ")").c_str());

		LegState a0, b0, a1, b1;
		if (!run_leg(leg, 0, a0, b0, msg, sizeof(msg))) continue;

		// L1: the transit is real — the window is populated.
		std::snprintf(msg, sizeof(msg),
			"%s L1: >= 50%% of molecules strictly inside the window (%zu of %zu)",
			leg.name, a0.in_window, a0.molecules);
		harness::check(a0.molecules > 0 && a0.in_window * 2 >= a0.molecules, msg);

		// L2: FREEZE — with every external door closed, the latch's one step
		// is self-consistent: nothing re-fronts, liq/e do not move a byte.
		std::snprintf(msg, sizeof(msg),
			"%s L2: liq/e_int byte-identical across 20 updates (no buzz)", leg.name);
		if (!harness::check(states_identical(a0, b0), msg)) {
			diff_report(leg.name, a0, b0);
		}

		// L3: determinism ×2 (in-process re-run, the empirical-D1 class).
		if (!run_leg(leg, 1, a1, b1, msg, sizeof(msg))) continue;
		std::snprintf(msg, sizeof(msg),
			"%s L3: run-to-run (liq, e_int) byte-identical", leg.name);
		harness::check(states_identical(b0, b1), msg);
	}

	SECTION("L4: the latch <-> meter identity (booked == -d(u_lj), isolated)");
	{
		// The ONLY controlled test of the booking's exactness: no thermostat,
		// no exchange flow, no formation — after the seed, e_buf moves ONLY
		// by the latch and u_lj moves ONLY by the weights the latch set.
		// The balance [Δe_buf − seed] + Δu_lj must close to the meter's
		// float-measurement floor. This is the gate that separates a genuine
		// booking leak from scene-level noise (thermostat/exchange/pump).
		const Leg& leg = LEGS[0];
		const std::string json = make_leg_json(leg.eps_B);
		if (harness::check(init_world(json), "L4: world initialized")) {
			const std::string mpath = harness::out_path("latch_L4_meter.txt");
			harness::check(SimAPI_SetEnergyMeter(1, 0, mpath.c_str()) != 0,
				"L4: meter session opened (stride 1)");
			settle_fill("latch_L4_settle.lmol");
			run_updates(3);
			const int seeded = SimAPI_DebugSeedEInt(0, SEED_SALT);
			harness::check(seeded > 0, "L4: seeded");
			run_updates(6);
			harness::check(SimAPI_SetEnergyMeter(0, 0, "") != 0, "L4: meter closed");
			SimAPI_Shutdown();

			MeterFileData meter;
			if (harness::check(load_meter_file(mpath, meter)
				&& meter.records.size() >= 6, "L4: meter file loads")) {
				const std::vector<MeterRecord> r = meter.layer(0);
				const size_t n = r.size();
				// The seed lands between the 3rd and 4th recorded updates:
				// find the record pair with the e_buf jump.
				size_t k = 0;
				double jump = 0.0;
				for (size_t i = 1; i < n; ++i) {
					const double d = r[i].e_buf_units() - r[i - 1].e_buf_units();
					if (std::fabs(d) > std::fabs(jump)) { jump = d; k = i; }
				}
				const double seed_units = static_cast<double>(seeded)
					* 6144.0 / 128.0;   // 6144 quanta each, 2^-7 units
				// Record-internal skew (order (б)): e_buf is measured at the
				// Stage HEAD (pre-latch), u_lj by the bond pass AFTER the
				// bake — so the k-th record carries the seed jump in e_buf
				// and the weight change in u_lj, while the BOOKING lands in
				// e_buf only at k+1. Balance over the k−1 → k+1 span.
				if (k + 1 >= n) k = n - 2;
				const double de_buf = r[k + 1].e_buf_units() - r[k - 1].e_buf_units()
					- seed_units;
				const double du_lj = r[k + 1].meter(MeterRecord::U_LJ)
					- r[k - 1].meter(MeterRecord::U_LJ);
				const double residual = de_buf + du_lj;
				// Float pair-U measurement floor at ~4.7k molecules with
				// ε_B-deep pairs: sub-unit per pair ulp noise; the booked
				// flux here is ~1e4-unit scale — gate at 1% of the flux.
				const double flux = std::max(std::fabs(de_buf), std::fabs(du_lj));
				const double bar = std::max(50.0, 0.01 * flux);
				std::printf("  L4: seed %+.1f, latch booked %+.1f, d(u_lj) %+.1f, "
					"residual %+.3f (bar %.1f)\n",
					seed_units, de_buf, du_lj, residual, bar);
				std::snprintf(msg, sizeof(msg),
					"L4: booked == -d(u_lj) within %.1f (residual %+.1f)",
					bar, residual);
				harness::check(std::fabs(residual) <= bar, msg);
				// And the tail is FROZEN. The booking lands at k+1 (the
				// record-internal skew above) — the tail starts at k+2.
				// e_buf must be EXACTLY still (integer column, no doors
				// open); u_lj is a float re-measurement of a ~1M-unit sum
				// each record — sub-unit ulp noise per record is its floor.
				double tail_ebuf = 0.0, tail_ulj = 0.0;
				for (size_t i = k + 2; i < n; ++i) {
					tail_ebuf += std::fabs(r[i].e_buf_units() - r[i - 1].e_buf_units());
					tail_ulj  += std::fabs(r[i].meter(MeterRecord::U_LJ)
					                       - r[i - 1].meter(MeterRecord::U_LJ));
				}
				std::snprintf(msg, sizeof(msg),
					"L4: post-step tail quiet (e_buf %.3f == 0, u_lj noise %.3f <= 5)",
					tail_ebuf, tail_ulj);
				harness::check(tail_ebuf == 0.0 && tail_ulj <= 5.0, msg);
			}
		}
	}

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
