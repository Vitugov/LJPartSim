// ============================================================================
// bondbody_test.cu — Б′ gameplay stand #1: gravity-settled melt, slow-cooled
// into a solid body (owner order 2026-07-27).
//
// The route is the GAMEPLAY one, not a lattice pre-cement: uniform fill 1.0
// over the whole box, the top third removed (free surface + vacuum), uniform
// gravity g = -1 pulls the material to the floor; the buffers charge through
// the melt window on the way UP (a transient weld-then-melt is expected and
// tracked — the hot hold must dissolve it before the cool starts), then a
// linear thermostat ramp drains the body back through the window at the
// owner's pace (rampUpdates), a cold hold parks it below T_lo, and the final
// dumps deliver the per-molecule body map (position, e, liq, n_b by tag).
//
// Catalog: R = eps_B/eps_M = 3 (z/R = 2 of 6 — the comfortable ratio, owner's
// pick), c swept {10, 25, 50} (low c is a known open edge of the scheme).
//
// REPORT stand (no-test-fitting): the checks are loose sanity + the standing
// shortfall == 0 tripwire; the numbers and the raw series are the
// deliverable. Series -> test_out/ bb_c*_series.csv + bb_c*_final.csv +
// bb_c*_meter.txt; tools/bondbody_report.py renders npz + maps + curves.
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "core/configs/bond_wca_config.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/meter_file.h"
#include "common/bond_dump.h"
#include "scenarios/bondbody_test.h"

using namespace particle_craft::core::shared;

namespace bondbody_test {

// ---- scene constants --------------------------------------------------------

constexpr double VIEW      = 300.0;    // camera box; halo margin 0 -> active box == camera domains
constexpr float  FILL_TEMP = 3.0f;     // kinetic fill scale (buffers are born EMPTY — БР-2 dust)
constexpr float  GRAVITY_Y = -1.0f;    // owner's pick for a small scene
constexpr unsigned SEED    = 0xB0D1u;

constexpr double T_LO = 4.0, T_HI = 12.0;      // melt window (class-B family)
constexpr double EPS_M = 40.0, EPS_B = 120.0;  // R = 3

// ZONE-TARGET UNITS (the pump investigation, 2026-07-27): the thermostat
// target is a SPEED (target_kin = target² — tools_state.h), while the melt
// window is in T_buf = e/(128 c) units; the exchange honestly EQUIPARTITIONS
// the buffers against the kinetic energy per DOF: T_buf_eq = ¼·m·v_rms²
// (measured to ~3% at v targets 13/16/24 + the NVE control). A zone target
// copied numerically from the window (the old t_hi + 4 idiom) therefore
// drives the material ×(m·T/4)-fold hotter than intended. All temperature
// INTENTS below are in T_buf units and are converted at the call site:
constexpr double M_MOL = 12.0;         // catalog molecule mass
inline double zone_v(double t_buf_intent)
{
	return 2.0 * std::sqrt(t_buf_intent / M_MOL);
}

// The measured condensed-phase equilibrium factor: the exchange equilibrium
// runs T_buf ≈ (0.5..1.0)×¼mv² depending on the phase, so intents carry
// allowance and every arrival is steered by the MEASURED T̄_buf — the
// mapping precision is not load-bearing anywhere below.
//
// THE CLEAN EXPERIMENT (owner protocol, 2026-07-27): three phases, ONE knob.
//   1. SPAWN HOT — `DebugSeedEInt` uniform puts every buffer at SPAWN_T
//      (well above the window: NO upward window transit, no heat-up weld,
//      and the seeded-hot skins sit at p = FULL forever — no wall welds);
//      a short zone hold settles the liquid under gravity.
//   2. Fast DESCEND into the ORDERING BAND (t_high < T̄ < LJ crystallization
//      ≈ τ*·ε ~ 16) and HOLD there for `hold_updates` — THE ONLY KNOB. The
//      bang-bang intent trim keeps the MEASURED T̄_buf inside the band;
//      formation is structurally OFF above t_high (p = FULL), so the LJ
//      lattice orders itself with zero bonds — the census (above/halves)
//      audits that invariant live.
//   3. Fast COOL through the window (FAST_COOL updates) + a short park —
//      the bonds weld whatever order the hold has prepared.
constexpr double SPAWN_T      = 25.0;  // uniform seed + spawn-settle intent
constexpr int    SPAWN_SETTLE = 1500;  // liquid gravity-settle at SPAWN_T
constexpr double HOT_COUPLING = 0.2;
constexpr double DESCEND_T    = 18.0;  // descend intent toward the ordering band
constexpr int    DESCEND_CAP  = 8000;
constexpr double BAND_LO      = 12.8;  // measured ordering band, just above t_high = 12
constexpr double BAND_HI      = 14.2;
constexpr double BAND_TRIM    = 1.5;   // bang-bang intent trim (the phase factor drifts with state)
constexpr int    BAND_POLL    = 200;
constexpr double HOLD_MAX_BPM = 0.05;  // clean-hold invariant: no stable bonds above t_high
constexpr double RAMP_END_T   = 1.5;   // fast-cool floor (below T_lo)
constexpr double RAMP_COUPLING = 0.2;
constexpr int    FAST_COOL    = 1000;  // owner: ~1000 updates suffice for the whole cool
constexpr int    RETARGET     = 20;    // updates per fast-cool step (and its poll cadence)
constexpr double COLD_TARGET_T = 0.75; // park leg (T_buf intent)
constexpr double COLD_COUPLING = 0.3;
constexpr double COLD_STOP_TB = 2.0;   // T̄_buf(body) below this = parked
constexpr int    COLD_CAP     = 4000;
constexpr int    NVE_TAIL     = 300;   // free settle before the final dumps

constexpr double ZONE = 600.0;         // thermo-zone rect half-size (covers every active domain)
constexpr double SKIN_MARGIN = 30.0;   // frozen-skin exclusion band (2 chunks + slack) for stats

// The measured body frame: fluid statistics exclude the frozen skins (their
// buffers never charge — a constant e = 0 population that pollutes T̄ and the
// n_b census; measured: 2857 of 8715 «body» rows were skin).
struct BodyFrame {
	double x0 = 0, x1 = 0, y0 = 0, y_cut = 0;
	bool fluid(double wx, double wy) const {
		return wx > x0 + SKIN_MARGIN && wx < x1 - SKIN_MARGIN
		    && wy > y0 + SKIN_MARGIN && wy < y_cut;
	}
};

// ---- catalog ----------------------------------------------------------------

std::string make_catalog(double c)
{
	char buf[1024];
	std::snprintf(buf, sizeof(buf),
		R"({"version":5,
		    "atoms":[{"name":"A","mass":12.0,"sigma":3.0,"epsilon":40.0,"color":"FFFFFF","size":3.0,
		              "bond":{"eps_B":120.0,"alpha_bar":6.0}}],
		    "molecules":[{"name":"Body","momentOfInertia":0.0,"bondable":true,"c":%.1f,
		                  "melt_window":{"T_lo":4.0,"T_hi":12.0},
		                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})",
		c);
	return std::string(buf);
}

bool init_world(const std::string& json, float gravity_y = GRAVITY_Y)
{
	if (SimAPI_SetSubstances(json.c_str()) != 1) return false;
	// The BOND lattice filler with latticeBonds = 0 — a "gas" fill that still
	// STAMPS birth-hash bond_tags. UniformFill leaves bond_tag = 0 and the
	// formation dedup gate then refuses every birth (measured: 0 bonds over a
	// full window transit — the first bondbody run). The relaxed r_e lattice
	// also avoids the overlap explosion of a random 1.0-density fill (the
	// storm banked T̄_buf ≈ 180 through the exchange on the same run).
	BondLatticeFillStrategyParameters p{};
	p.particleType      = 0;
	p.densityFactor     = 1.0f;
	p.temperatureFactor = FILL_TEMP;
	p.seed              = SEED;
	p.latticeBonds      = 0;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.gravity             = gravity_y;
	phys.bond.enabled        = 1;
	phys.bond.formation      = 1;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256, 0 } };
	return SimAPI_Initialize(s) != 0;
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

void run_updates(int n)
{
	for (int i = 0; i < n; ++i) SimAPI_Update();
}

// ---- polling (LMOL + LBND joined by domain offset + slot index) -------------
//
// Dumps never mutate and both ride the same paused state, so slot i in a
// domain is the SAME molecule in both files (the bondformation join idiom).

inline uint64_t dom_key(const int2& o)
{
	return (static_cast<uint64_t>(static_cast<uint32_t>(o.x)) << 32)
	     |  static_cast<uint64_t>(static_cast<uint32_t>(o.y));
}

struct PollStats {
	int n_body = 0;                      // molecules below y_cut
	double tbuf = 0.0;                   // mean e/(128 c) over the body
	double ekin = 0.0;                   // mean ½m|v|² over the body (m = 12)
	double vmean = 0.0;                  // mean |v| over the body
	long long halves = 0;                // bond halves over body molecules
	int above = 0, band = 0, ramp = 0, floor_c = 0;   // liq census (body)
	bool ok = false;
};

PollStats poll_state(const BodyFrame& fr, double c_heat)
{
	namespace bw = particle_craft::core::config::bondwca;
	static const std::string pm = harness::out_path("bb_poll.lmol");
	static const std::string pb = harness::out_path("bb_poll.lbnd");
	PollStats s;
	cudaDeviceSynchronize();
	LmolDump md; LbndDump bd;
	if (!SimAPI_DebugDumpMolecules(pm.c_str(), 0) || !load_lmol_dump(pm.c_str(), md)) return s;
	if (!SimAPI_DebugDumpBonds(pb.c_str(), 0)     || !load_lbnd_dump(pb.c_str(), bd)) return s;
	std::unordered_map<uint64_t, const LbndDomain*> bmap;
	for (const auto& d : bd.domains) bmap[dom_key(d.offset)] = &d;
	long long e_sum = 0;
	double ke_sum = 0.0, v_sum = 0.0;
	for (const auto& dm : md.domains) {
		const auto it = bmap.find(dom_key(dm.offset));
		const LbndDomain* db = (it != bmap.end()) ? it->second : nullptr;
		if (db && db->mol_count != dm.pos.size()) db = nullptr;   // paged between dumps — skip
		for (size_t i = 0; i < dm.pos.size(); ++i) {
			const double wx = dm.offset.x * 75.0 + dm.pos[i].x;
			const double wy = dm.offset.y * 75.0 + dm.pos[i].y;
			if (!fr.fluid(wx, wy)) continue;
			++s.n_body;
			e_sum += dm.e_int[i];
			const double v2 = static_cast<double>(dm.vel[i].x) * dm.vel[i].x
			                + static_cast<double>(dm.vel[i].y) * dm.vel[i].y;
			ke_sum += 0.5 * 12.0 * v2;
			v_sum  += std::sqrt(v2);
			if (db) {
				const uint16_t p = db->liq[i];
				if (p == 65535)                 ++s.above;
				else if (p >= bw::P_BAND_BASE)  ++s.band;
				else if (p > 0)                 ++s.ramp;
				else                            ++s.floor_c;
				const LbndPair span = db->mol_to_sites[i];
				for (int r = 0; r < span.b
					&& span.a + r < static_cast<int>(db->total_rows); ++r)
					s.halves += db->partner_count[span.a + r];
			}
		}
	}
	if (s.n_body > 0) {
		s.tbuf  = static_cast<double>(e_sum) / 128.0 / s.n_body / c_heat;
		s.ekin  = ke_sum / s.n_body;
		s.vmean = v_sum / s.n_body;
	}
	s.ok = true;
	return s;
}

// ---- meter series (shortfall + closed balance, report-only) -----------------

struct Series {
	std::vector<MeterRecord> r;
	bool ok = false;
	double closed() const {
		return (r.back().e_total() - r.front().e_total())
		     - (r.back().de_sources() - r.front().de_sources());
	}
	long long shortfall_q() const {
		return r.back().v[MeterRecord::U_FADE_SHORTFALL]
		     - r.front().v[MeterRecord::U_FADE_SHORTFALL];
	}
};

bool load_series(const std::string& path, Series& out)
{
	MeterFileData m;
	if (!load_meter_file(path, m) || m.records.empty()) return false;
	out.r = m.layer(0);
	out.ok = out.r.size() >= 2;
	return out.ok;
}

// ---- the leg ----------------------------------------------------------------

struct SeriesRow {
	int upd; double target;
	int n_body; double tbuf; long long halves;
	int above, band, ramp, floor_c;
};

struct LegSummary {
	double c = 0.0;
	int hold = 0;
	int n_start = 0, n_body = 0;
	double bonds_per_mol = 0.0, frac_ge6 = 0.0, tbuf_final = 0.0;
	double hold_bpm = 0.0;         // bonds/mol at the END of the hold (clean invariant)
	int hold_inwin = 0;            // fluid molecules with p < FULL at the hold end
	int upd_desc = 0, upd_hold = 0, upd_cold = 0;
	long long shortfall_q = 0;
	double closed = 0.0;
	double wall_s = 0.0;
	bool ok = false;
};

void set_zone(double target, double coupling)
{
	SimAPI_AddThermoZone(-ZONE, -ZONE, ZONE, ZONE,
		static_cast<float>(target), static_cast<float>(coupling), 0);
}

bool run_leg(double c, int hold_updates, LegSummary& out, char* msg, size_t msg_n)
{
	const auto t0 = std::chrono::steady_clock::now();
	out.c = c;
	out.hold = hold_updates;
	const std::string cname = "h" + std::to_string(hold_updates);
	const std::string json = make_catalog(c);
	if (!harness::check(init_world(json),
		(std::string("bondbody[") + cname + "]: init (R=3, gravity, formation ON)").c_str()))
		return false;
	const int n_fill = settle_fill(("bb_" + cname + "_fill.lmol").c_str());

	// The active box from the first dump: y_cut = bottom + 2/3 height.
	double x_min = 1e300, x_max = -1e300, y_min = 1e300, y_max = -1e300;
	{
		LmolDump d;
		const std::string path = harness::out_path(("bb_" + cname + "_fill.lmol").c_str());
		if (!load_lmol_dump(path.c_str(), d) || d.domains.empty()) {
			harness::check(false, "bondbody: fill dump readable");
			return false;
		}
		for (const auto& dom : d.domains) {
			x_min = std::min(x_min, dom.offset.x * 75.0);
			x_max = std::max(x_max, (dom.offset.x + 1) * 75.0);
			y_min = std::min(y_min, dom.offset.y * 75.0);
			y_max = std::max(y_max, (dom.offset.y + 1) * 75.0);
		}
	}
	const double y_cut = y_min + (y_max - y_min) * 2.0 / 3.0;
	const BodyFrame fr{ x_min, x_max, y_min, y_cut };

	// Free the top third (dust, no bonds yet — the cut is crisp; the frozen
	// skin survives by design and stays a remote pinned ceiling).
	harness::check(SimAPI_RemoveMolecules(-1000.0, y_cut, 1000.0, 1000.0, 0) == 1,
		"bondbody: top-third removal accepted");
	run_updates(3);
	PollStats ps = poll_state(fr, c);
	out.n_start = ps.n_body;
	std::printf("  [%s] box y [%.0f, %.0f], y_cut %.0f: fill %d -> body %d molecules\n",
		cname.c_str(), y_min, y_max, y_cut, n_fill, ps.n_body);

	std::vector<SeriesRow> series;
	int upd = 0;
	auto note = [&](double target, const PollStats& p) {
		series.push_back({ upd, target, p.n_body, p.tbuf, p.halves,
		                   p.above, p.band, p.ramp, p.floor_c });
	};
	note(0.0, ps);

	// -- Phase 1: SPAWN HOT. Uniform e-seed well above the window (no upward
	// window transit — no heat-up weld; the seeded skins park at p = FULL
	// forever — no wall welds), then a short liquid gravity-settle.
	{
		const uint32_t quanta = static_cast<uint32_t>(SPAWN_T * c * 128.0 + 0.5);
		const unsigned salt = ((quanta / 64u) << 16) | 0x8000u;
		const int seeded = SimAPI_DebugSeedEInt(0, salt);
		std::snprintf(msg, msg_n, "bondbody[%s]: hot seed applied (%d molecules, "
			"%u quanta = T %.1f)", cname.c_str(), seeded, quanta, SPAWN_T);
		harness::check(seeded > 0, msg);
	}
	set_zone(zone_v(SPAWN_T), HOT_COUPLING);
	for (int s2 = 0; s2 < SPAWN_SETTLE; s2 += 100) {
		run_updates(100); upd += 100;
		ps = poll_state(fr, c);
		note(SPAWN_T, ps);
	}

	// -- Phase 2a: fast DESCEND into the ordering band.
	set_zone(zone_v(DESCEND_T), HOT_COUPLING);
	while (out.upd_desc < DESCEND_CAP) {
		run_updates(100); out.upd_desc += 100; upd += 100;
		ps = poll_state(fr, c);
		note(DESCEND_T, ps);
		if (ps.tbuf <= BAND_HI) break;
	}

	// The meter opens HERE (after the settle/descend storms — Ф′ discipline);
	// it covers the hold + the fast cool + the park.
	const std::string mpath = harness::out_path(("bb_" + cname + "_meter.txt").c_str());
	harness::check(SimAPI_SetEnergyMeter(25, 0, mpath.c_str()) != 0,
		"bondbody: meter session opens before the hold");

	// -- Phase 2b: the ORDERING HOLD — the experiment's ONLY knob. Bang-bang
	// intent trim holds the MEASURED T̄_buf inside [BAND_LO, BAND_HI] (the
	// intent-to-measured factor drifts with the material state, open-loop
	// targets cannot hold a 1.4-unit band).
	double intent = DESCEND_T;
	while (out.upd_hold < hold_updates) {
		const int step = std::min(BAND_POLL, hold_updates - out.upd_hold);
		run_updates(step); out.upd_hold += step; upd += step;
		ps = poll_state(fr, c);
		note(intent, ps);
		if (ps.tbuf > BAND_HI && intent > 14.0) intent -= BAND_TRIM;
		else if (ps.tbuf < BAND_LO && intent < 30.0) intent += BAND_TRIM;
		set_zone(zone_v(intent), HOT_COUPLING);
	}
	// The clean-hold invariant: no stable bonds above t_high, fluid above the
	// window. (The census `above` counts p == FULL — the in-window leak is
	// the delta-spread audit the owner asked for.)
	out.hold_bpm = ps.n_body ? 0.5 * ps.halves / ps.n_body : 0.0;
	out.hold_inwin = ps.n_body - ps.above;
	std::printf("  [%s] hold end: %d upd, T̄_buf %.2f, bonds/mol %.3f, "
		"in-window fluid %d of %d\n", cname.c_str(), out.upd_hold, ps.tbuf,
		out.hold_bpm, out.hold_inwin, ps.n_body);
	std::snprintf(msg, msg_n, "bondbody[%s]: clean hold (bonds/mol %.3f <= %.2f)",
		cname.c_str(), out.hold_bpm, HOLD_MAX_BPM);
	harness::check(out.hold_bpm <= HOLD_MAX_BPM, msg);

	// -- Phase 3: FAST COOL through the window (the owner's pace: ~1000 upd
	// for the whole descent), then a short park.
	const int steps = std::max(1, FAST_COOL / RETARGET);
	for (int st = 0; st < steps; ++st) {
		const double tgt_t = intent + (RAMP_END_T - intent) * (st + 1) / steps;
		set_zone(zone_v(tgt_t), RAMP_COUPLING);
		run_updates(RETARGET); upd += RETARGET;
		ps = poll_state(fr, c);
		note(tgt_t, ps);
	}
	set_zone(zone_v(COLD_TARGET_T), COLD_COUPLING);
	while (out.upd_cold < COLD_CAP) {
		run_updates(50); out.upd_cold += 50; upd += 50;
		ps = poll_state(fr, c);
		note(COLD_TARGET_T, ps);
		if (ps.tbuf <= COLD_STOP_TB) break;
	}

	// -- Phase 6: free tail, then the final state.
	SimAPI_ClearThermoZones();
	run_updates(NVE_TAIL); upd += NVE_TAIL;
	ps = poll_state(fr, c);
	note(0.0, ps);
	cudaDeviceSynchronize();
	SimAPI_SetEnergyMeter(0, 0, nullptr);

	// Final joined per-molecule map (tag, world pos, e, liq, n_b).
	{
		static const std::string pm = harness::out_path("bb_final.lmol");
		static const std::string pb = harness::out_path("bb_final.lbnd");
		LmolDump md; LbndDump bd;
		const bool loaded =
			SimAPI_DebugDumpMolecules(pm.c_str(), 0) && load_lmol_dump(pm.c_str(), md)
			&& SimAPI_DebugDumpBonds(pb.c_str(), 0) && load_lbnd_dump(pb.c_str(), bd);
		harness::check(loaded, "bondbody: final dumps load");
		if (loaded) {
			std::unordered_map<uint64_t, const LbndDomain*> bmap;
			for (const auto& d : bd.domains) bmap[dom_key(d.offset)] = &d;
			std::FILE* f = std::fopen(
				harness::out_path(("bb_" + cname + "_final.csv").c_str()).c_str(), "wb");
			int nb_hist[13] = {};
			int n_body = 0, n_ge6 = 0;
			long long halves = 0;
			for (const auto& dm : md.domains) {
				const auto it = bmap.find(dom_key(dm.offset));
				const LbndDomain* db = (it != bmap.end()) ? it->second : nullptr;
				if (db && db->mol_count != dm.pos.size()) db = nullptr;
				for (size_t i = 0; i < dm.pos.size(); ++i) {
					const double wx = dm.offset.x * 75.0 + dm.pos[i].x;
					const double wy = dm.offset.y * 75.0 + dm.pos[i].y;
					int nb = 0; uint32_t tag = 0; uint16_t liq = 0;
					if (db) {
						tag = db->bond_tag[i];
						liq = db->liq[i];
						const LbndPair span = db->mol_to_sites[i];
						for (int r = 0; r < span.b
							&& span.a + r < static_cast<int>(db->total_rows); ++r)
							nb += db->partner_count[span.a + r];
					}
					if (f) std::fprintf(f, "%u,%.4f,%.4f,%u,%u,%d\n",
						tag, wx, wy, dm.e_int[i], liq, nb);
					if (fr.fluid(wx, wy)) {
						++n_body;
						halves += nb;
						nb_hist[std::min(nb, 12)]++;
						if (nb >= 6) ++n_ge6;
					}
				}
			}
			if (f) std::fclose(f);
			out.n_body = n_body;
			out.bonds_per_mol = n_body ? 0.5 * halves / n_body : 0.0;
			out.frac_ge6 = n_body ? static_cast<double>(n_ge6) / n_body : 0.0;
			out.tbuf_final = ps.tbuf;
			std::printf("  [%s] final: body %d, bonds/mol %.3f, n_b>=6 %.1f%%, "
				"T̄_buf %.2f\n  [%s] n_b hist:", cname.c_str(), n_body,
				out.bonds_per_mol, 100.0 * out.frac_ge6, ps.tbuf, cname.c_str());
			for (int h = 0; h <= 12; ++h) std::printf(" %d:%d", h, nb_hist[h]);
			std::printf("\n");
		}
	}

	// Raw series CSV.
	{
		std::FILE* f = std::fopen(
			harness::out_path(("bb_" + cname + "_series.csv").c_str()).c_str(), "wb");
		if (f) {
			std::fprintf(f, "update,target,n_body,tbuf,halves,above,band,ramp,floor\n");
			for (const auto& r : series)
				std::fprintf(f, "%d,%.3f,%d,%.4f,%lld,%d,%d,%d,%d\n",
					r.upd, r.target, r.n_body, r.tbuf, r.halves,
					r.above, r.band, r.ramp, r.floor_c);
			std::fclose(f);
		}
		harness::check(f != nullptr, "bondbody: raw series persisted");
	}
	SimAPI_Shutdown();

	// The meter report: shortfall is the standing tripwire (a gate even on a
	// report stand); the closed balance is report-only (thermostat-door
	// percent-class + the velocity-cap channels of a raining vapor).
	Series s;
	if (harness::check(load_series(mpath, s),
		(std::string("bondbody[") + cname + "]: meter series").c_str())) {
		out.shortfall_q = s.shortfall_q();
		out.closed = s.closed();
		std::snprintf(msg, msg_n, "bondbody[%s]: u_fade_shortfall identically 0 (got %lld q)",
			cname.c_str(), out.shortfall_q);
		harness::check(out.shortfall_q == 0, msg);
	}
	std::snprintf(msg, msg_n, "bondbody[%s]: a body exists (bonds/mol %.3f > 1.0)",
		cname.c_str(), out.bonds_per_mol);
	harness::check(out.bonds_per_mol > 1.0, msg);

	out.wall_s = std::chrono::duration<double>(
		std::chrono::steady_clock::now() - t0).count();
	out.ok = true;
	return true;
}

// ---- drift stand (owner order 2026-07-27): energy / self-heating control ----
//
// Three NVE legs on the standard-protocol body (hold 2000), SHORT spans
// (owner: a few thousand updates; the extrapolation to an hour = 360k upd at
// 100 upd/s is an upper-bound estimate — the meter's integer ledger resolves
// the 20%/hour bar on a 6k span with margin):
//   d1  cold parked body, g = -1 (the flagship gameplay case: a built base
//       standing idle, bonds loaded by gravity pressure)
//   d2  cold parked body, g = 0 (discriminates the load contribution; also
//       the CLEAN closed balance — the meter's gy mirror does not see the
//       uniform Y gravity, u_ext == 0, so d1's closure needs the manual mgh
//       correction computed from the dump endpoints)
//   d3  mid-window parked body (T̄ ~ 8), g = -1 (the live fade/formation
//       equilibrium — the historically risky class)
// Below the window the churn invariant is exact: formation is gate-closed
// (max(p) > 0 fails) and nothing moves past the cut — births == deaths == 0.

struct DriftResult {
	std::string tag;
	int n_fluid = 0;
	double tbuf0 = 0.0, tbuf1 = 0.0;
	double r_ebuf = 0.0, r_ekin = 0.0, r_closed = 0.0;   // units/upd, world totals
	double mgh_rate = 0.0;        // gravity work rate from dump endpoints
	long long births = 0, deaths = 0;
	bool ok = false;
};

template<typename F>
double series_slope(const Series& s, F col)
{
	double sx = 0, sy = 0, sxx = 0, sxy = 0;
	const double n = static_cast<double>(s.r.size());
	for (const auto& r : s.r) {
		const double x = static_cast<double>(r.v[MeterRecord::UPDATE]);
		const double y = col(r);
		sx += x; sy += y; sxx += x * x; sxy += x * y;
	}
	const double d = n * sxx - sx * sx;
	return (d != 0.0) ? (n * sxy - sx * sy) / d : 0.0;
}

bool snap_pairs(const char* fname, std::unordered_map<uint64_t, int>& pairs)
{
	const std::string path = harness::out_path(fname);
	LbndDump d;
	if (!SimAPI_DebugDumpBonds(path.c_str(), 0) || !load_lbnd_dump(path.c_str(), d))
		return false;
	pairs.clear();
	for (const auto& dom : d.domains) {
		for (uint32_t r = 0; r < dom.total_rows; ++r) {
			const uint16_t mol = dom.site_to_mol[r].a;
			const uint32_t own = dom.bond_tag[mol];
			for (int i = 0; i < dom.partner_count[r]; ++i) {
				const uint32_t p = dom.partner_tag[r * LBND_ROW_SLOTS + i];
				const uint64_t lo = std::min(own, p), hi = std::max(own, p);
				pairs[(lo << 32) | hi] += 1;
			}
		}
	}
	return true;
}

void pair_churn(const std::unordered_map<uint64_t, int>& a,
                const std::unordered_map<uint64_t, int>& b,
                long long& births, long long& deaths)
{
	long long bh = 0, dh = 0;
	for (const auto& kv : b) {
		const auto it = a.find(kv.first);
		const int va = (it == a.end()) ? 0 : it->second;
		if (kv.second > va) bh += kv.second - va;
	}
	for (const auto& kv : a) {
		const auto it = b.find(kv.first);
		const int vb = (it == b.end()) ? 0 : it->second;
		if (kv.second > vb) dh += kv.second - vb;
	}
	births = bh / 2; deaths = dh / 2;
}

// Σy over the fluid frame (for the manual mgh correction of gravity legs).
double fluid_sum_y(const BodyFrame& fr, int& count)
{
	static const std::string pm = harness::out_path("bb_drift_y.lmol");
	count = 0;
	LmolDump md;
	cudaDeviceSynchronize();
	if (!SimAPI_DebugDumpMolecules(pm.c_str(), 0) || !load_lmol_dump(pm.c_str(), md))
		return 0.0;
	double sum = 0.0;
	for (const auto& dm : md.domains) {
		for (size_t i = 0; i < dm.pos.size(); ++i) {
			const double wx = dm.offset.x * 75.0 + dm.pos[i].x;
			const double wy = dm.offset.y * 75.0 + dm.pos[i].y;
			if (!fr.fluid(wx, wy)) continue;
			sum += wy; ++count;
		}
	}
	return sum;
}

bool drift_leg(const char* tag, float gravity, bool midwindow, int nve,
               DriftResult& out, char* msg, size_t msg_n)
{
	constexpr double c = 10.0;
	out.tag = tag;
	if (!harness::check(init_world(make_catalog(c), gravity),
		(std::string("drift[") + tag + "]: init").c_str())) return false;
	settle_fill((std::string("bb_drift_") + tag + "_fill.lmol").c_str());
	double x_min = 1e300, x_max = -1e300, y_min = 1e300, y_max = -1e300;
	{
		LmolDump d;
		const std::string path = harness::out_path(
			(std::string("bb_drift_") + tag + "_fill.lmol").c_str());
		if (!load_lmol_dump(path.c_str(), d) || d.domains.empty()) {
			harness::check(false, "drift: fill dump readable");
			return false;
		}
		for (const auto& dom : d.domains) {
			x_min = std::min(x_min, dom.offset.x * 75.0);
			x_max = std::max(x_max, (dom.offset.x + 1) * 75.0);
			y_min = std::min(y_min, dom.offset.y * 75.0);
			y_max = std::max(y_max, (dom.offset.y + 1) * 75.0);
		}
	}
	const double y_cut = y_min + (y_max - y_min) * 2.0 / 3.0;
	const BodyFrame fr{ x_min, x_max, y_min, y_cut };
	SimAPI_RemoveMolecules(-1000.0, y_cut, 1000.0, 1000.0, 0);
	run_updates(3);

	// The standard build: hot seed -> settle -> descend -> hold 2000 -> cool.
	{
		const uint32_t quanta = static_cast<uint32_t>(SPAWN_T * c * 128.0 + 0.5);
		SimAPI_DebugSeedEInt(0, ((quanta / 64u) << 16) | 0x8000u);
	}
	set_zone(zone_v(SPAWN_T), HOT_COUPLING);
	run_updates(SPAWN_SETTLE);
	set_zone(zone_v(DESCEND_T), HOT_COUPLING);
	PollStats ps;
	for (int spent = 0; spent < DESCEND_CAP; spent += 100) {
		run_updates(100);
		ps = poll_state(fr, c);
		if (ps.tbuf <= BAND_HI) break;
	}
	double intent = DESCEND_T;
	for (int spent = 0; spent < 2000; spent += BAND_POLL) {
		run_updates(BAND_POLL);
		ps = poll_state(fr, c);
		if (ps.tbuf > BAND_HI && intent > 14.0) intent -= BAND_TRIM;
		else if (ps.tbuf < BAND_LO && intent < 30.0) intent += BAND_TRIM;
		set_zone(zone_v(intent), HOT_COUPLING);
	}
	// Cool: full descent for the cold legs; stop mid-window for d3.
	const int steps = std::max(1, FAST_COOL / RETARGET);
	double last_tgt = intent;
	for (int st = 0; st < steps; ++st) {
		const double tgt_t = intent + (RAMP_END_T - intent) * (st + 1) / steps;
		set_zone(zone_v(tgt_t), RAMP_COUPLING);
		run_updates(RETARGET);
		last_tgt = tgt_t;
		if (midwindow) {
			ps = poll_state(fr, c);
			if (ps.tbuf <= 8.5) break;
		}
	}
	if (!midwindow) {
		// The DEEP park: the Boltzmann tail into the window shrinks only
		// exponentially with depth (P(e > c·T_lo) = e^(-T_lo/T̄): 37% at
		// T̄ = 4, 7% at 1.5) — a base parked AT the window bottom is not
		// «cold». Thermostatted phase, so length is cheap.
		set_zone(zone_v(COLD_TARGET_T), COLD_COUPLING);
		for (int spent = 0; spent < 12000; spent += 50) {
			run_updates(50);
			ps = poll_state(fr, c);
			if (ps.tbuf <= 1.5) break;
		}
	} else {
		// Stabilize at the arrival point before the release — the NVE span
		// must measure the standing drift, not the thermostat-off relaxation
		// (the first pass measured ekin -7.3 u/upd of pure equilibration).
		set_zone(zone_v(last_tgt), HOT_COUPLING);
		run_updates(1500);
	}

	// The metered NVE span: thermostat OFF, release, then measure.
	SimAPI_ClearThermoZones();
	run_updates(600);
	int ny0 = 0, ny1 = 0;
	const double sum_y0 = fluid_sum_y(fr, ny0);
	std::unordered_map<uint64_t, int> pairs0, pairs1;
	harness::check(snap_pairs((std::string("bb_drift_") + tag + "_a.lbnd").c_str(), pairs0),
		"drift: start pair snapshot");
	const std::string mpath = harness::out_path(
		(std::string("bb_drift_") + tag + "_meter.txt").c_str());
	harness::check(SimAPI_SetEnergyMeter(10, 0, mpath.c_str()) != 0,
		"drift: meter session");
	std::FILE* f = std::fopen(harness::out_path(
		(std::string("bb_drift_") + tag + "_nve.csv").c_str()).c_str(), "wb");
	if (f) std::fprintf(f, "update,n_fluid,tbuf,ekin,halves\n");
	ps = poll_state(fr, c);
	out.tbuf0 = ps.tbuf;
	out.n_fluid = ps.n_body;
	for (int spent = 0; spent < nve; spent += 100) {
		run_updates(100);
		ps = poll_state(fr, c);
		if (f) std::fprintf(f, "%d,%d,%.5f,%.4f,%lld\n",
			spent + 100, ps.n_body, ps.tbuf, ps.ekin, ps.halves);
	}
	if (f) std::fclose(f);
	out.tbuf1 = ps.tbuf;
	cudaDeviceSynchronize();
	SimAPI_SetEnergyMeter(0, 0, nullptr);
	harness::check(snap_pairs((std::string("bb_drift_") + tag + "_b.lbnd").c_str(), pairs1),
		"drift: end pair snapshot");
	const double sum_y1 = fluid_sum_y(fr, ny1);
	SimAPI_Shutdown();

	pair_churn(pairs0, pairs1, out.births, out.deaths);
	// Gravity work rate on the fluid (positive = energy pumped in by
	// settling). Valid only over a STABLE frame population — rain arrivals
	// shift Σy without any work being done on the tracked set.
	out.mgh_rate = (gravity != 0.0f && ny0 > 0 && std::abs(ny1 - ny0) <= 5)
		? 12.0 * std::fabs(gravity) * (sum_y0 - sum_y1) / nve : 0.0;

	Series s;
	if (!harness::check(load_series(mpath, s),
		(std::string("drift[") + tag + "]: meter series").c_str())) return false;
	out.r_ebuf   = series_slope(s, [](const MeterRecord& r) { return r.e_buf_units(); });
	out.r_ekin   = series_slope(s, [](const MeterRecord& r) {
		return r.meter(MeterRecord::E_KIN_TRANS) + r.meter(MeterRecord::E_KIN_ROT); });
	out.r_closed = series_slope(s, [](const MeterRecord& r) {
		return r.e_total() - r.de_sources(); });
	std::snprintf(msg, msg_n, "drift[%s]: shortfall identically 0 (got %lld q)",
		tag, s.shortfall_q());
	harness::check(s.shortfall_q() == 0, msg);
	// Churn is REPORT-ONLY: the Boltzmann tail keeps a nonzero in-window
	// fraction at any parking depth — «zero churn below the window» was a
	// mean-field presumption, not an invariant (first-pass lesson).
	out.ok = true;
	return true;
}

}   // namespace bondbody_test

int RunBondBodyDrift(int nveUpdates)
{
	using namespace bondbody_test;
	constexpr double C_HEAT = 10.0, UPD_PER_HOUR = 360000.0;
	std::cout << "\n=== bondbody drift (energy / self-heating passport, c=10, R=3) ==="
	          << std::endl;
	char msg[256];
	std::printf("drift: NVE span %d upd, extrapolation 100 upd/s -> %d upd/hour\n",
		nveUpdates, static_cast<int>(UPD_PER_HOUR));

	struct LegDef { const char* tag; float g; bool mid; };
	const LegDef defs[] = {
		{ "cold_g1", -1.0f, false },
		{ "cold_g0",  0.0f, false },
		{ "mid_g1",  -1.0f, true  },
	};
	std::vector<DriftResult> legs;
	for (const LegDef& d : defs) {
		char sec[64];
		std::snprintf(sec, sizeof(sec), "drift leg %s", d.tag);
		SECTION(sec);
		DriftResult r;
		if (drift_leg(d.tag, d.g, d.mid, nveUpdates, r, msg, sizeof(msg)))
			legs.push_back(r);
	}

	SECTION("drift summary");
	harness::check(legs.size() == 3, "drift: all three legs measured");
	std::printf("  %-9s %-8s %-7s %-7s %-12s %-12s %-12s %-12s %-11s %-13s %s\n",
		"leg", "n_fluid", "T0", "T1", "ebuf u/upd", "ekin u/upd", "closed u/upd",
		"mgh u/upd", "churn b/d", "dT/hour", "%T/hour");
	for (const auto& l : legs) {
		const double dT_upd = (l.n_fluid > 0)
			? l.r_ebuf / C_HEAT / l.n_fluid : 0.0;
		const double dT_hour = dT_upd * UPD_PER_HOUR;
		const double pct_hour = (l.tbuf0 > 0.0) ? 100.0 * dT_hour / l.tbuf0 : 0.0;
		char churn[24];
		std::snprintf(churn, sizeof(churn), "%lld/%lld", l.births, l.deaths);
		std::printf("  %-9s %-8d %-7.2f %-7.2f %+-12.4f %+-12.4f %+-12.4f %+-12.4f %-11s %+-13.3f %+.1f%%\n",
			l.tag.c_str(), l.n_fluid, l.tbuf0, l.tbuf1, l.r_ebuf, l.r_ekin,
			l.r_closed, l.mgh_rate, churn, dT_hour, pct_hour);
	}
	std::printf("  (dT/hour in T̄_buf units; window bottom T_lo = %.0f — hours to "
		"the window = (T_lo - T1)/dT_hour when positive)\n", T_LO);

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}

// The pump discriminator rig (c = 25, gravity/cut/zone parameterized). The
// measured baseline: a hot hold pumps the fluid T̄_buf toward a plateau ≈ 700
// (c-independent; g-independent; the free surface doubles the rate but is not
// the cause — slopes +0.019 cut / +0.011 nocut at target 16, coupling 0.2).
// The owner's question (2026-07-27): is the THERMOSTAT the source? Legs:
//   A: charge, then thermostat OFF -> pure NVE. Buffers keep climbing while
//      the kinetic drains = the rectifier lives in the EXCHANGE (the
//      thermostat is just the fuel pump); an instant stop = the injection is
//      inside the thermostat door itself.
//   B: coupling 0.2 vs 0.05 at one target — rate follows the door throughput?
//   C: targets 13/16/24 — the plateau law (∝ target = temperature scale;
//      ∝ target² = pair-energy scale, the exchange-equilibrium hypothesis).
// The poll now measures the kinetic side directly (mean ½m|v|², mean |v|) —
// it also settles WHAT quantity the thermostat actually regulates.
int RunBondBodyPump(double target, double coupling, int holdUpdates,
                    int nveUpdates, int doCut, float gravityY)
{
	using namespace bondbody_test;
	std::cout << "\n=== bondbody pump (hot-hold buffer-pump discriminator) ===" << std::endl;
	std::printf("pump: c 25, target %.1f, coupling %.2f, hold %d upd, nve %d upd, "
		"top cut %d, gravity %.2f\n",
		target, coupling, holdUpdates, nveUpdates, doCut, gravityY);

	const std::string json = make_catalog(25.0);
	if (!harness::check(init_world(json, gravityY), "pump: init")) return harness::summary();
	settle_fill("bb_pump_fill.lmol");
	double x_min = 1e300, x_max = -1e300, y_min = 1e300, y_max = -1e300;
	{
		LmolDump d;
		const std::string path = harness::out_path("bb_pump_fill.lmol");
		if (!load_lmol_dump(path.c_str(), d) || d.domains.empty()) {
			harness::check(false, "pump: fill dump readable");
			return harness::summary();
		}
		for (const auto& dom : d.domains) {
			x_min = std::min(x_min, dom.offset.x * 75.0);
			x_max = std::max(x_max, (dom.offset.x + 1) * 75.0);
			y_min = std::min(y_min, dom.offset.y * 75.0);
			y_max = std::max(y_max, (dom.offset.y + 1) * 75.0);
		}
	}
	// doCut = 0: full box, no free surface — the interface/vacuum discriminator
	// (the stats frame then reaches the top skin band instead of y_cut).
	const double y_cut = doCut
		? y_min + (y_max - y_min) * 2.0 / 3.0
		: y_max - SKIN_MARGIN;
	const BodyFrame fr{ x_min, x_max, y_min, y_cut };
	if (doCut) {
		SimAPI_RemoveMolecules(-1000.0, y_cut, 1000.0, 1000.0, 0);
		run_updates(3);
	}

	char gname[64];
	std::snprintf(gname, sizeof(gname), "bb_pump_t%.0f_k%03d_n%d%s%s.csv",
		target, static_cast<int>(coupling * 100 + 0.5), nveUpdates,
		doCut ? "_cut" : "", (gravityY != 0.0f) ? "_g" : "");
	std::FILE* f = std::fopen(harness::out_path(gname).c_str(), "wb");
	if (f) std::fprintf(f, "update,phase,n_fluid,tbuf,ekin,vmean,halves\n");
	struct Pt { int upd; double tbuf, ekin; };
	std::vector<Pt> hold_tr, nve_tr;
	auto sample = [&](int upd, const char* phase, std::vector<Pt>& tr) {
		const PollStats ps = poll_state(fr, 25.0);
		tr.push_back({ upd, ps.tbuf, ps.ekin });
		if (f) std::fprintf(f, "%d,%s,%d,%.4f,%.4f,%.4f,%lld\n",
			upd, phase, ps.n_body, ps.tbuf, ps.ekin, ps.vmean, ps.halves);
	};
	set_zone(target, coupling);
	for (int upd = 0; upd < holdUpdates; ) {
		run_updates(100); upd += 100;
		sample(upd, "hold", hold_tr);
	}
	SimAPI_ClearThermoZones();
	for (int upd = 0; upd < nveUpdates; ) {
		run_updates(100); upd += 100;
		sample(holdUpdates + upd, "nve", nve_tr);
	}
	if (f) std::fclose(f);
	SimAPI_Shutdown();

	auto slope = [](const std::vector<Pt>& tr, double Pt::* field) {
		const size_t h = tr.size() / 2;
		return (tr.back().*field - tr[h].*field)
		     / static_cast<double>(tr.back().upd - tr[h].upd);
	};
	std::printf("  pump[hold t%.0f k%.2f]: T̄_buf %.2f -> %.2f (slope %+.5f), "
		"ekin %.1f -> %.1f\n",
		target, coupling, hold_tr.front().tbuf, hold_tr.back().tbuf,
		slope(hold_tr, &Pt::tbuf), hold_tr.front().ekin, hold_tr.back().ekin);
	if (!nve_tr.empty()) {
		std::printf("  pump[NVE %d upd]: T̄_buf %.2f -> %.2f (slope %+.5f), "
			"ekin %.1f -> %.1f (slope %+.4f)\n",
			nveUpdates, nve_tr.front().tbuf, nve_tr.back().tbuf,
			slope(nve_tr, &Pt::tbuf), nve_tr.front().ekin, nve_tr.back().ekin,
			slope(nve_tr, &Pt::ekin));
	}
	harness::check(hold_tr.size() >= 4, "pump: trace measured");

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}

int RunBondBody(const std::vector<int>& holds)
{
	using namespace bondbody_test;
	std::cout << "\n=== bondbody (clean 3-phase experiment: ordering-hold ladder, c=10, R=3) ==="
	          << std::endl;
	char msg[256];
	std::printf("bondbody: spawn-seed T %.0f, band [%.1f, %.1f], fast cool %d upd, "
		"g %.1f, window {%.0f, %.0f}, eps_B/eps_M %.1f; holds:",
		SPAWN_T, BAND_LO, BAND_HI, FAST_COOL, GRAVITY_Y, T_LO, T_HI, EPS_B / EPS_M);
	for (const int h : holds) std::printf(" %d", h);
	std::printf("\n");

	constexpr double C_HEAT = 10.0;
	std::vector<LegSummary> legs;
	for (const int h : holds) {
		char sec[64];
		std::snprintf(sec, sizeof(sec), "bondbody leg hold=%d", h);
		SECTION(sec);
		LegSummary ls;
		if (run_leg(C_HEAT, h, ls, msg, sizeof(msg))) legs.push_back(ls);
	}

	SECTION("bondbody summary");
	std::snprintf(msg, sizeof(msg), "bondbody: all %zu ladder legs ran", holds.size());
	harness::check(legs.size() == holds.size(), msg);
	std::printf("  %-7s %-8s %-11s %-9s %-10s %-10s %-9s %-16s %-11s %-9s %s\n",
		"hold", "n_body", "bonds/mol", "nb>=6", "hold_bpm", "hold_inwin",
		"tbuf_fin", "upd desc/cold", "shortfall", "closed", "wall_s");
	for (const auto& l : legs) {
		char phases[32];
		std::snprintf(phases, sizeof(phases), "%d/%d", l.upd_desc, l.upd_cold);
		std::printf("  %-7d %-8d %-11.3f %-9.1f %-10.3f %-10d %-9.2f %-16s %-11lld %-9.0f %.0f\n",
			l.hold, l.n_body, l.bonds_per_mol, 100.0 * l.frac_ge6,
			l.hold_bpm, l.hold_inwin, l.tbuf_final, phases,
			l.shortfall_q, l.closed, l.wall_s);
	}

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
