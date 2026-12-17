// ============================================================================
// bondformation_test.cu — the bond FORMATION gate (dynamics plan §C5)
//
// World: bondLatticeFill with latticeBonds=0 — the "bond-capable gas": every
// molecule carries a birth-hash tag and catalog mappings, ZERO bond records.
// bonds+rupture+formation enabled; energy buffers ON (c=10, β=0.5 — the
// working exchange point); an F5 thermostat zone cools the gas so buffers
// drain through the liq window [T_lo, T_hi]·c — the ABSOLUTE catalog melt
// window of type 3 (catalog v3; numerically identical to the old
// BOND_TAU·ε·c derivation by construction) — molecules in transit satisfy
// the §0 liq gates and the notes/confirm machinery welds the condensate.
//
// Gates:
//  A) the gas starts bondless; tags nonzero.
//  B) cooling -> bonds FORM (count grows from zero); mirror symmetry.
//  C) the exact-timing necessary-condition check (the B4 trick): new pairs of
//     the measured update satisfy the distance window on the PRE-update LMOL
//     bytes (σ−ε .. √2σ+ε, ε = the window-quantization tolerance — the notes
//     gate ran on quantized window positions), were NOT already bonded, and
//     the post-update rows respect capacity/dedup/mirror.
//  D) the liq coordinate, two EXACT gates (Ф4): D1 — the window plane carries
//     each molecule's persistent liq (pure addressing); D2 — the LATCH
//     IDENTITY liq == f(e) within the anchor deadband, stalled debtors only
//     at the 1-quantum floor with liq above target; zero tolerance beyond.
//  E) the combined B+C cycle: reheat -> the condensate melts/disperses ->
//     ruptures shrink the bond set; mirror holds.
//  F) the meter file (session over the whole scene): u_fade_shortfall
//     IDENTICALLY 0 (the stall defers, never injects) + the closed NVE
//     balance |Δ(E_total) − Δ(sources)| within NVE_TOL per window.
// (No byte-determinism leg: thermostat+exchange are enabled and sit OUTSIDE
//  the D1 plain-pipeline scope — the bonds-only determinism gates live in
//  bondstorage/bondrupture, the latch stationarity x2 in bondlatch.)
// ============================================================================

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "core/directions_operations.h"
#include "core/configs/bond_wca_config.h"
#include "core/configs/energy_config.h"
#include "data_set/structures/base_types_declaration.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "common/meter_file.h"
#include "scenarios/bondformation_test.h"

using namespace particle_craft::core::shared;

namespace bondformation_test {

constexpr int    FILL_TYPE   = 3;       // water (single-site)
constexpr float  FILL_DENS   = 0.45f;   // dense enough to condense locally
// The τ ladder, calibrated EMPIRICALLY (first run of this scene): the
// equilibrium buffer level measures E_buf(raw) ≈ 3110·tF², so the liq
// window [26 624, 29 952] raw sits at tF ≈ 2.9..3.1. The gas must START
// ABOVE the window (fully liquid) and COOL THROUGH it — the first cut of
// this scene started below (tF 2.0 ⇒ τ_buf ≈ 0.03·ε-scale) and formation
// honestly fired only on the REHEAT crossing (the mechanism was right,
// the scene was inverted).
constexpr float  FILL_TEMP   = 4.0f;    // hot gas, buffers above the window
constexpr unsigned FILL_SEED = 0xF0121EEDu;
constexpr double VIEW        = 300.0;
constexpr float  TYPE_SIGMA  = 3.166f;
// (catalog v3: c = 10 rides the type-3 card — CATALOG_C below; the former
// settings heatCapacity knob is gone.)
constexpr float  EXCH_BETA   = 0.5f;
constexpr float  COOL_TARGET = 2.0f;    // below the window -> full downward transit
constexpr float  HEAT_TARGET = 4.5f;    // the cycle's melt phase (back above)
constexpr float  WIN_EPS     = 0.02f;   // window-position quantization band
// Ф4 closed-NVE bar (section F), energy units per 4-record (100-update)
// window. Measured profile on the re-armed scene (worklog 2026-07-27):
// quiet cooling ~±100/record, the window transit +400..+1100/record, the
// reheat ±1700/record, worst 100-update window 3358, whole-run cumulative
// +5784 over 1150 updates on a ~1.4M-unit stock (0.4%). ATTRIBUTION: the
// KNOWN standing-lattice substrate pump (plan §7 line 6 — open task,
// catalogued at the same ~6.3k scale in Ф′) + exchange rescale noise — the
// bondthermal predecessor gated the SAME machinery class at 1500–3150. The
// LATCH's own exactness is NOT covered by this bar — it is proven by the
// sharp gates: bondlatch (bit-frozen stationarity = literally zero leak),
// D2 (the exact integer identity) and shortfall ≡ 0. Re-derive this bar
// when the pump task closes.
constexpr double NVE_TOL = 5000.0;

bool init_world()
{
	if (!load_substances_file("substances.json")) {
		std::cerr << "  SetSubstances failed" << std::endl;
		return false;
	}
	BondLatticeFillStrategyParameters p{};
	p.particleType      = FILL_TYPE;
	p.densityFactor     = FILL_DENS;
	p.temperatureFactor = FILL_TEMP;
	p.seed              = FILL_SEED;
	p.latticeBonds      = 0;            // the bond-capable GAS (§C5)
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled   = 1;
	phys.bond.formation = 1;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = EXCH_BETA;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (SimAPI_Initialize(s) == 0) return false;
	// The energymeter rides the WHOLE scene (Ф4): two gates stand on its
	// file — u_fade_shortfall ≡ 0 (the stall defers, never injects) and the
	// closed NVE balance on the reheat cycle (sources = thermostat work).
	const std::string mpath = harness::out_path("form_meter.txt");
	if (SimAPI_SetEnergyMeter(25, 0, mpath.c_str()) == 0) {
		std::cerr << "  SetEnergyMeter failed" << std::endl;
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

using PairKey = std::array<uint32_t, 4>;

std::vector<PairKey> collect_pairs(const LbndDump& bonds)
{
	std::vector<PairKey> keys;
	for (const LbndDomain& d : bonds.domains) {
		for (uint32_t r = 0; r < d.total_rows; ++r) {
			const LbndPair ref = d.site_to_mol[r];
			const uint32_t own_tag = d.bond_tag[ref.a];
			const uint32_t own_ord = ref.b;
			const uint8_t cnt = d.partner_count[r];
			for (int s = 0; s < cnt && s < LBND_ROW_SLOTS; ++s) {
				const uint32_t pt = d.partner_tag[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
				const uint32_t po = d.partner_ord[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
				PairKey k;
				if (own_tag < pt || (own_tag == pt && own_ord <= po)) {
					k = { own_tag, own_ord, pt, po };
				} else {
					k = { pt, po, own_tag, own_ord };
				}
				keys.push_back(k);
			}
		}
	}
	std::sort(keys.begin(), keys.end());
	return keys;
}

bool mirror_ok(const std::vector<PairKey>& keys, const char* label)
{
	char msg[160];
	size_t odd = 0;
	for (size_t i = 0; i < keys.size(); ) {
		size_t j = i;
		while (j < keys.size() && keys[j] == keys[i]) ++j;
		if ((j - i) % 2 != 0) ++odd;
		i = j;
	}
	std::snprintf(msg, sizeof(msg), "%s: mirror symmetry (%zu odd groups)", label, odd);
	return harness::check(odd == 0, msg);
}

size_t count_bonds(const char* tag)
{
	const std::string p = harness::out_path(std::string("form_") + tag + ".lbnd");
	LbndDump d;
	if (!SimAPI_DebugDumpBonds(p.c_str(), 0) || !load_lbnd_dump(p.c_str(), d)) return 0;
	return d.total_records();
}

// tag -> molecule world position (home bits + domain offset)
struct TagPos { int dom_x, dom_y; float2 pos; uint32_t e_int; };

bool build_tag_map(const LbndDump& bonds, const LmolDump& mols,
	std::map<uint32_t, TagPos>& out)
{
	if (bonds.domains.size() != mols.domains.size()) return false;
	out.clear();
	for (size_t di = 0; di < bonds.domains.size(); ++di) {
		const LbndDomain& bd = bonds.domains[di];
		const LmolDomain& md = mols.domains[di];
		if (bd.mol_count != md.pos.size()) return false;
		for (uint32_t i = 0; i < bd.mol_count; ++i) {
			out[bd.bond_tag[i]] = TagPos{ bd.offset.x, bd.offset.y, md.pos[i], md.e_int[i] };
		}
	}
	return true;
}

// World-frame distance from home bits (single-site; the window-gate replica
// needs only a tolerance band, not bit-exactness — the notes gate ran on
// quantized window positions).
float pair_distance(const TagPos& a, const TagPos& b)
{
	const float ax = a.pos.x + 75.0f * static_cast<float>(a.dom_x);
	const float ay = a.pos.y + 75.0f * static_cast<float>(a.dom_y);
	const float bx = b.pos.x + 75.0f * static_cast<float>(b.dom_x);
	const float by = b.pos.y + 75.0f * static_cast<float>(b.dom_y);
	const float dx = bx - ax, dy = by - ay;
	return std::sqrt(dx * dx + dy * dy);
}

// The liq boundary-table replica (the catalog-v3 builder + the bake's
// liq_from_e, same float order): the ABSOLUTE substances.json type-3 melt
// window x its catalog c — mirrors MoleculeLiqBoundsBuilder verbatim.
// Mirrors data_set::LIQ_FULL — the saturation of the liq_t coordinate.
constexpr uint16_t LIQ_FULL_REPLICA = 65535;
// Mirrors core::config::bondwca::BOND_PHASE_DEADBAND — the anchor's frozen
// band, i.e. exactly how far the stored liq may legally lag behind f(e).
constexpr int DEADBAND_REPLICA = 4;
// Mirrors core::config::bondwca::P_BAND_BASE (Ф5): at/above it the molecule
// is band-involved — the coordinate moves capped and free there, so the
// latch identity liq == f(e) holds on the RAMP only.
constexpr int BAND_BASE_REPLICA = 45875;
struct LiqBounds { float e_low_raw, liq_scale; };

constexpr float CATALOG_T_LO = 20.8f;   // substances.json type-3 melt_window
constexpr float CATALOG_T_HI = 23.4f;
constexpr float CATALOG_C    = 10.0f;   // type-3 catalog c (the working exchange point)

LiqBounds liq_bounds_replica()
{
	namespace ecfg = particle_craft::core::config::energy;
	const float e_low_raw = CATALOG_T_LO * CATALOG_C * ecfg::E_INT_INV_QUANTUM;
	const float e_high_raw = CATALOG_T_HI * CATALOG_C * ecfg::E_INT_INV_QUANTUM;
	const float span = e_high_raw - e_low_raw;
	if (span > 0.0f) return { e_low_raw, static_cast<float>(LIQ_FULL_REPLICA) / span };
	return { 0.0f, 0.0f };
}

uint16_t liq_replica(const LiqBounds& b, uint32_t e_raw)
{
	const float f = (static_cast<float>(e_raw) - b.e_low_raw) * b.liq_scale;
	const int v = std::min(static_cast<int>(LIQ_FULL_REPLICA),
		std::max(0, static_cast<int>(f)));   // trunc toward zero
	// (Ф3 shipped a u8 cast here — a replica bug that silently reduced the
	// comparison mod 256. Caught while re-arming D2 for the latch.)
	return static_cast<uint16_t>(v);
}

} // namespace bondformation_test

int RunBondFormation()
{
	using namespace bondformation_test;
	std::cout << "\n=== Bond formation gate (bondformation) ===" << std::endl;
	char msg[160];

	SECTION("A: bond-capable gas (tags, zero bonds)");
	if (!harness::check(init_world(), "world initialized (formation on)")) {
		return harness::summary();
	}
	const int n0 = settle_fill("form_settle.lmol");
	std::snprintf(msg, sizeof(msg), "fill settled (%d molecules)", n0);
	if (!harness::check(n0 > 0, msg)) { SimAPI_Shutdown(); return harness::summary(); }
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	{
		const size_t b0 = count_bonds("A");
		std::snprintf(msg, sizeof(msg), "the gas starts bondless (%zu records)", b0);
		harness::check(b0 == 0, msg);
	}

	SECTION("B: cooling -> formation");
	harness::check(SimAPI_AddThermoZone(-VIEW / 2, -VIEW / 2, VIEW / 2, VIEW / 2,
		COOL_TARGET, 0.05f, 0) > 0, "cooling zone stamped");
	size_t formed = 0;
	int cool_batches = 0;
	for (; cool_batches < 40; ++cool_batches) {
		for (int i = 0; i < 25; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		formed = count_bonds("B");
		if (formed > 200) break;   // enough statistics to gate on
	}
	std::snprintf(msg, sizeof(msg), "bonds FORMED under cooling (%zu records after %d batches)",
		formed, cool_batches + 1);
	harness::check(formed > 0, msg);
	std::cout << "  B: " << formed << " half-records after "
	          << (cool_batches + 1) * 25 << " cooled updates" << std::endl;

	SECTION("C: measured updates — necessary conditions on new pairs");
	{
		// The B4 exact-timing trick per round: the LMOL taken before a
		// measured update carries the bytes its notes/confirm read
		// (positions are Stage-constant). Formation is bursty — accumulate
		// fresh pairs over up to 30 single-update rounds so the window check
		// is NOT vacuous.
		size_t total_fresh = 0, window_bad = 0;
		LbndDump last_after;
		const float lo = TYPE_SIGMA - WIN_EPS;
		const float hi = TYPE_SIGMA * 1.4142136f + WIN_EPS;
		for (int round = 0; round < 30 && total_fresh < 20; ++round) {
			const std::string bpath = harness::out_path("form_C_before.lbnd");
			const std::string mpath = harness::out_path("form_C_before.lmol");
			LbndDump before_b; LmolDump before_m;
			if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0)
				|| !SimAPI_DebugDumpMolecules(mpath.c_str(), 0)
				|| !load_lbnd_dump(bpath.c_str(), before_b)
				|| !load_lmol_dump(mpath.c_str(), before_m)) break;
			const auto before_pairs = collect_pairs(before_b);

			SimAPI_Update();
			cudaDeviceSynchronize();

			const std::string apath = harness::out_path("form_C_after.lbnd");
			if (!SimAPI_DebugDumpBonds(apath.c_str(), 0)
				|| !load_lbnd_dump(apath.c_str(), last_after)) break;
			const auto after_pairs = collect_pairs(last_after);

			std::set<PairKey> before_set(before_pairs.begin(), before_pairs.end());
			std::vector<PairKey> fresh;
			for (const PairKey& k : after_pairs) {
				if (before_set.find(k) == before_set.end()) fresh.push_back(k);
			}
			std::sort(fresh.begin(), fresh.end());
			fresh.erase(std::unique(fresh.begin(), fresh.end()), fresh.end());
			if (fresh.empty()) continue;

			std::map<uint32_t, TagPos> tag_map;
			if (!build_tag_map(before_b, before_m, tag_map)) break;
			for (const PairKey& k : fresh) {
				const auto ia = tag_map.find(k[0]);
				const auto ib = tag_map.find(k[2]);
				if (ia == tag_map.end() || ib == tag_map.end()) { ++window_bad; continue; }
				const float d = pair_distance(ia->second, ib->second);
				if (d < lo || d > hi) ++window_bad;
			}
			total_fresh += fresh.size();
		}
		std::snprintf(msg, sizeof(msg),
			"fresh pairs observed across measured updates (%zu)", total_fresh);
		harness::check(total_fresh > 0, msg);
		std::snprintf(msg, sizeof(msg),
			"every fresh pair sits in the formation window (%zu bad of %zu)",
			window_bad, total_fresh);
		harness::check(window_bad == 0, msg);
		std::cout << "  C: " << total_fresh << " fresh pairs across the measured rounds"
		          << std::endl;

		mirror_ok(collect_pairs(last_after), "C");

		// Row discipline on the last after-dump: counts <= LIMIT, no
		// duplicate partner in a row (dedup held).
		size_t dup = 0, over = 0;
		for (const LbndDomain& d : last_after.domains) {
			for (uint32_t r = 0; r < d.total_rows; ++r) {
				const uint8_t cnt = d.partner_count[r];
				if (cnt > LBND_ROW_SLOTS) { ++over; continue; }
				for (int s = 1; s < cnt; ++s) {
					for (int t = 0; t < s; ++t) {
						const size_t base = static_cast<size_t>(r) * LBND_ROW_SLOTS;
						if (d.partner_tag[base + s] == d.partner_tag[base + t] &&
							d.partner_ord[base + s] == d.partner_ord[base + t]) ++dup;
					}
				}
			}
		}
		harness::check(over == 0, "no row exceeds BOND_PER_SITE_LIMIT");
		std::snprintf(msg, sizeof(msg), "no duplicate partners in any row (%zu dups)", dup);
		harness::check(dup == 0, msg);
	}

	// D — the liq coordinate, two exact questions (rebuilt for the latch, Ф4):
	//
	// D1 — DISTRIBUTION, exact. The plane is a copy of the persistent liq into
	// window slots. "Did slot w receive the liq of the molecule slot w refers
	// to" is pure addressing: no tolerance, no scene dependence, always valid.
	//
	// D2 — THE LATCH IDENTITY, exact. The integer-first bake stores
	// liq := f(e_after_payment) — the stored (liq, e) pair is consistent on
	// the integer grid BY CONSTRUCTION, and this replica IS that f. Within
	// the anchor deadband the stored value legally freezes (±DEADBAND); any
	// molecule beyond it must be a STALLED debtor: e at the 1-quantum floor,
	// liq ABOVE f(e) (the deferred-debt direction). Everything else is a bug
	// with ZERO tolerance. This gate died under the explicit bake (it stored
	// f(e BEFORE the payment) — the λ = −St ringing, see the worklog) and is
	// re-armed here exactly as the Ф3 instruction in this file demanded.
	// There are no event exemptions: under order (б) NOTHING writes e
	// between the latch and the trailing dump — the birth credits land
	// BEFORE the bake and are already latched in.
	SECTION("D: the liq coordinate — distribution and the latch identity (both exact)");
	{
		// QUIESCE first (Ф5): under an active cooling drive some molecules
		// are legally MID-CLICK — the S < 0 instability resolves over a few
		// gain-capped latch updates, and a snapshot catches them between the
		// anchor and the target. Stop the drive, let the clicks finish and
		// the exchange settle to sub-deadband jitter; then the identity is
		// exact for every non-band, non-stalled molecule.
		harness::check(SimAPI_ClearThermoZones() >= 0, "D: drive stopped");
		for (int i = 0; i < 30; ++i) SimAPI_Update();
		cudaDeviceSynchronize();

		SimAPI_Update();
		cudaDeviceSynchronize();

		const std::string ppath = harness::out_path("form_D.lbnp");
		const std::string mpath = harness::out_path("form_D.lmol");
		const std::string bpath = harness::out_path("form_D.lbnd");
		LbnpDump prep; LmolDump mols; LbndDump bonds;
		harness::check(SimAPI_DebugDumpBondPrep(ppath.c_str(), 0) != 0
			&& SimAPI_DebugDumpMolecules(mpath.c_str(), 0) != 0
			&& SimAPI_DebugDumpBonds(bpath.c_str(), 0) != 0
			&& load_lbnp_dump(ppath.c_str(), prep)
			&& load_lmol_dump(mpath.c_str(), mols)
			&& load_lbnd_dump(bpath.c_str(), bonds), "D dumps load");

		std::map<std::pair<int,int>, size_t> lmol_by_offset, lbnd_by_offset;
		for (size_t i = 0; i < mols.domains.size(); ++i)
			lmol_by_offset[{mols.domains[i].offset.x, mols.domains[i].offset.y}] = i;
		for (size_t i = 0; i < bonds.domains.size(); ++i)
			lbnd_by_offset[{bonds.domains[i].offset.x, bonds.domains[i].offset.y}] = i;

		// ---- D1: the plane IS the persistent liq, slot by slot ----
		size_t slots = 0, wrong_slots = 0;
		for (const LbnpDomain& p : prep.domains) {
			if (p.mol_count == 0) continue;
			for (int w = 0; w < p.n_win; ++w) {
				const LbnpRef ref = LbnpRef::decode(p.win_ref[w]);
				const char2 v = igw::directions::vec_from_idx(ref.dir);
				const auto it = lbnd_by_offset.find({p.offset.x + v.x, p.offset.y + v.y});
				if (it == lbnd_by_offset.end()) continue;      // phantom / outside the dump
				const LbndDomain& src = bonds.domains[it->second];
				if (ref.mol >= src.liq.size()) continue;
				++slots;
				if (p.liq[w] != src.liq[ref.mol]) ++wrong_slots;
			}
		}
		std::snprintf(msg, sizeof(msg),
			"D1: every window slot carries ITS molecule's persistent liq "
			"(%zu slots, %zu wrong)", slots, wrong_slots);
		harness::check(slots > 0 && wrong_slots == 0, msg);

		// ---- D2: the latch law over TWO dumps — settle or converge (Ф5) ----
		// The Ф4 snapshot identity «liq == f(e)» held after EVERY booked
		// step only because the store was f(e_after) UNCONDITIONALLY —
		// which the Ф5 segment rule showed to be a teleport at clamps. The
		// honest law: a molecule is either SETTLED (|p − f| ≤ deadband —
		// note the deadband is SMALLER than one e-quantum in p16, so any
		// jitter re-fronts and re-lands exactly), or mid-transit and
		// CONVERGING toward f — the high-St latent plateau legally takes
		// ~St updates (the gain-capped click, §3.2), so convergence, not
		// arrival, is the per-snapshot invariant. Gap growth is legal only
		// with a MATERIAL e rise (a birth credit re-aimed the target).
		// Anything else — frozen inconsistency, oscillation — is the
		// ringing class this gate exists to kill. Band-involved molecules
		// move capped and free (no f relation); stalls sit at the floor.
		const LiqBounds lb = liq_bounds_replica();

		// Second snapshot, 10 quiesced updates later, matched BY TAG (the
		// chunk sort may permute slots between dumps). Every intermediate
		// update is dumped too — the per-tag trajectory is the diagnostic
		// that separates a slow legal convergence from ringing.
		std::vector<LbndDump> traj_b(10);
		std::vector<LmolDump> traj_m(10);
		for (int i = 0; i < 10; ++i) {
			SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string bp = harness::out_path("form_D2_t.lbnd");
			const std::string mp = harness::out_path("form_D2_t.lmol");
			if (!SimAPI_DebugDumpBonds(bp.c_str(), 0)
				|| !SimAPI_DebugDumpMolecules(mp.c_str(), 0)
				|| !load_lbnd_dump(bp.c_str(), traj_b[i])
				|| !load_lmol_dump(mp.c_str(), traj_m[i])) break;
		}
		LmolDump& mols2 = traj_m[9];
		LbndDump& bonds2 = traj_b[9];
		harness::check(!bonds2.domains.empty() && !mols2.domains.empty(),
			"D2 second dumps load");

		struct PE { int p; uint32_t e; float x, y; int dx, dy; int bonds; };
		std::set<uint32_t> dup_tags;   // birth-hash collisions poison matching
		auto tag_pe = [&](const LbndDump& b, const LmolDump& mm,
			std::map<uint32_t, PE>& out) -> bool {
			std::map<std::pair<int,int>, size_t> mo;
			for (size_t i = 0; i < mm.domains.size(); ++i)
				mo[{mm.domains[i].offset.x, mm.domains[i].offset.y}] = i;
			for (const LbndDomain& bd : b.domains) {
				const auto it = mo.find({bd.offset.x, bd.offset.y});
				if (it == mo.end()) return false;
				const LmolDomain& md = mm.domains[it->second];
				if (bd.liq.size() != md.e_int.size()) return false;
				for (size_t m = 0; m < bd.liq.size(); ++m) {
					if (md.type[m] != FILL_TYPE) continue;
					const uint32_t tag = bd.bond_tag[m];
					if (out.count(tag)) dup_tags.insert(tag);
					int nb = 0;
					const LbndPair span = bd.mol_to_sites[m];
					for (int rr = 0; rr < span.b && span.a + rr < static_cast<int>(bd.total_rows); ++rr) {
						nb += bd.partner_count[span.a + rr];
					}
					out[tag] = PE{ static_cast<int>(bd.liq[m]), md.e_int[m],
						md.pos[m].x, md.pos[m].y, bd.offset.x, bd.offset.y, nb };
				}
			}
			return true;
		};
		std::map<uint32_t, PE> A, B;
		harness::check(tag_pe(bonds, mols, A) && tag_pe(bonds2, mols2, B),
			"D2 tag maps built");

		size_t checked = 0, settled = 0, converging = 0, credits = 0,
		       in_band = 0, stalls = 0, dups = 0, chasing = 0, bad = 0;
		int worst = 0;
		for (const auto& [tag, a] : A) {
			const auto itb = B.find(tag);
			if (itb == B.end()) continue;
			if (dup_tags.count(tag)) { ++dups; continue; }   // poisoned match
			const PE& b2 = itb->second;
			++checked;
			const int fA = static_cast<int>(liq_replica(lb, a.e));
			const int fB = static_cast<int>(liq_replica(lb, b2.e));
			if (a.p >= BAND_BASE_REPLICA || fA >= BAND_BASE_REPLICA
				|| b2.p >= BAND_BASE_REPLICA || fB >= BAND_BASE_REPLICA) {
				++in_band;
				continue;
			}
			const int gapB = std::abs(b2.p - fB);
			if (gapB <= DEADBAND_REPLICA) { ++settled; continue; }
			if (b2.e <= 1 && b2.p > fB) { ++stalls; continue; }
			// Convergence toward the CURRENT target: the target itself moves
			// between the dumps (the freezing cascade rides e down; the
			// window-floor clamp pins f at 0 while p still descends), so the
			// honest metric is «did p move toward TODAY's f», not «did the
			// gap shrink against yesterday's».
			if (std::abs(b2.p - fB) < std::abs(a.p - fB)) { ++converging; continue; }
			if (b2.e > a.e + 64) { ++credits; continue; }   // birth credit re-aim
			// The BONDED CHASER (the §3.2 plateau lag, traced live on this
			// scene): a bonded molecule has S > 0 and chases a drive-swung
			// target at gain 1/(1+St) — under equilibration swings of
			// ±several-hundred quanta/update the lag is permanent and legal.
			// An UNBONDED molecule cannot lag: its |St| is either tiny (gain
			// ≈ 1, snaps to f every front) or negative (gain ≥ 1) — an
			// unbonded laggard IS the ringing/defect class. The chaser census
			// is capped: a defect that swelled this class would trip the cap.
			if (b2.bonds > 0) { ++chasing; continue; }
			if (bad < 6) {
				std::printf("  D2 bad[%zu]: tag %u  A(p=%d f=%d e=%u)  B(p=%d f=%d e=%u)  "
					"dom(%d,%d) pos(%.2f, %.2f) bonds=%d\n",
					bad, tag, a.p, fA, a.e, b2.p, fB, b2.e,
					b2.dx, b2.dy, b2.x, b2.y, b2.bonds);
				// The full trajectory of the straggler across the 10 updates.
				for (int i = 0; i < 10; ++i) {
					std::map<uint32_t, PE> ti;
					if (!tag_pe(traj_b[i], traj_m[i], ti)) break;
					const auto itt = ti.find(tag);
					if (itt == ti.end()) { std::printf("    t%02d: <missing>\n", i); continue; }
					const int ft = static_cast<int>(liq_replica(lb, itt->second.e));
					std::printf("    t%02d: p=%5d f=%5d e=%u dom(%d,%d) pos(%.2f, %.2f)\n",
						i, itt->second.p, ft, itt->second.e,
						itt->second.dx, itt->second.dy, itt->second.x, itt->second.y);
				}
			}
			++bad;
			if (gapB > worst) worst = gapB;
		}
		std::snprintf(msg, sizeof(msg),
			"D2: settle-or-converge law (%zu checked: %zu settled, %zu converging, "
			"%zu credits, %zu band, %zu stalls, %zu chasing, %zu dup-tags, %zu bad, "
			"worst gap %d)",
			checked, settled, converging, credits, in_band, stalls, chasing, dups,
			bad, worst);
		harness::check(checked > 0 && settled > 0 && bad == 0
			&& chasing * 50 <= checked, msg);
	}

	SECTION("E: the combined cycle — reheat -> the START set ruptures");
	{
		// At FILL_DENS 0.45 the box mean spacing (~2.7 Å < σ) never lets the
		// gas DISPERSE — a net-count decline is not the physical claim here
		// (formation churns on while liq transits upward). The honest cycle
		// gate: a substantial fraction of the pairs welded at reheat START
		// must be GONE (ruptured) by the end — set difference, not net count.
		const std::string s0path = harness::out_path("form_E0.lbnd");
		LbndDump s0b;
		harness::check(SimAPI_DebugDumpBonds(s0path.c_str(), 0) != 0
			&& load_lbnd_dump(s0path.c_str(), s0b), "E start dump");
		auto start_pairs = collect_pairs(s0b);
		start_pairs.erase(std::unique(start_pairs.begin(), start_pairs.end()),
			start_pairs.end());
		const size_t s0 = start_pairs.size();

		harness::check(SimAPI_ClearThermoZones() >= 0, "cooling zone cleared");
		harness::check(SimAPI_AddThermoZone(-VIEW / 2, -VIEW / 2, VIEW / 2, VIEW / 2,
			HEAT_TARGET, 0.05f, 0) > 0, "heating zone stamped");

		size_t ruptured = 0;
		LbndDump eb;
		for (int batch = 0; batch < 60; ++batch) {
			for (int i = 0; i < 25; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string epath = harness::out_path("form_E1.lbnd");
			if (!SimAPI_DebugDumpBonds(epath.c_str(), 0)
				|| !load_lbnd_dump(epath.c_str(), eb)) break;
			const auto now_pairs = collect_pairs(eb);
			std::set<PairKey> now_set(now_pairs.begin(), now_pairs.end());
			ruptured = 0;
			for (const PairKey& k : start_pairs) {
				if (now_set.find(k) == now_set.end()) ++ruptured;
			}
			if (ruptured * 2 >= s0) break;   // half the start weld is gone
		}
		std::snprintf(msg, sizeof(msg),
			"reheat ruptures the start weld (%zu of %zu start pairs gone)", ruptured, s0);
		harness::check(s0 > 0 && ruptured * 2 >= s0, msg);

		// Mirror under dispersal, CORPSE-AWARE (Ф5): the 2.5σ cut needs the
		// pair RESOLVED, and resolvability is per-side (each row resolves in
		// its own home window) — a dispersing pair can be cut on the side
		// that still sees the partner while the other side SLEEPS (miss =
		// keep, never rupture — the Ф2 letter). The sleeping half is a
		// force-less corpse pending its own cut. So: an odd group is LEGAL
		// if and only if the pair is separated PAST the cut (it would die
		// the moment it resolves); an odd group within the cut is a genuine
		// half-record bug. Distance from home bits, conservative floor.
		{
			const std::string empath = harness::out_path("form_E1.lmol");
			LmolDump emols;
			harness::check(SimAPI_DebugDumpMolecules(empath.c_str(), 0) != 0
				&& load_lmol_dump(empath.c_str(), emols), "E: lmol for the corpse check");
			std::map<uint32_t, TagPos> tag_map;
			harness::check(build_tag_map(eb, emols, tag_map), "E: tag map");
			const auto keys = collect_pairs(eb);
			const float cut_floor = 2.0f * TYPE_SIGMA - 0.15f;   // conservative
			size_t odd = 0, corpses = 0, bad = 0;
			for (size_t i = 0; i < keys.size(); ) {
				size_t j = i;
				while (j < keys.size() && keys[j] == keys[i]) ++j;
				if ((j - i) % 2 != 0) {
					++odd;
					const auto ia = tag_map.find(keys[i][0]);
					const auto ib = tag_map.find(keys[i][2]);
					const bool found = (ia != tag_map.end() && ib != tag_map.end());
					const float d = found
						? pair_distance(ia->second, ib->second) : -1.0f;
					if (found && d > cut_floor) {
						++corpses;   // pending-cut sleeper — legal transient
					} else {
						std::printf("  E odd[%zu]: tags %u/%u ords %u/%u count %zu "
							"dist %.3f (floor %.3f)%s\n", bad, keys[i][0], keys[i][2],
							keys[i][1], keys[i][3], j - i, d, cut_floor,
							found ? "" : " [tag missing]");
						++bad;
					}
				}
				i = j;
			}
			std::snprintf(msg, sizeof(msg),
				"E: mirror holds for all live pairs (%zu odd: %zu far corpses, %zu bad)",
				odd, corpses, bad);
			harness::check(bad == 0, msg);
		}
		std::cout << "  E: " << ruptured << " of " << s0
		          << " start pairs ruptured under reheat" << std::endl;
	}

	SECTION("F: the meter file — shortfall tripwire + the closed NVE balance");
	{
		// Close the session (flushes the file), then decode.
		harness::check(SimAPI_SetEnergyMeter(0, 0, "") != 0, "meter session closed");
		MeterFileData meter;
		harness::check(load_meter_file(harness::out_path("form_meter.txt"), meter)
			&& !meter.records.empty(), "meter file loads with records");

		// u_fade_shortfall ≡ 0 — the Ф4 standing tripwire: the latch stall
		// DEFERS an unpayable step (BOND_PHASE_STALL), it never injects.
		// Nothing feeds the column any more; ANY nonzero value is a bug,
		// not a named regime (plan §4).
		long long shortfall_max = 0;
		for (const MeterRecord& r : meter.records) {
			if (r.v[MeterRecord::U_FADE_SHORTFALL] > shortfall_max)
				shortfall_max = r.v[MeterRecord::U_FADE_SHORTFALL];
		}
		std::snprintf(msg, sizeof(msg),
			"u_fade_shortfall is IDENTICALLY zero across %zu records (max %lld)",
			meter.records.size(), shortfall_max);
		harness::check(shortfall_max == 0, msg);

		// The closed NVE balance over the whole scene (cooling + reheat):
		// Δ(E_total) − Δ(sources) per 4-record (100-update) window. Sources
		// here = thermostat work (the only external door; formation credits
		// and latch bookings are INTERNAL e_buf <-> U transfers and must
		// cancel inside E_total). The bar covers the honest noise floor:
		// float pair-U measurement at ~11k molecules plus the latch's
		// per-step payment rounding (<= 1/2 e-quantum per booked front).
		const std::vector<MeterRecord> front = meter.layer(0);
		if (front.size() >= 2) {
			const double total = (front.back().e_total() - front.front().e_total())
				- (front.back().de_sources() - front.front().de_sources());
			std::printf("  F: cumulative |dE - dSrc| over the run: %+.1f units "
				"(%zu records)\n", total, front.size());
		}
		const bool nve_ok = energy_drift_gate(front, 4, NVE_TOL);
		std::snprintf(msg, sizeof(msg),
			"closed NVE: |d(E_total) - d(sources)| <= %.0f units per 100-update window",
			NVE_TOL);
		harness::check(nve_ok, msg);
	}
	SimAPI_Shutdown();

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
