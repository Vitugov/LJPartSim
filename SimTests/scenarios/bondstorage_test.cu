// ============================================================================
// bondstorage_test.cu — the bond STORAGE lifecycle gate
// (docs/bond_storage_plan.md §5; design docs/bond_links_design.md §2).
//
// World: bondLatticeFill (uniform lattice + per-molecule birth-hash tags +
// static grid-graph bonds, degree <= 4), bonds ENABLED, one layer, closed
// world. No formation/rupture machinery exists yet, so the BOND SET is an
// invariant of the run: the multiset of canonical bond pairs must survive
// drift, cross-domain migration, paging and save/load EXACTLY.
//
// The one thing this test must NEVER assume is partner proximity: static
// bonds drift apart by design (owner directive) — every check below is
// data-level and global.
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
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "core/directions_operations.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "scenarios/bondstorage_test.h"

using namespace particle_craft::core::shared;

namespace bondstorage_test {

constexpr int    FILL_TYPE   = 3;      // water (single-site)
constexpr float  FILL_DENS   = 0.4f;
// О10 re-derivation: with the exchange live (c = 10) the buffers absorb
// ~c/(2+c) of the scene energy — the equilibrium kinetic temperature is
// T_init/(1 + c/2). The pre-О10 scene ran all-kinetic T = 1.5; 9.0 restores
// the SAME equilibrium mobility (9/6 = 1.5), keeping section C's cross-domain
// migration real. ⟨e⟩ ≈ (c/2)·T_eq·128 ≈ 960 raw — still 27× below E_lo_q.
constexpr float  FILL_TEMP   = 9.0f;   // enough drift for real migration (post-exchange)
constexpr unsigned FILL_SEED = 0xB07D1234u;
constexpr double VIEW        = 300.0;  // 4x4 domains + halo
constexpr int    DRIFT_UPDATES = 300;

// One canonical bond half: (own tag, own ord, partner tag, partner ord),
// swapped so the lexicographically smaller (tag, ord) endpoint goes first.
// Both halves of one bond produce the SAME key -> every key must appear an
// EVEN number of times (mirror check), and the sorted multiset must be
// IDENTICAL across every stage of the run (conservation check).
using PairKey = std::array<uint32_t, 4>;

// Mirrors data_set::LIQ_FULL — the saturation of the liq_t coordinate.
constexpr uint16_t LIQ_FULL_REPLICA = 65535;
// Mirrors core::config::bondwca::P_BAND_BASE (Ф5) — the weight pins at 1
// at/above it; the wca saturation drop tests against THIS, not LIQ_FULL.
constexpr uint16_t BAND_BASE_REPLICA = 45875;

struct WorldState {
	LbndDump bonds;
	LmolDump mols;
};

// The COLD fill for section H (the В5(б) two-branch gate): at tF 1.5 the
// equilibrium buffer ⟨e⟩ ≈ 3110·tF² ≈ 7000 raw sits 3.8× below E_lo_q =
// 26 624 — the «forever solid» window arithmetic honestly holds INCLUDING
// equilibrium (the pre-О10 scene proved the all-zero plane empirically at
// this temperature over 300 updates).
constexpr float COLD_TEMP = 1.5f;

// STATIC DENSE SOLID (schema B-prime, 2026-07-25). The 2*sigma cut is
// unconditional now, so «no record ever dies» is a legal invariant only where
// no bond can stretch. What this world IS: a proper solid of single-site
// molecules on the filler's own hexagonal lattice — 6 bonds each (graph ==
// geometry) at densityFactor 1, i.e. nearest-neighbour distance ON the
// substance spacing, so the interior net force is zero by hex symmetry and
// NOTHING moves. The legacy FILL_DENS = 0.4 is a sparse gas geometry that
// collapses toward equilibrium over the drift span; that collapse, not any
// transport, is what used to generate relative motion.
//
// WHAT THIS WORLD CANNOT DO — and why section C below claims nothing:
// a FILL STRATEGY broadcast-stamps its template into EVERY domain, so it
// produces an UNBOUNDED MEDIUM, never a bounded body. The medium's only
// boundary is the FROZEN SKIN of the active set, and skin molecules are
// PINNED. Therefore bulk motion of any kind shears against the skin, bonds
// crossing it stretch, and the 2*sigma cut fires — for ANY drift speed; the
// speed only sets how many updates that takes. Motion and exact conservation
// are mutually exclusive on a fill-strategy world: one may have either.
// A moving bonded solid therefore needs a genuinely BOUNDED body — spawn a
// gas into a small world and let a thermostat condense it, then let gravity
// carry it across domain boundaries (owner's design, 2026-07-25; recorded as
// a separate task). Until that exists, transport-under-motion is NOT COVERED
// here, and this file says so out loud instead of tuning a drift constant
// until the counter reads zero.
constexpr float SOLID_DENS  = 1.0f;   // lattice at the LJ minimum = at rest

bool init_world(float fill_temp = FILL_TEMP, float density = FILL_DENS)
{
	if (!load_substances_file("substances.json")) {
		std::cerr << "  SetSubstances failed" << std::endl;
		return false;
	}
	BondLatticeFillStrategyParameters p{};
	p.particleType      = FILL_TYPE;
	p.densityFactor     = density;
	p.temperatureFactor = fill_temp;
	p.seed              = FILL_SEED;
	p.latticeBonds      = 1;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled = 1;
	// О10 (variant Г patch P1, 2026-07-22): bond.enabled requires
	// energy.enabled — bonds live on the buffers. Scene re-derivation (the
	// plan's В5(б) estimate «⟨e⟩ ≈ c·T·128 ≈ 1900» ignored COHESION heating:
	// the condensing LJ lattice releases ~ε-scale binding heat which the
	// exchange banks into the buffers — empirically E_buf_eq(raw) ≈ 3110·tF²,
	// the bondformation anchor, i.e. ≈ 250k at tF 9, well ABOVE the type-3
	// melt window E_lo_q = 26 624). The equilibrated bulk is therefore the
	// spec §4.4 LEGAL TRANSIENT «горячая-но-связанная» — bonds are records,
	// not weights, and every storage invariant (pair multiset, mirrors,
	// resolve) is liq-agnostic. The В5(б) «forever solid» window arithmetic
	// is proven where it actually holds: on FRESH snapshots (A below, H)
	// before the buffers charge. Byte-determinism section F moves to the
	// EMPIRICAL D1 class (the exchange rides the scene; react_energy
	// precedent).
	phys.energy.enabled = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };   // one layer, capacity-sane
	return SimAPI_Initialize(s) != 0;
}

// The О10 buffer probes. At the FRESH snapshot (A: settle + 3 updates) the
// exchange has barely run — ⟨e⟩ must sit far below the melt window floor
// (the В5(б) window arithmetic, «forever solid» at birth). By the drift end
// (B) the buffers must have CHARGED (the exchange is live) — the hot bulk is
// the §4.4 legal transient, no upper plank applies there.
constexpr uint32_t MELT_E_LO_RAW = 26624;   // 20.8 * c(10) * 128 (type-3 card)

double mean_e_int(const LmolDump& mols)
{
	uint64_t sum = 0, count = 0;
	for (const LmolDomain& d : mols.domains) {
		for (uint32_t e : d.e_int) { sum += e; ++count; }
	}
	return count > 0 ? static_cast<double>(sum) / count : 0.0;
}

// Fill settles asynchronously (load thread); poll via the molecule dump until
// the total is positive and stable. NO TICKING while polling (the F13-R9
// lesson, activate_zone_no_tick): the paused owner loop applies camera
// rebuilds by itself, and a tick spent on a not-yet-built world would make
// the number of make_steps timing-dependent — breaking the FIXED command
// schedule the determinism section stands on.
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

bool take_state(const char* tag, WorldState& out)
{
	const std::string bpath = harness::out_path(std::string("bond_") + tag + ".lbnd");
	const std::string mpath = harness::out_path(std::string("bond_") + tag + ".lmol");
	if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0)) return false;
	if (!SimAPI_DebugDumpMolecules(mpath.c_str(), 0)) return false;
	return load_lbnd_dump(bpath.c_str(), out.bonds) && load_lmol_dump(mpath.c_str(), out.mols);
}

// ---- invariants of one dump ------------------------------------------------

bool check_invariants(const WorldState& w, const char* label)
{
	char msg[160];
	bool ok = true;
	size_t tagged = 0;
	std::map<uint32_t, int> tag_seen;   // global tag -> occurrences

	ok &= harness::check(w.bonds.domains.size() == w.mols.domains.size(),
		"LBND/LMOL domain counts match");

	for (size_t di = 0; di < w.bonds.domains.size(); ++di) {
		const LbndDomain& d = w.bonds.domains[di];
		const LmolDomain& m = w.mols.domains[di];
		if (d.mol_count != m.pos.size()) {
			std::snprintf(msg, sizeof(msg), "%s: domain %zu LBND/LMOL molecule count", label, di);
			ok &= harness::check(false, msg);
			continue;
		}
		// mol_to_sites is the prefix over sites; site_to_mol is its inverse.
		uint32_t running = 0;
		for (uint32_t i = 0; i < d.mol_count; ++i) {
			const LbndPair span = d.mol_to_sites[i];
			if (span.a != running || span.b < 1) {
				std::snprintf(msg, sizeof(msg), "%s: domain %zu mol %u span prefix", label, di, i);
				ok &= harness::check(false, msg);
				break;
			}
			for (uint16_t k = 0; k < span.b; ++k) {
				const LbndPair ref = d.site_to_mol[span.a + k];
				if (ref.a != i || ref.b != k) {
					std::snprintf(msg, sizeof(msg), "%s: domain %zu row %u inverse map", label, di, span.a + k);
					ok &= harness::check(false, msg);
					break;
				}
			}
			running += span.b;
			const uint32_t tag = d.bond_tag[i];
			if (tag != 0) { ++tagged; ++tag_seen[tag]; }
		}
		if (running != d.total_rows) {
			std::snprintf(msg, sizeof(msg), "%s: domain %zu total_rows == site prefix", label, di);
			ok &= harness::check(false, msg);
		}
		// Row discipline: count <= LIMIT, live prefix nonzero tags, zero tail.
		for (uint32_t r = 0; r < d.total_rows; ++r) {
			const uint8_t cnt = d.partner_count[r];
			if (cnt > LBND_ROW_SLOTS) {
				std::snprintf(msg, sizeof(msg), "%s: domain %zu row %u count > limit", label, di, r);
				ok &= harness::check(false, msg);
				continue;
			}
			for (int s = 0; s < LBND_ROW_SLOTS; ++s) {
				const uint32_t t = d.partner_tag[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
				const uint8_t  o = d.partner_ord[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
				const bool live = s < cnt;
				if (live && t == 0) {
					std::snprintf(msg, sizeof(msg), "%s: domain %zu row %u live slot with zero tag", label, di, r);
					ok &= harness::check(false, msg);
				}
				if (!live && (t != 0 || o != 0)) {
					std::snprintf(msg, sizeof(msg), "%s: domain %zu row %u tail not zero", label, di, r);
					ok &= harness::check(false, msg);
				}
			}
		}
	}

	std::snprintf(msg, sizeof(msg), "%s: every molecule carries a nonzero tag", label);
	ok &= harness::check(tagged == w.bonds.total_molecules(), msg);

	size_t dup = 0;
	for (const auto& kv : tag_seen) if (kv.second > 1) ++dup;
	std::snprintf(msg, sizeof(msg), "%s: tags globally unique (%zu duplicates)", label, dup);
	ok &= harness::check(dup == 0, msg);

	return ok;
}

// ---- canonical pair multiset ------------------------------------------------

std::vector<PairKey> collect_pairs(const WorldState& w)
{
	std::vector<PairKey> keys;
	for (const LbndDomain& d : w.bonds.domains) {
		for (uint32_t r = 0; r < d.total_rows; ++r) {
			const LbndPair ref = d.site_to_mol[r];       // {mol, rank}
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

bool check_pairs(const std::vector<PairKey>& keys, const char* label)
{
	char msg[160];
	bool ok = true;
	size_t odd = 0;
	for (size_t i = 0; i < keys.size(); ) {
		size_t j = i;
		while (j < keys.size() && keys[j] == keys[i]) ++j;
		if ((j - i) % 2 != 0) ++odd;
		i = j;
	}
	std::snprintf(msg, sizeof(msg), "%s: every half-record has its mirror (%zu odd groups)", label, odd);
	ok &= harness::check(odd == 0, msg);
	return ok;
}

std::map<uint32_t, int2> tag_locations(const WorldState& w)
{
	std::map<uint32_t, int2> loc;
	for (const LbndDomain& d : w.bonds.domains)
		for (uint32_t i = 0; i < d.mol_count; ++i)
			loc[d.bond_tag[i]] = d.offset;
	return loc;
}

// ---- resolve cross-check (LBNP vs the CPU expectation, plan §5) -------------
//
// For every own dom site, rebuild the kernel's resolve chain on the CPU from
// LBND + LBNP alone: the window ref table gives (direction, mol, rank) per
// placed win site; tags come from the referenced molecule's home-domain LBND.
// Expectation per record (partner_tag, partner_ord): the partner site present
// in THIS domain's H1 window AND the delta encodable -> the pack MUST hold
// exactly that window site; otherwise the pair MUST be absent. Both bond
// directions are covered — each endpoint is checked in its own domain.

struct LbnpCheckStats { size_t resolved = 0, missed = 0, sites = 0; };

bool check_resolve(const LbnpDump& prep, const LbndDump& bonds, LbnpCheckStats& st)
{
	char msg[160];
	bool ok = true;
	if (prep.domains.size() != bonds.domains.size()) {
		return harness::check(false, "LBNP/LBND domain counts match");
	}
	// offset -> LBND domain index
	std::map<std::pair<int,int>, size_t> by_offset;
	for (size_t i = 0; i < bonds.domains.size(); ++i)
		by_offset[{bonds.domains[i].offset.x, bonds.domains[i].offset.y}] = i;

	auto neighbor_of = [&](const int2 base, uint8_t dir) -> const LbndDomain* {
		const char2 v = igw::directions::vec_from_idx(dir);
		const auto it = by_offset.find({base.x + v.x, base.y + v.y});
		return it == by_offset.end() ? nullptr : &bonds.domains[it->second];
	};

	for (size_t di = 0; di < prep.domains.size(); ++di) {
		const LbnpDomain& p = prep.domains[di];
		if (p.mol_count == 0) continue;

		// (tag, rank) -> win index of the placed site (tags are globally
		// unique — checked by the invariants — so at most one entry).
		std::map<std::pair<uint32_t,uint32_t>, uint16_t> win_of;
		for (int w = 0; w < p.n_win; ++w) {
			const LbnpRef ref = LbnpRef::decode(p.win_ref[w]);
			const LbndDomain* home = neighbor_of(p.offset, ref.dir);
			if (home == nullptr || ref.mol >= home->mol_count) continue;
			const uint32_t tag = home->bond_tag[ref.mol];
			if (tag == 0) continue;
			win_of[{tag, ref.rank}] = static_cast<uint16_t>(w);
		}

		for (int r = 0; r < p.n_dom; ++r) {
			++st.sites;
			const uint16_t own_win = p.to_win[r];
			const LbnpRef own = LbnpRef::decode(p.to_molecule[r]);
			const LbndDomain* home = neighbor_of(p.offset, own.dir);
			if (home == nullptr || own.mol >= home->mol_count) {
				std::snprintf(msg, sizeof(msg), "G: domain %zu site %d own ref resolves", di, r);
				ok &= harness::check(false, msg);
				continue;
			}
			const uint32_t row = home->mol_to_sites[own.mol].a + own.rank;
			const uint8_t cnt = row < home->total_rows ? home->partner_count[row] : 0;

			// Expected partner window indices.
			std::vector<uint16_t> expect;
			for (int s = 0; s < cnt && s < LBND_ROW_SLOTS; ++s) {
				const uint32_t pt = home->partner_tag[static_cast<size_t>(row) * LBND_ROW_SLOTS + s];
				const uint32_t po = home->partner_ord[static_cast<size_t>(row) * LBND_ROW_SLOTS + s];
				const auto it = win_of.find({pt, po});
				if (it == win_of.end()) { ++st.missed; continue; }   // not in window
				const int delta = static_cast<int>(it->second) - static_cast<int>(own_win);
				if (delta < -512 || delta > 511) { ++st.missed; continue; }
				expect.push_back(it->second);
			}

			// Actual pack partner window indices.
			std::vector<uint16_t> got;
			const int n0 = lbnp_pack_size(p.pack0[r]);
			for (int i = 0; i < n0; ++i)
				got.push_back(static_cast<uint16_t>(own_win + lbnp_pack_delta(p.pack0[r], i)));
			if (n0 == 6) {
				const int n1 = lbnp_pack_size(p.pack1[r]);
				for (int i = 0; i < n1; ++i)
					got.push_back(static_cast<uint16_t>(own_win + lbnp_pack_delta(p.pack1[r], i)));
			}
			st.resolved += got.size();

			std::sort(expect.begin(), expect.end());
			std::sort(got.begin(), got.end());
			if (expect != got) {
				std::snprintf(msg, sizeof(msg),
					"G: domain %zu site %d pack == expectation (%zu vs %zu partners)",
					di, r, got.size(), expect.size());
				ok &= harness::check(false, msg);
			}
		}
	}
	ok &= harness::check(ok, "G: pack contents match the CPU expectation pair-by-pair");
	return ok;
}

// ---- Wall/WCA/liq cross-check (LBNP v2 vs LMOL, dynamics plan §A7) --------
//
// WallList: rebuilt from LMOL positions alone — for every own dom site, any
// OTHER placed window site within WALL_COVERAGE_RADIUS(σ_AB) − ε MUST be in
// the wall segment, any site beyond +ε MUST NOT be (ε covers the kernel's
// lj_pos_t quantization vs the CPU's float positions); segments must ascend
// (the named Verlet-order invariant). WCAList: exact set algebra on dumped
// data — wall − bonded(packs) − (liq_i = liq_j = 255). liq bytes: since the
// О10 migration the scene runs energy ON and the cohesion-heated bulk
// legitimately CROSSES the melt window over the drift (the spec §4.4
// «горячая-но-связанная» legal transient) — the WCA algebra reads the
// DUMPED liq bytes, exact at any liq. The В5(б) two-branch value gate
// (liq 0 below the window / 255 for bondable:false) lives on the FRESH
// world: section A's mean-e probe + section H's per-type expectation.

constexpr float WALL_SIGMA_AB   = 3.166f;   // substances.json type-3 (Water) site pair
constexpr float WALL_COV_RADIUS = 1.122462048f * WALL_SIGMA_AB + 0.6f * 2.556f;
constexpr float WALL_COV_EPS    = 0.02f;    // quantization tolerance band

struct ListsCheckStats { size_t wall_pairs = 0, wca_pairs = 0, band = 0, sites = 0; };

bool check_lists(const LbnpDump& prep, const LmolDump& mols, ListsCheckStats& st)
{
	char msg[160];
	bool ok = true;

	std::map<std::pair<int,int>, size_t> mol_by_offset;
	for (size_t i = 0; i < mols.domains.size(); ++i)
		mol_by_offset[{mols.domains[i].offset.x, mols.domains[i].offset.y}] = i;

	for (size_t di = 0; di < prep.domains.size(); ++di) {
		const LbnpDomain& p = prep.domains[di];
		if (p.mol_count == 0) continue;

		// Window-site positions in THIS domain's frame, from LMOL alone.
		std::vector<float2> win_pos(p.n_win);
		std::vector<bool>   win_ok(p.n_win, false);
		for (int w = 0; w < p.n_win; ++w) {
			const LbnpRef ref = LbnpRef::decode(p.win_ref[w]);
			const char2 v = igw::directions::vec_from_idx(ref.dir);
			const auto it = mol_by_offset.find({p.offset.x + v.x, p.offset.y + v.y});
			if (it == mol_by_offset.end()) continue;
			const LmolDomain& src = mols.domains[it->second];
			if (ref.mol >= src.pos.size()) continue;
			win_pos[w] = make_float2(src.pos[ref.mol].x + 75.0f * v.x,
			                         src.pos[ref.mol].y + 75.0f * v.y);
			win_ok[w] = true;
		}

		// (The pre-О10 «L» all-zero liq gate is GONE: after 300 energy-on
		// updates the cohesion-heated bulk legitimately sits above the melt
		// window — the spec §4.4 «горячая-но-связанная» transient. The
		// В5(б) two-branch value gate lives on the FRESH world: section A's
		// mean-e probe + section H's per-type expectation. The WCA algebra
		// below reads the DUMPED liq bytes, so it stays exact at any liq.)

		for (int r = 0; r < p.n_dom; ++r) {
			++st.sites;
			const uint16_t own_win = p.to_win[r];
			if (own_win >= p.n_win || !win_ok[own_win]) continue;
			const float2 own = win_pos[own_win];

			const auto wall = p.wall_sites(r, own_win);
			const auto wca  = p.wca_sites(r, own_win);
			st.wall_pairs += wall.size();
			st.wca_pairs  += wca.size();

			// Sortedness (ascending window indices = ascending deltas).
			for (size_t i = 1; i < wall.size(); ++i) {
				if (wall[i] <= wall[i - 1]) {
					std::snprintf(msg, sizeof(msg), "W: domain %zu site %d wall segment ascends", di, r);
					ok &= harness::check(false, msg);
					break;
				}
			}

			// Membership vs the CPU r-filter (band-tolerant).
			std::vector<uint16_t> wall_sorted = wall;
			std::sort(wall_sorted.begin(), wall_sorted.end());
			auto in_wall = [&](uint16_t w) {
				return std::binary_search(wall_sorted.begin(), wall_sorted.end(), w);
			};
			for (int w = 0; w < p.n_win; ++w) {
				if (w == own_win || !win_ok[w]) continue;
				const int delta = w - static_cast<int>(own_win);
				if (delta < -512 || delta > 511) continue;   // unencodable — legal drop
				const float dx = win_pos[w].x - own.x, dy = win_pos[w].y - own.y;
				const float d = std::sqrt(dx * dx + dy * dy);
				if (d < WALL_COV_RADIUS - WALL_COV_EPS) {
					if (!in_wall(static_cast<uint16_t>(w))) {
						std::snprintf(msg, sizeof(msg),
							"W: domain %zu site %d misses in-radius partner (d=%.3f)", di, r, d);
						ok &= harness::check(false, msg);
					}
				} else if (d > WALL_COV_RADIUS + WALL_COV_EPS) {
					if (in_wall(static_cast<uint16_t>(w))) {
						std::snprintf(msg, sizeof(msg),
							"W: domain %zu site %d keeps out-of-radius partner (d=%.3f)", di, r, d);
						ok &= harness::check(false, msg);
					}
				} else {
					++st.band;   // inside the tolerance band — either way legal
				}
			}

			// WCA = wall − bonded − saturated (exact set algebra on dumped
			// data; Ф5: saturation = at/above the band base, where the
			// weight pins at 1).
			std::vector<uint16_t> bonded;
			{
				const int n0 = lbnp_pack_size(p.pack0[r]);
				for (int i = 0; i < n0; ++i)
					bonded.push_back(static_cast<uint16_t>(own_win + lbnp_pack_delta(p.pack0[r], i)));
				if (n0 == 6) {
					const int n1 = lbnp_pack_size(p.pack1[r]);
					for (int i = 0; i < n1; ++i)
						bonded.push_back(static_cast<uint16_t>(own_win + lbnp_pack_delta(p.pack1[r], i)));
				}
				std::sort(bonded.begin(), bonded.end());
			}
			std::vector<uint16_t> expect_wca;
			for (uint16_t w : wall) {
				if (std::binary_search(bonded.begin(), bonded.end(), w)) continue;
				if (p.liq[own_win] >= BAND_BASE_REPLICA
					&& p.liq[w] >= BAND_BASE_REPLICA) continue;
				expect_wca.push_back(w);
			}
			if (expect_wca != wca) {
				std::snprintf(msg, sizeof(msg),
					"X: domain %zu site %d wca == wall - bonded - saturated (%zu vs %zu)",
					di, r, wca.size(), expect_wca.size());
				ok &= harness::check(false, msg);
			}
		}
	}
	ok &= harness::check(ok, "W/X/L: wall membership, wca algebra and liq plane hold");
	return ok;
}

bool files_equal(const std::string& a, const std::string& b)
{
	std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
	if (!fa || !fb) return false;
	std::vector<char> va((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
	std::vector<char> vb((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
	return !va.empty() && va == vb;
}

// ---- В5 two-branch liq gate (catalog v3 П1) --------------------------------
// (а) a bondable:false type (Inert = catalog type 7, the same Water atom)
//     bakes the SATURATING liq ≡ 255 — «forever liquid», E_buf never read;
// (б) the bondable lattice type bakes liq = 0 — its ABSOLUTE melt window
//     sits above this scene's reachable energy (energy off, e_int ≡ 0).
// Per window slot the expectation is a pure function of the molecule TYPE.

constexpr int INERT_TYPE = 7;   // substances.json 'Inert' (bondable:false)

bool check_liq_two_branch(const LbnpDump& prep, const LmolDump& mols, size_t& inert_slots)
{
	char msg[160];
	size_t checked = 0, mismatched = 0;
	inert_slots = 0;

	std::map<std::pair<int,int>, size_t> mol_by_offset;
	for (size_t i = 0; i < mols.domains.size(); ++i)
		mol_by_offset[{mols.domains[i].offset.x, mols.domains[i].offset.y}] = i;

	for (size_t di = 0; di < prep.domains.size(); ++di) {
		const LbnpDomain& p = prep.domains[di];
		for (int w = 0; w < p.n_win; ++w) {
			const LbnpRef ref = LbnpRef::decode(p.win_ref[w]);
			const char2 v = igw::directions::vec_from_idx(ref.dir);
			const auto it = mol_by_offset.find({p.offset.x + v.x, p.offset.y + v.y});
			if (it == mol_by_offset.end()) continue;
			const LmolDomain& src = mols.domains[it->second];
			if (ref.mol >= src.type.size()) continue;
			const bool inert = (src.type[ref.mol] == INERT_TYPE);
			const uint16_t expect = inert ? LIQ_FULL_REPLICA : 0;
			++checked;
			if (inert) ++inert_slots;
			if (p.liq[w] != expect) ++mismatched;
		}
	}
	std::snprintf(msg, sizeof(msg),
		"H: phase two-branch by type (%zu slots, %zu inert saturated, %zu mismatched)",
		checked, inert_slots, mismatched);
	return harness::check(checked > 0 && inert_slots > 0 && mismatched == 0, msg);
}

} // namespace bondstorage_test

int RunBondStorage()
{
	using namespace bondstorage_test;
	std::cout << "\n=== Bond storage lifecycle (bondstorage) ===" << std::endl;

	SECTION("A: birth (generation + first preps)");
	if (!harness::check(init_world(0.0f, SOLID_DENS),
		"world initialized (bonds enabled, rigid-translation transport world)")) {
		return harness::summary();
	}
	const int n0 = settle_fill("bond_settle.lmol");
	char msg[160];
	std::snprintf(msg, sizeof(msg), "fill settled (%d molecules)", n0);
	if (!harness::check(n0 > 0, msg)) { SimAPI_Shutdown(); return harness::summary(); }
	// A couple of extra updates so the catalog has been through full ring
	// cycles (both preps) after generation.
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	WorldState A;
	if (!harness::check(take_state("A", A), "state A dumped")) {
		SimAPI_Shutdown(); return harness::summary();
	}
	check_invariants(A, "A");
	const auto pairsA = collect_pairs(A);
	std::snprintf(msg, sizeof(msg), "bonds exist at birth (%zu half-records)", pairsA.size());
	harness::check(!pairsA.empty(), msg);
	check_pairs(pairsA, "A");
	std::cout << "  A: " << A.mols.total_molecules() << " molecules, "
	          << pairsA.size() << " half-records" << std::endl;
	// The birth thermal stat (kept from the 2026-08-01 investigation): this
	// fill stamps NO velocities — the lattice is born cold and still, which
	// is what makes section B the anti-pump tripwire below.
	{
		double kin = 0.0; long long n = 0; double esum = 0.0;
		for (const auto& dm : A.mols.domains) {
			for (size_t i = 0; i < dm.vel.size(); ++i) {
				kin += 0.5 * (dm.vel[i].x * dm.vel[i].x + dm.vel[i].y * dm.vel[i].y);
				++n;
			}
			for (size_t i = 0; i < dm.e_int.size(); ++i) esum += dm.e_int[i];
		}
		std::printf("  A: mean e_int %.4f raw, mean v^2/2 %.4f over %lld mols\n",
			(n > 0) ? esum / n : 0.0, (n > 0) ? kin / n : 0.0, n);
	}

	// О9 was LIFTED 2026-07-28 (the aperture refuses bonded molecules and a
	// jump carries the bond payload) — a bond world no longer rejects mech.
	// What this ONE-LAYER scene still asserts is the LAYER rule of mech v2
	// step 7: a two-payload body needs a second layer, and the reject names
	// the layer reason, not a bond one.
	{
		harness::check(SimAPI_AddMechBody(0.0, 0.0, 0.0f, 1 | 2,
			FILL_TYPE, FILL_TYPE, 0.0f) == 0,
			"one-layer: a two-payload mech body is rejected (bonds are no longer the reason)");
		char errbuf[256] = {};
		SimAPI_GetLastError(errbuf, sizeof(errbuf));
		harness::check(std::string(errbuf).find("layer") != std::string::npos,
			"the reject names the LAYER reason");
		SimAPI_ClearLastError();
	}

	SECTION("B: drift conservation");
	for (int i = 0; i < DRIFT_UPDATES; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	WorldState B;
	harness::check(take_state("B", B), "state B dumped");
	check_invariants(B, "B");
	const auto pairsB = collect_pairs(B);
	check_pairs(pairsB, "B");
	harness::check(B.mols.total_molecules() == A.mols.total_molecules(),
		"molecule total conserved through drift");
	{
		std::vector<PairKey> lost, gained;
		std::set_difference(pairsA.begin(), pairsA.end(), pairsB.begin(), pairsB.end(),
			std::back_inserter(lost));
		std::set_difference(pairsB.begin(), pairsB.end(), pairsA.begin(), pairsA.end(),
			std::back_inserter(gained));
		std::printf("  B: pairs A %zu -> B %zu (lost %zu, gained %zu)\n",
			pairsA.size(), pairsB.size(), lost.size(), gained.size());
	}
	harness::check(pairsB == pairsA,
		"bond pair multiset EXACTLY conserved through drift");
	{
		const double meanB = mean_e_int(B.mols);
		double kin = 0.0; long long n = 0;
		for (const auto& dm : B.mols.domains) {
			for (size_t i = 0; i < dm.vel.size(); ++i) {
				kin += 0.5 * (dm.vel[i].x * dm.vel[i].x
				            + dm.vel[i].y * dm.vel[i].y);
				++n;
			}
		}
		std::printf("  B: mean e_int %.4f raw, mean v^2/2 %.4f over %lld mols\n",
			meanB, (n > 0) ? kin / n : 0.0, n);
		// GATE FLIPPED 2026-08-01 (the drift-pump necropsy): this lattice is
		// born COLD and STILL (the fill stamps no velocities; migration is 0
		// — see section C), so the old «buffers charged => exchange live»
		// gate was fed EXCLUSIVELY by the quantized-staging self-pump the
		// float2 fix removed. The honest invariant of a still cold lattice
		// is the OPPOSITE: it must bank (almost) NOTHING — this is now the
		// ANTI-PUMP tripwire. Exchange-live coverage belongs to the scenes
		// with real heat (bondformation, bondheat). The plank 100 raw
		// (< 1 e_buf unit/molecule over 300 updates) allows the residual
		// float-ulp ring; the old pump banked orders more.
		std::snprintf(msg, sizeof(msg),
			"B: still cold lattice banks ~nothing (mean e_int %.2f raw < 100 — "
			"the drift-pump anti-regression tripwire)", meanB);
		harness::check(meanB < 100.0, msg);
	}

	SECTION("C: cross-domain migration — REPORTED, NOT GATED (see the header)");
	{
		const auto locA = tag_locations(A);
		const auto locB = tag_locations(B);
		size_t moved = 0;
		for (const auto& kv : locB) {
			auto it = locA.find(kv.first);
			if (it != locA.end() &&
				(it->second.x != kv.second.x || it->second.y != kv.second.y)) ++moved;
		}
		// NO CHECK HERE, DELIBERATELY. A fill-strategy world cannot hold a
		// bounded body: the medium reaches the pinned frozen skin, so any bulk
		// motion shears against it and the 2.5σ cut fires — motion and exact
		// conservation are mutually exclusive here (header). Demanding
		// «moved > 0» on this world would only be satisfiable by tuning a drift
		// constant to the largest displacement that has not yet reached the cut
		// — a gate that flips with the update count, not with the physics.
		// Transport of bonds THROUGH motion is covered by the future
		// condensed-body scene (spawn a gas, condense it with the thermostat,
		// let gravity carry the solid across domain boundaries).
		std::cout << "  migration (observation only): " << moved
			<< " molecules changed domain; motion-transport NOT covered by this scene"
			<< std::endl;
	}

	SECTION("D: paging round-trip");
	SimAPI_UpdateCamera(3000.0, 3000.0, VIEW, VIEW);
	for (int i = 0; i < 5; ++i) SimAPI_Update();
	SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
	{
		// Settle the return rebuild (same poll as the fill).
		const int nD = settle_fill("bond_settle_d.lmol");
		std::snprintf(msg, sizeof(msg), "world returned from paging (%d molecules)", nD);
		harness::check(nD == static_cast<int>(A.mols.total_molecules()), msg);
	}
	WorldState D;
	harness::check(take_state("D", D), "state D dumped");
	check_invariants(D, "D");
	harness::check(collect_pairs(D) == pairsA,
		"bond pair multiset survives the page round-trip");

	SECTION("G: resolve cross-check (packs vs CPU expectation)");
	{
		const std::string ppath = harness::out_path("bond_G.lbnp");
		const std::string bpath = harness::out_path("bond_G.lbnd");
		const std::string gmpath = harness::out_path("bond_G.lmol");
		LbnpDump prep; LbndDump bonds; LmolDump gmols;
		if (harness::check(SimAPI_DebugDumpBondPrep(ppath.c_str(), 0) != 0, "LBNP dump accepted")
			&& harness::check(SimAPI_DebugDumpBonds(bpath.c_str(), 0) != 0, "LBND dump (G) accepted")
			&& harness::check(SimAPI_DebugDumpMolecules(gmpath.c_str(), 0) != 0, "LMOL dump (G) accepted")
			&& harness::check(load_lbnp_dump(ppath.c_str(), prep), "LBNP loads")
			&& harness::check(load_lbnd_dump(bpath.c_str(), bonds), "LBND (G) loads")
			&& harness::check(load_lmol_dump(gmpath.c_str(), gmols), "LMOL (G) loads")) {
			LbnpCheckStats st;
			check_resolve(prep, bonds, st);
			std::snprintf(msg, sizeof(msg),
				"resolve produced live packs (%zu resolved partners)", st.resolved);
			harness::check(st.resolved > 0, msg);
			std::cout << "  G: " << st.sites << " own sites, " << st.resolved
			          << " resolved partners, " << st.missed
			          << " misses (out-of-window / unencodable)" << std::endl;

			// §A7: Wall/WCA/liq cross-checks from LMOL + the v2 sections.
			ListsCheckStats ls;
			check_lists(prep, gmols, ls);
			std::snprintf(msg, sizeof(msg),
				"wall list is populated (%zu pairs, %zu band)", ls.wall_pairs, ls.band);
			harness::check(ls.wall_pairs > 0, msg);
			std::cout << "  G2: " << ls.sites << " sites, " << ls.wall_pairs
			          << " wall pairs, " << ls.wca_pairs << " wca pairs, "
			          << ls.band << " in the tolerance band" << std::endl;
		}
	}

	SECTION("E: save/load round-trip");
	const std::string saveDir = harness::out_path("bond_save");
	if (harness::check(SimAPI_Save(saveDir.c_str()) != 0, "save accepted")) {
		while (SimAPI_SaveInProgress()) {
			std::this_thread::sleep_for(std::chrono::milliseconds(50));
		}
		SimAPI_Shutdown();
		if (harness::check(SimAPI_Load(saveDir.c_str()) != 0, "load succeeded")) {
			const int nE = settle_fill("bond_settle_e.lmol");
			std::snprintf(msg, sizeof(msg), "loaded world settled (%d molecules)", nE);
			harness::check(nE == static_cast<int>(A.mols.total_molecules()), msg);
			WorldState E;
			harness::check(take_state("E", E), "state E dumped");
			check_invariants(E, "E");
			harness::check(collect_pairs(E) == pairsA,
				"bond pair multiset survives save/load");
		}
	}
	SimAPI_Shutdown();

	SECTION("F: determinism x2 (bond bytes in the D1 scope)");
	{
		std::string b1, b2, m1, m2, p1, p2;
		for (int run = 1; run <= 2; ++run) {
			if (!harness::check(init_world(0.0f, SOLID_DENS),
				"determinism run initialized")) break;
			const int n = settle_fill("bond_settle_f.lmol");
			harness::check(n == static_cast<int>(A.mols.total_molecules()),
				"determinism run settled at the same count");
			for (int i = 0; i < 50; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string bp = harness::out_path(std::string("bond_det_r") + std::to_string(run) + ".lbnd");
			const std::string mp = harness::out_path(std::string("bond_det_r") + std::to_string(run) + ".lmol");
			const std::string pp = harness::out_path(std::string("bond_det_r") + std::to_string(run) + ".lbnp");
			harness::check(SimAPI_DebugDumpBonds(bp.c_str(), 0) != 0, "determinism bond dump");
			harness::check(SimAPI_DebugDumpMolecules(mp.c_str(), 0) != 0, "determinism molecule dump");
			harness::check(SimAPI_DebugDumpBondPrep(pp.c_str(), 0) != 0, "determinism resolve dump");
			if (run == 1) { b1 = bp; m1 = mp; p1 = pp; } else { b2 = bp; m2 = mp; p2 = pp; }
			SimAPI_Shutdown();
		}
		harness::check(files_equal(m1, m2), "molecule dumps byte-identical (bonds enabled)");
		harness::check(files_equal(b1, b2), "bond dumps byte-identical");
		harness::check(files_equal(p1, p2), "resolve dumps byte-identical (dict + packs D1-clean)");
	}

	SECTION("H: catalog v3 two-branch liq (bondable window vs bondable:false)");
	{
		// The COLD world (В5(б) arithmetic): at tF 1.5 the equilibrium buffer
		// sits far below the melt window — branch (б) liq ≡ 0 holds honestly,
		// while the spawned Inert sort proves branch (а) liq ≡ 255.
		if (harness::check(init_world(COLD_TEMP), "H world initialized (cold)")) {
			const int nH = settle_fill("bond_settle_h.lmol");
			std::snprintf(msg, sizeof(msg), "H world settled (%d molecules)", nH);
			harness::check(nH > 0, msg);

			// Spawn inert singles into the active area (off-grid coordinates —
			// the intro-λ ramp absorbs any close contact with the lattice).
			constexpr int K = 8;
			SpawnMoleculeRequest reqs[K] = {};
			SpawnResult res[K] = {};
			for (int k = 0; k < K; ++k) {
				reqs[k].moleculeTypeId = INERT_TYPE;
				reqs[k].worldX = -70.37 + 20.0 * k;
				reqs[k].worldY = 40.37;
			}
			const int spawned = SimAPI_SpawnMolecules(reqs, K, res, 0);
			std::snprintf(msg, sizeof(msg), "H: inert spawn accepted (%d of %d)", spawned, K);
			harness::check(spawned == K, msg);
			// Let the exchange approach its (sub-window) equilibrium so the
			// В5(б) probe below is a statement about the LIVE ledger, not a
			// zero one; 30 updates also flush the spawn edit.
			for (int i = 0; i < 30; ++i) SimAPI_Update();
			cudaDeviceSynchronize();

			const std::string ppath = harness::out_path("bond_H.lbnp");
			const std::string hmpath = harness::out_path("bond_H.lmol");
			LbnpDump prep; LmolDump hmols;
			if (harness::check(SimAPI_DebugDumpBondPrep(ppath.c_str(), 0) != 0, "H LBNP dump accepted")
				&& harness::check(SimAPI_DebugDumpMolecules(hmpath.c_str(), 0) != 0, "H LMOL dump accepted")
				&& harness::check(load_lbnp_dump(ppath.c_str(), prep), "H LBNP loads")
				&& harness::check(load_lmol_dump(hmpath.c_str(), hmols), "H LMOL loads")) {
				size_t inert_slots = 0;
				check_liq_two_branch(prep, hmols, inert_slots);
				std::cout << "  H: " << inert_slots
				          << " inert window replicas baked at LIQ_FULL" << std::endl;
				const double meanH = mean_e_int(hmols);
				std::snprintf(msg, sizeof(msg),
					"H: cold-world mean e_int %.0f raw in (0, E_lo/2) — the B5(b) "
					"window arithmetic on a LIVE ledger", meanH);
				harness::check(meanH > 0.0 && meanH < MELT_E_LO_RAW / 2.0, msg);
			}
		}
		SimAPI_Shutdown();
	}

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
