// ============================================================================
// bondseam_test.cu — a bond ASTRIDE a domain seam with ONE side away.
//
// The uncovered case (bondstorage D pages the WHOLE world out and back, and
// the bond lattice filler only bonds inside its own domain): a bond whose two
// half-records live in two neighbouring domains A | B, ONE of them leaves the
// active set, the other keeps simulating, then the first one returns.
// The contract under test is «dictionary MISS = SLEEP, never rupture»
// (3_bond_resolve_fused_operation.cuh / 2_bond_mutual_prune_operation.cuh):
// the stayer's half-record must stay byte-untouched while the partner is
// away, emit nothing, and be a live bond again after the return.
//
// World: EMPTY worldgen (no background gas — the patch is the only matter,
// born with zero velocity at the lattice minimum: a cold still body), bonds
// ON, formation OFF (a lost record can never be re-formed — whatever is lost
// stays lost and is seen), energy ON (the bond.enabled init gate).
// Body: an 8x6 auto-bonded hex patch of the shipped Water (type 3) centred on
// the x = 0 seam at y = 37.5, i.e. 24 molecules in A = (-1, 0) and 24 in
// B = (0, 0); the seam runs a quarter spacing away from the nearest column.
// x = 0 is also a 16-domain storage REGION boundary, so A and B sit in two
// different spatial pages — the only geometry where one side can really be
// evicted to disk while the other stays (legs D/E).
//
// Legs (each: unload one side -> AWAY_UPDATES updates -> S1 -> return ->
// AWAY_UPDATES updates -> S2; every state is compared against the ONE S0):
//  B) camera shift west : active columns -5..-1, B out, A = frozen-skin edge;
//  C) camera shift east : active columns  0..4,  A out (mirror);
//     NOTE: in B/C the away side only leaves the ACTIVE set — its page stays
//     resident in VRAM (prefetch ring + page-granular eviction).
//  D) A pinned constant-active, camera to THREE far stations in a row, so
//     that B's page really leaves VRAM (SpatialPageManager's schedule: a
//     rebuild never collects the pages of the rect it is leaving, so hop 1
//     collects nothing; hop 2 collects B's region and its save starts; hop 3
//     closes that batch — save joined, page object FREED). Only then is the
//     return a disk restore; with fewer hops the return takes the
//     «reclaimed just-evicted page» shortcut and the bytes never leave VRAM
//     (measured on the first version of this leg: two hops -> reclaimed);
//  E) the mirror of D (B pinned, A's page evicted).
//
// NOT covered here, said out loud: thermal motion across the seam (the body
// is cold and still by design), a horizontal / corner seam, multi-site
// molecules, save/load with one side away. The disk legs gate on the away
// region's .spp file being written during the leg — a NECESSARY condition
// only. That the return actually read the file has no API witness; the
// witness is simulation.log (no «reclaimed just-evicted page for region»
// line for the away region on the return), read by hand, not by this test.
// ============================================================================

#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <iterator>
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
#include "scenarios/bondseam_test.h"

using namespace particle_craft::core::shared;

namespace bondseam_test {

constexpr int    PATCH_TYPE = 3;          // Water: single-site, bondable
constexpr double TYPE_SIGMA = 3.166;      // substances.json
constexpr double PATCH_D    = 1.1224620483 * TYPE_SIGMA;   // 2^(1/6) * sigma — the LJ minimum
constexpr double ROW_H      = 0.8660254037844386;
constexpr int    PATCH_COLS = 8;
constexpr int    PATCH_ROWS = 6;
constexpr double PATCH_CY   = 37.5;       // mid-height of domain row 0

constexpr double EDGE = 75.0;             // domain edge
constexpr double VIEW = 300.0;            // 5x5 active domains per camera
constexpr int    HOME_DOMAINS = 25;
constexpr int    REGION_SIZE_REPLICA = 16;   // mirrors igw::config::REGION_SIZE

// The seam under test: x = 0, between A = (-1, 0) and B = (0, 0).
const int2 DOM_A = { -1, 0 };
const int2 DOM_B = {  0, 0 };

// Camera stations (viewport VIEW x VIEW; active rect = covered domains).
constexpr double CAM_Y      = 0.0;        // rows -2..2 at every near station
constexpr double CAM_HOME_X = 0.0;        // columns -2..2: A and B interior
constexpr double CAM_WEST_X = -187.5;     // columns -5..-1: B out, A on the edge
constexpr double CAM_EAST_X = 187.5;      // columns  0..4:  A out, B on the edge
constexpr double CAM_FAR1   = 3000.0;     // domains 38..42 (region 2)
constexpr double CAM_FAR2   = 6000.0;     // domains 78..82 (regions 4 and 5)
constexpr double CAM_FAR3   = 9000.0;     // domains 118..122 (region 7)

constexpr int RELAX_UPDATES = 20;         // after birth, before S0
constexpr int AWAY_UPDATES  = 8;          // while one side is away / after return

enum class Unload { CameraShift, PinAndEvict };

// {own tag, own ord, partner tag, partner ord}. Canonical form (PairKey):
// swapped so the smaller (tag, ord) endpoint goes first — both halves of one
// bond give the SAME key. Directed form (HalfRec): exactly as stored.
using PairKey = std::array<uint32_t, 4>;
using HalfRec = std::array<uint32_t, 4>;
using TagHome = std::map<uint32_t, int2>;
using LivePair = std::array<uint32_t, 2>;   // {own tag, partner tag} out of a pack

// One catalog row, verbatim (count + the full slot planes, zero tail included).
struct RowBytes {
	uint8_t count = 0;
	std::array<uint32_t, LBND_ROW_SLOTS> tag{};
	std::array<uint8_t, LBND_ROW_SLOTS>  ord{};
	bool operator==(const RowBytes& o) const {
		return count == o.count && tag == o.tag && ord == o.ord;
	}
};
using RowsByTag = std::map<uint32_t, std::vector<RowBytes>>;   // own tag -> its site rows

struct WorldState {
	LbndDump bonds;
	LmolDump mols;
};

struct ActiveProbe {
	size_t domains = 0;
	size_t molecules = 0;
	int x0 = 0, x1 = 0, y0 = 0, y1 = 0;   // bounding box of the active offsets
};

static bool same(const int2 a, const int2 b) { return a.x == b.x && a.y == b.y; }

static bool init_world()
{
	char err[512] = {};
	if (!load_substances_file("substances.json")) {
		SimAPI_GetLastError(err, sizeof(err));
		std::printf("  [diag] SetSubstances failed: %s\n", err);
		return false;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity        = 0.0f;
	phys.bond.enabled   = 1;
	phys.bond.formation = 0;   // birth bonds only — a lost record cannot come back
	phys.energy.enabled      = 1;   // bond.enabled requires energy.enabled
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (SimAPI_Initialize(s) != 0) return true;
	SimAPI_GetLastError(err, sizeof(err));
	std::printf("  [diag] Initialize failed: %s\n", err);
	return false;
}

// The patch: offset-row triangular lattice. Columns sit on odd multiples of
// d/4 around the seam, so no molecule is closer than d/4 (~0.89 A) to x = 0
// and each row has PATCH_COLS/2 molecules on either side.
static std::vector<SpawnMoleculeRequest> patch_requests()
{
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(static_cast<size_t>(PATCH_COLS) * PATCH_ROWS);
	for (int j = 0; j < PATCH_ROWS; ++j) {
		for (int i = 0; i < PATCH_COLS; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = PATCH_TYPE;
			r.worldX = PATCH_D * (i - 0.5 * PATCH_COLS + 0.25 + 0.5 * (j & 1));
			r.worldY = PATCH_CY + PATCH_D * ROW_H * (j - 0.5 * (PATCH_ROWS - 1));
			reqs.push_back(r);
		}
	}
	return reqs;
}

// Host mirror of the library's auto-bond sweep (the formation window
// sigma < r <= sqrt(2) * sigma), split into all edges / seam-crossing edges.
static void expected_edges(const std::vector<SpawnMoleculeRequest>& reqs, int& all, int& cross)
{
	const double s2 = TYPE_SIGMA * TYPE_SIGMA;
	all = cross = 0;
	for (size_t a = 0; a < reqs.size(); ++a) {
		for (size_t b = a + 1; b < reqs.size(); ++b) {
			const double dx = reqs[a].worldX - reqs[b].worldX;
			const double dy = reqs[a].worldY - reqs[b].worldY;
			const double r2 = dx * dx + dy * dy;
			if (r2 > s2 && r2 <= 2.0 * s2) {
				++all;
				if ((reqs[a].worldX < 0.0) != (reqs[b].worldX < 0.0)) ++cross;
			}
		}
	}
}

// Move the camera and wait for the rebuild WITHOUT ticking (the F13-R9 rule:
// the paused owner loop applies rebuilds by itself). Readiness is a NEUTRAL
// signal — `marker` (a domain only the target rect holds) is active, the set
// has `want_domains` domains, the molecule total repeats — so «A is in, B is
// out» stays a real check for the caller instead of the wait condition.
static bool settle_camera(double cam_x, double cam_y, int2 marker, size_t want_domains,
                          ActiveProbe& out)
{
	const std::string path = harness::out_path("bondseam_poll.lmol");
	long long prev = -1;
	int stable = 0;
	for (int round = 0; round < 200; ++round) {
		SimAPI_UpdateCamera(cam_x, cam_y, VIEW, VIEW);
		cudaDeviceSynchronize();
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(path.c_str(), 0) && load_lmol_dump(path.c_str(), d)) {
			bool has_marker = false;
			out = ActiveProbe{};
			out.domains = d.domains.size();
			out.molecules = d.total_molecules();
			out.x0 = out.y0 = INT_MAX;
			out.x1 = out.y1 = INT_MIN;
			for (const LmolDomain& dom : d.domains) {
				has_marker |= same(dom.offset, marker);
				out.x0 = std::min(out.x0, dom.offset.x); out.x1 = std::max(out.x1, dom.offset.x);
				out.y0 = std::min(out.y0, dom.offset.y); out.y1 = std::max(out.y1, dom.offset.y);
			}
			const bool shaped = has_marker && d.domains.size() == want_domains;
			const long long n = static_cast<long long>(d.total_molecules());
			stable = (shaped && n == prev) ? stable + 1 : 0;
			prev = shaped ? n : -1;
			if (stable >= 2) return true;
		}
		std::this_thread::sleep_for(std::chrono::milliseconds(50));
	}
	std::printf("  [diag] settle_camera(%.1f, %.1f): last seen %zu domains, x %d..%d, y %d..%d, "
		"%zu molecules (wanted %zu domains incl. (%d, %d))\n", cam_x, cam_y,
		out.domains, out.x0, out.x1, out.y0, out.y1, out.molecules,
		want_domains, marker.x, marker.y);
	return false;
}

static bool take_state(const std::string& tag, WorldState& out)
{
	const std::string bpath = harness::out_path("bondseam_" + tag + ".lbnd");
	const std::string mpath = harness::out_path("bondseam_" + tag + ".lmol");
	if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0)) return false;
	if (!SimAPI_DebugDumpMolecules(mpath.c_str(), 0)) return false;
	return load_lbnd_dump(bpath.c_str(), out.bonds) && load_lmol_dump(mpath.c_str(), out.mols);
}

static const LbndDomain* find_domain(const LbndDump& b, int2 offset)
{
	for (const LbndDomain& d : b.domains) if (same(d.offset, offset)) return &d;
	return nullptr;
}

static bool mols_have_domain(const LmolDump& m, int2 offset)
{
	for (const LmolDomain& d : m.domains) if (same(d.offset, offset)) return true;
	return false;
}

static void print_active(const char* label, const WorldState& w)
{
	int x0 = INT_MAX, x1 = INT_MIN, y0 = INT_MAX, y1 = INT_MIN;
	for (const LbndDomain& d : w.bonds.domains) {
		x0 = std::min(x0, d.offset.x); x1 = std::max(x1, d.offset.x);
		y0 = std::min(y0, d.offset.y); y1 = std::max(y1, d.offset.y);
	}
	std::printf("  %s: active set = %zu domains, offsets x %d..%d, y %d..%d; A(-1,0) %s, B(0,0) %s; "
		"%zu molecules\n", label, w.bonds.domains.size(), x0, x1, y0, y1,
		find_domain(w.bonds, DOM_A) ? "ACTIVE" : "absent",
		find_domain(w.bonds, DOM_B) ? "ACTIVE" : "absent",
		w.bonds.total_molecules());
}

// ---- invariants of one dump (copied from bondstorage_test.cu) ---------------

static bool check_invariants(const WorldState& w, const char* label)
{
	char msg[200];
	bool ok = true;
	size_t tagged = 0;
	std::map<uint32_t, int> tag_seen;   // global tag -> occurrences

	std::snprintf(msg, sizeof(msg), "%s: LBND/LMOL domain counts match", label);
	ok &= harness::check(w.bonds.domains.size() == w.mols.domains.size(), msg);
	if (w.bonds.domains.size() != w.mols.domains.size()) return false;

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

// ---- canonical pair multiset (copied from bondstorage_test.cu) --------------

static std::vector<PairKey> collect_pairs(const WorldState& w)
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

// Every canonical key must appear exactly twice (one half per endpoint).
static size_t unpaired_groups(const std::vector<PairKey>& keys)
{
	size_t bad = 0;
	for (size_t i = 0; i < keys.size(); ) {
		size_t j = i;
		while (j < keys.size() && keys[j] == keys[i]) ++j;
		if (j - i != 2) ++bad;
		i = j;
	}
	return bad;
}

static TagHome tag_locations(const WorldState& w)
{
	TagHome loc;
	for (const LbndDomain& d : w.bonds.domains)
		for (uint32_t i = 0; i < d.mol_count; ++i)
			loc[d.bond_tag[i]] = d.offset;
	return loc;
}

// ---- seam census ------------------------------------------------------------

// The half-records STORED in `dom` whose partner's S0 home is `other`,
// directed and sorted. The partner's home comes from S0 on purpose: while the
// partner's domain is away its tag is in no dump — which is the whole point.
static std::vector<HalfRec> seam_halves(const WorldState& w, int2 dom, int2 other,
                                        const TagHome& home0)
{
	std::vector<HalfRec> out;
	const LbndDomain* d = find_domain(w.bonds, dom);
	if (d == nullptr) return out;
	for (uint32_t r = 0; r < d->total_rows; ++r) {
		const LbndPair ref = d->site_to_mol[r];
		const uint8_t cnt = d->partner_count[r];
		for (int s = 0; s < cnt && s < LBND_ROW_SLOTS; ++s) {
			const uint32_t pt = d->partner_tag[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
			const uint32_t po = d->partner_ord[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
			const auto it = home0.find(pt);
			if (it != home0.end() && same(it->second, other))
				out.push_back({ d->bond_tag[ref.a], ref.b, pt, po });
		}
	}
	std::sort(out.begin(), out.end());
	return out;
}

// The same records seen from the partner's side (sorted).
static std::vector<HalfRec> mirrored(const std::vector<HalfRec>& v)
{
	std::vector<HalfRec> out;
	out.reserve(v.size());
	for (const HalfRec& h : v) out.push_back({ h[2], h[3], h[0], h[1] });
	std::sort(out.begin(), out.end());
	return out;
}

// Every catalog row of `dom`, verbatim, keyed by the owning molecule's tag
// (slot order inside a domain is free to change; the row bytes are not).
static bool rows_of(const WorldState& w, int2 dom, RowsByTag& out)
{
	out.clear();
	const LbndDomain* d = find_domain(w.bonds, dom);
	if (d == nullptr) return false;
	for (uint32_t i = 0; i < d->mol_count; ++i) {
		const LbndPair span = d->mol_to_sites[i];
		std::vector<RowBytes> rows;
		for (uint16_t k = 0; k < span.b; ++k) {
			const uint32_t r = static_cast<uint32_t>(span.a) + k;
			if (r >= d->total_rows) return false;
			RowBytes rb;
			rb.count = d->partner_count[r];
			for (int s = 0; s < LBND_ROW_SLOTS; ++s) {
				rb.tag[s] = d->partner_tag[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
				rb.ord[s] = d->partner_ord[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
			}
			rows.push_back(rb);
		}
		out[d->bond_tag[i]] = std::move(rows);
	}
	return true;
}

static bool same_tags(const RowsByTag& a, const RowsByTag& b)
{
	if (a.size() != b.size()) return false;
	auto ia = a.begin(), ib = b.begin();
	for (; ia != a.end(); ++ia, ++ib) if (ia->first != ib->first) return false;
	return true;
}

// ---- liveness (LBNP packs) --------------------------------------------------
//
// Re-run the resolve (the dump's own canonical half-stage, non-mutating) and
// decode the bond packs back into tags, the way bondstorage G does: own site
// -> (dir, mol) -> home LBND tag; pack delta -> window site -> (dir, mol) ->
// its home LBND tag. Collected: every directed pack partner across the A | B
// seam. A record that is LIVE (resolved, carries force) shows up here; a
// SLEEPING one does not.

struct LiveSeam {
	std::vector<LivePair> across;   // {own tag, partner tag}, sorted
	size_t resolved = 0;            // all pack partners (in-domain ones included)
	size_t bad_refs = 0;            // pack/own refs that decode to nothing
};

static bool dump_live_seam(const std::string& tag, const TagHome& home0, LiveSeam& out)
{
	const std::string ppath = harness::out_path("bondseam_" + tag + ".lbnp");
	const std::string bpath = harness::out_path("bondseam_" + tag + "_p.lbnd");
	LbnpDump prep;
	LbndDump bonds;
	// LBNP first: it re-runs the canonical prep, the LBND taken right after
	// is index-aligned with it.
	if (!SimAPI_DebugDumpBondPrep(ppath.c_str(), 0)) return false;
	if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0)) return false;
	if (!load_lbnp_dump(ppath.c_str(), prep) || !load_lbnd_dump(bpath.c_str(), bonds)) return false;
	if (prep.domains.size() != bonds.domains.size()) return false;

	out = LiveSeam{};
	auto neighbor_of = [&](const int2 base, uint8_t dir) -> const LbndDomain* {
		const char2 v = igw::directions::vec_from_idx(dir);
		return find_domain(bonds, make_int2(base.x + v.x, base.y + v.y));
	};
	auto across_seam = [&](uint32_t own, uint32_t partner) {
		const auto io = home0.find(own), ip = home0.find(partner);
		if (io == home0.end() || ip == home0.end()) return false;
		return (same(io->second, DOM_A) && same(ip->second, DOM_B))
		    || (same(io->second, DOM_B) && same(ip->second, DOM_A));
	};

	for (const LbnpDomain& p : prep.domains) {
		if (p.mol_count == 0) continue;
		for (int r = 0; r < p.n_dom; ++r) {
			const uint16_t own_win = p.to_win[r];
			const LbnpRef own = LbnpRef::decode(p.to_molecule[r]);
			const LbndDomain* home = neighbor_of(p.offset, own.dir);
			if (home == nullptr || own.mol >= home->mol_count) { ++out.bad_refs; continue; }
			const uint32_t own_tag = home->bond_tag[own.mol];

			std::vector<int> wins;
			const int n0 = lbnp_pack_size(p.pack0[r]);
			for (int i = 0; i < n0; ++i) wins.push_back(own_win + lbnp_pack_delta(p.pack0[r], i));
			if (n0 == 6) {
				const int n1 = lbnp_pack_size(p.pack1[r]);
				for (int i = 0; i < n1; ++i) wins.push_back(own_win + lbnp_pack_delta(p.pack1[r], i));
			}
			for (int w : wins) {
				if (w < 0 || w >= p.n_win) { ++out.bad_refs; continue; }
				const LbnpRef ref = LbnpRef::decode(p.win_ref[w]);
				const LbndDomain* ph = neighbor_of(p.offset, ref.dir);
				if (ph == nullptr || ref.mol >= ph->mol_count) { ++out.bad_refs; continue; }
				++out.resolved;
				const uint32_t partner_tag = ph->bond_tag[ref.mol];
				if (across_seam(own_tag, partner_tag)) out.across.push_back({ own_tag, partner_tag });
			}
		}
	}
	std::sort(out.across.begin(), out.across.end());
	return true;
}

// The directed {own, partner} tag pairs the catalog holds across the seam.
static std::vector<LivePair> catalog_across(const std::vector<HalfRec>& a_to_b,
                                            const std::vector<HalfRec>& b_to_a)
{
	std::vector<LivePair> out;
	for (const HalfRec& h : a_to_b) out.push_back({ h[0], h[2] });
	for (const HalfRec& h : b_to_a) out.push_back({ h[0], h[2] });
	std::sort(out.begin(), out.end());
	return out;
}

// ---- the disk witness -------------------------------------------------------

static int floor_div(int a, int b) { return (a >= 0) ? a / b : -((-a + b - 1) / b); }

// The page file of the storage region holding `dom` (the library's documented
// layout: <cwd>/cache/world_<N>/r_<x>_<y>.spp — page_io.h).
static std::filesystem::path page_file(int2 dom)
{
	const int rx = floor_div(dom.x, REGION_SIZE_REPLICA);
	const int ry = floor_div(dom.y, REGION_SIZE_REPLICA);
	return std::filesystem::current_path() / "cache" / "world_0"
		/ ("r_" + std::to_string(rx) + "_" + std::to_string(ry) + ".spp");
}

// ---- the S0 baseline --------------------------------------------------------

struct Baseline {
	WorldState s0;
	std::vector<PairKey> pairs;        // canonical multiset (each bond twice)
	TagHome home;                      // tag -> S0 domain
	RowsByTag rows_a, rows_b;          // verbatim rows per side
	std::vector<HalfRec> a_to_b;       // halves stored in A pointing into B
	std::vector<HalfRec> b_to_a;       // halves stored in B pointing into A
	std::vector<LivePair> live;        // live pack partners across the seam
};

// One leg: unload `away`, keep `stay` simulating, look (S1), bring it back,
// look again (S2). Returns false only when the leg cannot go on (the active
// set never took the expected shape / a dump failed) — every finding in
// between is a recorded check, not an abort.
static bool run_leg(const char* id, bool stay_is_a, Unload mode, const Baseline& base)
{
	char msg[256];
	const int2 stay = stay_is_a ? DOM_A : DOM_B;
	const int2 away = stay_is_a ? DOM_B : DOM_A;
	const char* stay_name = stay_is_a ? "A" : "B";
	const char* away_name = stay_is_a ? "B" : "A";
	const RowsByTag& stay_rows0 = stay_is_a ? base.rows_a : base.rows_b;
	const std::vector<HalfRec>& stay_halves0 = stay_is_a ? base.a_to_b : base.b_to_a;
	const size_t cross0 = base.a_to_b.size();
	ActiveProbe probe;

	// ---- unload ONE side ----------------------------------------------------
	const auto t_unload = std::filesystem::file_time_type::clock::now();
	bool shaped = false;
	if (mode == Unload::CameraShift) {
		// The far edge column of the shifted rect is the neutral marker.
		shaped = settle_camera(stay_is_a ? CAM_WEST_X : CAM_EAST_X, CAM_Y,
			make_int2(stay_is_a ? -5 : 4, 0), HOME_DOMAINS, probe);
	} else {
		const int pinned = SimAPI_SetDomainsConstantActive(
			stay.x * EDGE + 0.5, stay.y * EDGE + 0.5,
			(stay.x + 1) * EDGE - 0.5, (stay.y + 1) * EDGE - 0.5);
		std::snprintf(msg, sizeof(msg), "%s: %s pinned constant-active (%d domain marked)",
			id, stay_name, pinned);
		harness::check(pinned == 1, msg);
		// Three far stations in a row (the header's schedule): hop 2 collects
		// the away side's page and starts its save, hop 3 joins the save and
		// frees the page object — the return below is a disk restore.
		shaped = settle_camera(CAM_FAR1, CAM_FAR1, make_int2(40, 40), HOME_DOMAINS + 1, probe)
		      && settle_camera(CAM_FAR2, CAM_FAR2, make_int2(80, 80), HOME_DOMAINS + 1, probe)
		      && settle_camera(CAM_FAR3, CAM_FAR3, make_int2(120, 120), HOME_DOMAINS + 1, probe);
	}
	std::snprintf(msg, sizeof(msg), "%s: the active set took the away shape", id);
	if (!harness::check(shaped, msg)) return false;

	for (int i = 0; i < AWAY_UPDATES; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	// ---- S1: one side away --------------------------------------------------
	WorldState s1;
	std::snprintf(msg, sizeof(msg), "%s: state S1 dumped (after %d updates away)", id, AWAY_UPDATES);
	if (!harness::check(take_state(std::string(id) + "1", s1), msg)) return false;
	print_active((std::string(id) + " S1").c_str(), s1);

	std::snprintf(msg, sizeof(msg), "%s S1: %s is in the active set", id, stay_name);
	harness::check(find_domain(s1.bonds, stay) != nullptr && mols_have_domain(s1.mols, stay), msg);
	std::snprintf(msg, sizeof(msg), "%s S1: %s is NOT in the active set (exactly one side is away)",
		id, away_name);
	harness::check(find_domain(s1.bonds, away) == nullptr && !mols_have_domain(s1.mols, away), msg);
	check_invariants(s1, (std::string(id) + " S1").c_str());

	RowsByTag stay_rows1;
	rows_of(s1, stay, stay_rows1);
	std::snprintf(msg, sizeof(msg), "%s S1: %s holds its S0 molecules (%zu tags, S0 %zu)",
		id, stay_name, stay_rows1.size(), stay_rows0.size());
	harness::check(same_tags(stay_rows1, stay_rows0), msg);
	std::snprintf(msg, sizeof(msg), "%s S1: nothing else is in the active set (%zu molecules, %s has %zu)",
		id, s1.bonds.total_molecules(), stay_name, stay_rows0.size());
	harness::check(s1.bonds.total_molecules() == stay_rows0.size(), msg);

	// The half-records pointing at the absent partners: all there, verbatim.
	const std::vector<HalfRec> stay_halves1 = seam_halves(s1, stay, away, base.home);
	{
		std::vector<HalfRec> lost, gained;
		std::set_difference(stay_halves0.begin(), stay_halves0.end(),
			stay_halves1.begin(), stay_halves1.end(), std::back_inserter(lost));
		std::set_difference(stay_halves1.begin(), stay_halves1.end(),
			stay_halves0.begin(), stay_halves0.end(), std::back_inserter(gained));
		std::snprintf(msg, sizeof(msg),
			"%s S1: %s keeps every half-record into absent %s (%zu, S0 %zu; lost %zu, gained %zu)",
			id, stay_name, away_name, stay_halves1.size(), stay_halves0.size(),
			lost.size(), gained.size());
		harness::check(!stay_halves0.empty() && stay_halves1 == stay_halves0, msg);
	}
	{
		size_t differing = 0, rows = 0;
		for (const auto& kv : stay_rows0) {
			rows += kv.second.size();
			const auto it = stay_rows1.find(kv.first);
			if (it == stay_rows1.end() || !(it->second == kv.second)) ++differing;
		}
		std::snprintf(msg, sizeof(msg),
			"%s S1: %s catalog rows byte-identical to S0 (%zu molecules / %zu rows compared, %zu differ)",
			id, stay_name, stay_rows0.size(), rows, differing);
		harness::check(differing == 0, msg);
		std::printf("  %s S1: %s-side half-records into absent %s: %zu (S0 %zu); "
			"%zu molecules / %zu catalog rows compared with S0, %zu differ\n",
			id, stay_name, away_name, stay_halves1.size(), stay_halves0.size(),
			stay_rows0.size(), rows, differing);
	}
	// Asleep means asleep: the stayer's packs hold NO partner across the seam.
	{
		LiveSeam live1;
		std::snprintf(msg, sizeof(msg), "%s S1: LBNP dump decodes", id);
		if (harness::check(dump_live_seam(std::string(id) + "1", base.home, live1), msg)) {
			std::snprintf(msg, sizeof(msg),
				"%s S1: the seam bonds SLEEP — no pack partner across the seam (%zu; %zu in-domain "
				"partners resolved, %zu bad refs)", id, live1.across.size(), live1.resolved, live1.bad_refs);
			harness::check(live1.across.empty() && live1.bad_refs == 0 && live1.resolved > 0, msg);
			std::printf("  %s S1: live pack partners across the seam: %zu (asleep); "
				"in-domain partners resolved: %zu\n", id, live1.across.size(), live1.resolved);
		}
	}
	if (mode == Unload::PinAndEvict) {
		// The away side's region file was written during THIS leg — necessary
		// for a disk round-trip, not sufficient (see the header: the restore
		// itself has no API witness).
		const std::filesystem::path file = page_file(away);
		std::error_code ec;
		const bool exists = std::filesystem::exists(file, ec);
		const bool fresh = exists && std::filesystem::last_write_time(file, ec) >= t_unload && !ec;
		std::snprintf(msg, sizeof(msg), "%s S1: %s's page file %s was written during this leg "
			"(the page went to disk)", id, away_name, file.filename().string().c_str());
		harness::check(fresh, msg);
		std::printf("  %s S1: page file %s: %s\n", id, file.string().c_str(),
			fresh ? "written during this leg" : (exists ? "present but STALE" : "MISSING"));
	}

	// ---- bring the away side back -------------------------------------------
	// Marker: a home edge column the away shape did not hold (the east edge
	// after a west shift, the west edge after an east shift; either one
	// works for the far stations).
	const int2 home_marker = make_int2(stay_is_a ? 2 : -2, 0);
	shaped = settle_camera(CAM_HOME_X, CAM_Y, home_marker, HOME_DOMAINS, probe);
	if (shaped && mode == Unload::PinAndEvict) {
		const int cleared = SimAPI_ClearDomainsConstantActive(
			stay.x * EDGE + 0.5, stay.y * EDGE + 0.5,
			(stay.x + 1) * EDGE - 0.5, (stay.y + 1) * EDGE - 0.5);
		std::snprintf(msg, sizeof(msg), "%s: pin released (%d domain unmarked)", id, cleared);
		harness::check(cleared == 1, msg);
		// Let the paused owner loop fold the staged un-pin (no ticking).
		shaped = settle_camera(CAM_HOME_X, CAM_Y, home_marker, HOME_DOMAINS, probe);
	}
	std::snprintf(msg, sizeof(msg), "%s: the home active set is back (%zu domains, %zu molecules)",
		id, probe.domains, probe.molecules);
	if (!harness::check(shaped, msg)) return false;

	// The bonds must SURVIVE waking up, not merely be present at page-in:
	// run the full ring with both sides present before looking.
	for (int i = 0; i < AWAY_UPDATES; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	// ---- S2: both sides back ------------------------------------------------
	WorldState s2;
	std::snprintf(msg, sizeof(msg), "%s: state S2 dumped (return + %d updates)", id, AWAY_UPDATES);
	if (!harness::check(take_state(std::string(id) + "2", s2), msg)) return false;
	print_active((std::string(id) + " S2").c_str(), s2);

	std::snprintf(msg, sizeof(msg), "%s S2: A and B are both in the active set", id);
	harness::check(find_domain(s2.bonds, DOM_A) != nullptr && find_domain(s2.bonds, DOM_B) != nullptr, msg);
	check_invariants(s2, (std::string(id) + " S2").c_str());

	std::snprintf(msg, sizeof(msg), "%s S2: molecule total conserved (%zu, S0 %zu)",
		id, s2.mols.total_molecules(), base.s0.mols.total_molecules());
	harness::check(s2.mols.total_molecules() == base.s0.mols.total_molecules(), msg);
	{
		RowsByTag ra, rb;
		rows_of(s2, DOM_A, ra);
		rows_of(s2, DOM_B, rb);
		std::snprintf(msg, sizeof(msg),
			"%s S2: no molecule changed domain (A %zu / B %zu tags, S0 %zu / %zu)",
			id, ra.size(), rb.size(), base.rows_a.size(), base.rows_b.size());
		harness::check(same_tags(ra, base.rows_a) && same_tags(rb, base.rows_b), msg);
	}
	{
		const std::vector<PairKey> pairs2 = collect_pairs(s2);
		std::vector<PairKey> lost, gained;
		std::set_difference(base.pairs.begin(), base.pairs.end(), pairs2.begin(), pairs2.end(),
			std::back_inserter(lost));
		std::set_difference(pairs2.begin(), pairs2.end(), base.pairs.begin(), base.pairs.end(),
			std::back_inserter(gained));
		std::snprintf(msg, sizeof(msg),
			"%s S2: bond pair multiset EXACTLY equals S0 (%zu half-records, S0 %zu; lost %zu, gained %zu)",
			id, pairs2.size(), base.pairs.size(), lost.size(), gained.size());
		harness::check(pairs2 == base.pairs, msg);
		std::printf("  %s S2: %zu half-records (S0 %zu): lost %zu, gained %zu\n",
			id, pairs2.size(), base.pairs.size(), lost.size(), gained.size());
	}
	const std::vector<HalfRec> a_to_b2 = seam_halves(s2, DOM_A, DOM_B, base.home);
	const std::vector<HalfRec> b_to_a2 = seam_halves(s2, DOM_B, DOM_A, base.home);
	std::snprintf(msg, sizeof(msg), "%s S2: seam bond count equals S0 (A side %zu, B side %zu, S0 %zu)",
		id, a_to_b2.size(), b_to_a2.size(), cross0);
	harness::check(a_to_b2.size() == cross0 && b_to_a2.size() == cross0, msg);
	std::snprintf(msg, sizeof(msg), "%s S2: seam half-records equal S0 record-by-record on both sides", id);
	harness::check(a_to_b2 == base.a_to_b && b_to_a2 == base.b_to_a, msg);
	std::snprintf(msg, sizeof(msg), "%s S2: every seam bond has BOTH halves (A side mirrors B side)", id);
	harness::check(!a_to_b2.empty() && mirrored(a_to_b2) == b_to_a2, msg);
	std::printf("  %s S2: bonds across the seam: A-side halves %zu, B-side halves %zu (S0 %zu)\n",
		id, a_to_b2.size(), b_to_a2.size(), cross0);
	// Awake again: every seam half-record is a live pack partner, as at S0.
	{
		LiveSeam live2;
		std::snprintf(msg, sizeof(msg), "%s S2: LBNP dump decodes", id);
		if (harness::check(dump_live_seam(std::string(id) + "2", base.home, live2), msg)) {
			std::snprintf(msg, sizeof(msg),
				"%s S2: the seam bonds are LIVE — pack partners across the seam equal S0 "
				"(%zu directed, S0 %zu, 2 x %zu bonds; %zu bad refs)",
				id, live2.across.size(), base.live.size(), cross0, live2.bad_refs);
			harness::check(live2.across == base.live && live2.bad_refs == 0, msg);
			std::printf("  %s S2: live pack partners across the seam: %zu (S0 %zu)\n",
				id, live2.across.size(), base.live.size());
		}
	}
	return true;
}

}   // namespace bondseam_test

int RunBondSeam()
{
	using namespace bondseam_test;
	std::cout << "\n=== Bond across a domain seam, one side away (bondseam) ===" << std::endl;
	char msg[256];
	const auto t_start = std::chrono::steady_clock::now();

	SECTION("A: scene — a cold bonded patch astride the x = 0 seam, state S0");
	if (!harness::check(init_world(), "world initialized (empty, bonds on, formation off)")) {
		return harness::summary();
	}
	ActiveProbe probe;
	if (!harness::check(settle_camera(CAM_HOME_X, CAM_Y, DOM_B, HOME_DOMAINS, probe),
		"home active set is up (5x5 domains, columns -2..2)")) {
		SimAPI_Shutdown();
		return harness::summary();
	}

	const std::vector<SpawnMoleculeRequest> reqs = patch_requests();
	int want_edges = 0, want_cross = 0;
	expected_edges(reqs, want_edges, want_cross);
	{
		double x0 = reqs[0].worldX, x1 = x0, y0 = reqs[0].worldY, y1 = y0, gap = 1e30;
		for (const auto& r : reqs) {
			x0 = std::min(x0, r.worldX); x1 = std::max(x1, r.worldX);
			y0 = std::min(y0, r.worldY); y1 = std::max(y1, r.worldY);
			gap = std::min(gap, std::fabs(r.worldX));
		}
		std::printf("  patch: %zu molecules, x [%.2f, %.2f], y [%.2f, %.2f], nearest column %.3f A "
			"from the seam; host sweep expects %d bonds, %d across the seam\n",
			reqs.size(), x0, x1, y0, y1, gap, want_edges, want_cross);
	}
	std::vector<SpawnResult> res(reqs.size());
	const int accepted = SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
		res.data(), 0, nullptr, 0, /*autoBonds*/1);
	std::snprintf(msg, sizeof(msg), "patch spawn accepted (%d of %zu)", accepted, reqs.size());
	harness::check(accepted == static_cast<int>(reqs.size()), msg);
	for (int i = 0; i < RELAX_UPDATES; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	Baseline base;
	if (!harness::check(take_state("S0", base.s0), "state S0 dumped")) {
		SimAPI_Shutdown();
		return harness::summary();
	}
	print_active("S0", base.s0);
	check_invariants(base.s0, "S0");
	base.pairs = collect_pairs(base.s0);
	base.home  = tag_locations(base.s0);
	const bool rows_ok = rows_of(base.s0, DOM_A, base.rows_a) && rows_of(base.s0, DOM_B, base.rows_b);
	harness::check(rows_ok, "S0: A and B are both in the active set");
	base.a_to_b = seam_halves(base.s0, DOM_A, DOM_B, base.home);
	base.b_to_a = seam_halves(base.s0, DOM_B, DOM_A, base.home);

	std::snprintf(msg, sizeof(msg), "S0: the whole batch landed (%zu molecules; A %zu, B %zu)",
		base.s0.mols.total_molecules(), base.rows_a.size(), base.rows_b.size());
	harness::check(base.s0.mols.total_molecules() == reqs.size()
		&& base.rows_a.size() == reqs.size() / 2 && base.rows_b.size() == reqs.size() / 2, msg);
	std::snprintf(msg, sizeof(msg), "S0: bond graph matches the host sweep (%zu half-records == 2 x %d)",
		base.pairs.size(), want_edges);
	harness::check(base.pairs.size() == 2 * static_cast<size_t>(want_edges), msg);
	std::snprintf(msg, sizeof(msg), "S0: every bond has both halves (%zu unpaired keys)",
		unpaired_groups(base.pairs));
	harness::check(unpaired_groups(base.pairs) == 0, msg);
	// THE precondition: without bonds across the seam the legs prove nothing.
	std::snprintf(msg, sizeof(msg),
		"S0: bonds ACROSS the A|B seam exist (%zu; A-side halves %zu, B-side halves %zu, host sweep %d)",
		base.a_to_b.size(), base.a_to_b.size(), base.b_to_a.size(), want_cross);
	const bool seam_ok = harness::check(!base.a_to_b.empty()
		&& base.a_to_b.size() == static_cast<size_t>(want_cross)
		&& mirrored(base.a_to_b) == base.b_to_a, msg);
	std::printf("  S0: %zu molecules (A %zu, B %zu), %zu half-records = %zu bonds; "
		"bonds ACROSS the A|B seam: %zu (A-side halves %zu, B-side halves %zu)\n",
		base.s0.mols.total_molecules(), base.rows_a.size(), base.rows_b.size(),
		base.pairs.size(), base.pairs.size() / 2,
		base.a_to_b.size(), base.a_to_b.size(), base.b_to_a.size());
	{
		LiveSeam live0;
		if (harness::check(dump_live_seam("S0", base.home, live0), "S0: LBNP dump decodes")) {
			base.live = live0.across;
			std::snprintf(msg, sizeof(msg),
				"S0: every seam half-record is a LIVE pack partner (%zu directed == 2 x %zu bonds; "
				"%zu partners resolved in all, %zu bad refs)",
				live0.across.size(), base.a_to_b.size(), live0.resolved, live0.bad_refs);
			harness::check(live0.across == catalog_across(base.a_to_b, base.b_to_a)
				&& live0.bad_refs == 0, msg);
			std::printf("  S0: live pack partners across the seam: %zu directed (2 x %zu bonds); "
				"%zu partners resolved in all\n",
				live0.across.size(), base.a_to_b.size(), live0.resolved);
		}
	}
	// Observation only: how still the body really is.
	{
		double vmax = 0.0, esum = 0.0;
		size_t n = 0;
		for (const LmolDomain& d : base.s0.mols.domains) {
			for (size_t i = 0; i < d.vel.size(); ++i) {
				vmax = std::max(vmax, std::hypot(static_cast<double>(d.vel[i].x),
					static_cast<double>(d.vel[i].y)));
				esum += d.e_int[i];
				++n;
			}
		}
		std::printf("  S0 (observation): max |v| %.5f, mean e_int %.3f raw over %zu molecules "
			"after %d updates\n", vmax, n ? esum / n : 0.0, n, RELAX_UPDATES);
	}
	if (!seam_ok) {
		// No seam bonds -> nothing to test; say so instead of running empty legs.
		std::printf("  no bonds across the seam — the legs are skipped\n");
		SimAPI_Shutdown();
		return harness::summary();
	}

	bool go = true;
	SECTION("B: camera shift west — B leaves the active set, A stays (page resident)");
	go = go && run_leg("B", /*stay_is_a*/true, Unload::CameraShift, base);
	if (go) {
		SECTION("C: camera shift east — A leaves the active set, B stays (mirror)");
		go = run_leg("C", /*stay_is_a*/false, Unload::CameraShift, base);
	}
	if (go) {
		SECTION("D: A pinned, camera far away x3 — B's page is evicted to disk and restored");
		go = run_leg("D", /*stay_is_a*/true, Unload::PinAndEvict, base);
	}
	if (go) {
		SECTION("E: B pinned, camera far away x3 — A's page is evicted to disk and restored (mirror)");
		go = run_leg("E", /*stay_is_a*/false, Unload::PinAndEvict, base);
	}
	if (!go) std::printf("  a leg could not continue — the remaining legs were NOT run\n");
	SimAPI_Shutdown();

	const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
	std::printf("  elapsed: %.1f s\n", secs);
	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
