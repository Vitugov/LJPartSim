// ============================================================================
// solidauth_test.cu — solid authoring gates (docs/solid_authoring_plan.md)
//
// Step 1 (S1) sections:
//  A) birth tags: every runtime spawn in a bond world gets a fresh nonzero
//     bond_tag (worldgen UniformFill stays TAGLESS — the count of nonzero
//     tags equals exactly the spawned batch).
//  B) spawned matter is first-class bondable: a spawned hex patch parked at
//     the melt window by a thermostat zone FORMS bonds (before S1 the spawn
//     path was tag-dead — formation could never fire on spawned molecules).
//
// World: UniformFill type 3 at low density (readiness/settle signal; tagless
// => formation-dead background), bonds+formation+energy exchange ON, cold
// (below the window). The spawned patch is the only tagged matter.
// ============================================================================

#include <algorithm>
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
#include <utility>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "scenarios/solidauth_test.h"

using namespace particle_craft::core::shared;

namespace solidauth_test {

constexpr int      FILL_TYPE  = 3;        // water (single-site, bondable)
constexpr float    FILL_DENS  = 0.05f;    // sparse tagless background
constexpr float    FILL_TEMP  = 2.0f;     // below the melt window
constexpr unsigned FILL_SEED  = 0x501DA07u;
constexpr double   VIEW       = 300.0;
constexpr float    TYPE_SIGMA = 3.166f;
constexpr float    EXCH_BETA  = 0.5f;
// Park the patch AT the melt window: the bondformation calibration measured
// the equilibrium buffer at ~3110*tF^2 raw vs the type-3 window
// [26624, 29952] raw => tF ~ 2.9..3.1.
constexpr float    PARK_TARGET = 3.0f;
// Hex patch: spacing = the LJ minimum (relaxed birth, pairs inside the
// formation window sigma..sqrt(2)*sigma).
constexpr float    PATCH_D    = 1.12246f * TYPE_SIGMA;
constexpr int      PATCH_W    = 8;
constexpr int      PATCH_H    = 8;
constexpr int      PATCH_N    = PATCH_W * PATCH_H;
constexpr double   PATCH_CX   = 0.37;
constexpr double   PATCH_CY   = 0.37;

static bool init_world(bool exchange_on = true, int formation = 1)
{
	if (!load_substances_file("substances.json")) {
		std::cerr << "  SetSubstances failed" << std::endl;
		return false;
	}
	UniformFillStrategyParameters p{};
	p.particleType      = FILL_TYPE;
	p.densityFactor     = FILL_DENS;
	p.temperatureFactor = FILL_TEMP;
	p.seed              = FILL_SEED;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled   = 1;
	phys.bond.formation = formation;
	if (exchange_on) {
		phys.energy.enabled      = 1;
		phys.energy.exchangeBeta = EXCH_BETA;
	}
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	return SimAPI_Initialize(s) != 0;
}

static int settle_fill(const char* poll_name)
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

struct BondStats {
	size_t mols = 0;
	size_t tagged = 0;      // nonzero bond_tag
	size_t records = 0;     // live half-records
};

static bool dump_stats(const char* name, BondStats& out)
{
	const std::string path = harness::out_path(name);
	LbndDump d;
	if (!SimAPI_DebugDumpBonds(path.c_str(), 0) || !load_lbnd_dump(path.c_str(), d))
		return false;
	out = BondStats{};
	for (const auto& dom : d.domains) {
		out.mols += dom.mol_count;
		for (uint32_t t : dom.bond_tag) out.tagged += (t != 0u) ? 1 : 0;
		for (uint8_t c : dom.partner_count) out.records += c;
	}
	return true;
}

// Hex patch spawn requests (triangular lattice, the worldgen filler geometry).
static void build_patch(std::vector<SpawnMoleculeRequest>& reqs,
                        double cx = PATCH_CX, double cy = PATCH_CY,
                        int w = PATCH_W, int h = PATCH_H)
{
	const double dy = PATCH_D * 0.8660254;   // d*sqrt(3)/2
	const double x0 = cx - 0.5 * PATCH_D * w;
	const double y0 = cy - 0.5 * dy * h;
	reqs.clear();
	reqs.reserve(static_cast<size_t>(w) * h);
	for (int j = 0; j < h; ++j) {
		for (int i = 0; i < w; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = FILL_TYPE;
			r.worldX = x0 + i * PATCH_D + ((j % 2 == 0) ? PATCH_D * 0.5 : 0.0);
			r.worldY = y0 + j * dy;
			reqs.push_back(r);
		}
	}
}

// ---- S2 helpers: tagged molecules + canonical tag-pair sets ----------------

struct TaggedMol { uint32_t tag; double wx, wy; uint8_t lambda_raw; uint32_t e_int; };

// World-position correlation: LBND and LMOL are slot-aligned per domain
// (the bondstorage invariant); world = domain offset * (75, 75) + local.
static bool collect_tagged(const char* name, std::vector<TaggedMol>& out)
{
	const std::string bp = harness::out_path(std::string(name) + ".lbnd");
	const std::string mp = harness::out_path(std::string(name) + ".lmol");
	LbndDump b; LmolDump m;
	if (!SimAPI_DebugDumpBonds(bp.c_str(), 0) || !load_lbnd_dump(bp.c_str(), b)) return false;
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), m)) return false;
	if (b.domains.size() != m.domains.size()) return false;
	out.clear();
	for (size_t d = 0; d < b.domains.size(); ++d) {
		const auto& bd = b.domains[d];
		const auto& md = m.domains[d];
		if (bd.mol_count != md.pos.size()) return false;
		for (uint32_t i = 0; i < bd.mol_count; ++i) {
			if (bd.bond_tag[i] == 0) continue;
			out.push_back(TaggedMol{ bd.bond_tag[i],
				bd.offset.x * 75.0 + md.pos[i].x,
				bd.offset.y * 75.0 + md.pos[i].y,
				md.lambda_raw[i], md.e_int[i] });
		}
	}
	return true;
}

// Canonical (min-tag, max-tag) pair set restricted to a tag set (single-site
// types: ordinals are all zero — the tag pair identifies the bond).
static bool collect_pairs_among(const char* name, const std::set<uint32_t>& tags,
                                std::set<std::pair<uint32_t, uint32_t>>& out,
                                size_t& mirror_misses)
{
	const std::string bp = harness::out_path(std::string(name) + ".lbnd");
	LbndDump b;
	if (!SimAPI_DebugDumpBonds(bp.c_str(), 0) || !load_lbnd_dump(bp.c_str(), b)) return false;
	out.clear();
	std::map<std::pair<uint32_t, uint32_t>, int> halves;
	for (const auto& d : b.domains) {
		for (uint32_t r = 0; r < d.total_rows; ++r) {
			const LbndPair ref = d.site_to_mol[r];
			const uint32_t own = d.bond_tag[ref.a];
			if (tags.find(own) == tags.end()) continue;
			for (int s = 0; s < d.partner_count[r] && s < LBND_ROW_SLOTS; ++s) {
				const uint32_t pt = d.partner_tag[static_cast<size_t>(r) * LBND_ROW_SLOTS + s];
				halves[{ std::min(own, pt), std::max(own, pt) }]++;
				out.insert({ std::min(own, pt), std::max(own, pt) });
			}
		}
	}
	mirror_misses = 0;
	for (const auto& [k, n] : halves) if (n != 2) ++mirror_misses;
	return true;
}

static bool files_equal(const std::string& a, const std::string& b)
{
	std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
	if (!fa || !fb) return false;
	std::vector<char> ba((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
	std::vector<char> bb((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
	return ba == bb;
}

}   // namespace solidauth_test

int RunSolidAuth()
{
	using namespace solidauth_test;
	std::cout << "\n=== Solid authoring gates (solidauth) ===" << std::endl;
	char msg[256];

	SECTION("A: birth tags on runtime spawns");
	if (!harness::check(init_world(), "world initialized (bonds+formation on)")) {
		return harness::summary();
	}
	const int n0 = settle_fill("sa_settle.lmol");
	std::snprintf(msg, sizeof(msg), "fill settled (%d molecules)", n0);
	if (!harness::check(n0 > 0, msg)) { SimAPI_Shutdown(); return harness::summary(); }

	BondStats before{};
	if (harness::check(dump_stats("sa_before.lbnd", before), "pre-spawn bond dump")) {
		std::snprintf(msg, sizeof(msg),
			"worldgen background is TAGLESS (%zu tagged of %zu)", before.tagged, before.mols);
		harness::check(before.tagged == 0, msg);
		harness::check(before.records == 0, "background starts bondless");
	}

	std::vector<SpawnMoleculeRequest> reqs;
	build_patch(reqs);
	std::vector<SpawnResult> res(reqs.size());
	const int accepted = SimAPI_SpawnMolecules(reqs.data(),
		static_cast<int>(reqs.size()), res.data(), 0);
	std::snprintf(msg, sizeof(msg), "patch spawn accepted (%d of %d)", accepted, PATCH_N);
	harness::check(accepted == PATCH_N, msg);
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	BondStats after{};
	if (harness::check(dump_stats("sa_after.lbnd", after), "post-spawn bond dump")) {
		std::snprintf(msg, sizeof(msg),
			"every spawn carries a fresh tag (%zu tagged == %d spawned; %zu mols)",
			after.tagged, PATCH_N, after.mols);
		harness::check(after.tagged == static_cast<size_t>(PATCH_N), msg);
		harness::check(after.records == 0, "cold birth stays bondless (liq gates)");
	}

	SECTION("B: spawned matter forms bonds at the window");
	{
		const double half = 0.5 * PATCH_D * (PATCH_W + 4);
		harness::check(SimAPI_AddThermoZone(
			PATCH_CX - half, PATCH_CY - half, PATCH_CX + half, PATCH_CY + half,
			PARK_TARGET, 0.05f, 0) > 0, "park zone stamped (window temperature)");
		size_t formed = 0;
		int batches = 0;
		for (; batches < 40; ++batches) {
			for (int i = 0; i < 25; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			BondStats s{};
			if (!dump_stats("sa_b.lbnd", s)) continue;
			formed = s.records;
			if (formed >= 12) break;   // enough statistics to gate on
		}
		std::snprintf(msg, sizeof(msg),
			"spawned patch FORMED bonds (%zu half-records after %d batches)",
			formed, batches + 1);
		harness::check(formed > 0, msg);
		// Attribution is structural: the only tagged matter in the world is
		// the spawned patch — the tagless background cannot form by the
		// own_tag/nb_tag gates.
	}
	SimAPI_Shutdown();

	SECTION("C: spawn WITH bonds (S2) — chain, auto hex, rejects, stability");
	// A FRESH quiet world: no thermostat zone, no window-heated tagged
	// wanderers from section B — the stability hold below is a statement
	// about the spawned bodies, not about the B scene's condensate.
	if (harness::check(init_world(), "C world initialized")) {
		const int nC = settle_fill("sa_settle_c.lmol");
		harness::check(nC > 0, "C fill settled");
		// Clear the body bands of background gas: a MATURE birth on top of an
		// embedded background molecule is a full-LJ kick that tears bonds —
		// the stability hold must gate the bodies, not that collision. (The
		// background is tagless — its catalog planes are all-zero, so the
		// pre-S3 remove path is safe here.)
		harness::check(SimAPI_RemoveMolecules(-45.0, 45.0, 45.0, 75.0, 0) != 0,
			"chain band cleared");
		harness::check(SimAPI_RemoveMolecules(-45.0, -80.0, 45.0, -45.0, 0) != 0,
			"auto band cleared");
		SimAPI_Update();
		cudaDeviceSynchronize();
		// -- reject matrix (nothing spawns; every result SPAWN_INVALID_BOND) --
		SpawnMoleculeRequest r2[2] = {};
		r2[0].moleculeTypeId = FILL_TYPE; r2[0].worldX = 120.37; r2[0].worldY = 0.37;
		r2[1].moleculeTypeId = FILL_TYPE; r2[1].worldX = 120.37 + PATCH_D; r2[1].worldY = 0.37;
		SpawnBondRequest bad{};
		const auto reject = [&](const char* what, SpawnBondRequest b, int autoB = 0) {
			SpawnResult res2[2] = {};
			const int ret = SimAPI_SpawnMolecules(r2, 2, res2, 0, &b, 1, autoB);
			char m2[160];
			std::snprintf(m2, sizeof(m2), "reject: %s (ret 0, status INVALID_BOND)", what);
			harness::check(ret == 0 && res2[0].status == SPAWN_INVALID_BOND
				&& res2[1].status == SPAWN_INVALID_BOND, m2);
		};
		bad = SpawnBondRequest{ 0, 0, 0, 0 };  reject("self-bond", bad);
		bad = SpawnBondRequest{ 0, 0, 2, 0 };  reject("index out of range", bad);
		bad = SpawnBondRequest{ 0, 3, 1, 0 };  reject("site ordinal out of range", bad);
		bad = SpawnBondRequest{ 0, 0, 1, 0 };  reject("explicit + auto together", bad, 1);
		{
			SpawnMoleculeRequest far2[2] = { r2[0], r2[1] };
			far2[1].worldX = r2[0].worldX + 40.0;   // > 2*sigma_AB — outside survival
			SpawnBondRequest b{ 0, 0, 1, 0 };
			SpawnResult res2[2] = {};
			const int ret = SimAPI_SpawnMolecules(far2, 2, res2, 0, &b, 1, 0);
			harness::check(ret == 0 && res2[0].status == SPAWN_INVALID_BOND,
				"reject: pair outside the survival window");
		}
		{
			SpawnBondRequest dup[2] = { { 0, 0, 1, 0 }, { 1, 0, 0, 0 } };   // same unordered pair
			SpawnResult res2[2] = {};
			const int ret = SimAPI_SpawnMolecules(r2, 2, res2, 0, dup, 2, 0);
			harness::check(ret == 0 && res2[0].status == SPAWN_INVALID_BOND,
				"reject: duplicate bond (mirrored record)");
		}
		{
			SpawnMoleculeRequest inert2[2] = { r2[0], r2[1] };
			inert2[0].moleculeTypeId = 7;   // substances.json 'Inert' (bondable:false)
			SpawnBondRequest b{ 0, 0, 1, 0 };
			SpawnResult res2[2] = {};
			const int ret = SimAPI_SpawnMolecules(inert2, 2, res2, 0, &b, 1, 0);
			harness::check(ret == 0 && res2[0].status == SPAWN_INVALID_BOND,
				"reject: non-bondable type in a bond");
		}

		// -- chain: 8 molecules, explicit consecutive bonds ------------------
		constexpr int CHAIN_N = 8;
		constexpr double CHAIN_Y = 60.37;
		std::vector<SpawnMoleculeRequest> chain(CHAIN_N);
		for (int i = 0; i < CHAIN_N; ++i) {
			chain[i] = SpawnMoleculeRequest{};
			chain[i].moleculeTypeId = FILL_TYPE;
			chain[i].worldX = -14.0 + i * PATCH_D;
			chain[i].worldY = CHAIN_Y;
		}
		std::vector<SpawnBondRequest> links(CHAIN_N - 1);
		for (int i = 0; i < CHAIN_N - 1; ++i) links[i] = SpawnBondRequest{ i, 0, i + 1, 0 };
		std::vector<SpawnResult> cres(CHAIN_N);
		const int cacc = SimAPI_SpawnMolecules(chain.data(), CHAIN_N, cres.data(), 0,
			links.data(), CHAIN_N - 1, 0);
		std::snprintf(msg, sizeof(msg), "chain spawn accepted (%d of %d)", cacc, CHAIN_N);
		harness::check(cacc == CHAIN_N, msg);

		// -- auto hex: 6x6 patch, bonds derived by the library ---------------
		constexpr double AUTO_CY = -60.37;
		std::vector<SpawnMoleculeRequest> patch2;
		build_patch(patch2, 0.37, AUTO_CY, 6, 6);
		// The expected auto graph: the test's own sweep over the SAME request
		// coordinates (single-site type: site pos == request pos, exactly the
		// library's arithmetic).
		size_t expected_auto = 0;
		{
			const double s2lo = static_cast<double>(TYPE_SIGMA) * TYPE_SIGMA;
			for (size_t a = 0; a < patch2.size(); ++a)
				for (size_t b = a + 1; b < patch2.size(); ++b) {
					const double dx = patch2[a].worldX - patch2[b].worldX;
					const double dy = patch2[a].worldY - patch2[b].worldY;
					const double r2v = dx * dx + dy * dy;
					if (r2v > s2lo && r2v <= 2.0 * s2lo) ++expected_auto;
				}
		}
		std::vector<SpawnResult> pres(patch2.size());
		const int pacc = SimAPI_SpawnMolecules(patch2.data(), static_cast<int>(patch2.size()),
			pres.data(), 0, nullptr, 0, /*autoBonds*/1);
		std::snprintf(msg, sizeof(msg), "auto-hex spawn accepted (%d of %zu)", pacc, patch2.size());
		harness::check(pacc == static_cast<int>(patch2.size()), msg);

		// -- birth silence at ZERO updates: the dump runs only the canonical
		// prep chain (no Stage, no exchange) — a formation-style deposit
		// would have happened AT the spawn itself. Exact zero, no tolerance.
		{
			std::vector<TaggedMol> born;
			if (harness::check(collect_tagged("sa_c0", born), "C birth dump correlates")) {
				uint64_t e_sum = 0;
				for (const auto& t : born) e_sum += t.e_int;
				std::snprintf(msg, sizeof(msg),
					"birth booked NO heat (sum e_int == %llu, exact zero)",
					static_cast<unsigned long long>(e_sum));
				harness::check(e_sum == 0, msg);
			}
		}

		for (int i = 0; i < 2; ++i) SimAPI_Update();
		cudaDeviceSynchronize();

		// -- graph == request (chain), maturity -----------------------------
		std::vector<TaggedMol> tagged;
		if (harness::check(collect_tagged("sa_c", tagged), "C dump correlates")) {
			std::vector<TaggedMol> in_chain, in_auto;
			for (const auto& t : tagged) {
				if (std::abs(t.wy - CHAIN_Y) < 10.0) in_chain.push_back(t);
				if (std::abs(t.wy - AUTO_CY) < 15.0) in_auto.push_back(t);
			}
			std::snprintf(msg, sizeof(msg), "chain band holds its 8 tagged (%zu)", in_chain.size());
			harness::check(in_chain.size() == CHAIN_N, msg);
			bool mature_ok = true;
			for (const auto& t : in_chain) mature_ok &= (t.lambda_raw == 0);
			harness::check(mature_ok, "bonded batch born MATURE (lambda_raw == 0)");

			// Expected chain pairs: consecutive tags in x order.
			std::sort(in_chain.begin(), in_chain.end(),
				[](const TaggedMol& a, const TaggedMol& b) { return a.wx < b.wx; });
			std::set<std::pair<uint32_t, uint32_t>> expect_pairs;
			std::set<uint32_t> chain_tags;
			for (const auto& t : in_chain) chain_tags.insert(t.tag);
			for (size_t i = 0; i + 1 < in_chain.size(); ++i)
				expect_pairs.insert({ std::min(in_chain[i].tag, in_chain[i + 1].tag),
				                      std::max(in_chain[i].tag, in_chain[i + 1].tag) });
			std::set<std::pair<uint32_t, uint32_t>> got;
			size_t mirror_misses = 1;
			if (harness::check(collect_pairs_among("sa_c2", chain_tags, got, mirror_misses),
				"C chain pair dump")) {
				harness::check(got == expect_pairs, "chain bond graph EQUALS the request");
				harness::check(mirror_misses == 0, "every chain bond has both halves");
			}
			// Auto graph: total pair count matches the test's own sweep.
			std::set<uint32_t> auto_tags;
			for (const auto& t : in_auto) auto_tags.insert(t.tag);
			std::snprintf(msg, sizeof(msg), "auto band holds its %zu tagged (%zu)",
				patch2.size(), in_auto.size());
			harness::check(in_auto.size() == patch2.size(), msg);
			std::set<std::pair<uint32_t, uint32_t>> auto_got;
			if (harness::check(collect_pairs_among("sa_c3", auto_tags, auto_got, mirror_misses),
				"C auto pair dump")) {
				std::snprintf(msg, sizeof(msg),
					"auto graph matches the window sweep (%zu == %zu expected)",
					auto_got.size(), expected_auto);
				harness::check(auto_got.size() == expected_auto, msg);
				harness::check(mirror_misses == 0, "every auto bond has both halves");
			}

			// -- stability: 1000 cold updates, the graphs survive ------------
			for (int i = 0; i < 1000; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			std::set<std::pair<uint32_t, uint32_t>> got2, auto2;
			collect_pairs_among("sa_c4", chain_tags, got2, mirror_misses);
			collect_pairs_among("sa_c5", auto_tags, auto2, mirror_misses);
			harness::check(got2 == expect_pairs, "chain survives 1000 updates intact");
			harness::check(auto2 == auto_got, "auto hex survives 1000 updates intact");
		}
	}
	SimAPI_Shutdown();

	SECTION("D: determinism x2 (spawn-with-bonds in the D1 scope)");
	{
		std::string b1, b2, m1, m2;
		for (int run = 1; run <= 2; ++run) {
			// bond.enabled REQUIRES energy.enabled (the init gate) — the x2
			// leg runs with the exchange on; bondstorage F proves this
			// combination byte-reproducible in-process.
			if (!harness::check(init_world(/*exchange*/true), "determinism run initialized")) break;
			const int n = settle_fill("sa_det_settle.lmol");
			harness::check(n > 0, "determinism run settled");
			std::vector<SpawnMoleculeRequest> chain(6);
			for (int i = 0; i < 6; ++i) {
				chain[i] = SpawnMoleculeRequest{};
				chain[i].moleculeTypeId = FILL_TYPE;
				chain[i].worldX = -9.0 + i * PATCH_D;
				chain[i].worldY = 60.37;
			}
			std::vector<SpawnBondRequest> links(5);
			for (int i = 0; i < 5; ++i) links[i] = SpawnBondRequest{ i, 0, i + 1, 0 };
			std::vector<SpawnResult> res(6);
			harness::check(SimAPI_SpawnMolecules(chain.data(), 6, res.data(), 0,
				links.data(), 5, 0) == 6, "determinism chain spawned");
			std::vector<SpawnMoleculeRequest> ap;
			build_patch(ap, 0.37, -60.37, 5, 5);
			std::vector<SpawnResult> ares(ap.size());
			harness::check(SimAPI_SpawnMolecules(ap.data(), static_cast<int>(ap.size()),
				ares.data(), 0, nullptr, 0, 1) == static_cast<int>(ap.size()),
				"determinism auto patch spawned");
			for (int i = 0; i < 50; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string bp = harness::out_path(std::string("sa_det_r") + std::to_string(run) + ".lbnd");
			const std::string mp = harness::out_path(std::string("sa_det_r") + std::to_string(run) + ".lmol");
			harness::check(SimAPI_DebugDumpBonds(bp.c_str(), 0) != 0, "determinism bond dump");
			harness::check(SimAPI_DebugDumpMolecules(mp.c_str(), 0) != 0, "determinism molecule dump");
			if (run == 1) { b1 = bp; m1 = mp; } else { b2 = bp; m2 = mp; }
			SimAPI_Shutdown();
		}
		harness::check(files_equal(m1, m2), "molecule dumps byte-identical");
		harness::check(files_equal(b1, b2), "bond dumps byte-identical");
	}

	SECTION("E: removal discipline (S3) — the unified death channel");
	if (harness::check(init_world(), "E world initialized")) {
		const int nE = settle_fill("sa_settle_e.lmol");
		harness::check(nE > 0, "E fill settled");
		harness::check(SimAPI_RemoveMolecules(-45.0, -80.0, 45.0, -45.0, 0) != 0,
			"E band cleared");
		SimAPI_Update();
		cudaDeviceSynchronize();

		// A bonded auto-hex body in the cleared band.
		constexpr double E_CY = -60.37;
		std::vector<SpawnMoleculeRequest> body;
		build_patch(body, 0.37, E_CY, 6, 6);
		std::vector<SpawnResult> bres(body.size());
		harness::check(SimAPI_SpawnMolecules(body.data(), static_cast<int>(body.size()),
			bres.data(), 0, nullptr, 0, 1) == static_cast<int>(body.size()),
			"E body spawned (auto bonds)");
		for (int i = 0; i < 2; ++i) SimAPI_Update();
		cudaDeviceSynchronize();

		std::vector<TaggedMol> tagged;
		std::set<uint32_t> body_tags, left_tags, right_tags;
		if (harness::check(collect_tagged("sa_e0", tagged), "E dump correlates")) {
			for (const auto& t : tagged) {
				if (std::abs(t.wy - E_CY) > 15.0) continue;
				body_tags.insert(t.tag);
				if (t.wx < 0.37) left_tags.insert(t.tag); else right_tags.insert(t.tag);
			}
			std::snprintf(msg, sizeof(msg), "E body holds its %zu tagged (%zu left / %zu right)",
				body.size(), left_tags.size(), right_tags.size());
			harness::check(body_tags.size() == body.size()
				&& !left_tags.empty() && !right_tags.empty(), msg);
		}
		std::set<std::pair<uint32_t, uint32_t>> before;
		size_t mm = 1;
		harness::check(collect_pairs_among("sa_e1", body_tags, before, mm)
			&& !before.empty(), "E body is bonded before the removal");

		// Remove the LEFT half; the survivors' halves must drop the SAME
		// update (miss + obituary => drop, not sleep).
		harness::check(SimAPI_RemoveMolecules(-45.0, E_CY - 16.0, 0.37, E_CY + 16.0, 0) != 0,
			"E half-removal enqueued");
		SimAPI_Update();   // the removal + obituaries + prune ride THIS update
		cudaDeviceSynchronize();

		std::vector<TaggedMol> after_mols;
		if (harness::check(collect_tagged("sa_e2", after_mols), "E post dump correlates")) {
			size_t left_alive = 0;
			for (const auto& t : after_mols)
				if (left_tags.count(t.tag)) ++left_alive;
			std::snprintf(msg, sizeof(msg), "E left half removed (%zu of %zu remain)",
				left_alive, left_tags.size());
			harness::check(left_alive == 0, msg);
		}
		std::set<std::pair<uint32_t, uint32_t>> after;
		if (harness::check(collect_pairs_among("sa_e3", body_tags, after, mm),
			"E post pair dump")) {
			size_t dead_refs = 0;
			for (const auto& p : after)
				if (left_tags.count(p.first) || left_tags.count(p.second)) ++dead_refs;
			std::snprintf(msg, sizeof(msg),
				"E survivors reference NO dead tags same update (%zu zombie pairs)", dead_refs);
			harness::check(dead_refs == 0, msg);
			harness::check(mm == 0, "E surviving rows keep both halves (mirror)");
			// Capacity freed: the surviving pair set is exactly the request
			// graph restricted to survivors.
			std::set<std::pair<uint32_t, uint32_t>> expect_after;
			for (const auto& p : before)
				if (!left_tags.count(p.first) && !left_tags.count(p.second))
					expect_after.insert(p);
			harness::check(after == expect_after,
				"E surviving graph == the pre-removal graph minus the dead");
		}
	}
	SimAPI_Shutdown();

	SECTION("F: removal determinism x2 (death channel in the D1 scope)");
	{
		std::string b1, b2, m1, m2;
		for (int run = 1; run <= 2; ++run) {
			if (!harness::check(init_world(), "F determinism run initialized")) break;
			const int n = settle_fill("sa_f_settle.lmol");
			harness::check(n > 0, "F determinism run settled");
			std::vector<SpawnMoleculeRequest> body;
			build_patch(body, 0.37, -60.37, 6, 6);
			std::vector<SpawnResult> res(body.size());
			harness::check(SimAPI_SpawnMolecules(body.data(), static_cast<int>(body.size()),
				res.data(), 0, nullptr, 0, 1) == static_cast<int>(body.size()),
				"F body spawned");
			for (int i = 0; i < 5; ++i) SimAPI_Update();
			harness::check(SimAPI_RemoveMolecules(-45.0, -76.4, 0.37, -44.4, 0) != 0,
				"F half-removal enqueued");
			for (int i = 0; i < 30; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string bp = harness::out_path(std::string("sa_f_r") + std::to_string(run) + ".lbnd");
			const std::string mp = harness::out_path(std::string("sa_f_r") + std::to_string(run) + ".lmol");
			harness::check(SimAPI_DebugDumpBonds(bp.c_str(), 0) != 0, "F bond dump");
			harness::check(SimAPI_DebugDumpMolecules(mp.c_str(), 0) != 0, "F molecule dump");
			if (run == 1) { b1 = bp; m1 = mp; } else { b2 = bp; m2 = mp; }
			SimAPI_Shutdown();
		}
		harness::check(files_equal(m1, m2), "F molecule dumps byte-identical");
		harness::check(files_equal(b1, b2), "F bond dumps byte-identical");
	}

	SECTION("G: BondZone (S4) — seam welding, boundaries, expiry");
	// A FORMATION-OFF world: natural formation is dead everywhere — every
	// bond formed below is the zone's work, and «outside the zone nothing
	// forms» is a world-wide statement.
	if (harness::check(init_world(/*exchange*/true, /*formation*/0),
		"G world initialized (formation OFF)")) {
		const int nG = settle_fill("sa_settle_g.lmol");
		harness::check(nG > 0, "G fill settled");
		harness::check(SimAPI_RemoveMolecules(-45.0, -80.0, 45.0, -45.0, 0) != 0,
			"G band cleared");
		SimAPI_Update();
		cudaDeviceSynchronize();

		// Reject leg: a rect far outside the active set.
		harness::check(SimAPI_AddBondZone(5000.0, 5000.0, 5100.0, 5100.0, 0) == 0,
			"G zone outside the active set rejected");

		// Two bodies side by side. Centers at ±2D put the facing edge columns
		// exactly one lattice spacing D apart (build_patch spans cx − 2D ..
		// cx + D per row; both bodies share the even-row +D/2 shift) — the
		// seam pairs sit inside the formation window.
		constexpr double G_CY = -60.37;
		std::vector<SpawnMoleculeRequest> left, right;
		build_patch(left,  0.37 - 2.0 * PATCH_D, G_CY, 4, 6);
		build_patch(right, 0.37 + 2.0 * PATCH_D, G_CY, 4, 6);
		std::vector<SpawnResult> lres(left.size()), rres(right.size());
		harness::check(SimAPI_SpawnMolecules(left.data(), static_cast<int>(left.size()),
			lres.data(), 0, nullptr, 0, 1) == static_cast<int>(left.size()),
			"G left body spawned");
		harness::check(SimAPI_SpawnMolecules(right.data(), static_cast<int>(right.size()),
			rres.data(), 0, nullptr, 0, 1) == static_cast<int>(right.size()),
			"G right body spawned");
		for (int i = 0; i < 2; ++i) SimAPI_Update();
		cudaDeviceSynchronize();

		// Tag the two bodies by x-band.
		std::vector<TaggedMol> tagged;
		std::set<uint32_t> lt, rt, all;
		if (harness::check(collect_tagged("sa_g0", tagged), "G dump correlates")) {
			for (const auto& t : tagged) {
				if (std::abs(t.wy - G_CY) > 15.0) continue;
				all.insert(t.tag);
				if (t.wx < 0.37) lt.insert(t.tag); else rt.insert(t.tag);
			}
			harness::check(all.size() == left.size() + right.size()
				&& !lt.empty() && !rt.empty(), "G bodies hold their tagged");
		}
		const auto cross_count = [&](const std::set<std::pair<uint32_t, uint32_t>>& s) {
			size_t n = 0;
			for (const auto& p : s)
				if ((lt.count(p.first) && rt.count(p.second)) ||
				    (rt.count(p.first) && lt.count(p.second))) ++n;
			return n;
		};
		std::set<std::pair<uint32_t, uint32_t>> pairs0;
		size_t mm = 1;
		if (harness::check(collect_pairs_among("sa_g1", all, pairs0, mm), "G pre-zone pairs")) {
			harness::check(cross_count(pairs0) == 0, "G seam starts unwelded");
			// Intra-body bonds exist (auto graphs) — the world itself cannot
			// form (formation off): counts stay frozen without a zone.
			harness::check(!pairs0.empty(), "G bodies are internally bonded");
		}

		// The zone over the SEAM only.
		const double seam_half = PATCH_D * 1.2;
		harness::check(SimAPI_AddBondZone(0.37 - seam_half, G_CY - 14.0,
			0.37 + seam_half, G_CY + 14.0, 0) > 0, "G seam zone stamped");
		size_t crossed = 0;
		int upd = 0;
		std::set<std::pair<uint32_t, uint32_t>> pairs1;
		for (; upd < 30; ++upd) {
			SimAPI_Update();
			cudaDeviceSynchronize();
			if (!collect_pairs_among("sa_g2", all, pairs1, mm)) continue;
			crossed = cross_count(pairs1);
			if (crossed >= 4) break;
		}
		std::snprintf(msg, sizeof(msg),
			"G zone WELDED the seam (%zu cross-bonds after %d updates)", crossed, upd + 1);
		harness::check(crossed > 0, msg);
		harness::check(mm == 0, "G welded rows keep both halves (mirror)");
		// Outside the zone nothing formed: every new pair is a seam pair.
		{
			size_t non_cross_new = 0;
			for (const auto& p : pairs1)
				if (!pairs0.count(p) &&
				    !((lt.count(p.first) && rt.count(p.second)) ||
				      (rt.count(p.first) && lt.count(p.second)))) ++non_cross_new;
			std::snprintf(msg, sizeof(msg),
				"G no formation outside the zone (%zu non-seam new pairs)", non_cross_new);
			harness::check(non_cross_new == 0, msg);
		}
		// Welding heats the seam (the standard formation booking).
		{
			std::vector<TaggedMol> heated;
			uint64_t e_sum = 0;
			if (collect_tagged("sa_g3", heated)) {
				for (const auto& t : heated)
					if (all.count(t.tag)) e_sum += t.e_int;
			}
			std::snprintf(msg, sizeof(msg),
				"G welding deposited heat (sum e_int %llu > 0)",
				static_cast<unsigned long long>(e_sum));
			harness::check(e_sum > 0, msg);
		}

		// EXPIRY: burn the remaining lifetime, then rebuild the SAME seam at
		// the SAME location with fresh bodies — the dead zone must not weld.
		for (int i = 0; i < 35; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		harness::check(SimAPI_RemoveMolecules(-45.0, -80.0, 45.0, -45.0, 0) != 0,
			"G expiry: old bodies removed");
		SimAPI_Update();
		cudaDeviceSynchronize();
		std::vector<SpawnMoleculeRequest> l2, r2;
		build_patch(l2, 0.37 - 2.0 * PATCH_D, G_CY, 4, 6);
		build_patch(r2, 0.37 + 2.0 * PATCH_D, G_CY, 4, 6);
		std::vector<SpawnResult> l2res(l2.size()), r2res(r2.size());
		harness::check(SimAPI_SpawnMolecules(l2.data(), static_cast<int>(l2.size()),
			l2res.data(), 0, nullptr, 0, 1) == static_cast<int>(l2.size()), "G expiry left spawned");
		harness::check(SimAPI_SpawnMolecules(r2.data(), static_cast<int>(r2.size()),
			r2res.data(), 0, nullptr, 0, 1) == static_cast<int>(r2.size()), "G expiry right spawned");
		for (int i = 0; i < 20; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		std::set<std::pair<uint32_t, uint32_t>> pairs2;
		std::set<uint32_t> all2, lt2, rt2;
		std::vector<TaggedMol> t2;
		if (collect_tagged("sa_g4", t2)) {
			for (const auto& t : t2) {
				if (std::abs(t.wy - G_CY) > 15.0) continue;
				// Only the FRESH bodies live in the band now (the old ones
				// were removed — their tags are gone from matter).
				all2.insert(t.tag);
				if (t.wx < 0.37) lt2.insert(t.tag); else rt2.insert(t.tag);
			}
		}
		if (harness::check(collect_pairs_among("sa_g5", all2, pairs2, mm), "G expiry pairs")) {
			size_t cross2 = 0;
			for (const auto& p : pairs2)
				if ((lt2.count(p.first) && rt2.count(p.second)) ||
				    (rt2.count(p.first) && lt2.count(p.second))) ++cross2;
			std::snprintf(msg, sizeof(msg),
				"G EXPIRED zone welds nothing at the same seam (%zu cross-bonds)", cross2);
			harness::check(cross2 == 0, msg);
		}
	}
	SimAPI_Shutdown();

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
