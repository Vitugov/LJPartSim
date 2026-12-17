// ============================================================================
// bondinherit_test.cu — bond inheritance gates (part B,
// docs/bond_inheritance_plan.md шаг 3, docs/bond_inheritance_report.md).
//
// Sections:
//  A) init: an 11-type catalog with FOUR inheriting rules passes the part-B
//     validator caps (single-site, Δσ up to +24% — just under the 0.25 cap).
//  B) reparameterization: an isolated bonded A–A pair; a lone B1 mutates one
//     node into C1 whose bond well is DEEPER (ε_B 195 → pair 279) — the bond
//     SURVIVES the mutation (same tags, tag-addressed rows) and the E2b
//     booking CREDITS the deepening into the mutant's e_int.
//  C) etching held by the DEBT (part B decision 6): a body of E (shallow
//     wells, ε_B 12) faces three cold F's parked at contact — the rupture
//     debt of a surface node (~24-36) exceeds the cold pair energy, the
//     surface HOLDS (no F+E events, body intact) for the whole window.
//  D) etching paid by speed: fast F projectiles (v = 4.5, rel-KE ~50 + the
//     LJ well boost) arrive mature and BURN surface nodes — E dies, its
//     partners' halves drop via the obituary channel (no zombie pairs,
//     mirrors intact), G products fly on.
//  E) Δσ jerk stand (BOND_INHERIT_SIGMA_CAP calibration): three 4×4 A
//     bodies each take ONE edge mutation — σ +0% (control), +12%, +24% —
//     and must hold their pair graphs through a 300-update soak. The
//     passing set calibrates the cap (report).
//  F) determinism ×2: the etch scene ON A DOMAIN SEAM (body straddles
//     x = 0, projectiles cross it) — LMOL+LBND byte-identical.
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
#include "scenarios/bondinherit_test.h"

using namespace particle_craft::core::shared;

namespace bondinherit_test {

constexpr int TYPE_H  = 0;   // inert settle background
constexpr int TYPE_E  = 1;   // etchable lattice (shallow wells)
constexpr int TYPE_F  = 2;   // etcher gas (inherits -> G)
constexpr int TYPE_G  = 3;   // etch product
constexpr int TYPE_A  = 4;   // strong lattice (jerk + reparam)
constexpr int TYPE_B1 = 5;   // mutagen -> C1 (Δσ 0, deeper well)
constexpr int TYPE_B2 = 6;   // mutagen -> C2 (Δσ +12%)
constexpr int TYPE_B3 = 7;   // mutagen -> C3 (Δσ +24%)
constexpr int TYPE_C1 = 8;
constexpr int TYPE_C2 = 9;
constexpr int TYPE_C3 = 10;

constexpr float  SIGMA    = 3.0f;
constexpr float  LAT_D    = 1.12246f * SIGMA;
constexpr double VIEW     = 300.0;
constexpr double ETCH_CY  = -60.37;
constexpr double REPAR_CY = 60.37;
constexpr double JERK_CY  = 2.6;

const char* BI_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreH",  "mass": 10.0, "sigma": 3.0,  "epsilon": 40.0, "color": "888888", "size": 3.0 },
    { "name": "CoreE",  "mass": 10.0, "sigma": 3.0,  "epsilon": 8.0, "color": "8FBF7F", "size": 3.0,
      "bond": { "eps_B": 12.0, "alpha_bar": 6.0 } },
    { "name": "CoreF",  "mass": 10.0, "sigma": 3.0,  "epsilon": 40.0, "color": "00FF00", "size": 3.0 },
    { "name": "CoreG",  "mass": 20.0, "sigma": 3.4,  "epsilon": 40.0, "color": "FFFF00", "size": 3.4 },
    { "name": "CoreA",  "mass": 10.0, "sigma": 3.0,  "epsilon": 40.0, "color": "FF0000", "size": 3.0,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } },
    { "name": "CoreB",  "mass": 10.0, "sigma": 3.0,  "epsilon": 40.0, "color": "00FFFF", "size": 3.0 },
    { "name": "CoreC1", "mass": 20.0, "sigma": 3.0,  "epsilon": 40.0, "color": "0000FF", "size": 3.0,
      "bond": { "eps_B": 400.0, "alpha_bar": 6.0 } },
    { "name": "CoreC2", "mass": 20.0, "sigma": 3.36, "epsilon": 40.0, "color": "0000FF", "size": 3.36,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } },
    { "name": "CoreC3", "mass": 20.0, "sigma": 3.72, "epsilon": 40.0, "color": "0000FF", "size": 3.72,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } }
  ],
  "molecules": [
    { "name": "H",  "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "888888", "size": 3.0,
      "sites": [ { "atom": "CoreH", "x": 0.0, "y": 0.0 } ] },
    { "name": "E",  "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "8FBF7F", "size": 3.0,
      "sites": [ { "atom": "CoreE", "x": 0.0, "y": 0.0 } ] },
    { "name": "F",  "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "00FF00", "size": 3.0,
      "sites": [ { "atom": "CoreF", "x": 0.0, "y": 0.0 } ] },
    { "name": "G",  "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "FFFF00", "size": 3.4,
      "sites": [ { "atom": "CoreG", "x": 0.0, "y": 0.0 } ] },
    { "name": "A",  "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "B1", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "00FFFF", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "B2", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "00FFFF", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "B3", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "00FFFF", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "C1", "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "0000FF", "size": 3.0,
      "sites": [ { "atom": "CoreC1", "x": 0.0, "y": 0.0 } ] },
    { "name": "C2", "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "0000FF", "size": 3.36,
      "sites": [ { "atom": "CoreC2", "x": 0.0, "y": 0.0 } ] },
    { "name": "C3", "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "0000FF", "size": 3.72,
      "sites": [ { "atom": "CoreC3", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

const char* BI_RULES = R"json({
  "version": 1,
  "reactions": [
    { "name": "etch",
      "fusion": { "a": "F", "b": "E", "products": ["G"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0, "deltaE": 0.0 },
    { "name": "jerk0",
      "fusion": { "a": "A", "b": "B1", "products": ["C1"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0, "deltaE": 0.0 },
    { "name": "jerk12",
      "fusion": { "a": "A", "b": "B2", "products": ["C2"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0, "deltaE": 0.0 },
    { "name": "jerk24",
      "fusion": { "a": "A", "b": "B3", "products": ["C3"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0, "deltaE": 0.0 }
  ]
})json";

static bool init_world()
{
	if (SimAPI_SetSubstances(BI_SUBSTANCES) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::cerr << "  SetSubstances failed: " << buf << std::endl;
		return false;
	}
	if (SimAPI_SetReactions(BI_RULES) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::cerr << "  SetReactions failed: " << buf << std::endl;
		return false;
	}
	UniformFillStrategyParameters p{};
	p.particleType      = TYPE_H;
	p.densityFactor     = 0.05f;
	p.temperatureFactor = 2.0f;
	p.seed              = 0x1AB13DEu;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled   = 1;
	phys.bond.formation = 1;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (SimAPI_Initialize(s) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::cerr << "  Initialize failed: " << buf << std::endl;
		return false;
	}
	return true;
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

static void build_hex(std::vector<SpawnMoleculeRequest>& reqs, int type,
                      double cx, double cy, int w, int h)
{
	const double dy = LAT_D * 0.8660254;
	const double x0 = cx - 0.5 * LAT_D * w;
	const double y0 = cy - 0.5 * dy * h;
	reqs.clear();
	for (int j = 0; j < h; ++j) {
		for (int i = 0; i < w; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = type;
			r.worldX = x0 + i * LAT_D + ((j % 2 == 0) ? LAT_D * 0.5 : 0.0);
			r.worldY = y0 + j * dy;
			reqs.push_back(r);
		}
	}
}

static int spawn_batch(std::vector<SpawnMoleculeRequest>& reqs, int auto_bonds)
{
	std::vector<SpawnResult> res(reqs.size());
	return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
		res.data(), 0, nullptr, 0, auto_bonds);
}

static bool spawn_one(int type, double x, double y, float vx = 0.0f, float vy = 0.0f)
{
	SpawnMoleculeRequest r{};
	r.moleculeTypeId = type;
	r.worldX = x; r.worldY = y;
	r.velocityX = vx; r.velocityY = vy;
	SpawnResult res{};
	return SimAPI_SpawnMolecules(&r, 1, &res, 0) == 1;
}

struct MolRec { uint16_t type; uint32_t tag; uint16_t liq; uint32_t e_int;
                double wx, wy; };

static bool collect_mols(const char* name, std::vector<MolRec>& out)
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
			out.push_back(MolRec{ md.type[i], bd.bond_tag[i], bd.liq[i],
				md.e_int[i],
				bd.offset.x * 75.0 + md.pos[i].x,
				bd.offset.y * 75.0 + md.pos[i].y });
		}
	}
	return true;
}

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

// Even-row right-edge x of a build_hex body (the adjacency math shared by
// the mutagen/etcher placement below).
static double hex_right_edge(double cx, int w)
{
	return cx - 0.5 * LAT_D * w + (w - 1) * LAT_D + 0.5 * LAT_D;
}

}   // namespace bondinherit_test

int RunBondInherit()
{
	using namespace bondinherit_test;
	std::cout << "\n=== Bond inheritance gates (bondinherit) ===" << std::endl;
	char msg[256];

	SECTION("A: init — four inheriting rules pass the part-B caps");
	if (!harness::check(init_world(), "world initialized (caps: single-site, dSigma <= 24%)")) {
		return harness::summary();
	}
	const int n0 = settle_fill("bi_settle.lmol");
	std::snprintf(msg, sizeof(msg), "fill settled (%d molecules)", n0);
	if (!harness::check(n0 > 0, msg)) { SimAPI_Shutdown(); return harness::summary(); }

	// ---- staging: three cleared bands, everything spawned up front ----
	harness::check(SimAPI_RemoveMolecules(-45.0, -80.0, 45.0, -45.0, 0) != 0,
		"etch band cleared");
	harness::check(SimAPI_RemoveMolecules(-45.0, 45.0, 45.0, 80.0, 0) != 0,
		"reparam band cleared");
	harness::check(SimAPI_RemoveMolecules(-70.0, -15.0, 60.0, 20.0, 0) != 0,
		"jerk band cleared");
	SimAPI_Update();
	cudaDeviceSynchronize();

	// Etch scene: E body + three COLD F parked at even-row edge contact.
	std::vector<SpawnMoleculeRequest> ebody;
	build_hex(ebody, TYPE_E, 10.37, ETCH_CY, 6, 6);
	harness::check(spawn_batch(ebody, 1) == 36, "E body spawned (auto bonds)");
	{
		const double dy = LAT_D * 0.8660254;
		const double y0 = ETCH_CY - 0.5 * dy * 6.0;
		const double fx = hex_right_edge(10.37, 6) + 3.2;
		for (int r = 0; r < 3; ++r) {
			harness::check(spawn_one(TYPE_F, fx, y0 + (2 * r) * dy),
				"cold F parked at the E edge");
		}
	}
	// Reparam scene: explicit A–A bond + a lone B1 mutagen.
	{
		SpawnMoleculeRequest pr[2] = {};
		pr[0].moleculeTypeId = TYPE_A; pr[0].worldX = 0.37;         pr[0].worldY = REPAR_CY;
		pr[1].moleculeTypeId = TYPE_A; pr[1].worldX = 0.37 + LAT_D; pr[1].worldY = REPAR_CY;
		SpawnBondRequest link{ 0, 0, 1, 0 };
		SpawnResult res[2] = {};
		harness::check(SimAPI_SpawnMolecules(pr, 2, res, 0, &link, 1, 0) == 2,
			"A-A bonded pair spawned");
		harness::check(spawn_one(TYPE_B1, 0.37 - 3.1, REPAR_CY), "B1 mutagen parked");
	}
	// Jerk scene: three 4x4 A bodies, one mutagen each (edge contact).
	const double JERK_CX[3] = { -55.0, -20.0, 40.0 };
	const int    JERK_B[3]  = { TYPE_B1, TYPE_B2, TYPE_B3 };
	const int    JERK_C[3]  = { TYPE_C1, TYPE_C2, TYPE_C3 };
	for (int k = 0; k < 3; ++k) {
		std::vector<SpawnMoleculeRequest> body;
		build_hex(body, TYPE_A, JERK_CX[k], JERK_CY, 4, 4);
		std::snprintf(msg, sizeof(msg), "jerk body %d spawned", k);
		harness::check(spawn_batch(body, 1) == 16, msg);
		const double dy = LAT_D * 0.8660254;
		const double y0 = JERK_CY - 0.5 * dy * 4.0;
		harness::check(spawn_one(JERK_B[k],
			hex_right_edge(JERK_CX[k], 4) + 3.2, y0 + 2.0 * dy), "mutagen parked");
	}
	for (int i = 0; i < 2; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	// Identities before any chemistry.
	std::set<uint32_t> e_tags, pair_tags;
	std::set<uint32_t> jerk_tags[3];
	std::set<std::pair<uint32_t, uint32_t>> e_pairs0, pair_pairs0, jerk_pairs0[3];
	{
		std::vector<MolRec> mols;
		if (harness::check(collect_mols("bi_pre", mols), "pre dump correlates")) {
			for (const auto& m : mols) {
				if (m.type == TYPE_E) e_tags.insert(m.tag);
				if (m.type == TYPE_A && std::abs(m.wy - REPAR_CY) < 15.0)
					pair_tags.insert(m.tag);
				if (m.type == TYPE_A && std::abs(m.wy - JERK_CY) < 12.0)
					for (int k = 0; k < 3; ++k)
						if (std::abs(m.wx - JERK_CX[k]) < 12.0) jerk_tags[k].insert(m.tag);
			}
			harness::check(e_tags.size() == 36, "E body holds 36 tags");
			harness::check(pair_tags.size() == 2, "reparam pair holds 2 tags");
			bool jt = true;
			for (int k = 0; k < 3; ++k) jt &= (jerk_tags[k].size() == 16);
			harness::check(jt, "jerk bodies hold 16 tags each");
		}
		size_t mm = 1;
		harness::check(collect_pairs_among("bi_pre2", e_tags, e_pairs0, mm)
			&& !e_pairs0.empty(), "E body bonded");
		harness::check(collect_pairs_among("bi_pre3", pair_tags, pair_pairs0, mm)
			&& pair_pairs0.size() == 1, "reparam pair bonded (1 bond)");
		for (int k = 0; k < 3; ++k) {
			collect_pairs_among("bi_pre4", jerk_tags[k], jerk_pairs0[k], mm);
			std::snprintf(msg, sizeof(msg), "jerk body %d bonded (%zu pairs)",
				k, jerk_pairs0[k].size());
			harness::check(!jerk_pairs0[k].empty(), msg);
		}
	}

	// ---- run until the mutagens fire (maturity ramp + contact) ----
	SECTION("B: reparameterization — the bond survives, the deepening is credited");
	{
		bool fired = false;
		std::vector<MolRec> mols;
		for (int burst = 0; burst < 40 && !fired; ++burst) {
			for (int i = 0; i < 10; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			if (!collect_mols("bi_poll", mols)) continue;
			size_t c_n = 0;
			for (const auto& m : mols) {
				if (m.type == TYPE_C1 && std::abs(m.wy - REPAR_CY) < 15.0) ++c_n;
				}
			bool jerks = true;
			for (int k = 0; k < 3; ++k) {
				size_t ck = 0;
				for (const auto& m : mols)
					if (m.type == JERK_C[k] && std::abs(m.wy - JERK_CY) < 12.0) ++ck;
				jerks &= (ck >= 1);
			}
			fired = (c_n >= 1) && jerks;
		}
		harness::check(fired, "all mutagens fired (C1 + three jerk products)");

		const MolRec* c1 = nullptr;
		for (const auto& m : mols)
			if (m.type == TYPE_C1 && std::abs(m.wy - REPAR_CY) < 15.0) c1 = &m;
		if (harness::check(c1 != nullptr, "reparam C1 present")) {
			harness::check(pair_tags.count(c1->tag) != 0,
				"C1 kept the mutated node's tag (identity = the node)");
			std::snprintf(msg, sizeof(msg),
				"well deepening CREDITED (e_int(C1) = %u quanta > 2000)", c1->e_int);
			harness::check(c1->e_int > 2000u, msg);
		}
		std::set<std::pair<uint32_t, uint32_t>> pair_now;
		size_t mm = 1;
		if (harness::check(collect_pairs_among("bi_b1", pair_tags, pair_now, mm),
			"reparam pair dump")) {
			harness::check(pair_now == pair_pairs0,
				"the A-C1 bond SURVIVED the mutation (same tag pair)");
			harness::check(mm == 0, "reparam mirrors intact");
		}
	}

	SECTION("C: cold etchers are HELD by the rupture debt");
	{
		// The window above ran ~hundreds of updates with three mature cold
		// F's parked at contact with the E surface — the debt gate must have
		// refused every candidate pair.
		std::vector<MolRec> mols;
		if (harness::check(collect_mols("bi_c", mols), "etch-cold dump correlates")) {
			size_t e_alive = 0, f_alive = 0, g_here = 0;
			for (const auto& m : mols) {
				if (m.type == TYPE_E) ++e_alive;
				if (m.type == TYPE_F && std::abs(m.wy - ETCH_CY) < 20.0) ++f_alive;
				if (m.type == TYPE_G && std::abs(m.wy - ETCH_CY) < 20.0) ++g_here;
			}
			std::snprintf(msg, sizeof(msg),
				"the surface HOLDS cold (E %zu of 36, F %zu of 3, G %zu)",
				e_alive, f_alive, g_here);
			harness::check(e_alive == 36 && f_alive == 3 && g_here == 0, msg);
		}
	}

	SECTION("E: dSigma jerk stand (cap calibration soak)");
	{
		for (int i = 0; i < 300; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		for (int k = 0; k < 3; ++k) {
			std::set<std::pair<uint32_t, uint32_t>> now;
			size_t mm = 1;
			collect_pairs_among("bi_e", jerk_tags[k], now, mm);
			size_t lost = 0;
			for (const auto& p : jerk_pairs0[k]) if (!now.count(p)) ++lost;
			std::snprintf(msg, sizeof(msg),
				"jerk body %d (dSigma %s) holds its graph (%zu of %zu pairs lost)",
				k, k == 0 ? "+0%" : (k == 1 ? "+12%" : "+24%"),
				lost, jerk_pairs0[k].size());
			harness::check(lost == 0, msg);
			harness::check(mm == 0, "jerk mirrors intact");
		}
	}

	SECTION("D: fast etchers PAY the debt — the surface burns, obituaries clean up");
	{
		// Launch point: 4.8 off the edge — OUTSIDE the reaction radius (4.0)
		// at spawn, and the intro-λ ramp (~30 updates) expires just as the
		// projectile (0.045 units/update) enters the window at full speed
		// (rel-KE ~50 + the pair-well boost > the 24-36 surface debt).
		const double dy = LAT_D * 0.8660254;
		const double y0 = ETCH_CY - 0.5 * dy * 6.0;
		const double fx = hex_right_edge(10.37, 6) + 4.8;
		for (int r = 0; r < 3; ++r) {
			harness::check(spawn_one(TYPE_F, fx, y0 + (2 * r) * dy, -4.5f, 0.0f),
				"fast F launched");
		}
		size_t e_alive = 36;
		for (int burst = 0; burst < 12; ++burst) {
			for (int i = 0; i < 10; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			std::vector<MolRec> mols;
			if (!collect_mols("bi_d", mols)) continue;
			e_alive = 0;
			for (const auto& m : mols) if (m.type == TYPE_E) ++e_alive;
			if (e_alive < 36) break;
		}
		std::snprintf(msg, sizeof(msg),
			"fast etchers BURNED the surface (E %zu of 36)", e_alive);
		harness::check(e_alive < 36, msg);
		// Necrology: each projectile burns exactly ONE node (F itself mutates
		// into G on its event), but the three hits SPREAD over ~30 updates
		// (per-row LJ differences) and each death's obituaries are consumed
		// by the NEXT update's prune — settle well past the last possible
		// hit before the zombie sweep.
		for (int i = 0; i < 40; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		std::vector<MolRec> mols;
		std::set<uint32_t> live_e;
		if (harness::check(collect_mols("bi_d2", mols), "etch-hot dump correlates")) {
			for (const auto& m : mols)
				if (e_tags.count(m.tag)) live_e.insert(m.tag);
		}
		std::set<std::pair<uint32_t, uint32_t>> pairs;
		size_t mm = 1;
		if (harness::check(collect_pairs_among("bi_d3", e_tags, pairs, mm),
			"etch-hot pair dump")) {
			size_t zombies = 0;
			for (const auto& p : pairs) {
				if (e_tags.count(p.first) && !live_e.count(p.first)) ++zombies;
				if (e_tags.count(p.second) && !live_e.count(p.second)) ++zombies;
			}
			std::snprintf(msg, sizeof(msg),
				"no zombie halves after the deaths (%zu refs to dead tags)", zombies);
			harness::check(zombies == 0, msg);
			harness::check(mm == 0, "surviving rows keep both halves");
		}
	}
	SimAPI_Shutdown();

	SECTION("F: determinism x2 — etching across a domain seam");
	{
		std::string b1, b2, m1, m2;
		for (int run = 1; run <= 2; ++run) {
			if (!harness::check(init_world(), "determinism run initialized")) break;
			const int n = settle_fill("bi_det_settle.lmol");
			harness::check(n > 0, "determinism run settled");
			harness::check(SimAPI_RemoveMolecules(-45.0, -80.0, 45.0, -45.0, 0) != 0,
				"det band cleared");
			SimAPI_Update();
			cudaDeviceSynchronize();
			// The body straddles x = 0 (the domain seam).
			std::vector<SpawnMoleculeRequest> body;
			build_hex(body, TYPE_E, 0.0, ETCH_CY, 6, 6);
			harness::check(spawn_batch(body, 1) == 36, "det seam body spawned");
			const double dy = LAT_D * 0.8660254;
			const double y0 = ETCH_CY - 0.5 * dy * 6.0;
			const double fx = hex_right_edge(0.0, 6) + 4.8;
			for (int r = 0; r < 3; ++r) {
				harness::check(spawn_one(TYPE_F, fx, y0 + (2 * r) * dy, -4.5f, 0.0f),
					"det fast F launched");
			}
			for (int i = 0; i < 60; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string bp = harness::out_path(std::string("bi_det_r") + std::to_string(run) + ".lbnd");
			const std::string mp = harness::out_path(std::string("bi_det_r") + std::to_string(run) + ".lmol");
			harness::check(SimAPI_DebugDumpBonds(bp.c_str(), 0) != 0, "det bond dump");
			harness::check(SimAPI_DebugDumpMolecules(mp.c_str(), 0) != 0, "det molecule dump");
			if (run == 1) { b1 = bp; m1 = mp; } else { b2 = bp; m2 = mp; }
			SimAPI_Shutdown();
		}
		harness::check(files_equal(m1, m2), "molecule dumps byte-identical");
		harness::check(files_equal(b1, b2), "bond dumps byte-identical");
	}

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
