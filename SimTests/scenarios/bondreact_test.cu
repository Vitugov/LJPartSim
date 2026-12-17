// ============================================================================
// bondreact_test.cu — bonds × reactions minimal-patch gates
// (docs/bond_reactions_plan.md R6, docs/bond_reactions_report.md).
//
// Sections:
//  A) init: a world with bond.enabled + formation + energy + a reaction
//     catalog comes up at all (the former В7 loud reject).
//  B) the surface RUSTS in place (part B inheritance — supersedes the part-A
//     «lattice inertness» reading of this scene): a bonded auto-hex body of
//     type A next to a reacting A+B gas mix IN THE SAME DOMAIN — gas A
//     mutates where it flies, surface A mutates ON ITS NODE: every tag
//     survives, the pair graph is byte-unchanged (tag-addressed rows), the
//     nodes stay on the lattice, and some of them are type C afterwards.
//  C) products first-class: an ISOLATED A+B micro-pair in a far cleared band
//     — the product C has no exchange partners, so its e_int stays at the
//     deposit and the bake freezes in the deadband: tag != 0 and
//     liq == f(e_int) hold EXACTLY (host mirror of the builder + kernel
//     arithmetic), any time after the birth.
//  D) E3 catalog integrity: after the reaction bursts the LBND dump must be
//     structurally sound (mol_to_sites <-> site_to_mol backrefs, live-row
//     ownership, pair mirrors) — the scatter rebuilds FROM the E3 output, so
//     a broken donor swap surfaces here as graph/mirror damage.
//  E) determinism ×2: full re-init, same command schedule, LMOL+LBND dumps
//     byte-identical.
//
// World: UniformFill type D (inert, non-participating, bondable:false) as the
// settle signal; custom 4-type catalog (A bondable reagent, B plain reagent,
// C bondable product with its own melt window, D background); one rule
// A+B -> C, deltaE sized to land the product INSIDE C's melt window (the
// anchor check is nontrivial: liq != 0 and != FULL).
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
#include "scenarios/bondreact_test.h"

using namespace particle_craft::core::shared;

namespace bondreact_test {

constexpr int TYPE_A = 0;   // bondable reagent (body + gas)
constexpr int TYPE_B = 1;   // plain reagent
constexpr int TYPE_C = 2;   // bondable product (own melt window)
constexpr int TYPE_D = 3;   // inert background (settle signal)

constexpr float  SIGMA_A   = 3.0f;
constexpr float  LATTICE_D = 1.12246f * SIGMA_A;   // LJ minimum spacing
constexpr double VIEW      = 300.0;

// C's melt window (the host mirror below MUST match these numbers). The
// rule's deltaE = 220 (stock chemistry: chemicalEnergy(A) = 220) is sized to
// land the deposit INSIDE it: e_raw ~ 220*128 = 28160 vs [26624, 29952].
constexpr float C_T_LO = 20.8f;
constexpr float C_T_HI = 23.4f;
constexpr float C_HEAT = 10.0f;

const char* BR_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } },
    { "name": "CoreB", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "00FF00", "size": 3.0 },
    { "name": "CoreC", "mass": 20.0, "sigma": 3.4, "epsilon": 40.0, "color": "0000FF", "size": 3.4,
      "bond": { "eps_B": 195.0, "alpha_bar": 6.0 } },
    { "name": "CoreD", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "888888", "size": 3.0 }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "chemicalEnergy": 220.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "B", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "00FF00", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "C", "momentOfInertia": 0.0, "bondable": true, "c": 10,
      "melt_window": { "T_lo": 20.8, "T_hi": 23.4 }, "color": "0000FF", "size": 3.4,
      "sites": [ { "atom": "CoreC", "x": 0.0, "y": 0.0 } ] },
    { "name": "D", "momentOfInertia": 0.0, "bondable": false, "c": 10, "color": "888888", "size": 3.0,
      "sites": [ { "atom": "CoreD", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

const char* BR_RULES = R"json({
  "version": 1,
  "reactions": [
    { "name": "ab-fuse",
      "fusion": { "a": "A", "b": "B", "products": ["C"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0, "deltaE": 220.0 }
  ]
})json";

static bool init_world()
{
	if (SimAPI_SetSubstances(BR_SUBSTANCES) == 0) {
		std::cerr << "  SetSubstances failed" << std::endl;
		return false;
	}
	if (SimAPI_SetReactions(BR_RULES) == 0) {
		std::cerr << "  SetReactions failed" << std::endl;
		return false;
	}
	UniformFillStrategyParameters p{};
	p.particleType      = TYPE_D;
	p.densityFactor     = 0.05f;
	p.temperatureFactor = 2.0f;
	p.seed              = 0xB0DDAC7u;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled   = 1;
	phys.bond.formation = 1;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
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

// Auto-hex body requests (the solidauth patch geometry).
static void build_hex(std::vector<SpawnMoleculeRequest>& reqs, int type,
                      double cx, double cy, int w, int h)
{
	const double dy = LATTICE_D * 0.8660254;
	const double x0 = cx - 0.5 * LATTICE_D * w;
	const double y0 = cy - 0.5 * dy * h;
	reqs.clear();
	reqs.reserve(static_cast<size_t>(w) * h);
	for (int j = 0; j < h; ++j) {
		for (int i = 0; i < w; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = type;
			r.worldX = x0 + i * LATTICE_D + ((j % 2 == 0) ? LATTICE_D * 0.5 : 0.0);
			r.worldY = y0 + j * dy;
			reqs.push_back(r);
		}
	}
}

// Checkerboard A/B gas grid (square lattice — every A has B contacts inside
// the reaction radius 4.0 > LATTICE_D).
static void build_gas_mix(std::vector<SpawnMoleculeRequest>& reqs,
                          double cx, double cy, int w, int h)
{
	const double x0 = cx - 0.5 * LATTICE_D * w;
	const double y0 = cy - 0.5 * LATTICE_D * h;
	reqs.clear();
	reqs.reserve(static_cast<size_t>(w) * h);
	for (int j = 0; j < h; ++j) {
		for (int i = 0; i < w; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = ((i + j) % 2 == 0) ? TYPE_A : TYPE_B;
			r.worldX = x0 + i * LATTICE_D;
			r.worldY = y0 + j * LATTICE_D;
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

struct MolRec { uint16_t type; uint32_t tag; uint16_t liq; uint32_t e_int;
                uint8_t lambda_raw; double wx, wy; };

// Correlated LBND+LMOL sweep (slot-aligned per domain — the bondstorage
// invariant); world = domain offset * 75 + local.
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
				md.e_int[i], md.lambda_raw[i],
				bd.offset.x * 75.0 + md.pos[i].x,
				bd.offset.y * 75.0 + md.pos[i].y });
		}
	}
	return true;
}

// Canonical (min-tag, max-tag) pair set restricted to a tag set.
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

// D-section structural sweep: span <-> backref consistency over the whole
// catalog (the dump runs the canonical prep, so the scatter has rebuilt the
// layout FROM the E3 output — a broken donor swap lands here).
static size_t catalog_structural_faults(const char* name)
{
	const std::string bp = harness::out_path(std::string(name) + ".lbnd");
	LbndDump b;
	if (!SimAPI_DebugDumpBonds(bp.c_str(), 0) || !load_lbnd_dump(bp.c_str(), b))
		return static_cast<size_t>(-1);
	size_t bad = 0;
	for (const auto& d : b.domains) {
		for (uint32_t i = 0; i < d.mol_count; ++i) {
			const LbndPair span = d.mol_to_sites[i];
			for (uint16_t k = 0; k < span.b; ++k) {
				const uint32_t r = static_cast<uint32_t>(span.a) + k;
				if (r >= d.total_rows) { ++bad; continue; }
				const LbndPair ref = d.site_to_mol[r];
				if (ref.a != i || ref.b != k) ++bad;
			}
		}
		for (uint32_t r = 0; r < d.total_rows; ++r) {
			if (d.partner_count[r] == 0) continue;
			const LbndPair ref = d.site_to_mol[r];
			if (ref.a >= d.mol_count) { ++bad; continue; }
			const LbndPair span = d.mol_to_sites[ref.a];
			if (r < span.a || r >= static_cast<uint32_t>(span.a) + span.b) ++bad;
		}
	}
	return bad;
}

// Host mirror of liq = f(e): the builder arithmetic (molecule_liq_bounds
// builder — e_low_raw = T_lo*c*128, scale = 65535/span) + the kernel formula
// (bond_liq_anchor.cuh — trunc toward zero, clamp). Two-op float chains, no
// FMA contraction — bit-identical to the device by construction.
static uint16_t host_liq_from_e(uint32_t e_raw)
{
	const float e_low_raw  = C_T_LO * C_HEAT * 128.0f;
	const float e_high_raw = C_T_HI * C_HEAT * 128.0f;
	const float scale = 65535.0f / (e_high_raw - e_low_raw);
	const float liq_f = (static_cast<float>(e_raw) - e_low_raw) * scale;
	const int t = static_cast<int>(liq_f);
	return static_cast<uint16_t>(std::min(65535, std::max(0, t)));
}

static bool files_equal(const std::string& a, const std::string& b)
{
	std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
	if (!fa || !fb) return false;
	std::vector<char> ba((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
	std::vector<char> bb((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
	return ba == bb;
}

// The shared scene: cleared bands, bonded body + adjacent gas mix (one
// domain), isolated micro-pair in the far band. Returns false on setup
// failure. Used by the main sections AND the determinism runs.
static bool stage_scene()
{
	if (SimAPI_RemoveMolecules(-45.0, -80.0, 45.0, -45.0, 0) == 0) return false;
	if (SimAPI_RemoveMolecules(-45.0, 45.0, 45.0, 80.0, 0) == 0) return false;
	SimAPI_Update();
	cudaDeviceSynchronize();
	std::vector<SpawnMoleculeRequest> body, gas;
	build_hex(body, TYPE_A, 10.37, -60.37, 6, 6);
	// The gas mix reacts INTERNALLY (checkerboard contacts, probability 1) —
	// its B molecules never survive long enough to reach the body, and a
	// gas B's pairing note points at its NEAREST neighbour, which is the
	// gas lattice itself. The RUST LINE below gives the surface its own
	// reagents: three lone B's 3.2 units off the even-row edge nodes —
	// closer to the body than to anything else, so the mutual notes pair
	// them WITH the surface. The mix starts 4.3 away from the line (outside
	// the reaction radius).
	build_gas_mix(gas, 36.37, -60.37, 6, 6);
	if (spawn_batch(body, /*autoBonds*/1) != static_cast<int>(body.size())) return false;
	if (spawn_batch(gas, 0) != static_cast<int>(gas.size())) return false;
	{
		const double dy = LATTICE_D * 0.8660254;
		const double y0 = -60.37 - 0.5 * dy * 6.0;
		std::vector<SpawnMoleculeRequest> rust(3);
		for (int r = 0; r < 3; ++r) {
			rust[r] = SpawnMoleculeRequest{};
			rust[r].moleculeTypeId = TYPE_B;
			rust[r].worldX = 22.0;
			rust[r].worldY = y0 + (2 * r) * dy;
		}
		if (spawn_batch(rust, 0) != 3) return false;
	}
	SpawnMoleculeRequest pair2[2] = {};
	pair2[0].moleculeTypeId = TYPE_A; pair2[0].worldX = 0.37;             pair2[0].worldY = 60.37;
	pair2[1].moleculeTypeId = TYPE_B; pair2[1].worldX = 0.37 + LATTICE_D; pair2[1].worldY = 60.37;
	SpawnResult pres[2] = {};
	if (SimAPI_SpawnMolecules(pair2, 2, pres, 0, nullptr, 0, 0) != 2) return false;
	for (int i = 0; i < 2; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	return true;
}

}   // namespace bondreact_test

int RunBondReact()
{
	using namespace bondreact_test;
	std::cout << "\n=== Bonds x reactions gates (bondreact) ===" << std::endl;
	char msg[256];

	SECTION("A: init — bonds + formation + energy + reactions (the former B7)");
	if (!harness::check(init_world(), "world initialized with a live reaction catalog")) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::cerr << "  Initialize: " << buf << std::endl;
		return harness::summary();
	}
	const int n0 = settle_fill("br_settle.lmol");
	std::snprintf(msg, sizeof(msg), "fill settled (%d molecules)", n0);
	if (!harness::check(n0 > 0, msg)) { SimAPI_Shutdown(); return harness::summary(); }

	if (!harness::check(stage_scene(), "scene staged (body + gas mix + micro-pair)")) {
		SimAPI_Shutdown(); return harness::summary();
	}

	// The body's identity before any reaction (tags + graph + positions).
	std::set<uint32_t> body_tags;
	std::map<uint32_t, std::pair<double, double>> body_pos0;
	std::set<std::pair<uint32_t, uint32_t>> body_pairs0;
	{
		std::vector<MolRec> mols;
		if (harness::check(collect_mols("br_pre", mols), "pre-burst dump correlates")) {
			for (const auto& m : mols)
				if (m.type == TYPE_A && std::abs(m.wy + 60.37) < 15.0 && m.wx < 21.0) {
					body_tags.insert(m.tag);
					body_pos0[m.tag] = { m.wx, m.wy };
				}
			std::snprintf(msg, sizeof(msg), "body holds its 36 tagged (%zu)", body_tags.size());
			harness::check(body_tags.size() == 36, msg);
		}
		size_t mm = 1;
		harness::check(collect_pairs_among("br_pre2", body_tags, body_pairs0, mm)
			&& !body_pairs0.empty(), "body is internally bonded before the bursts");
		harness::check(mm == 0, "body rows keep both halves (mirror)");
	}

	SECTION("B: the surface RUSTS in place (part B inheritance)");
	int committed = 0, dropped = 0;
	size_t c_gas = 0, c_micro = 0;
	{
		int bursts = 0;
		for (; bursts < 40; ++bursts) {
			for (int i = 0; i < 10; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			SimAPI_DebugGetCollisionCounters(&committed, &dropped);
			std::vector<MolRec> mols;
			if (!collect_mols("br_poll", mols)) continue;
			c_gas = c_micro = 0;
			for (const auto& m : mols) {
				if (m.type != TYPE_C) continue;
				if (std::abs(m.wy + 60.37) < 20.0) ++c_gas;
				if (std::abs(m.wy - 60.37) < 20.0) ++c_micro;
			}
			if (committed > 0 && c_gas > 0 && c_micro > 0) break;
		}
		std::snprintf(msg, sizeof(msg),
			"gas mix reacted (committed %d, %zu C in the gas band, %d bursts)",
			committed, c_gas, bursts + 1);
		harness::check(committed > 0 && c_gas > 0, msg);
		std::snprintf(msg, sizeof(msg), "micro-pair reacted (%zu C in the far band)", c_micro);
		harness::check(c_micro == 1, msg);
		harness::check(dropped == 0, "no capacity drops");
	}
	{
		// Part B: a bonded A is a REAGENT now — the surface node MUTATES in
		// place into C, keeping its tag, its bonds and its lattice position
		// (identity = the node). The old «inertness» claims become the
		// inheritance claims: same tags, same graph, same places — new types.
		std::vector<MolRec> mols;
		std::set<uint32_t> body_now;
		size_t rusted = 0;
		double max_disp = 0.0;
		if (harness::check(collect_mols("br_post", mols), "post-burst dump correlates")) {
			for (const auto& m : mols) {
				if (!body_tags.count(m.tag)) continue;
				body_now.insert(m.tag);
				if (m.type == TYPE_C) ++rusted;
				const auto& p0 = body_pos0[m.tag];
				const double dx = m.wx - p0.first, dy = m.wy - p0.second;
				max_disp = std::max(max_disp, std::sqrt(dx * dx + dy * dy));
			}
			std::snprintf(msg, sizeof(msg),
				"every node survives its chemistry (%zu of %zu tags alive)",
				body_now.size(), body_tags.size());
			harness::check(body_now.size() == body_tags.size(), msg);
			std::snprintf(msg, sizeof(msg),
				"the surface RUSTED in place (%zu body nodes are C now)", rusted);
			harness::check(rusted > 0, msg);
			std::snprintf(msg, sizeof(msg),
				"nodes stayed on the lattice (max drift %.2f < 1.5; the old COM "
				"placement would displace a mutant ~half the gas gap)", max_disp);
			harness::check(max_disp < 1.5, msg);
		}
		std::set<std::pair<uint32_t, uint32_t>> body_pairs1;
		size_t mm = 1;
		if (harness::check(collect_pairs_among("br_post2", body_tags, body_pairs1, mm),
			"post-burst pair dump")) {
			harness::check(body_pairs1 == body_pairs0,
				"body pair graph UNCHANGED through the mutations (tag-addressed rows)");
			harness::check(mm == 0, "post-burst mirrors intact");
		}
	}

	SECTION("C: products are first-class (tag + exact liq anchor)");
	{
		std::vector<MolRec> mols;
		if (harness::check(collect_mols("br_prod", mols), "product dump correlates")) {
			size_t c_total = 0, tagged = 0;
			for (const auto& m : mols) {
				if (m.type != TYPE_C) continue;
				++c_total;
				if (m.tag != 0u) ++tagged;
			}
			std::snprintf(msg, sizeof(msg),
				"every product carries a nonzero tag — inherited or minted "
				"(%zu of %zu C tagged)", tagged, c_total);
			harness::check(c_total > 0 && tagged == c_total, msg);

			// The exact anchor: the ISOLATED micro-product only — no exchange
			// partners since birth, e_int == the deposit, the bake freezes in
			// the deadband => liq == f(e) bit-exact.
			const MolRec* micro = nullptr;
			size_t micro_n = 0;
			for (const auto& m : mols)
				if (m.type == TYPE_C && std::abs(m.wy - 60.37) < 20.0) { micro = &m; ++micro_n; }
			std::snprintf(msg, sizeof(msg), "micro band holds exactly one C (%zu)", micro_n);
			if (harness::check(micro_n == 1 && micro != nullptr, msg)) {
				const uint16_t expect = host_liq_from_e(micro->e_int);
				std::snprintf(msg, sizeof(msg),
					"anchor is exact: liq %u == f(e_int %u) = %u",
					micro->liq, micro->e_int, expect);
				harness::check(micro->liq == expect, msg);
				std::snprintf(msg, sizeof(msg),
					"anchor is nontrivial (0 < %u < 65535; deposit inside C's window)",
					micro->liq);
				harness::check(micro->liq > 0 && micro->liq < 65535, msg);
			}
		}
	}

	SECTION("D: E3 catalog integrity after the bursts");
	{
		const size_t faults = catalog_structural_faults("br_struct");
		std::snprintf(msg, sizeof(msg),
			"catalog structurally sound (%zu span/backref faults)", faults);
		harness::check(faults == 0, msg);
	}
	SimAPI_Shutdown();

	SECTION("E: determinism x2 (reactions + bonds in one world)");
	{
		std::string b1, b2, m1, m2;
		for (int run = 1; run <= 2; ++run) {
			if (!harness::check(init_world(), "determinism run initialized")) break;
			const int n = settle_fill("br_det_settle.lmol");
			harness::check(n > 0, "determinism run settled");
			harness::check(stage_scene(), "determinism scene staged");
			for (int i = 0; i < 50; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string bp = harness::out_path(std::string("br_det_r") + std::to_string(run) + ".lbnd");
			const std::string mp = harness::out_path(std::string("br_det_r") + std::to_string(run) + ".lmol");
			harness::check(SimAPI_DebugDumpBonds(bp.c_str(), 0) != 0, "determinism bond dump");
			harness::check(SimAPI_DebugDumpMolecules(mp.c_str(), 0) != 0, "determinism molecule dump");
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
