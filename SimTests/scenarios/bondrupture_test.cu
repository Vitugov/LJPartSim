// ============================================================================
// bondrupture_test.cu — the bond RUPTURE gate (docs/bond_dynamics_plan.md §B4)
//
// World: bondLatticeFill with bonds ENABLED and rupture ENABLED. Bonds are
// forceless, the lattice drifts (temp), pairs stretch past the 2.5σ forced
// cut (package 2-minimal 2026-08-01; was 2σ) and the fused resolve prunes
// them EVERY update.
//
// The EXACT gate (no threshold margin — the В2(б) canonical frame makes it
// possible): positions are Stage-constant, so an LMOL dump taken after
// update N carries BIT-EXACTLY the home bits update N+1's prune will read.
// The CPU replays the SAME __host__ __device__ formula (bond_canonical_frame)
// over the LBND_N pair set -> the expected survivor multiset must EQUAL the
// LBND_{N+1} multiset EXACTLY. Mirror check: both halves of every ruptured
// bond die in the SAME update (the В2 symmetry gate — this is what the
// canonical frame buys). Determinism: the whole scene x2 byte-identical.
//
// The conservation counterpart (rupture OFF) is the untouched bondstorage.
// ============================================================================

#include <algorithm>
#include <array>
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
#include "physics/bond/bond_canonical_frame.cuh"
#include "data_set/structures/base_types_declaration.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "scenarios/bondrupture_test.h"

using namespace particle_craft::core::shared;

namespace bondrupture_test {

constexpr int    FILL_TYPE   = 3;      // water (single-site)
constexpr float  FILL_DENS   = 0.4f;
constexpr float  FILL_TEMP   = 1.5f;   // real drift -> real ruptures
constexpr unsigned FILL_SEED = 0xB07D5EEDu;
constexpr double VIEW        = 300.0;
constexpr float  TYPE_SIGMA  = 3.166f; // substances.json type-3 (Water) site

// The DEVICE-exact cut: sigma_half goes through the int8 ScalarFP quantizer
// (lj_types_builder: sigma / 2 -> sigma_half_t -> to_float), then
// cut = 2.5*(sh + sh) — the same expression tree as the fused kernel's
// (package 2-minimal 2026-08-01: the cut moved 2σ -> 2.5σ).
inline float device_exact_cut()
{
	const float sh = particle_craft::data_set::sigma_half_t(TYPE_SIGMA / 2.0f).to_float();
	return 2.5f * (sh + sh);
}

// One bond half key: (own tag, own ord, partner tag, partner ord), smaller
// endpoint first — both halves map to the same key (the bondstorage idiom).
using PairKey = std::array<uint32_t, 4>;

struct BondEnd { uint32_t tag; uint8_t ord; int dom_x, dom_y; float2 pos; };

struct WorldSnap {
	LbndDump bonds;
	LmolDump mols;
	// tag -> (domain offset, molecule position home bits)
	std::map<uint32_t, BondEnd> by_tag;
};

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
	p.latticeBonds      = 1;
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled = 1;
	// О10 (variant Г patch P1): bond ⇒ energy. The exact survivor gate is
	// untouched (the prune reads position bits only); ⟨e_int⟩ ≈ c·T·128 ≈
	// 1900 raw ≪ E_lo_q = 26 624 (В5(б) window arithmetic — checked below);
	// the byte-determinism section C moves to the EMPIRICAL D1 class (the
	// exchange rides the scene; react_energy precedent).
	phys.energy.enabled = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	return SimAPI_Initialize(s) != 0;
}

// В5(б) arithmetic (the О10 migration gate) — the bondstorage twin.
constexpr uint32_t MELT_E_LO_RAW = 26624;   // 20.8 * c(10) * 128 (type-3 card)

bool check_buffer_arithmetic(const LmolDump& mols, const char* label)
{
	char msg[160];
	uint64_t sum = 0, count = 0;
	for (const LmolDomain& d : mols.domains) {
		for (uint32_t e : d.e_int) { sum += e; ++count; }
	}
	const double mean = count > 0 ? static_cast<double>(sum) / count : 0.0;
	std::snprintf(msg, sizeof(msg),
		"%s: mean e_int %.0f raw in (0, E_lo/4) — B5(b) arithmetic, exchange live",
		label, mean);
	return harness::check(count > 0 && mean > 0.0 && mean < MELT_E_LO_RAW / 4.0, msg);
}

// The bondstorage no-tick settle poll (F13-R9: a fixed command schedule).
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

bool take_snap(const char* tag, WorldSnap& out)
{
	const std::string bpath = harness::out_path(std::string("rup_") + tag + ".lbnd");
	const std::string mpath = harness::out_path(std::string("rup_") + tag + ".lmol");
	if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0)) return false;
	if (!SimAPI_DebugDumpMolecules(mpath.c_str(), 0)) return false;
	if (!load_lbnd_dump(bpath.c_str(), out.bonds) || !load_lmol_dump(mpath.c_str(), out.mols))
		return false;

	// tag -> home bits (tags are globally unique — the bondstorage invariant).
	out.by_tag.clear();
	if (out.bonds.domains.size() != out.mols.domains.size()) return false;
	for (size_t di = 0; di < out.bonds.domains.size(); ++di) {
		const LbndDomain& bd = out.bonds.domains[di];
		const LmolDomain& md = out.mols.domains[di];
		if (bd.mol_count != md.pos.size()) return false;
		for (uint32_t i = 0; i < bd.mol_count; ++i) {
			BondEnd e{};
			e.tag = bd.bond_tag[i];
			e.ord = 0;                       // single-site scene
			e.dom_x = bd.offset.x;
			e.dom_y = bd.offset.y;
			e.pos = md.pos[i];
			out.by_tag[e.tag] = e;
		}
	}
	return true;
}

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

// The CPU replay of the fused kernel's prune over one pair, from home bits.
bool pair_survives(const WorldSnap& snap, const PairKey& k, float cut, bool& known)
{
	namespace bond = particle_craft::physics_engine::bond;
	const auto it_a = snap.by_tag.find(k[0]);
	const auto it_b = snap.by_tag.find(k[2]);
	if (it_a == snap.by_tag.end() || it_b == snap.by_tag.end()) { known = false; return true; }
	known = true;

	bond::BondEndpoint ea{}, eb{};
	ea.pos = it_a->second.pos;
	ea.cos_sin = make_float2(1.0f, 0.0f);   // single-site: rel (0,0) rotates to exact 0
	ea.rel_pos = make_float2(0.0f, 0.0f);
	ea.dom_x = it_a->second.dom_x; ea.dom_y = it_a->second.dom_y;
	ea.tag = k[0]; ea.ord = static_cast<uint8_t>(k[1]);
	eb.pos = it_b->second.pos;
	eb.cos_sin = make_float2(1.0f, 0.0f);
	eb.rel_pos = make_float2(0.0f, 0.0f);
	eb.dom_x = it_b->second.dom_x; eb.dom_y = it_b->second.dom_y;
	eb.tag = k[2]; eb.ord = static_cast<uint8_t>(k[3]);

	return !(bond::bond_pair_r2(ea, eb) > cut * cut);
}

std::string dump_pair(const std::string& base, int run)
{
	// One determinism artifact per run: LBND after the full schedule.
	const std::string path = harness::out_path(base + "_r" + std::to_string(run) + ".lbnd");
	SimAPI_DebugDumpBonds(path.c_str(), 0);
	return path;
}

bool files_equal(const std::string& a, const std::string& b)
{
	std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
	if (!fa || !fb) return false;
	std::vector<char> va((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
	std::vector<char> vb((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
	return !va.empty() && va == vb;
}

} // namespace bondrupture_test

int RunBondRupture()
{
	using namespace bondrupture_test;
	std::cout << "\n=== Bond rupture gate (bondrupture) ===" << std::endl;
	char msg[160];

	const float cut = device_exact_cut();
	std::cout << "  device-exact cut = " << cut << " (nominal 2.5*sigma = "
	          << 2.5f * TYPE_SIGMA << ")" << std::endl;

	SECTION("A: init (bonds + rupture enabled)");
	if (!harness::check(init_world(), "world initialized (rupture on)")) {
		return harness::summary();
	}
	const int n0 = settle_fill("rup_settle.lmol");
	std::snprintf(msg, sizeof(msg), "fill settled (%d molecules)", n0);
	if (!harness::check(n0 > 0, msg)) { SimAPI_Shutdown(); return harness::summary(); }
	for (int i = 0; i < 3; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	WorldSnap snap0;
	harness::check(take_snap("0", snap0), "initial snapshot dumped");
	auto pairs0 = collect_pairs(snap0.bonds);
	std::snprintf(msg, sizeof(msg), "bonds alive after first prunes (%zu half-records)", pairs0.size());
	harness::check(!pairs0.empty(), msg);
	mirror_ok(pairs0, "A");

	SECTION("B: exact survivor set, three measured rounds");
	size_t total_cut = 0, total_kept = 0, unknown = 0;
	std::vector<PairKey> prev_pairs = pairs0;
	WorldSnap prev_snap = std::move(snap0);
	for (int round = 0; round < 3; ++round) {
		// Drift, then ONE measured update: prev_snap's LMOL home bits ARE the
		// Stage bytes of the measured update's prune (positions move only in
		// the narrow loop; the catalog moves only at the Stage prune).
		for (int i = 0; i < 40; ++i) SimAPI_Update();
		cudaDeviceSynchronize();
		WorldSnap before;
		std::snprintf(msg, sizeof(msg), "round %d pre-snapshot", round);
		if (!harness::check(take_snap(("b" + std::to_string(round)).c_str(), before), msg)) break;
		const auto before_pairs = collect_pairs(before.bonds);
		mirror_ok(before_pairs, "B/pre");

		SimAPI_Update();
		cudaDeviceSynchronize();
		WorldSnap after;
		std::snprintf(msg, sizeof(msg), "round %d post-snapshot", round);
		if (!harness::check(take_snap(("a" + std::to_string(round)).c_str(), after), msg)) break;
		const auto after_pairs = collect_pairs(after.bonds);
		mirror_ok(after_pairs, "B/post");

		// CPU expectation: exact replay of the prune over the before-set.
		std::vector<PairKey> expect;
		for (const PairKey& k : before_pairs) {
			bool known = true;
			const bool survives = pair_survives(before, k, cut, known);
			if (!known) { ++unknown; expect.push_back(k); continue; }
			if (survives) expect.push_back(k);
		}
		std::sort(expect.begin(), expect.end());

		const size_t cut_now = before_pairs.size() - expect.size();
		total_cut += cut_now;
		total_kept += expect.size();
		std::snprintf(msg, sizeof(msg),
			"round %d survivor multiset EXACT (%zu kept, %zu cut)", round, expect.size(), cut_now);
		harness::check(expect == after_pairs, msg);
		std::cout << "  round " << round << ": " << before_pairs.size() << " -> "
		          << after_pairs.size() << " half-records (" << cut_now << " cut)" << std::endl;

		prev_pairs = after_pairs;
		prev_snap = std::move(after);
	}
	std::snprintf(msg, sizeof(msg), "ruptures actually happened (%zu total cut)", total_cut);
	harness::check(total_cut > 0, msg);
	std::snprintf(msg, sizeof(msg), "no unknown endpoints in the replay (%zu)", unknown);
	harness::check(unknown == 0, msg);
	check_buffer_arithmetic(prev_snap.mols, "B");
	SimAPI_Shutdown();

	SECTION("C: determinism x2 (rupture path in the D1 scope)");
	{
		std::string d1, d2;
		for (int run = 1; run <= 2; ++run) {
			if (!harness::check(init_world(), "determinism run initialized")) break;
			settle_fill("rup_settle_c.lmol");
			for (int i = 0; i < 60; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			const std::string p = dump_pair("rup_det", run);
			if (run == 1) d1 = p; else d2 = p;
			SimAPI_Shutdown();
		}
		harness::check(files_equal(d1, d2), "rupture-path bond dumps byte-identical");
	}

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
