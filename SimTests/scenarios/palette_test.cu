// ============================================================================
// palette — the type-palette gates (docs/type_palette_plan.md steps 2/5).
// See palette_test.h for the leg list.
// ============================================================================

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/scenario_utils.h"
#include <nlohmann/json.hpp>
#include "core/directions_operations.h"
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/type_palette.h"
#include "scenarios/palette_test.h"

namespace palette_test {

using namespace particle_craft::core::shared;
using particle_craft::data_set::TypePalette;

// ---------------------------------------------------------------- LPAL reader
struct LpalDomain {
	int2 offset{};
	uint32_t count = 0;
	uint16_t mol_count = 0, lj_count = 0, site_count = 0, present_count = 0;
	uint32_t overflow = 0, rejected = 0;
	int32_t n_win = 0;
	std::vector<uint16_t> mol_global, lj_global, site_base;
	std::vector<short2>   site_rel_pos;
	std::vector<uint8_t>  site_lj_pal;
	std::vector<float>    inv_mass, inv_moi;
	std::vector<uint32_t> potential;     // 4 raw bytes each
	std::vector<uint16_t> win_refs;      // mol_ref raw
	std::vector<uint8_t>  win_pal;
};

static bool load_lpal(const std::string& path, std::vector<LpalDomain>& out)
{
	std::ifstream f(path, std::ios::binary);
	if (!f) return false;
	int32_t magic = 0, version = 0, dc = 0;
	f.read(reinterpret_cast<char*>(&magic), 4);
	f.read(reinterpret_cast<char*>(&version), 4);
	f.read(reinterpret_cast<char*>(&dc), 4);
	if (!f || magic != 0x4C41504C || version != 1 || dc < 0) return false;
	out.clear();
	for (int d = 0; d < dc; ++d) {
		LpalDomain dom;
		f.read(reinterpret_cast<char*>(&dom.offset.x), 4);
		f.read(reinterpret_cast<char*>(&dom.offset.y), 4);
		f.read(reinterpret_cast<char*>(&dom.count), 4);
		if (!f) return false;
		if (dom.count > 0) {
			f.read(reinterpret_cast<char*>(&dom.mol_count), 2);
			f.read(reinterpret_cast<char*>(&dom.lj_count), 2);
			f.read(reinterpret_cast<char*>(&dom.site_count), 2);
			f.read(reinterpret_cast<char*>(&dom.present_count), 2);
			f.read(reinterpret_cast<char*>(&dom.overflow), 4);
			f.read(reinterpret_cast<char*>(&dom.rejected), 4);
			f.read(reinterpret_cast<char*>(&dom.n_win), 4);
			if (!read_pod_array(f, dom.mol_global, dom.mol_count)) return false;
			if (!read_pod_array(f, dom.lj_global, dom.lj_count)) return false;
			if (!read_pod_array(f, dom.site_base, dom.mol_count + 1u)) return false;
			if (!read_pod_array(f, dom.site_rel_pos, dom.site_count)) return false;
			if (!read_pod_array(f, dom.site_lj_pal, dom.site_count)) return false;
			if (!read_pod_array(f, dom.inv_mass, dom.mol_count)) return false;
			if (!read_pod_array(f, dom.inv_moi, dom.mol_count)) return false;
			if (!read_pod_array(f, dom.potential, dom.lj_count)) return false;
			if (!read_pod_array(f, dom.win_refs, static_cast<uint32_t>(dom.n_win))) return false;
			if (!read_pod_array(f, dom.win_pal, static_cast<uint32_t>(dom.n_win))) return false;
		}
		out.push_back(std::move(dom));
	}
	return true;
}

static bool files_equal(const std::string& a, const std::string& b)
{
	std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
	if (!fa || !fb) return false;
	std::vector<char> ba((std::istreambuf_iterator<char>(fa)), std::istreambuf_iterator<char>());
	std::vector<char> bb((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
	return !ba.empty() && ba == bb;
}

static std::string read_file(const char* path)
{
	std::ifstream f(path, std::ios::binary);
	std::stringstream ss;
	ss << f.rdbuf();
	return ss.str();
}

// ---------------------------------------------------------------- host mirror
// The catalog is NOT exported from the DLL — mirror the few derivations the
// palette carries straight from the catalog JSON (schema v5 keys), with the
// SAME float arithmetic as substance_derivation.h / the catalog traits.
struct MirrorSite { int lj; float x, y; };
struct MirrorMol  { float mass = 0.0f, moi = 0.0f; std::vector<MirrorSite> sites; };
struct MirrorAtom { float mass, sigma, eps; };
struct Mirror {
	std::vector<MirrorAtom> atoms;
	std::vector<MirrorMol>  mols;
	bool load(const std::string& text) {
		atoms.clear(); mols.clear();
		nlohmann::json j = nlohmann::json::parse(text, nullptr, false);
		if (j.is_discarded()) return false;
		std::map<std::string, int> by_name;
		for (const auto& a : j.at("atoms")) {
			by_name[a.at("name").get<std::string>()] = static_cast<int>(atoms.size());
			atoms.push_back({ a.at("mass").get<float>(), a.at("sigma").get<float>(), a.at("epsilon").get<float>() });
		}
		for (const auto& m : j.at("molecules")) {
			MirrorMol mm;
			float auto_moi = 0.0f;
			for (const auto& s : m.at("sites")) {
				const int lj = by_name.at(s.at("atom").get<std::string>());
				const float x = s.at("x").get<float>(), y = s.at("y").get<float>();
				mm.sites.push_back({ lj, x, y });
				mm.mass += atoms[lj].mass;                       // derive_molecule_mass
				auto_moi += atoms[lj].mass * (x * x + y * y);    // derive_auto_moment_of_inertia
			}
			mm.moi = m.contains("momentOfInertia") ? m.at("momentOfInertia").get<float>() : auto_moi;
			mols.push_back(std::move(mm));
		}
		return !mols.empty();
	}
	// LJPotentialTraits::value, from the atom row
	particle_craft::data_set::LJPotential potential(const int lj) const {
		return particle_craft::data_set::LJPotential(
			std::sqrt(24.0f * atoms[lj].eps), atoms[lj].sigma / 2.0f, particle_craft::data_set::lambda_t());
	}
};

static uint32_t potential_bits(const particle_craft::data_set::LJPotential& p)
{
	uint32_t b = 0;
	static_assert(sizeof(particle_craft::data_set::LJPotential) == 4, "LJPotential is 4 bytes");
	std::memcpy(&b, &p, 4);
	return b;
}

// ---------------------------------------------------------------- generated catalogs
// Deterministic LCG for the generated catalogs (no <random> state leakage).
struct Lcg {
	uint32_t s;
	explicit Lcg(uint32_t seed) : s(seed) {}
	uint32_t next() { s = s * 1664525u + 1013904223u; return s >> 8; }
	int range(int n) { return static_cast<int>(next() % static_cast<uint32_t>(n)); }
};

// atoms: "A<i>" with sigma in [3.0, 3.4], epsilon in [30, 50], mass in [10, 16].
// molecules: "M<j>" with `sites_of(j)` sites on the x axis (spacing 1.6 A),
// atoms by `atom_of(j, k)`; bondable:false, c:1.
template<typename SitesOf, typename AtomOf>
static std::string generate_catalog(int atoms, int molecules, SitesOf sites_of, AtomOf atom_of)
{
	std::string out = R"({"version":5,"atoms":[)";
	for (int i = 0; i < atoms; ++i) {
		if (i) out += ",";
		char buf[200];
		std::snprintf(buf, sizeof(buf),
			R"({"name":"A%d","mass":%.3f,"sigma":%.3f,"epsilon":%.3f,"color":"FFFFFF","size":3.0})",
			i, 10.0 + (i % 7), 3.0 + 0.1 * (i % 5), 30.0 + 2.0 * (i % 11));
		out += buf;
	}
	out += R"(],"molecules":[)";
	for (int j = 0; j < molecules; ++j) {
		if (j) out += ",";
		char buf[128];
		std::snprintf(buf, sizeof(buf), R"({"name":"M%d","bondable":false,"c":1.0,"color":"FFFFFF","size":3.0,"sites":[)", j);
		out += buf;
		const int n = sites_of(j);
		for (int k = 0; k < n; ++k) {
			if (k) out += ",";
			std::snprintf(buf, sizeof(buf), R"({"atom":"A%d","x":%.3f,"y":0.0})",
				atom_of(j, k), 1.6 * (k - 0.5 * (n - 1)));
			out += buf;
		}
		out += "]}";
	}
	out += "]}";
	return out;
}

// ---------------------------------------------------------------- scenes
struct Scene {
	std::string catalog;          // the catalog JSON (set + mirrored)
	int   fill_type = 0;
	float fill_density = 0.3f;
	float fill_temp = 1.0f;
	std::vector<SpawnMoleculeRequest> spawns;
	int   updates = 5;
};

constexpr unsigned FILL_SEED = 20261023u;
constexpr int    ZONE_MIN = 0, ZONE_SIZE = 2, ZONE_DOMAINS = 4;   // 2x2 domains at (0,0)..(150,150)
constexpr double VIEW = 400.0;

static void add_spawn(std::vector<SpawnMoleculeRequest>& v, int type, double x, double y)
{
	SpawnMoleculeRequest r{};
	r.moleculeTypeId = type;
	r.worldX = x;
	r.worldY = y;
	v.push_back(r);
}

static bool run_scene_and_dump(const Scene& sc, const std::string& lmol, const std::string& lpal)
{
	if (SimAPI_SetSubstances(sc.catalog.c_str()) == 0) {
		char buf[512] = {};
		SimAPI_GetLastError(buf, sizeof(buf));
		std::printf("  SetSubstances failed: %s\n", buf);
		return false;
	}
	SimPhysicsSettings phys{}; phys.gravity = 0.0f;
	UniformFillStrategyParameters up{ sc.fill_type, sc.fill_density, sc.fill_temp, FILL_SEED };
	const auto gen = createWorldGenSettings(up);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) { std::printf("  Initialize failed\n"); return false; }
	SimAPI_UpdateCamera(75.0, 75.0, VIEW, VIEW);
	if (!activate_zone_no_tick(ZONE_MIN, ZONE_SIZE, ZONE_DOMAINS)) {
		std::printf("  zone activation failed\n");
		SimAPI_Shutdown();
		return false;
	}
	if (!sc.spawns.empty()) {
		std::vector<SpawnResult> res(sc.spawns.size());
		const int accepted = SimAPI_SpawnMolecules(sc.spawns.data(),
			static_cast<int>(sc.spawns.size()), res.data(), 0);
		if (accepted != static_cast<int>(sc.spawns.size())) {
			std::printf("  spawn accepted %d of %zu\n", accepted, sc.spawns.size());
			SimAPI_Shutdown();
			return false;
		}
	}
	for (int i = 0; i < sc.updates; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	const bool ok = SimAPI_DebugDumpMolecules(lmol.c_str(), 0) == 1
	             && SimAPI_DebugDumpPalette(lpal.c_str(), 0) == 1;
	SimAPI_Shutdown();
	return ok;
}

// The catalog leg: substances.json, Water fill + five islands.
static Scene scene_catalog()
{
	Scene sc;
	sc.catalog = read_file("substances.json");
	sc.fill_type = 3;      // Water
	sc.fill_density = 0.30f;
	constexpr int ISLAND_TYPES[] = { 0, 1, 2, 5, 6 };   // Ethane, Propane, Methane, Benzene, Hydrogen
	int k = 0;
	for (const int t : ISLAND_TYPES) {
		const double cx = 25.0 + 25.0 * k, cy = 30.0 + 22.0 * k;
		for (int i = 0; i < 6; ++i) add_spawn(sc.spawns, t, cx + 9.0 * (i % 3), cy + 9.0 * (i / 3));
		++k;
	}
	sc.updates = 5;
	return sc;
}

// The many leg: 1200 substances / 1500 atoms; 256 distinct types on a 9 A
// grid over the zone (a 125 A window sees <= 196 of them + the fill type).
static Scene scene_many()
{
	Scene sc;
	Lcg rng(7u);
	std::vector<int> n_sites(1200), site_atom(1200 * 3);
	for (int j = 0; j < 1200; ++j) {
		n_sites[j] = 1 + rng.range(3);
		for (int k = 0; k < 3; ++k) site_atom[j * 3 + k] = rng.range(1500);
	}
	sc.catalog = generate_catalog(1500, 1200,
		[&](int j) { return n_sites[j]; },
		[&](int j, int k) { return site_atom[j * 3 + k]; });
	sc.fill_type = 0;
	sc.fill_density = 0.05f;
	int k = 0;
	for (int iy = 0; iy < 16; ++iy)
		for (int ix = 0; ix < 16; ++ix, ++k)
			add_spawn(sc.spawns, 1 + (k * 37) % 1199, 5.0 + 9.0 * ix, 5.0 + 9.0 * iy);
	sc.updates = 60;
	return sc;
}

// The overflow leg: 320 single-site types (own atom each) on a 3.5 A grid in
// one 63 A patch inside domain (1,1) -> its window holds > 255 types.
static Scene scene_overflow_mol()
{
	Scene sc;
	sc.catalog = generate_catalog(321, 321, [](int) { return 1; }, [](int j, int) { return j; });
	sc.fill_type = 0;
	sc.fill_density = 0.05f;
	int k = 0;
	for (int iy = 0; iy < 18 && k < 320; ++iy)
		for (int ix = 0; ix < 18 && k < 320; ++ix, ++k)
			add_spawn(sc.spawns, 1 + k, 81.0 + 3.5 * ix, 81.0 + 3.5 * iy);
	sc.updates = 20;
	return sc;
}

// The LJ-overflow leg: 200 two-site types over 400 distinct atoms on a 5 A
// grid in one patch -> the admitted prefix is cut by LJ_SLOTS (256).
static Scene scene_overflow_lj()
{
	Scene sc;
	sc.catalog = generate_catalog(401, 201,
		[](int j) { return j == 0 ? 1 : 2; },
		[](int j, int k) { return j == 0 ? 0 : 2 * j - 1 + k; });
	sc.fill_type = 0;
	sc.fill_density = 0.05f;
	int k = 0;
	for (int iy = 0; iy < 15 && k < 200; ++iy)
		for (int ix = 0; ix < 14 && k < 200; ++ix, ++k)
			add_spawn(sc.spawns, 1 + k, 80.0 + 5.0 * ix, 78.0 + 5.0 * iy);
	sc.updates = 20;
	return sc;
}

// ---------------------------------------------------------------- the checks
struct Verdict {
	size_t domains = 0, bad_sorted = 0, bad_csr = 0, bad_rows = 0, bad_scalars = 0,
	       bad_window = 0, bad_map = 0, bad_rejected = 0, checked_rows = 0, checked_win = 0,
	       max_types = 0, overflow_domains = 0, rejected_total = 0, nonfinite = 0;
	uint32_t overflow_bits = 0;
	std::set<int> types_seen;
};

static Verdict check_palette(const LmolDump& lmol, const std::vector<LpalDomain>& lpal, const Mirror& mirror)
{
	Verdict v;
	std::map<std::pair<int, int>, size_t> by_offset;
	for (size_t d = 0; d < lmol.domains.size(); ++d)
		by_offset[{ lmol.domains[d].offset.x, lmol.domains[d].offset.y }] = d;

	for (size_t d = 0; d < lpal.size(); ++d) {
		const LpalDomain& p = lpal[d];
		if (p.count == 0) continue;
		++v.domains;
		v.max_types = std::max<size_t>(v.max_types, p.mol_count);
		for (uint16_t g : p.mol_global) v.types_seen.insert(g);
		if (p.overflow != 0) { ++v.overflow_domains; v.overflow_bits |= p.overflow; }
		v.rejected_total += p.rejected;

		// sorted ascending, in range
		for (size_t i = 1; i < p.mol_global.size(); ++i) if (p.mol_global[i] <= p.mol_global[i - 1]) ++v.bad_sorted;
		for (size_t i = 1; i < p.lj_global.size(); ++i) if (p.lj_global[i] <= p.lj_global[i - 1]) ++v.bad_sorted;
		for (uint16_t g : p.mol_global) if (g >= mirror.mols.size()) ++v.bad_sorted;
		for (uint16_t g : p.lj_global) if (g >= mirror.atoms.size()) ++v.bad_sorted;
		if (p.mol_count > p.present_count) ++v.bad_sorted;
		// the site CSR mirrors the catalog
		if (p.site_base.empty() || p.site_base[0] != 0 || p.site_base.back() != p.site_count) ++v.bad_csr;
		for (size_t q = 0; q < p.mol_global.size() && q + 1 < p.site_base.size(); ++q) {
			const MirrorMol& mt = mirror.mols[p.mol_global[q]];
			const int n = static_cast<int>(p.site_base[q + 1]) - static_cast<int>(p.site_base[q]);
			if (n != static_cast<int>(mt.sites.size())) { ++v.bad_csr; continue; }
			for (int r = 0; r < n; ++r) {
				const size_t row = static_cast<size_t>(p.site_base[q]) + r;
				const MirrorSite& site = mt.sites[r];
				const particle_craft::data_set::rel_pos_t ref(site.x, site.y);
				++v.checked_rows;
				if (row >= p.site_rel_pos.size() || row >= p.site_lj_pal.size()) { ++v.bad_rows; continue; }
				if (p.site_rel_pos[row].x != ref.v.x || p.site_rel_pos[row].y != ref.v.y) ++v.bad_rows;
				const uint8_t lp = p.site_lj_pal[row];
				if (lp >= p.lj_global.size() || p.lj_global[lp] != site.lj) ++v.bad_rows;
			}
			const float inv_m = 1.0f / mt.mass;
			const float inv_i = (mt.moi > 0.0f) ? (1.0f / mt.moi) : 0.0f;
			if (std::memcmp(&p.inv_mass[q], &inv_m, 4) != 0 || std::memcmp(&p.inv_moi[q], &inv_i, 4) != 0) ++v.bad_scalars;
		}
		for (size_t l = 0; l < p.lj_global.size(); ++l)
			if (p.potential[l] != potential_bits(mirror.potential(p.lj_global[l]))) ++v.bad_scalars;
		// the window contains the domain itself exactly once
		{
			size_t self_refs = 0;
			for (int i = 0; i < p.n_win; ++i)
				if ((p.win_refs[i] & 0xF) == igw::directions::SELF) ++self_refs;
			if (self_refs != p.count) ++v.bad_window;
		}
		// window refs -> global type -> slot (or PAL_NONE iff not admitted)
		size_t none_count = 0;
		for (int i = 0; i < p.n_win; ++i) {
			const uint16_t raw = p.win_refs[i];
			const uint8_t dir = static_cast<uint8_t>(raw & 0xF);
			const uint16_t idx = static_cast<uint16_t>(raw >> 4);
			const char2 dv = igw::directions::vec_from_idx(dir);
			const auto it = by_offset.find({ p.offset.x + dv.x, p.offset.y + dv.y });
			if (it == by_offset.end()) { ++v.bad_map; continue; }
			const LmolDomain& src = lmol.domains[it->second];
			if (idx >= src.type.size()) { ++v.bad_map; continue; }
			const int g = src.type[idx] & 0x7FFF;
			const auto pos = std::lower_bound(p.mol_global.begin(), p.mol_global.end(), g);
			const bool admitted = (pos != p.mol_global.end() && *pos == g);
			const uint8_t slot = p.win_pal[i];
			++v.checked_win;
			if (admitted) {
				if (slot == TypePalette::PAL_NONE || slot != static_cast<uint8_t>(pos - p.mol_global.begin())) ++v.bad_map;
			} else {
				if (slot != TypePalette::PAL_NONE) ++v.bad_map;
				++none_count;
			}
		}
		if (none_count != p.rejected) ++v.bad_rejected;
	}
	for (const LmolDomain& d : lmol.domains) {
		for (const float2& q : d.pos) if (!std::isfinite(q.x) || !std::isfinite(q.y)) ++v.nonfinite;
		for (const float2& q : d.vel) if (!std::isfinite(q.x) || !std::isfinite(q.y)) ++v.nonfinite;
	}
	return v;
}

// One leg: run, dump, check the common invariants; returns the verdict (and
// the dumps for the leg-specific checks) or false on a run failure.
static bool run_leg(const char* tag, const Scene& sc, Verdict& v, std::vector<LpalDomain>& lpal_out,
                    std::string& lmol_path, std::string& lpal_path)
{
	char msg[256];
	Mirror mirror;
	if (!harness::check(mirror.load(sc.catalog), (std::string(tag) + ": host catalog mirror").c_str())) return false;
	lmol_path = harness::out_path(std::string("palette_") + tag + "_a.lmol");
	lpal_path = harness::out_path(std::string("palette_") + tag + "_a.lpal");
	if (!harness::check(run_scene_and_dump(sc, lmol_path, lpal_path), (std::string(tag) + ": scene run + LMOL/LPAL dumps").c_str())) return false;
	LmolDump lmol;
	std::vector<LpalDomain> lpal;
	if (!harness::check(load_lmol_dump(lmol_path.c_str(), lmol) && load_lpal(lpal_path, lpal)
	                    && lmol.domains.size() == lpal.size(), (std::string(tag) + ": dumps loaded, domain counts agree").c_str())) return false;
	v = check_palette(lmol, lpal, mirror);
	std::snprintf(msg, sizeof(msg), "%s: palettes sorted + in catalog range (%zu domains, %zu violations)", tag, v.domains, v.bad_sorted);
	harness::check(v.bad_sorted == 0, msg);
	std::snprintf(msg, sizeof(msg), "%s: site CSR == catalog rows (%zu rows; %zu csr + %zu row violations)", tag, v.checked_rows, v.bad_csr, v.bad_rows);
	harness::check(v.bad_csr == 0 && v.bad_rows == 0 && v.checked_rows > 0, msg);
	std::snprintf(msg, sizeof(msg), "%s: scalars/potentials byte-equal (%zu violations)", tag, v.bad_scalars);
	harness::check(v.bad_scalars == 0, msg);
	std::snprintf(msg, sizeof(msg), "%s: SELF window refs == molecule count (%zu violations)", tag, v.bad_window);
	harness::check(v.bad_window == 0, msg);
	std::snprintf(msg, sizeof(msg), "%s: win_mol_pal == slot of the global type / PAL_NONE iff not admitted (%zu refs, %zu violations)", tag, v.checked_win, v.bad_map);
	harness::check(v.bad_map == 0 && v.checked_win > 0, msg);
	std::snprintf(msg, sizeof(msg), "%s: rejected_molecules == PAL_NONE count (%zu violations)", tag, v.bad_rejected);
	harness::check(v.bad_rejected == 0, msg);
	std::snprintf(msg, sizeof(msg), "%s: positions/velocities finite (%zu non-finite)", tag, v.nonfinite);
	harness::check(v.nonfinite == 0, msg);
	lpal_out = std::move(lpal);
	return true;
}

static void determinism_leg(const char* tag, const Scene& sc, const std::string& lmol_a, const std::string& lpal_a)
{
	const std::string lmol_b = harness::out_path(std::string("palette_") + tag + "_b.lmol");
	const std::string lpal_b = harness::out_path(std::string("palette_") + tag + "_b.lpal");
	if (harness::check(run_scene_and_dump(sc, lmol_b, lpal_b), (std::string(tag) + ": second run + dumps").c_str())) {
		harness::check(files_equal(lpal_a, lpal_b), (std::string(tag) + ": LPAL dumps byte-identical").c_str());
		harness::check(files_equal(lmol_a, lmol_b), (std::string(tag) + ": LMOL dumps byte-identical").c_str());
	}
}

} // namespace palette_test

int RunPaletteTest(const char* leg_filter, int updates_override)
{
	using namespace palette_test;
	std::printf("\n=== Type palette gates (palette) ===\n");
	const auto want = [&](const char* leg) {
		return leg_filter == nullptr || leg_filter[0] == 0 || std::strcmp(leg_filter, leg) == 0;
	};
	const auto with_updates = [&](Scene sc) {
		if (updates_override > 0) sc.updates = updates_override;
		return sc;
	};
	char msg[256];
	Verdict v;
	std::vector<LpalDomain> lpal;
	std::string lmol_a, lpal_a;

	SECTION("catalog: substances.json + islands");
	if (want("catalog")) {
		const Scene sc = with_updates(scene_catalog());
		if (run_leg("catalog", sc, v, lpal, lmol_a, lpal_a)) {
			std::snprintf(msg, sizeof(msg), "catalog: no overflow anywhere (%zu domains flagged)", v.overflow_domains);
			harness::check(v.overflow_domains == 0 && v.rejected_total == 0, msg);
			std::snprintf(msg, sizeof(msg), "catalog: coverage %zu distinct types, max %zu per window", v.types_seen.size(), v.max_types);
			harness::check(v.types_seen.size() >= 5 && v.max_types >= 4, msg);
			determinism_leg("catalog", sc, lmol_a, lpal_a);
		}
	}

	SECTION("many: 1200 substances / 1500 atoms, 256 types in the zone");
	if (want("many")) {
		const Scene sc = with_updates(scene_many());
		if (run_leg("many", sc, v, lpal, lmol_a, lpal_a)) {
			std::snprintf(msg, sizeof(msg), "many: no overflow (%zu domains flagged, %zu rejected)", v.overflow_domains, v.rejected_total);
			harness::check(v.overflow_domains == 0 && v.rejected_total == 0, msg);
			std::snprintf(msg, sizeof(msg), "many: coverage %zu distinct types (>= 200), max %zu per window (> 64, <= 255)", v.types_seen.size(), v.max_types);
			harness::check(v.types_seen.size() >= 200 && v.max_types > 64 && v.max_types <= 255, msg);
			determinism_leg("many", sc, lmol_a, lpal_a);
		}
	}

	SECTION("overflow: 320 single-site types in one window");
	if (want("overflow")) {
		const Scene sc = with_updates(scene_overflow_mol());
		if (run_leg("overflow", sc, v, lpal, lmol_a, lpal_a)) {
			bool home = false;
			for (const LpalDomain& p : lpal) {
				if (p.offset.x == 1 && p.offset.y == 1) {
					home = true;
					std::snprintf(msg, sizeof(msg), "overflow: home domain present %u, admitted %u (== 255), OVERFLOW_MOL set (bits %u), rejected %u",
						p.present_count, p.mol_count, p.overflow, p.rejected);
					harness::check(p.present_count > 255 && p.mol_count == 255
						&& (p.overflow & TypePalette::OVERFLOW_MOL) != 0 && p.rejected > 0, msg);
				}
			}
			harness::check(home, "overflow: home domain (1,1) found");
			determinism_leg("overflow", sc, lmol_a, lpal_a);
		}
	}

	SECTION("overlj: 200 two-site types over 400 atoms in one window");
	if (want("overlj")) {
		const Scene sc = with_updates(scene_overflow_lj());
		if (run_leg("overlj", sc, v, lpal, lmol_a, lpal_a)) {
			bool home = false;
			for (const LpalDomain& p : lpal) {
				if (p.offset.x == 1 && p.offset.y == 1) {
					home = true;
					std::snprintf(msg, sizeof(msg), "overlj: home domain present %u, admitted %u, lj %u (<= 256), OVERFLOW_LJ set (bits %u), rejected %u",
						p.present_count, p.mol_count, p.lj_count, p.overflow, p.rejected);
					harness::check(p.present_count > p.mol_count && p.lj_count <= 256
						&& (p.overflow & TypePalette::OVERFLOW_LJ) != 0 && p.rejected > 0, msg);
				}
			}
			harness::check(home, "overlj: home domain (1,1) found");
			determinism_leg("overlj", sc, lmol_a, lpal_a);
		}
	}
	return harness::summary();
}
