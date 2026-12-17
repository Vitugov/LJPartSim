#pragma once

// ============================================================================
// Blueprint export (editor v1, task brief item 8): a RECORDER around the stand
// helpers' spawn / mech calls plus a writer of `pc-blueprint` JSON files
// (ParticleCraft docs/editor_v1_blocks.md §4 shape) — the ICE assembly and the
// gear pair become test assets of the editor.
//
//   bp_export::spawn_call / add_mech_body — the ONE indirection every stand
//     helper uses instead of the raw SimAPI calls; a null recorder = plain
//     pass-through (every existing stand is unaffected);
//   Recorder — batches (requests + explicit bonds), mech bodies, gas rects,
//     each stamped with the exporter's current part label;
//   resolve_auto_bonds — autoBonds batches get their bond graph read back
//     from the LMOL/LBND dumps (matched by layer + type + position);
//   write_blueprint / write_part — the JSON writer (types by catalog NAME).
//
// Host-only; included from the stand TUs (engine_test.cu, gears_test.cu).
// ============================================================================

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"

namespace bp_export {

using particle_craft::core::shared::SpawnMoleculeRequest;
using particle_craft::core::shared::SpawnResult;
using particle_craft::core::shared::SpawnBondRequest;

// ---- records -----------------------------------------------------------------

struct RecMolecule {
	int type = 0;
	double x = 0.0, y = 0.0;
	float vx = 0.0f, vy = 0.0f, angle = 0.0f;
};

struct RecBond { int a = 0, sa = 0, b = 0, sb = 0; };

struct RecBatch {
	std::string label;          // part label (exporter's current label at call time)
	int layer = 0;
	bool auto_bonds = false;
	int accepted = 0;
	std::vector<RecMolecule> mols;
	std::vector<RecBond> bonds;   // explicit at spawn time, or resolved from the dumps
};

struct RecMech {
	std::string label;
	double x = 0.0, y = 0.0;
	float theta0 = 0.0f;
	int mask = 0, type_front = -1, type_back = -1;
	float aperture = 0.0f;
	int id = 0;                   // engine id returned (0 = refused)
	bool has_spark = false;       // spark-plug PARAMETERS (the launch never fires it)
	float spark_energy = 0.0f;
	int spark_updates = 0;
};

struct RecGas {
	std::string label;
	int layer = 0;
	double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0;
	int type = 0;
	int count = 0;
	double temperature = 0.0;     // T_buf units: m·v²/4 of the stand's speed
	unsigned seed = 0;
};

// A feed / sink zone (docs/feed_sink_zones_plan.md). kind: 1 = feed, 2 = sink.
struct RecZoneEntry { int type = 0; float density = 0.0f; };
struct RecZone {
	int layer = 0;
	int kind = 1;
	double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0;
	std::vector<RecZoneEntry> entries;
	float vx = 0.0f, vy = 0.0f, thermal = 0.0f, tbuf = 0.0f;   // feed only
	int period = 1;
	bool enabled = true;          // enabled-at-launch
	int id = 0;                   // engine id returned (0 = refused)
};

struct Recorder {
	std::string current_label = "part";
	std::vector<RecBatch> batches;
	std::vector<RecMech> mech;
	std::vector<RecGas> gas;
	std::vector<RecZone> zones;
};

inline Recorder*& recorder() { static Recorder* r = nullptr; return r; }

// ---- the indirection every stand helper calls -----------------------------------

inline int spawn_call(const SpawnMoleculeRequest* reqs, int count, SpawnResult* res, int layer,
                      const SpawnBondRequest* bonds, int bond_count, int auto_bonds)
{
	const int accepted = SimAPI_SpawnMolecules(reqs, count, res, layer, bonds, bond_count, auto_bonds);
	Recorder* r = recorder();
	if (r != nullptr && count > 0) {
		RecBatch b;
		b.label = r->current_label;
		b.layer = layer;
		b.auto_bonds = auto_bonds != 0;
		b.accepted = accepted;
		b.mols.reserve(static_cast<size_t>(count));
		for (int i = 0; i < count; ++i) {
			RecMolecule m;
			m.type = reqs[i].moleculeTypeId;
			m.x = reqs[i].worldX;
			m.y = reqs[i].worldY;
			m.vx = reqs[i].velocityX;
			m.vy = reqs[i].velocityY;
			m.angle = reqs[i].orientation;
			b.mols.push_back(m);
		}
		for (int i = 0; i < bond_count; ++i)
			b.bonds.push_back({ bonds[i].moleculeIndexA, bonds[i].siteOrdinalA,
			                    bonds[i].moleculeIndexB, bonds[i].siteOrdinalB });
		r->batches.push_back(std::move(b));
	}
	return accepted;
}

inline int add_mech_body(double x, double y, float theta0, int mask, int type_front, int type_back,
                         float aperture_d)
{
	const int id = SimAPI_AddMechBody(x, y, theta0, mask, type_front, type_back, aperture_d);
	Recorder* r = recorder();
	if (r != nullptr) {
		RecMech m;
		m.label = r->current_label;
		m.x = x; m.y = y; m.theta0 = theta0; m.mask = mask;
		m.type_front = type_front; m.type_back = type_back; m.aperture = aperture_d;
		m.id = id;
		r->mech.push_back(m);
	}
	return id;
}

// Spark-plug parameters of a recorded body (by engine id). Records only: firing
// the plug is a runtime act (SimAPI_SetMechSpark), not part of a blueprint.
inline void note_mech_spark(int engine_id, float energy, int updates)
{
	Recorder* r = recorder();
	if (r == nullptr) return;
	for (RecMech& m : r->mech)
		if (m.id == engine_id) { m.has_spark = true; m.spark_energy = energy; m.spark_updates = updates; }
}

// Feed / sink zones: the same indirection as spawn_call. `enabled` = the state
// the zone is left in (a zone born closed gets SimAPI_SetZoneEnabled(id, 0)).
inline int add_feed_zone(double x0, double y0, double x1, double y1, int layer,
                         const particle_craft::core::shared::ZoneEntry* entries, int count,
                         float vx, float vy, float thermal, float tbuf, int period, bool enabled)
{
	const int id = SimAPI_AddFeedZone(x0, y0, x1, y1, layer, entries, count, vx, vy, thermal, tbuf, period);
	if (id > 0 && !enabled) SimAPI_SetZoneEnabled(id, 0);
	Recorder* r = recorder();
	if (r != nullptr) {
		RecZone z;
		z.layer = layer; z.kind = 1; z.x0 = x0; z.y0 = y0; z.x1 = x1; z.y1 = y1;
		for (int i = 0; i < count; ++i) z.entries.push_back({ entries[i].moleculeTypeId, entries[i].density });
		z.vx = vx; z.vy = vy; z.thermal = thermal; z.tbuf = tbuf; z.period = period; z.enabled = enabled; z.id = id;
		r->zones.push_back(z);
	}
	return id;
}

inline int add_sink_zone(double x0, double y0, double x1, double y1, int layer,
                         const particle_craft::core::shared::ZoneEntry* entries, int count, int period, bool enabled)
{
	const int id = SimAPI_AddSinkZone(x0, y0, x1, y1, layer, entries, count, period);
	if (id > 0 && !enabled) SimAPI_SetZoneEnabled(id, 0);
	Recorder* r = recorder();
	if (r != nullptr) {
		RecZone z;
		z.layer = layer; z.kind = 2; z.x0 = x0; z.y0 = y0; z.x1 = x1; z.y1 = y1;
		for (int i = 0; i < count; ++i) z.entries.push_back({ entries[i].moleculeTypeId, entries[i].density });
		z.period = period; z.enabled = enabled; z.id = id;
		r->zones.push_back(z);
	}
	return id;
}

// The gas: the exporter records the REGION (rect / count / temperature / seed)
// instead of the molecules the stand spawned; it pops the batch spawn_call
// recorded for the same call.
inline void replace_last_batch_with_gas(Recorder& r, int layer, double x0, double y0, double x1, double y1,
                                        int type, double speed, double molecule_mass, unsigned seed)
{
	RecGas g;
	g.label = r.current_label;
	g.layer = layer;
	g.x0 = x0; g.y0 = y0; g.x1 = x1; g.y1 = y1;
	g.type = type;
	g.count = r.batches.empty() ? 0 : static_cast<int>(r.batches.back().mols.size());
	g.temperature = 0.25 * molecule_mass * speed * speed;   // the editor's EngineUnits inverse
	g.seed = seed;
	if (!r.batches.empty()) r.batches.pop_back();
	r.gas.push_back(g);
}

// ---- catalog names --------------------------------------------------------------

// Molecule names in catalog order, scanned from the catalog JSON string: every
// `"name": "…"` after the `"molecules":[` marker (site objects carry "atom", not
// "name", so nothing else matches). Whitespace around the colon is allowed: the
// shipped Sim/substances.json is pretty-printed, the stands' own catalogs are not.
inline std::vector<std::string> molecule_names(const std::string& catalog_json)
{
	std::vector<std::string> names;
	const size_t start = catalog_json.find("\"molecules\"");
	if (start == std::string::npos) return names;
	size_t pos = start;
	const std::string key = "\"name\"";
	while ((pos = catalog_json.find(key, pos)) != std::string::npos) {
		pos += key.size();
		while (pos < catalog_json.size() && (catalog_json[pos] == ' ' || catalog_json[pos] == ':' || catalog_json[pos] == '\t')) ++pos;
		if (pos >= catalog_json.size() || catalog_json[pos] != '"') break;
		++pos;
		const size_t end = catalog_json.find('"', pos);
		if (end == std::string::npos) break;
		names.push_back(catalog_json.substr(pos, end - pos));
		pos = end + 1;
	}
	return names;
}

// Whole file as a string; empty when unreadable.
inline std::string read_text(const std::string& path)
{
	FILE* f = std::fopen(path.c_str(), "rb");
	if (!f) return std::string();
	std::string s;
	char buf[65536];
	size_t n;
	while ((n = std::fread(buf, 1, sizeof(buf), f)) > 0) s.append(buf, n);
	std::fclose(f);
	return s;
}

// ---- autoBonds resolution from the dumps ----------------------------------------

struct DumpMol {
	double x = 0.0, y = 0.0;
	int type = 0;
	uint32_t tag = 0;
	size_t domain = 0, slot = 0;
};

// Reads both dumps of `layer`; false when either is unavailable.
inline bool read_layer(int layer, LmolDump& mols, LbndDump& bonds)
{
	cudaDeviceSynchronize();
	const std::string mp = harness::out_path("export_mol.lmol");
	const std::string bp = harness::out_path("export_bond.lbnd");
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), layer) || !load_lmol_dump(mp.c_str(), mols)) return false;
	if (!SimAPI_DebugDumpBonds(bp.c_str(), layer) || !load_lbnd_dump(bp.c_str(), bonds)) return false;
	return true;
}

// Fills the bond lists of the autoBonds batches of `layer` from the live bond
// catalog. Returns the number of bonds resolved, or -1 on a dump/matching
// failure (the message says what did not match).
inline int resolve_auto_bonds(Recorder& r, int layer, char* err, size_t err_size)
{
	LmolDump md;
	LbndDump bd;
	if (!read_layer(layer, md, bd)) {
		std::snprintf(err, err_size, "layer %d: dumps unavailable", layer);
		return -1;
	}
	// flat dump molecule list + tag map
	std::vector<DumpMol> dm;
	std::map<uint32_t, size_t> by_tag;
	for (size_t d = 0; d < md.domains.size(); ++d) {
		const auto& dom = md.domains[d];
		const LbndDomain* db = (d < bd.domains.size() && bd.domains[d].mol_count == dom.pos.size())
			? &bd.domains[d] : nullptr;
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			DumpMol m;
			m.x = dom.offset.x * 75.0 + dom.pos[i].x;
			m.y = dom.offset.y * 75.0 + dom.pos[i].y;
			m.type = dom.type[i] & 0x7FFF;
			m.tag = db ? db->bond_tag[i] : 0u;
			m.domain = d;
			m.slot = i;
			if (m.tag != 0u) by_tag[m.tag] = dm.size();
			dm.push_back(m);
		}
	}

	// recorded molecule (batch, index) -> dump index, by nearest position of the same type
	std::map<size_t, std::pair<int, int>> owner;   // dump index -> (batch, index)
	for (size_t bi = 0; bi < r.batches.size(); ++bi) {
		RecBatch& b = r.batches[bi];
		if (b.layer != layer || !b.auto_bonds) continue;
		for (size_t mi = 0; mi < b.mols.size(); ++mi) {
			const RecMolecule& m = b.mols[mi];
			double best = 1e30;
			size_t best_k = static_cast<size_t>(-1);
			for (size_t k = 0; k < dm.size(); ++k) {
				if (dm[k].type != m.type) continue;
				const double d = std::hypot(dm[k].x - m.x, dm[k].y - m.y);
				if (d < best) { best = d; best_k = k; }
			}
			if (best_k == static_cast<size_t>(-1) || best > 0.05) {
				std::snprintf(err, err_size, "layer %d batch '%s' molecule %zu (type %d at %.3f, %.3f): no dump match (best %.4f)",
					layer, b.label.c_str(), mi, m.type, m.x, m.y, best);
				return -1;
			}
			if (owner.count(best_k) != 0) {
				std::snprintf(err, err_size, "layer %d: dump molecule matched twice (batch '%s' molecule %zu)", layer, b.label.c_str(), mi);
				return -1;
			}
			owner[best_k] = { static_cast<int>(bi), static_cast<int>(mi) };
		}
	}

	// walk the bond rows of every matched dump molecule
	int resolved = 0;
	std::set<std::tuple<int, int, int, int, int>> seen;   // batch, a, sa, b, sb (canonical)
	for (const auto& kv : owner) {
		const DumpMol& m = dm[kv.first];
		const LbndDomain& db = bd.domains[m.domain];
		const LbndPair span = db.mol_to_sites[m.slot];
		for (int rrow = 0; rrow < span.b; ++rrow) {
			const size_t row = static_cast<size_t>(span.a) + rrow;
			const int n = db.partner_count[row];
			for (int k = 0; k < n; ++k) {
				const uint32_t ptag = db.partner_tag[row * LBND_ROW_SLOTS + k];
				const int pord = db.partner_ord[row * LBND_ROW_SLOTS + k];
				const auto it = by_tag.find(ptag);
				if (it == by_tag.end()) continue;   // partner not in this layer's dump (cannot happen for a birth batch)
				const auto ow = owner.find(it->second);
				if (ow == owner.end()) continue;    // partner is not a recorded autoBonds molecule
				if (ow->second.first != kv.second.first) continue;   // different batch: not a birth bond
				int a = kv.second.second, sa = rrow, b = ow->second.second, sb = pord;
				if (a > b || (a == b && sa > sb)) { std::swap(a, b); std::swap(sa, sb); }
				if (!seen.insert(std::make_tuple(kv.second.first, a, sa, b, sb)).second) continue;
				r.batches[kv.second.first].bonds.push_back({ a, sa, b, sb });
				++resolved;
			}
		}
	}
	return resolved;
}

// ---- JSON writer --------------------------------------------------------------------

struct WorldEnvelope {
	float gravity = -1.0f;
	bool two_layers = true, bonds = true, formation = false, energy = true, open_boundary = false;
	float exchange_beta = 0.5f;
	std::string reactions_file;   // "" = none; a file name under StreamingAssets/reactions/
	int gravity_ramp = 0;         // updates over which the launcher raises gravity from 0 (0 = a step)
};

inline std::string num(double v)
{
	char b[64];
	std::snprintf(b, sizeof(b), "%.9g", v);
	return b;
}

inline std::string jstr(const std::string& s)
{
	std::string out = "\"";
	for (char c : s) {
		if (c == '"' || c == '\\') out += '\\';
		out += c;
	}
	return out + "\"";
}

inline std::string type_name(const std::vector<std::string>& names, int type)
{
	if (type < 0) return "null";
	if (type >= static_cast<int>(names.size())) return jstr("#" + std::to_string(type));
	return jstr(names[type]);
}

// Which recorded items a file covers: all (whole blueprint) or one label (a part).
struct Selection {
	bool all = true;
	std::string label;
	std::set<std::string> exclude;   // labels left out of a whole-blueprint file (standalone parts)
	bool has(const std::string& l) const { return all ? exclude.count(l) == 0 : l == label; }
	static Selection whole(std::set<std::string> excluded = {}) { Selection s; s.all = true; s.exclude = std::move(excluded); return s; }
	static Selection part(const std::string& l) { Selection s; s.all = false; s.label = l; return s; }
};

// Writes one pc-blueprint document. Ids: molecules in batch order, then mech,
// then regions, then one group per label (whole-blueprint files only). Bonds
// stay inside their batch (indices → ids). With `world == nullptr` the file is
// a PART (no world, no groups).
inline bool write_document(const std::string& path, const Recorder& r, const std::vector<std::string>& names,
                           const std::string& catalog_file, const WorldEnvelope* world, const Selection& sel)
{
	FILE* f = std::fopen(path.c_str(), "wb");
	if (f == nullptr) return false;
	auto out = [&](const std::string& s) { std::fwrite(s.data(), 1, s.size(), f); };

	// id assignment
	int next_id = 1;
	std::vector<std::vector<int>> mol_ids(r.batches.size());
	for (size_t bi = 0; bi < r.batches.size(); ++bi) {
		if (!sel.has(r.batches[bi].label)) continue;
		mol_ids[bi].resize(r.batches[bi].mols.size());
		for (size_t i = 0; i < mol_ids[bi].size(); ++i) mol_ids[bi][i] = next_id++;
	}
	std::vector<int> mech_ids(r.mech.size(), 0);
	for (size_t i = 0; i < r.mech.size(); ++i)
		if (sel.has(r.mech[i].label) && r.mech[i].id > 0) mech_ids[i] = next_id++;
	std::vector<int> gas_ids(r.gas.size(), 0);
	for (size_t i = 0; i < r.gas.size(); ++i)
		if (sel.has(r.gas[i].label)) gas_ids[i] = next_id++;
	int zone_id = next_id;
	if (world != nullptr) for (const RecZone& z : r.zones) if (z.id > 0) ++next_id;

	out("{\n  \"format\": \"pc-blueprint\",\n  \"formatVersion\": 1,\n");
	out("  \"catalogFile\": " + jstr(catalog_file) + ",\n");
	if (world != nullptr) {
		out("  \"world\": { \"gravity\": " + num(world->gravity)
			+ ", \"twoLayers\": " + (world->two_layers ? "true" : "false")
			+ ", \"bonds\": " + (world->bonds ? "true" : "false")
			+ ", \"formation\": " + (world->formation ? "true" : "false")
			+ ", \"energy\": " + (world->energy ? "true" : "false")
			+ ", \"exchangeBeta\": " + num(world->exchange_beta)
			+ ", \"openBoundary\": " + (world->open_boundary ? "true" : "false")
			+ (world->reactions_file.empty() ? std::string() : ", \"reactionsFile\": " + jstr(world->reactions_file))
			+ (world->gravity_ramp > 0 ? ", \"gravityRamp\": " + std::to_string(world->gravity_ramp) : std::string())
			+ " },\n");
	}
	out("  \"layers\": [\n");
	for (int layer = 0; layer < 2; ++layer) {
		out("    {\n      \"molecules\": [\n");
		bool first = true;
		for (size_t bi = 0; bi < r.batches.size(); ++bi) {
			const RecBatch& b = r.batches[bi];
			if (b.layer != layer || !sel.has(b.label)) continue;
			for (size_t i = 0; i < b.mols.size(); ++i) {
				const RecMolecule& m = b.mols[i];
				out(std::string(first ? "" : ",\n") + "        { \"id\": " + std::to_string(mol_ids[bi][i])
					+ ", \"type\": " + type_name(names, m.type)
					+ ", \"x\": " + num(m.x) + ", \"y\": " + num(m.y) + ", \"angle\": " + num(m.angle) + " }");
				first = false;
			}
		}
		out(first ? "" : "\n");
		out("      ],\n      \"bonds\": [\n");
		first = true;
		for (size_t bi = 0; bi < r.batches.size(); ++bi) {
			const RecBatch& b = r.batches[bi];
			if (b.layer != layer || !sel.has(b.label)) continue;
			for (const RecBond& bond : b.bonds) {
				out(std::string(first ? "" : ",\n") + "        { \"a\": " + std::to_string(mol_ids[bi][bond.a])
					+ ", \"sa\": " + std::to_string(bond.sa) + ", \"b\": " + std::to_string(mol_ids[bi][bond.b])
					+ ", \"sb\": " + std::to_string(bond.sb) + " }");
				first = false;
			}
		}
		out(first ? "" : "\n");
		out("      ],\n      \"regions\": [\n");
		first = true;
		for (size_t i = 0; i < r.gas.size(); ++i) {
			const RecGas& g = r.gas[i];
			if (g.layer != layer || !sel.has(g.label)) continue;
			out(std::string(first ? "" : ",\n") + "        { \"id\": " + std::to_string(gas_ids[i])
				+ ", \"x1\": " + num(g.x0) + ", \"y1\": " + num(g.y0) + ", \"x2\": " + num(g.x1) + ", \"y2\": " + num(g.y1)
				+ ", \"type\": " + type_name(names, g.type) + ", \"count\": " + std::to_string(g.count)
				+ ", \"temperature\": " + num(g.temperature) + ", \"seed\": " + std::to_string(g.seed) + " }");
			first = false;
		}
		out(first ? "" : "\n");
		out("      ]\n    }");
		out(layer == 0 ? ",\n" : "\n");
	}
	out("  ],\n  \"mech\": [\n");
	bool firstm = true;
	for (size_t i = 0; i < r.mech.size(); ++i) {
		const RecMech& m = r.mech[i];
		if (mech_ids[i] == 0) continue;
		out(std::string(firstm ? "" : ",\n") + "    { \"id\": " + std::to_string(mech_ids[i])
			+ ", \"x\": " + num(m.x) + ", \"y\": " + num(m.y) + ", \"theta0\": " + num(m.theta0)
			+ ", \"anchorMask\": " + std::to_string(m.mask)
			+ ", \"typeFront\": " + type_name(names, m.type_front) + ", \"typeBack\": " + type_name(names, m.type_back)
			+ ", \"apertureD\": " + num(m.aperture)
			+ (m.has_spark ? ", \"spark\": { \"energy\": " + num(m.spark_energy) + ", \"updates\": " + std::to_string(m.spark_updates) + " }" : std::string())
			+ " }");
		firstm = false;
	}
	out(firstm ? "" : "\n");
	// zones: whole-blueprint files only (a part carries none), ids after everything else
	if (world != nullptr && !r.zones.empty()) {
		out("  ],\n  \"zones\": [\n");
		bool firstz = true;
		for (const RecZone& z : r.zones) {
			if (z.id <= 0) continue;
			std::string entries;
			for (const RecZoneEntry& e : z.entries)
				entries += std::string(entries.empty() ? "" : ", ") + "{ \"type\": " + type_name(names, e.type)
					+ ", \"density\": " + num(e.density) + " }";
			std::string line = std::string(firstz ? "" : ",\n") + "    { \"id\": " + std::to_string(zone_id++)
				+ ", \"layer\": " + std::to_string(z.layer) + ", \"kind\": " + (z.kind == 1 ? "\"feed\"" : "\"sink\"")
				+ ", \"x1\": " + num(z.x0) + ", \"y1\": " + num(z.y0) + ", \"x2\": " + num(z.x1) + ", \"y2\": " + num(z.y1)
				+ ", \"entries\": [" + entries + "]";
			if (z.kind == 1)
				line += ", \"vx\": " + num(z.vx) + ", \"vy\": " + num(z.vy) + ", \"thermalSpeed\": " + num(z.thermal)
					+ ", \"bufferTemperature\": " + num(z.tbuf);
			line += ", \"period\": " + std::to_string(z.period) + ", \"enabled\": " + (z.enabled ? "true" : "false") + " }";
			out(line);
			firstz = false;
		}
		out(firstz ? "" : "\n");
	}
	out("  ],\n  \"groups\": [\n");
	if (world != nullptr) {
		// one group per label, in first-appearance order
		std::vector<std::string> labels;
		auto note = [&](const std::string& l) { if (std::find(labels.begin(), labels.end(), l) == labels.end()) labels.push_back(l); };
		for (const RecBatch& b : r.batches) if (sel.has(b.label)) note(b.label);
		for (size_t i = 0; i < r.mech.size(); ++i) if (mech_ids[i] != 0) note(r.mech[i].label);
		for (size_t i = 0; i < r.gas.size(); ++i) if (gas_ids[i] != 0) note(r.gas[i].label);
		bool firstg = true;
		for (const std::string& l : labels) {
			std::string mols, mech, regs;
			for (size_t bi = 0; bi < r.batches.size(); ++bi) {
				if (r.batches[bi].label != l || !sel.has(l)) continue;
				for (int id : mol_ids[bi]) mols += (mols.empty() ? "" : ", ") + std::to_string(id);
			}
			for (size_t i = 0; i < r.mech.size(); ++i)
				if (mech_ids[i] != 0 && r.mech[i].label == l) mech += (mech.empty() ? "" : ", ") + std::to_string(mech_ids[i]);
			for (size_t i = 0; i < r.gas.size(); ++i)
				if (gas_ids[i] != 0 && r.gas[i].label == l) regs += (regs.empty() ? "" : ", ") + std::to_string(gas_ids[i]);
			out(std::string(firstg ? "" : ",\n") + "    { \"id\": " + std::to_string(next_id++) + ", \"name\": " + jstr(l)
				+ ", \"source\": null, \"members\": [" + mols + "], \"mech\": [" + mech + "], \"regions\": [" + regs + "], \"groups\": [] }");
			firstg = false;
		}
		out(firstg ? "" : "\n");
	}
	out("  ]\n}\n");
	std::fclose(f);
	return true;
}

inline bool write_text(const std::string& path, const std::string& text)
{
	FILE* f = std::fopen(path.c_str(), "wb");
	if (f == nullptr) return false;
	std::fwrite(text.data(), 1, text.size(), f);
	std::fclose(f);
	return true;
}

inline bool ensure_dir(const std::string& dir)
{
	std::error_code ec;
	std::filesystem::create_directories(dir, ec);
	return !ec || std::filesystem::is_directory(dir);
}

// Summary line per label for the console.
inline void print_summary(const Recorder& r)
{
	std::map<std::string, std::pair<int, int>> per_label;   // molecules, bonds
	for (const RecBatch& b : r.batches) {
		per_label[b.label].first += static_cast<int>(b.mols.size());
		per_label[b.label].second += static_cast<int>(b.bonds.size());
	}
	for (const auto& kv : per_label)
		std::printf("  part %-12s %5d molecules %5d bonds\n", kv.first.c_str(), kv.second.first, kv.second.second);
	for (const RecMech& m : r.mech)
		std::printf("  mech %-12s id %d at (%.3f, %.3f) mask %d types %d/%d theta0 %.4f\n",
			m.label.c_str(), m.id, m.x, m.y, m.mask, m.type_front, m.type_back, m.theta0);
	for (const RecGas& g : r.gas)
		std::printf("  gas  %-12s layer %d [%.1f..%.1f]x[%.1f..%.1f] count %d T %.1f seed %u\n",
			g.label.c_str(), g.layer, g.x0, g.x1, g.y0, g.y1, g.count, g.temperature, g.seed);
	for (const RecZone& z : r.zones)
		std::printf("  zone %-4s id %d layer %d [%.1f..%.1f]x[%.1f..%.1f] entries %d period %d %s\n",
			z.kind == 1 ? "feed" : "sink", z.id, z.layer, z.x0, z.x1, z.y0, z.y1,
			static_cast<int>(z.entries.size()), z.period, z.enabled ? "open" : "closed");
}

}
