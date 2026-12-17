#pragma once

// Reader for the "LBND" v1 bond-catalog dump (SimAPI_DebugDumpBonds):
// per domain — offset, molecule count, bond_tag[], mol_to_sites[] (Chunk),
// total_rows, site_to_mol[] (Chunk as {mol, rank}), partner_count[] and the
// FULL row planes of the live prefix (ROW_SLOTS wide — the zero-tail slots
// beyond a row's count ride along so tests can verify the tail discipline).
// Host-only, nvcc-safe. Sibling of dump_formats.h.

#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>
#include <cuda_runtime.h>

constexpr int LBND_ROW_SLOTS = 12;   // BOND_PER_SITE_LIMIT at dump time

struct LbndPair { uint16_t a, b; };  // generic u16|u16 (Chunk mirror)

struct LbndDomain {
	int2 offset{};
	uint32_t mol_count = 0;
	std::vector<uint32_t> bond_tag;        // [mol_count]
	std::vector<uint16_t> liq;             // [mol_count] persistent liq coordinate (v2, liq_t)
	std::vector<LbndPair> mol_to_sites;    // [mol_count] {first row, sites}
	uint32_t total_rows = 0;
	std::vector<LbndPair> site_to_mol;     // [total_rows] {mol, rank}
	std::vector<uint8_t>  partner_count;   // [total_rows]
	std::vector<uint32_t> partner_tag;     // [total_rows * ROW_SLOTS]
	std::vector<uint8_t>  partner_ord;     // [total_rows * ROW_SLOTS]
};

struct LbndDump {
	std::vector<LbndDomain> domains;
	size_t total_molecules() const {
		size_t n = 0;
		for (const auto& d : domains) n += d.mol_count;
		return n;
	}
	size_t total_records() const {
		size_t n = 0;
		for (const auto& d : domains)
			for (uint8_t c : d.partner_count) n += c;
		return n;
	}
};

template<typename T>
static bool lbnd_read_array(std::ifstream& f, std::vector<T>& out, size_t count) {
	out.resize(count);
	f.read(reinterpret_cast<char*>(out.data()), sizeof(T) * count);
	return static_cast<bool>(f);
}

// ============================================================================
// Reader for the "LBNP" v2 bond-resolve dump (SimAPI_DebugDumpBondPrep):
// per domain — offset, molecule count, then the own-site tables (n_dom,
// to_win_spatial[], to_molecule[] as raw u32, bond pack words 0/1, wall pack
// words 0..2, wca pack words 0..2 as u64) and the window tables (n_win,
// molecule_ref[] as raw u32, the baked liq plane as u8). Ref decode helpers
// mirror mol_ref / mol_lj_ref_temp bit layouts (dir 0..3, mol 4..15,
// lj_id 16..23, additional 24..31).
// ============================================================================

constexpr uint16_t LBNP_NO_SITE = 0xFFFF;

struct LbnpRef {
	uint8_t dir; uint16_t mol; uint8_t rank; uint8_t extra;
	static LbnpRef decode(uint32_t raw) {
		return { static_cast<uint8_t>(raw & 0xF),
		         static_cast<uint16_t>((raw >> 4) & 0xFFF),
		         static_cast<uint8_t>((raw >> 16) & 0xFF),
		         static_cast<uint8_t>((raw >> 24) & 0xFF) };
	}
};

// PairListPartners6 pack decode (10-bit biased deltas, count in bits 60..63).
inline int lbnp_pack_size(uint64_t pack) {
	return static_cast<int>((pack >> 60) & 0xF);
}
inline int lbnp_pack_delta(uint64_t pack, int i) {
	return static_cast<int>((pack >> (i * 10)) & 0x3FF) - 512;
}

struct LbnpDomain {
	int2 offset{};
	uint32_t mol_count = 0;
	int32_t n_dom = 0;
	std::vector<uint16_t> to_win;          // [n_dom] own site -> window index
	std::vector<uint32_t> to_molecule;     // [n_dom] raw mol_scatter_ref
	std::vector<uint64_t> pack0;           // [n_dom] bond packs
	std::vector<uint64_t> pack1;           // [n_dom]
	std::vector<uint64_t> wall0;           // [n_dom] wall packs (v2)
	std::vector<uint64_t> wall1;           // [n_dom]
	std::vector<uint64_t> wall2;           // [n_dom]
	std::vector<uint64_t> wca0;            // [n_dom] wca packs (v2)
	std::vector<uint64_t> wca1;            // [n_dom]
	std::vector<uint64_t> wca2;            // [n_dom]
	int32_t n_win = 0;
	std::vector<uint32_t> win_ref;         // [n_win] raw mol_lj_ref
	std::vector<uint16_t> liq;             // [n_win] baked PHASE plane (v3: liq_t)

	// Decode one site's partner window indices from a 3-word pack column.
	std::vector<uint16_t> decode_wall_sites(const std::vector<uint64_t>* words[3],
		int r, uint16_t own_win) const
	{
		std::vector<uint16_t> out;
		for (int w = 0; w < 3; ++w) {
			const uint64_t pack = (*words[w])[r];
			const int n = lbnp_pack_size(pack);
			for (int i = 0; i < n; ++i)
				out.push_back(static_cast<uint16_t>(own_win + lbnp_pack_delta(pack, i)));
			if (n < 6) break;
		}
		return out;
	}
	std::vector<uint16_t> wall_sites(int r, uint16_t own_win) const {
		const std::vector<uint64_t>* w[3] = { &wall0, &wall1, &wall2 };
		return decode_wall_sites(w, r, own_win);
	}
	std::vector<uint16_t> wca_sites(int r, uint16_t own_win) const {
		const std::vector<uint64_t>* w[3] = { &wca0, &wca1, &wca2 };
		return decode_wall_sites(w, r, own_win);
	}
};

struct LbnpDump {
	std::vector<LbnpDomain> domains;
};

inline bool load_lbnp_dump(const char* path, LbnpDump& out) {
	std::ifstream f(path, std::ios::binary);
	if (!f) { std::fprintf(stderr, "load_lbnp_dump: cannot open %s\n", path); return false; }
	int32_t magic = 0, version = 0, dc = 0;
	f.read(reinterpret_cast<char*>(&magic), 4);
	f.read(reinterpret_cast<char*>(&version), 4);
	f.read(reinterpret_cast<char*>(&dc), 4);
	if (magic != 0x504E424C || version != 3) {
		std::fprintf(stderr, "load_lbnp_dump: bad header in %s (need LBNP v2)\n", path);
		return false;
	}
	out.domains.clear();
	out.domains.reserve(dc);
	for (int d = 0; d < dc; ++d) {
		LbnpDomain dom;
		f.read(reinterpret_cast<char*>(&dom.offset.x), 4);
		f.read(reinterpret_cast<char*>(&dom.offset.y), 4);
		f.read(reinterpret_cast<char*>(&dom.mol_count), 4);
		if (!f) return false;
		if (dom.mol_count > 0) {
			f.read(reinterpret_cast<char*>(&dom.n_dom), 4);
			if (!f) return false;
			if (dom.n_dom > 0) {
				if (!lbnd_read_array(f, dom.to_win, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.to_molecule, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.pack0, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.pack1, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.wall0, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.wall1, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.wall2, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.wca0, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.wca1, dom.n_dom)) return false;
				if (!lbnd_read_array(f, dom.wca2, dom.n_dom)) return false;
			}
			f.read(reinterpret_cast<char*>(&dom.n_win), 4);
			if (!f) return false;
			if (dom.n_win > 0) {
				if (!lbnd_read_array(f, dom.win_ref, dom.n_win)) return false;
				if (!lbnd_read_array(f, dom.liq, dom.n_win)) return false;
			}
		}
		out.domains.push_back(std::move(dom));
	}
	return true;
}

inline bool load_lbnd_dump(const char* path, LbndDump& out) {
	std::ifstream f(path, std::ios::binary);
	if (!f) { std::fprintf(stderr, "load_lbnd_dump: cannot open %s\n", path); return false; }
	int32_t magic = 0, version = 0, dc = 0;
	f.read(reinterpret_cast<char*>(&magic), 4);
	f.read(reinterpret_cast<char*>(&version), 4);
	f.read(reinterpret_cast<char*>(&dc), 4);
	if (magic != 0x444E424C || version != 2) {
		std::fprintf(stderr, "load_lbnd_dump: bad header in %s (need LBND v1)\n", path);
		return false;
	}
	out.domains.clear();
	out.domains.reserve(dc);
	for (int d = 0; d < dc; ++d) {
		LbndDomain dom;
		f.read(reinterpret_cast<char*>(&dom.offset.x), 4);
		f.read(reinterpret_cast<char*>(&dom.offset.y), 4);
		f.read(reinterpret_cast<char*>(&dom.mol_count), 4);
		if (!f) return false;
		if (dom.mol_count > 0) {
			if (!lbnd_read_array(f, dom.bond_tag, dom.mol_count)) return false;
			if (!lbnd_read_array(f, dom.liq, dom.mol_count)) return false;   // v2
			if (!lbnd_read_array(f, dom.mol_to_sites, dom.mol_count)) return false;
			f.read(reinterpret_cast<char*>(&dom.total_rows), 4);
			if (!f) return false;
			if (dom.total_rows > 0) {
				if (!lbnd_read_array(f, dom.site_to_mol, dom.total_rows)) return false;
				if (!lbnd_read_array(f, dom.partner_count, dom.total_rows)) return false;
				if (!lbnd_read_array(f, dom.partner_tag,
					static_cast<size_t>(dom.total_rows) * LBND_ROW_SLOTS)) return false;
				if (!lbnd_read_array(f, dom.partner_ord,
					static_cast<size_t>(dom.total_rows) * LBND_ROW_SLOTS)) return false;
			}
		}
		out.domains.push_back(std::move(dom));
	}
	return true;
}
