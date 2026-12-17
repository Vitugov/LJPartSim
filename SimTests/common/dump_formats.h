#pragma once

// Readers for the debug dump formats produced by SimAPI_DebugDumpMolecules
// ("LMOL" v3) and SimAPI_DebugDumpFieldAccel ("LFLD" v2). Shared by the
// field/gravity/coulomb/reaction numeric harnesses. Host-only, nvcc-safe.

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include <cuda_runtime.h>

struct LmolDomain {
	int2 offset{};
	std::vector<float2>   pos;
	std::vector<float2>   vel;
	std::vector<uint16_t> type;
	std::vector<uint32_t> orient_raw;   // AngleU32 steps (v3)
	std::vector<uint32_t> angvel_raw;   // f32 bits (v3)
	std::vector<uint8_t>  lambda_raw;   // ExpIndexCounter step (0 = mature)
	std::vector<uint16_t> tracked;      // tracked pair id (0 = not tracked)
	std::vector<uint32_t> e_int;        // passive energy buffer (dormant = 0)
};

struct LmolDump {
	std::vector<LmolDomain> domains;
	size_t total_molecules() const {
		size_t n = 0;
		for (const auto& d : domains) n += d.pos.size();
		return n;
	}
};

struct LfldDomain {
	int2 offset{};
	std::vector<float2> e;         // per-unit-G cached gravity acceleration
	std::vector<float2> coul_lin;  // Coulomb grid-tier linear acceleration
	std::vector<float>  coul_ang;  // Coulomb grid-tier angular acceleration
};

struct LfldDump {
	std::vector<LfldDomain> domains;
};

// f32 bits -> float (the v3 angular-velocity column; replaces the old
// half decoder — no half fields remain in the dump).
inline float f32_bits_to_float(uint32_t bits) {
	float out;
	std::memcpy(&out, &bits, 4);
	return out;
}

template<typename T>
static bool read_pod_array(std::ifstream& f, std::vector<T>& out, uint32_t count) {
	out.resize(count);
	f.read(reinterpret_cast<char*>(out.data()), sizeof(T) * count);
	return static_cast<bool>(f);
}

inline bool load_lmol_dump(const char* path, LmolDump& out) {
	std::ifstream f(path, std::ios::binary);
	if (!f) { std::fprintf(stderr, "load_lmol_dump: cannot open %s\n", path); return false; }
	int32_t magic = 0, version = 0, dc = 0;
	f.read(reinterpret_cast<char*>(&magic), 4);
	f.read(reinterpret_cast<char*>(&version), 4);
	f.read(reinterpret_cast<char*>(&dc), 4);
	if (magic != 0x4C4F4D4C || version != 3) {
		std::fprintf(stderr, "load_lmol_dump: bad header in %s (need LMOL v3)\n", path);
		return false;
	}
	out.domains.clear();
	out.domains.reserve(dc);
	for (int d = 0; d < dc; ++d) {
		LmolDomain dom;
		uint32_t count = 0;
		f.read(reinterpret_cast<char*>(&dom.offset.x), 4);
		f.read(reinterpret_cast<char*>(&dom.offset.y), 4);
		f.read(reinterpret_cast<char*>(&count), 4);
		if (!f) return false;
		if (count > 0) {
			if (!read_pod_array(f, dom.pos, count)) return false;
			if (!read_pod_array(f, dom.vel, count)) return false;
			if (!read_pod_array(f, dom.type, count)) return false;
			if (!read_pod_array(f, dom.orient_raw, count)) return false;
			if (!read_pod_array(f, dom.angvel_raw, count)) return false;
			if (!read_pod_array(f, dom.lambda_raw, count)) return false;
			if (!read_pod_array(f, dom.tracked, count)) return false;
			if (!read_pod_array(f, dom.e_int, count)) return false;
		}
		out.domains.push_back(std::move(dom));
	}
	return true;
}

inline bool load_lfld_dump(const char* path, LfldDump& out) {
	std::ifstream f(path, std::ios::binary);
	if (!f) { std::fprintf(stderr, "load_lfld_dump: cannot open %s\n", path); return false; }
	int32_t magic = 0, version = 0, dc = 0;
	f.read(reinterpret_cast<char*>(&magic), 4);
	f.read(reinterpret_cast<char*>(&version), 4);
	f.read(reinterpret_cast<char*>(&dc), 4);
	if (magic != 0x444C464C || version != 2) {
		std::fprintf(stderr, "load_lfld_dump: bad header in %s\n", path);
		return false;
	}
	out.domains.clear();
	out.domains.reserve(dc);
	for (int d = 0; d < dc; ++d) {
		LfldDomain dom;
		uint32_t count = 0;
		f.read(reinterpret_cast<char*>(&dom.offset.x), 4);
		f.read(reinterpret_cast<char*>(&dom.offset.y), 4);
		f.read(reinterpret_cast<char*>(&count), 4);
		if (!f) return false;
		if (count > 0) {
			if (!read_pod_array(f, dom.e, count)) return false;
			if (!read_pod_array(f, dom.coul_lin, count)) return false;
			if (!read_pod_array(f, dom.coul_ang, count)) return false;
		}
		out.domains.push_back(std::move(dom));
	}
	return true;
}
