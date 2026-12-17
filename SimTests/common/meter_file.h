#pragma once

// Energymeter file decoder + the drift gate (meter design §9.2): ONE reader
// of the W-record text contract, and the verdict helper on top of it. The
// verdict lives HERE — in the tests, not the engine: the acceptable drift
// depends on the scene, the duration and the configuration (§2.4).
//
// File contract (schema 2, Ф′ 2026-07-22): '#' header lines, then one line
// per record:
//   W; update; layer; sys_flags; stride; layers; beta; G; gx; gy;
//   n_molecules; n_domains; zone_x0..zone_y1; e_kin_trans; e_kin_rot; e_buf;
//   e_chem; u_ext; u_lj; u_grav; u_coulomb; n_events; saturations;
//   w_thermostat; w_forcehand; w_mech; de_tunnel; u_fade_shortfall
// ALL values are decimal integers. Stock/flow energy columns are 2^-24
// quanta EXCEPT e_buf (native 2^-7); beta/G/gx/gy are f32 bit patterns.
// e_chem = Σ per-type formation energies (stock chemistry): reaction energy
// is STATE — records are complete snapshots at any stride.
// u_fade_shortfall = cumulative Д10 unpaid freeze debits (bond worlds) — an
// INJECTION source (de_sources side, +), exact by construction (integer
// e_int-quanta << 17); the sum of BOND_FADE_FLOOR_CLAMP payloads, counted.
// An unknown schema number is REJECTED loudly — never silently misparsed.

#include <cstdint>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

struct MeterRecord {
	// Indices into v[]: 0=update, 1=layer, then the 28 record values in the
	// contract order (2=sys_flags .. 29=u_fade_shortfall).
	static constexpr int COLUMNS = 2 + 28;
	enum Col : int {
		UPDATE = 0, LAYER, SYS_FLAGS, STRIDE, LAYERS, BETA, G, GX, GY,
		N_MOLECULES, N_DOMAINS, ZONE_X0, ZONE_Y0, ZONE_X1, ZONE_Y1,
		E_KIN_TRANS, E_KIN_ROT, E_BUF, E_CHEM, U_EXT, U_LJ, U_GRAV, U_COULOMB,
		N_EVENTS, SATURATIONS,
		W_THERMOSTAT, W_FORCEHAND, W_MECH, DE_TUNNEL, U_FADE_SHORTFALL
	};
	long long v[COLUMNS] = {};

	static constexpr double METER_Q = 1.0 / 16777216.0;   // 2^-24
	static constexpr double E_BUF_Q = 1.0 / 128.0;        // 2^-7 (native e_int)

	double meter(const int col) const {
		return static_cast<double>(v[col]) * METER_Q;
	}
	double e_buf_units() const {
		return static_cast<double>(v[E_BUF]) * E_BUF_Q;
	}
	float f32(const int col) const {
		const uint32_t bits = static_cast<uint32_t>(v[col]);
		float out;
		std::memcpy(&out, &bits, sizeof(out));
		return out;
	}
	// The stock total in energy units — the NVE-gate observable. Reaction
	// energy is inside (e_chem, stock chemistry); v2 flow sources are NOT
	// folded in — a balance check compares d(E_total) against d(sources).
	double e_total() const {
		return meter(E_KIN_TRANS) + meter(E_KIN_ROT) + e_buf_units()
		     + meter(E_CHEM) + meter(U_EXT) + meter(U_LJ)
		     + meter(U_GRAV) + meter(U_COULOMB);
	}
	// u_fade_shortfall enters HERE (Ф′, owner 2026-07-22): the Д10 unpaid
	// remainder is an INJECTION — energy that appeared without payment — so
	// its place is among the sources, not inside the raw stock. The NVE
	// closure Δ(E_total) − Δ(sources) includes it identically by construction.
	double de_sources() const {
		return meter(W_THERMOSTAT) + meter(W_FORCEHAND)
		     + meter(W_MECH) + meter(DE_TUNNEL) + meter(U_FADE_SHORTFALL);
	}
};

struct MeterFileData {
	std::vector<std::string> header;
	std::vector<MeterRecord> records;      // all layers, file order
	std::vector<std::string> other;        // unexpected lines (overflow markers…)

	std::vector<MeterRecord> layer(const int L) const {
		std::vector<MeterRecord> out;
		for (const MeterRecord& r : records) {
			if (r.v[MeterRecord::LAYER] == L) out.push_back(r);
		}
		return out;
	}
};

inline bool load_meter_file(const std::string& path, MeterFileData& out) {
	std::ifstream f(path, std::ios::binary);
	if (!f) return false;
	std::string line;
	while (std::getline(f, line)) {
		if (!line.empty() && line.back() == '\r') line.pop_back();
		if (line.empty()) continue;
		if (line[0] == '#') {
			// Schema gate: an unknown schema number must fail LOUDLY here,
			// not misparse silently downstream (owner 2026-07-22).
			const size_t s = line.find("schema=");
			if (s != std::string::npos &&
				line.compare(s, 8, "schema=2") != 0) {
				std::fprintf(stderr,
					"load_meter_file: UNKNOWN SCHEMA in '%s' — this decoder "
					"reads schema=2 only (line: %s)\n",
					path.c_str(), line.c_str());
				return false;
			}
			out.header.push_back(line);
			continue;
		}
		if (line.rfind("W; ", 0) == 0) {
			MeterRecord w{};
			std::stringstream ss(line.substr(2));
			std::string tok;
			int idx = 0;
			while (std::getline(ss, tok, ';') && idx < MeterRecord::COLUMNS) {
				w.v[idx++] = std::stoll(tok);
			}
			if (idx != MeterRecord::COLUMNS) { out.other.push_back(line); continue; }
			out.records.push_back(w);
			continue;
		}
		out.other.push_back(line);
	}
	return true;
}

// The balance verdict (design §9.2/§10): over every window of `window`
// consecutive records of one layer, the source-corrected stock drift
//   |Δ(E_total) − Δ(Σ sources)|
// must stay under `tolerance` energy units. Returns true when the balance
// holds; prints the worst window on failure. The caller picks the window and
// the tolerance per scene (a coarse sanity bar in the smoke, a calibrated
// bar in the nightly NVE gate).
inline bool energy_drift_gate(const std::vector<MeterRecord>& records,
                              const int window, const double tolerance)
{
	if (static_cast<int>(records.size()) < 2 || window < 1) return true;
	double worst = 0.0;
	int worst_at = -1;
	const int n = static_cast<int>(records.size());
	for (int i = 0; i + 1 < n; ++i) {
		const int j = (i + window < n) ? i + window : n - 1;
		const double drift =
			(records[j].e_total() - records[i].e_total())
			- (records[j].de_sources() - records[i].de_sources());
		if (std::fabs(drift) > std::fabs(worst)) {
			worst = drift;
			worst_at = i;
		}
	}
	if (std::fabs(worst) <= tolerance) return true;
	std::fprintf(stderr,
		"energy_drift_gate: FAIL — worst window drift %.6f (> %.6f) at record %d\n",
		worst, tolerance, worst_at);
	return false;
}
