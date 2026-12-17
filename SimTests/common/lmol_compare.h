#pragma once

// Bit-exact comparator over two LMOL molecule dumps (determinism D0).
// Domains are matched by GRID OFFSET (not array order); per domain the counts
// are compared first, then every payload array is memcmp'ed. The report names
// the first differing domain offset, the first differing index per array, and
// the total mismatch count. Host-only, nvcc-safe.

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <utility>
#include "common/dump_formats.h"

struct LmolCompareStats {
	bool structural_ok = true;       // same domain set, same per-domain counts
	uint64_t mismatched_values = 0;  // total differing elements across all arrays
	bool bit_exact() const { return structural_ok && mismatched_values == 0; }
};

namespace lmol_compare_detail {

	template<typename T>
	inline void compare_array(const std::vector<T>& a, const std::vector<T>& b,
	                          const char* name, int2 offset, LmolCompareStats& st,
	                          bool& domain_reported) {
		if (a.size() != b.size()) {   // guarded by the count check; belt and braces
			st.structural_ok = false;
			return;
		}
		if (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0) return;
		int first = -1;
		uint64_t diff = 0;
		for (size_t i = 0; i < a.size(); ++i) {
			if (std::memcmp(&a[i], &b[i], sizeof(T)) != 0) {
				if (first < 0) first = static_cast<int>(i);
				++diff;
			}
		}
		st.mismatched_values += diff;
		if (!domain_reported) {
			std::printf("  first differing domain: offset (%d,%d)\n", offset.x, offset.y);
			domain_reported = true;
		}
		std::printf("    %-7s first diff at index %d, %llu of %llu elements differ\n",
		            name, first, static_cast<unsigned long long>(diff),
		            static_cast<unsigned long long>(a.size()));
	}
}

// Compares B against A; prints a report for the first differing domain and a
// final total. max_reported_domains caps the per-domain output (the totals
// always cover everything).
inline LmolCompareStats compare_lmol_dumps(const LmolDump& A, const LmolDump& B,
                                           int max_reported_domains = 4) {
	using Key = std::pair<int, int>;
	LmolCompareStats st;

	std::map<Key, const LmolDomain*> bmap;
	for (const auto& d : B.domains) bmap[{ d.offset.x, d.offset.y }] = &d;

	if (A.domains.size() != B.domains.size()) {
		std::printf("  domain count differs: %zu vs %zu\n", A.domains.size(), B.domains.size());
		st.structural_ok = false;
	}

	int reported = 0;
	for (const auto& da : A.domains) {
		const auto it = bmap.find({ da.offset.x, da.offset.y });
		if (it == bmap.end()) {
			std::printf("  domain (%d,%d) present only in A\n", da.offset.x, da.offset.y);
			st.structural_ok = false;
			continue;
		}
		const LmolDomain& db = *it->second;
		if (da.pos.size() != db.pos.size()) {
			std::printf("  domain (%d,%d): count differs %zu vs %zu\n",
			            da.offset.x, da.offset.y, da.pos.size(), db.pos.size());
			st.structural_ok = false;
			continue;
		}
		bool domain_reported = reported >= max_reported_domains;   // true = suppress prints
		const uint64_t before = st.mismatched_values;
		using namespace lmol_compare_detail;
		compare_array(da.pos,        db.pos,        "pos",    da.offset, st, domain_reported);
		compare_array(da.vel,        db.vel,        "vel",    da.offset, st, domain_reported);
		compare_array(da.type,       db.type,       "type",   da.offset, st, domain_reported);
		compare_array(da.orient_raw, db.orient_raw, "orient", da.offset, st, domain_reported);
		compare_array(da.angvel_raw, db.angvel_raw, "angvel", da.offset, st, domain_reported);
		compare_array(da.lambda_raw, db.lambda_raw, "lambda", da.offset, st, domain_reported);
		compare_array(da.tracked,    db.tracked,    "tracked", da.offset, st, domain_reported);
		compare_array(da.e_int,      db.e_int,      "e_int",  da.offset, st, domain_reported);
		if (st.mismatched_values != before && reported < max_reported_domains) ++reported;
	}
	std::printf("  total mismatched elements: %llu; structural %s\n",
	            static_cast<unsigned long long>(st.mismatched_values),
	            st.structural_ok ? "OK" : "MISMATCH");
	return st;
}
