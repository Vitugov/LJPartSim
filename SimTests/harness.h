#pragma once

// Minimal shared test harness (P0.2). Header-only, host-only.
//
//   CHECK(cond, "msg")   — records the result, prints "[FAIL] msg" on failure,
//                          returns cond (composes with the existing
//                          `ok &= ...` pattern);
//   REQUIRE(cond, "msg") — like CHECK but returns 1 from the enclosing test
//                          function on failure. ONLY for int-returning test
//                          functions (0 = success) — in a bool-returning
//                          function `return 1` would read as PASS;
//   SECTION("name")      — prints a section header;
//   harness::summary()   — prints "N passed / M failed", returns exit code
//                          (0 iff no failure was recorded).
//
// Retrofit policy (P0.2): adopt ONLY where it mechanically replaces an
// existing `ok &= (…) || (std::cerr …)` / expect-lambda pattern. New tests
// (Phase D onward) must use it.

#include <cstdio>
#include <filesystem>
#include <string>

namespace harness {

	// All artifacts a test writes (dumps, saves, polls) go under test_out/ in
	// the CWD (P0.4) — a full test run must leave `git status` clean when run
	// from the repo root. Creates the directory on first use (idempotent, and
	// robust for smoke child processes).
	inline std::string out_path(const std::string& name) {
		std::error_code ec;
		std::filesystem::create_directories("test_out", ec);
		return (std::filesystem::path("test_out") / name).string();
	}

	namespace detail {
		inline int passed = 0;
		inline int failed = 0;
	}

	inline bool check(bool ok, const char* msg) {
		if (ok) {
			++detail::passed;
		} else {
			++detail::failed;
			std::printf("[FAIL] %s\n", msg);
		}
		return ok;
	}

	inline void section(const char* name) {
		std::printf("\n--- %s ---\n", name);
	}

	inline int summary() {
		std::printf("harness: %d passed / %d failed\n", detail::passed, detail::failed);
		return detail::failed == 0 ? 0 : 1;
	}
}

#define CHECK(cond, msg)   harness::check((cond), (msg))
#define REQUIRE(cond, msg) do { if (!harness::check((cond), (msg))) return 1; } while (0)
#define SECTION(name)      harness::section(name)
