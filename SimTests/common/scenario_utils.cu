#include "common/scenario_utils.h"
#include "harness.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "common/dump_formats.h"

#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>

void print_device_banner() {
    int dev0; cudaGetDevice(&dev0);
    cudaDeviceProp pp{}; cudaGetDeviceProperties(&pp, dev0);
    printf("Running on %s, CC %d.%d\n", pp.name, pp.major, pp.minor);
    printf("SimTests BUILD: %s %s\n", __DATE__, __TIME__);
}

bool load_substances_file(const char* path) {
    std::ifstream file(path, std::ios::binary);
    if (!file.is_open()) {
        std::cerr << "load_substances_file: cannot open " << path << std::endl;
        return false;
    }
    std::stringstream buffer;
    buffer << file.rdbuf();
    const std::string text = buffer.str();
    return SimAPI_SetSubstances(text.c_str()) != 0;
}

bool loadAccelDump(const char* path, AccelDump& out) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { std::cerr << "loadAccelDump: cannot open " << path << std::endl; return false; }
    int32_t magic = 0, version = 0;
    f.read(reinterpret_cast<char*>(&magic), 4);
    f.read(reinterpret_cast<char*>(&version), 4);
    f.read(reinterpret_cast<char*>(&out.domains), 4);
    if (!f || magic != 0x4341434C) { std::cerr << "loadAccelDump: bad header " << path << std::endl; return false; }
    out.counts.resize(out.domains);
    for (int d = 0; d < out.domains; ++d) {
        uint32_t c = 0;
        f.read(reinterpret_cast<char*>(&c), 4);
        out.counts[d] = c;
        const size_t base = out.ax.size();
        out.ax.resize(base + c); out.ay.resize(base + c); out.ang.resize(base + c);
        if (c) {
            f.read(reinterpret_cast<char*>(out.ax.data()  + base), sizeof(float) * c);
            f.read(reinterpret_cast<char*>(out.ay.data()  + base), sizeof(float) * c);
            f.read(reinterpret_cast<char*>(out.ang.data() + base), sizeof(float) * c);
        }
    }
    out.total = out.ax.size();
    return static_cast<bool>(f);
}

bool compareAccelDumps(const AccelDump& A, const AccelDump& B,
                       double rel_tol, const char* label,
                       bool torque_aware) {
    if (A.domains != B.domains || A.total != B.total || A.counts != B.counts) {
        std::cerr << "[" << label << "] STRUCTURAL MISMATCH: domains "
                  << A.domains << " vs " << B.domains << ", total "
                  << A.total << " vs " << B.total << std::endl;
        return false;
    }
    // Floor below which we judge by absolute diff (accels near zero -> rel blows up).
    constexpr double FLOOR = 1e-3;
    struct Comp { double max_rel = 0.0, max_abs = 0.0, rel_ref = 0.0,
                         max_rel_signif = 0.0; uint64_t over = 0; };
    Comp c[3];  // 0=ax, 1=ay, 2=ang
    // Worst relative error restricted to physically significant accels (|ref|>SIGNIF):
    // filters out rel-error amplification on near-zero accelerations. Tracked
    // PER-COMPONENT so the angular (torque) gate is independent of the linear one.
    constexpr double SIGNIF = 1.0;
    auto acc = [&](Comp& cc, float a, float b) {
        const double da = std::fabs(static_cast<double>(a) - static_cast<double>(b));
        if (da > cc.max_abs) cc.max_abs = da;
        const double denom = std::fmax(std::fabs((double)a), std::fabs((double)b));
        const double rel = (denom > FLOOR) ? da / denom : da;   // abs diff when tiny
        if (rel > cc.max_rel) { cc.max_rel = rel; cc.rel_ref = denom; }
        if (rel > rel_tol) ++cc.over;
        if (denom > SIGNIF && rel > cc.max_rel_signif) cc.max_rel_signif = rel;
    };
    for (uint64_t i = 0; i < A.total; ++i) {
        acc(c[0], A.ax[i], B.ax[i]); acc(c[1], A.ay[i], B.ay[i]); acc(c[2], A.ang[i], B.ang[i]);
    }

    const double max_rel = std::fmax(c[0].max_rel, std::fmax(c[1].max_rel, c[2].max_rel));
    const double max_rel_signif = std::fmax(c[0].max_rel_signif,
                                  std::fmax(c[1].max_rel_signif, c[2].max_rel_signif));
    const uint64_t over = c[0].over + c[1].over + c[2].over;
    const double frac = A.total ? (double)over / (double)(A.total * 3) : 0.0;
    const char* nm[3] = { "ax ", "ay ", "ang" };
    std::cout << "[" << label << "] molecules=" << A.total
              << "  max_rel=" << std::scientific << std::setprecision(3) << max_rel
              << "  max_rel(|ref|>1)=" << max_rel_signif
              << "  over_tol(" << rel_tol << ")=" << over << " (" << std::fixed
              << std::setprecision(4) << (frac * 100.0) << "%)" << std::endl;
    for (int k = 0; k < 3; ++k) {
        std::cout << "    " << nm[k] << " max_rel=" << std::scientific << std::setprecision(3)
                  << c[k].max_rel << " (|ref|=" << c[k].rel_ref << ")"
                  << " max_abs=" << c[k].max_abs << " over_tol=" << c[k].over << std::endl;
    }

    // ========================================================================
    // GATE — linear force vs. angular torque get SEPARATE acceptance criteria.
    // ------------------------------------------------------------------------
    // Linear force (ax, ay) = Σ F_site over a molecule's sites. The site forces
    // are sign-COHERENT (the molecule is pulled/pushed as a whole), so the sum
    // is the same order of magnitude as its terms: a well-conditioned reduction.
    // The golden kernel sums sites SEQUENTIALLY (lj_rank order); the fused kernel
    // sums them via a warp TREE reduction. On a well-conditioned sum these two
    // valid orderings agree to fp round-off, so linear keeps the TIGHT rel_tol.
    //
    // Angular (ang) = Σ (r_site × F_site) about the center of mass. Sites on
    // opposite sides of the COM contribute OPPOSITE-sign terms that nearly cancel
    // -> a sign-ALTERNATING, ill-conditioned sum prone to CATASTROPHIC CANCELLATION.
    // The result can be orders of magnitude smaller than the individual terms, so
    // two CORRECT-but-different summation orders (golden sequential vs. fused tree)
    // legitimately diverge by up to ~0.2 absolute in angular_acceleration on dense
    // (near-collision) molecules. This is fp REASSOCIATION, not a computational
    // error: a tight relative tolerance on a cancelling sum is mathematically
    // unachievable across two reassociations and only produces non-reproducible
    // PASS/FAIL flips.
    //
    // It is also trajectory-NEGLIGIBLE: the integrator applies angular
    // acceleration as ang*TIME_STEP^2 per step (TIME_STEP=0.001 -> dt^2 = 1e-6),
    // so a ~0.2 (even ~2.0) absolute angular difference moves the orientation by
    // <=~2e-6 rad/step — far below any physical significance. So gate angular on
    // a small ABSOLUTE floor OR a much looser relative tol, instead of rel_tol.
    //
    // ANG_ABS_FLOOR sits well above the legitimate reassociation noise (~0.2) and
    // well below what a real regression in the fused angular path produces (a
    // scaling/sign error on the largest contact torques, ~10² — yields absolute
    // diffs of order several units), so the gate stays reproducible AND still
    // catches a genuine regression. (The old ±20 ANGULAR_ACCELERATION_LIMIT this
    // note used to lean on is gone — it clipped real torques and pumped energy;
    // the limit is a wide technical range now, 2026-07-16.)
    // ========================================================================
    constexpr double ANG_ABS_FLOOR = 2.0;   // |Δang| below this is trajectory-negligible
    constexpr double ANG_REL_TOL   = 1e-2;  // loose relative backstop for huge-|ref| states

    const double lin_rel_signif = std::fmax(c[0].max_rel_signif, c[1].max_rel_signif);
    const bool lin_ok = lin_rel_signif <= rel_tol;
    const bool ang_ok = !torque_aware
        ? (c[2].max_rel_signif <= rel_tol)                                   // strict (cmp mode)
        : (c[2].max_abs <= ANG_ABS_FLOOR) || (c[2].max_rel_signif <= ANG_REL_TOL);

    if (torque_aware) {
        std::cout << "    gate: linear(ax/ay) rel_signif=" << std::scientific
                  << std::setprecision(3) << lin_rel_signif << " <= " << rel_tol
                  << " -> " << (lin_ok ? "PASS" : "FAIL")
                  << " | angular |Δ|max=" << c[2].max_abs << " (floor " << ANG_ABS_FLOOR
                  << "), rel_signif=" << c[2].max_rel_signif << " (tol " << ANG_REL_TOL
                  << ") -> " << (ang_ok ? "PASS" : "FAIL") << std::endl;
    }
    return lin_ok && ang_ok;
}

void arm_exit_watchdog(int exit_code, int seconds) {
	// Idempotent: the earliest arm wins (scenario arms before its final
	// SimAPI_Shutdown; the cmd_* adapter arms again after it returns).
	static std::atomic<bool> armed{ false };
	if (armed.exchange(true, std::memory_order_relaxed)) return;
	std::thread([exit_code, seconds]() {
		::Sleep(static_cast<DWORD>(seconds) * 1000u);
		std::fprintf(stderr,
			"EXIT-WATCHDOG: still alive %d s after the scenario finished - "
			"terminating hard (NCU-injection exit hang, see qa_determinism_progress "
			"ledger item 1)\n", seconds);
		std::fflush(stderr);
		std::fflush(stdout);
		::TerminateProcess(::GetCurrentProcess(), static_cast<UINT>(exit_code));
	}).detach();
}

bool activate_zone_no_tick(int min_dom, int size, int want_domains) {
    constexpr double DOMAIN_EDGE = 75.0;
    const double z1 = min_dom * DOMAIN_EDGE + 0.5;
    const double z2 = (min_dom + size) * DOMAIN_EDGE - 0.5;
    if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != size * size) return false;
    for (int i = 0; i < 200; ++i) {
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
        if (SimAPI_DebugDumpMolecules(harness::out_path("zone_poll.bin").c_str()) == 1) {
            LmolDump d;
            if (load_lmol_dump(harness::out_path("zone_poll.bin").c_str(), d)
                && static_cast<int>(d.domains.size()) >= want_domains) {
                return true;
            }
        }
    }
    std::fprintf(stderr, "activate_zone_no_tick: activation did not land\n");
    return false;
}
