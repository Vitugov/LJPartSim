#include "scenarios/q16_test.h"

#include <iostream>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include "data_set/primitives/exp_index_counter.h"

// ============================================================================
// Q16/FMA counting-policy unit check (host, instant).
// Compares CountingPolicy<Q16> and <FMA> against the exact rational
// round-half-up reference k = round(M*data/TOTAL_STEPS) over the FULL uint8
// range. The production lambda_t shape demands strict three-way equality; the
// spread shapes allow |diff| <= 1 (the pre-rounded Q16 scale or the float
// ratio may legitimately flip an exact-half boundary). The 2026-07 operator-
// precedence bug in the Q16 policy (`data == (...)`) fails this on nearly
// every input.
// ============================================================================
template<int M, int S_NUM, int S_DEN, bool StrictEq>   // not "STRICT": windows.h macro
static bool CheckCountingPolicies(const char* name) {
    using namespace particle_craft::data_set::primitives;
    constexpr int TOTAL = (M * S_NUM + S_DEN / 2) / S_DEN;
    using Q16 = CountingPolicy<CountingMode::Q16, M, TOTAL>;
    using FMA = CountingPolicy<CountingMode::FMA, M, TOTAL>;

    int worst_q16 = 0, worst_fma = 0, worst_cross = 0;
    for (int d = 0; d <= 255; ++d) {
        const uint8_t data = static_cast<uint8_t>(d);
        const int q = Q16::calculate(data);
        const int f = FMA::calculate(data);
        // Exact round-half-up of M*d/TOTAL in integer arithmetic.
        const int ref = static_cast<int>((2LL * M * d + TOTAL) / (2LL * TOTAL));
        const int dq = std::abs(q - ref);
        const int df = std::abs(f - ref);
        const int dx = std::abs(q - f);
        if (dq > worst_q16)   worst_q16 = dq;
        if (df > worst_fma)   worst_fma = df;
        if (dx > worst_cross) worst_cross = dx;
    }
    const int tol = StrictEq ? 0 : 1;
    const bool ok = worst_q16 <= tol && worst_fma <= tol && worst_cross <= tol;
    printf("  %-24s M=%3d TOTAL=%3d  |Q16-ref|max=%d |FMA-ref|max=%d |Q16-FMA|max=%d  %s\n",
        name, M, TOTAL, worst_q16, worst_fma, worst_cross, ok ? "OK" : "FAIL");
    return ok;
}

bool RunQ16UnitCheck() {
    std::cout << "\n=== Q16/FMA counting-policy unit check ===" << std::endl;
    bool ok = true;
    // Production lambda_t shape (base_types_declaration.h): the Q16 scale is
    // exactly 2^16 and the FMA ratio exactly 1.0f -> strict equality.
    ok &= CheckCountingPolicies<33, 1, 1, true>("lambda_t <33,1,1> PROD");
    // Representative spreads.
    ok &= CheckCountingPolicies<33, 2, 1, false>("<33,2,1>");
    ok &= CheckCountingPolicies<10, 3, 2, false>("<10,3,2>");
    ok &= CheckCountingPolicies<126, 2, 1, false>("<126,2,1>");
    ok &= CheckCountingPolicies<1, 255, 1, false>("<1,255,1> max steps");
    std::cout << "  RESULT: " << (ok ? "PASS" : "FAIL") << std::endl;
    return ok;
}
