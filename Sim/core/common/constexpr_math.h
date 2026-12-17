#pragma once

namespace particle_craft::core::common
{
    // ============================================================================
    // Compile-time math functions for powers of two
    // ============================================================================

    /**
     * Returns floor(log₂(x)) - the power-of-two exponent for the range [2^n, 2^(n+1)]
     */
    constexpr int floor_log2(float x) {
        int n = 0;
        float pow2 = 1.0f;
        while (pow2 * 2.0f <= x) {
            pow2 *= 2.0f;
            n++;
        }
        return n;
    }

    /**
     * Returns 2^n (for positive and negative n)
     */
    constexpr float pow2(int n) {
        if (n >= 0) {
            float result = 1.0f;
            for (int i = 0; i < n; i++) {
                result *= 2.0f;
            }
            return result;
        } else {
            float result = 1.0f;
            for (int i = 0; i < -n; i++) {
                result /= 2.0f;
            }
            return result;
        }
    }

    /**
     * Returns ceil(log₂(x)) - the smallest power of two for which 2^n >= x
     */
    constexpr int next_power_of_2_log(float x) {
        int log2 = 0;
        float pow2 = 1.0f;
        while (pow2 < x) {
            pow2 *= 2.0f;
            log2++;
        }
        return log2;
    }

    /**
     * Returns the nearest power of two >= x
     */
    constexpr float next_power_of_2(float x) {
        return pow2(next_power_of_2_log(x));
    }
}
