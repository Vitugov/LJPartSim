#pragma once

#include <cstdint>
#include <cassert>
#include <cuda_runtime.h>


namespace particle_craft::data_set
{
    struct PairListPartners6 {
        uint64_t data;

        // Constants for bit operations. Everything below derives from
        // BITS_PER_PARTNER — change it and the mask/bias/range follow.
        static constexpr uint32_t BITS_PER_PARTNER = 10;
        static constexpr uint32_t MAX_PARTNERS = 6;
        static constexpr uint32_t COUNT_SHIFT = 60;

        static constexpr uint64_t PARTNER_MASK = (1ull << BITS_PER_PARTNER) - 1;
        static constexpr uint64_t COUNT_MASK = 0xF;      // 4 bits

        // Offset mapping [DELTA_MIN, DELTA_MAX] → [0, 2^BITS_PER_PARTNER - 1]
        static constexpr int16_t BIAS = 1 << (BITS_PER_PARTNER - 1);
        static constexpr int DELTA_MIN = -static_cast<int>(BIAS);
        static constexpr int DELTA_MAX =  static_cast<int>(BIAS) - 1;

        static_assert(MAX_PARTNERS * BITS_PER_PARTNER <= COUNT_SHIFT,
            "partner payload must fit below the count field");

        // Does a window-index delta fit the encoding? Two compares against
        // compile-time constants — cheap enough for the build kernel's inner
        // loop. A delta outside this range MUST NOT be encoded: the mask would
        // wrap it into a valid-looking WRONG partner.
        __device__ __host__ __forceinline__
        static constexpr bool delta_in_range(int delta) {
            return delta >= DELTA_MIN && delta <= DELTA_MAX;
        }

        // Constructor
        __device__ __host__ __forceinline__ PairListPartners6() : data(0) {}

        // Clear
        __device__ __host__ __forceinline__ void clear() {
            data = 0;
        }

        // Get the number of elements
        __device__ __host__ __forceinline__ uint32_t size() const {
            return (data >> COUNT_SHIFT) & COUNT_MASK;
        }

        // Check whether it is full
        __device__ __host__ __forceinline__ bool is_full() const {
            return size() >= MAX_PARTNERS;
        }

        // Check whether it is empty
        __device__ __host__ __forceinline__ bool is_empty() const {
            return size() == 0;
        }

        // Add an element
        __device__ __host__ __forceinline__ void push(int16_t potential_index_delta) {
            uint32_t count = size();
            assert(count < MAX_PARTNERS);
            assert(delta_in_range(potential_index_delta));

            uint64_t encoded_value = static_cast<uint64_t>(potential_index_delta + BIAS) & PARTNER_MASK;
            uint32_t shift_amount = count * BITS_PER_PARTNER;

            data |= (encoded_value << shift_amount);
            data += (1ULL << COUNT_SHIFT);
        }

        // Get an element by index
        __device__ __host__ __forceinline__ int16_t get(uint32_t index) const {
            assert(index < size());

            uint32_t shift_amount = index * BITS_PER_PARTNER;
            uint64_t encoded_value = (data >> shift_amount) & PARTNER_MASK;

            return static_cast<int16_t>(encoded_value) - BIAS;
        }

        // ============================================================
        // Static methods for working with raw uint64_t (without pointers)
        // ============================================================

        // Encode a partner into a value for OR-ing. The caller guards the range
        // (delta_in_range) — out-of-range deltas would wrap into a wrong partner.
        static __device__ __forceinline__
        uint64_t encode_partner(int16_t delta) {
            assert(delta_in_range(delta));
            return static_cast<uint64_t>(delta + BIAS) & PARTNER_MASK;
        }

        // Push into a raw uint64_t value
        static __device__ __forceinline__
        uint64_t push_raw(uint64_t data, uint64_t encoded_value) {
            uint32_t count = (data >> COUNT_SHIFT) & COUNT_MASK;
            assert(count < MAX_PARTNERS);
            data |= (encoded_value << (count * BITS_PER_PARTNER));
            data += (1ULL << COUNT_SHIFT);
            return data;
        }

        // Check fullness of a raw uint64_t
        static __device__ __forceinline__
        bool is_full_raw(uint64_t data) {
            return ((data >> COUNT_SHIFT) & COUNT_MASK) >= MAX_PARTNERS;
        }
    };
}
