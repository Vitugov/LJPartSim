#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/molecules_config.h"
#include "core/directions_operations.h"

namespace particle_craft::data_set
{
    // Reference to a molecule within a domain
    // domain_dir: direction of the domain relative to the current one (4 bits)
    // mol_idx: index of the molecule in its home domain (12 bits)
    struct mol_ref {
    private:
        uint16_t data;

        static constexpr uint16_t DOMAIN_DIR_BITS = 4;
        static constexpr uint16_t DOMAIN_DIR_MASK = (1u << DOMAIN_DIR_BITS) - 1u;
        static constexpr uint16_t DOMAIN_DIR_SHIFT = 0;

        static constexpr uint16_t MOL_IDX_BITS = 12;
        static constexpr uint16_t MOL_IDX_MASK = (1u << MOL_IDX_BITS) - 1u;
        static constexpr uint16_t MOL_IDX_SHIFT = DOMAIN_DIR_BITS;

        // The packing is only as wide as the configured limits — a config raise
        // past a field's range would silently truncate indices under the masks.
        static_assert(core::config::molecules::PER_DOMAIN_LIMIT <= (1 << MOL_IDX_BITS),
            "mol_idx is a 12-bit field: molecules::PER_DOMAIN_LIMIT must fit");
        static_assert(::igw::directions::COUNT <= (1 << DOMAIN_DIR_BITS),
            "domain_dir is a 4-bit field: the direction table must fit");

    public:
        // Constructors
        __host__ __device__ __forceinline__
        mol_ref() : data(0) {}

        __host__ __device__ __forceinline__
        mol_ref(uint8_t domain_dir, uint16_t mol_idx) {
            data = (domain_dir & DOMAIN_DIR_MASK) |
                   ((mol_idx & MOL_IDX_MASK) << MOL_IDX_SHIFT);
        }

        // Getters
        __host__ __device__ __forceinline__
        uint8_t get_domain_dir() const {
            return static_cast<uint8_t>(data & DOMAIN_DIR_MASK);
        }

        __host__ __device__ __forceinline__
        uint16_t get_mol_idx() const {
            return (data >> MOL_IDX_SHIFT) & MOL_IDX_MASK;
        }

        // Setters
        __host__ __device__ __forceinline__
        void set_domain_dir(uint8_t domain_dir) {
            data = (data & ~DOMAIN_DIR_MASK) | (domain_dir & DOMAIN_DIR_MASK);
        }

        __host__ __device__ __forceinline__
        void set_mol_idx(uint16_t mol_idx) {
            data = (data & DOMAIN_DIR_MASK) | ((mol_idx & MOL_IDX_MASK) << MOL_IDX_SHIFT);
        }

        // Comparison operators
        __host__ __device__ __forceinline__
        bool operator==(const mol_ref& other) const {
            return data == other.data;
        }

        __host__ __device__ __forceinline__
        bool operator!=(const mol_ref& other) const {
            return data != other.data;
        }

        // Raw access (for serialization/debugging)
        __host__ __device__ __forceinline__
        uint16_t get_raw() const {
            return data;
        }

        __host__ __device__ __forceinline__
        static mol_ref from_raw(uint16_t raw_data) {
            mol_ref result;
            result.data = raw_data;
            return result;
        }
    };
}
