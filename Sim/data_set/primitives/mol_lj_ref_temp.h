#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include <concepts>
#include "data_set/primitives/mol_ref.h"
#include "core/configs/lj_config.h"
#include <cassert>

namespace particle_craft::data_set
{
    // Concept to check that the data type occupies exactly 8 bits
    template<typename T>
    concept OneByteSized = sizeof(T) == 1;

    // Template structure referencing a molecule's LJ site with additional data
    // mol_data: reference to the molecule (domain_dir + mol_idx)
    // lj_id: index of the LJ potential within the molecule (8 bits)
    // additional_data: additional data of type AddDataType (8 bits)
    template<OneByteSized AddDataType>
    struct mol_lj_ref_temp {
    private:
        mol_ref mol_data;
        uint8_t lj_id;
        AddDataType additional_data;

        // lj_id indexes an LJ site within its molecule — the 8-bit field must
        // cover the configured per-molecule site limit or ids would wrap.
        static_assert(core::config::lj::PER_MOLECULE_LIMIT <= 256,
            "lj_id is an 8-bit field: lj::PER_MOLECULE_LIMIT must fit");

    public:
        // Constructors
        __host__ __device__ __forceinline__
        mol_lj_ref_temp() : mol_data(), lj_id(0), additional_data() {}

        __host__ __device__ __forceinline__
        mol_lj_ref_temp(mol_ref mol, uint8_t lj_id_val, AddDataType additional_val)
            : mol_data(mol), lj_id(lj_id_val), additional_data(additional_val) {}

        __host__ __device__ __forceinline__
        mol_lj_ref_temp(mol_ref mol, uint8_t lj_id_val)
            : mol_data(mol), lj_id(lj_id_val), additional_data() {}

        // Copy constructor from another mol_lj_ref_temp with a different additional-data type
        template<OneByteSized OtherAddDataType>
        __host__ __device__ __forceinline__
        mol_lj_ref_temp(const mol_lj_ref_temp<OtherAddDataType>& other, AddDataType new_additional_val)
            : mol_data(other.get_mol_ref()), lj_id(other.get_lj_id()), additional_data(new_additional_val) {}

        // Getters
        __host__ __device__ __forceinline__
        mol_ref get_mol_ref() const { return mol_data; }

        __host__ __device__ __forceinline__
        uint16_t get_mol_idx() const { return mol_data.get_mol_idx(); }

        __host__ __device__ __forceinline__
        uint8_t get_domain_dir() const { return mol_data.get_domain_dir(); }

        __host__ __device__ __forceinline__
        uint8_t get_lj_id() const { return lj_id; }

        __host__ __device__ __forceinline__
        AddDataType get_additional_data() const { return additional_data; }

        // Setters
        __host__ __device__ __forceinline__
        void set_mol_ref(mol_ref mol) { mol_data = mol; }

        __host__ __device__ __forceinline__
        void set_lj_id(uint8_t value) { lj_id = value; }

        __host__ __device__ __forceinline__
        void set_additional_data(AddDataType value) { additional_data = value; }
    };
}
