#pragma once

#include <cuda_runtime.h>


namespace particle_craft::data_set
{
    template<typename Pack4Type>
    concept Pack4Concept = requires {
        // Size must be exactly 4 bytes
            requires sizeof(Pack4Type) == 4;

    // The ELEMENTS_CAPACITY constant must exist and be greater than zero
        requires Pack4Type::ELEMENTS_CAPACITY > 0;

    // The ElementType type must be defined
    typename Pack4Type::ElementType;

    // ElementType size must not exceed 4 bytes
        requires sizeof(typename Pack4Type::ElementType) <= 4;

    }&& requires(Pack4Type pack, const Pack4Type const_pack, int index, typename Pack4Type::ElementType value) {
        // get method for reading (const version)
        { const_pack.get(index) } -> std::same_as<typename Pack4Type::ElementType>;

        // set method for writing
        { pack.set(index, value) } -> std::same_as<void>;
    };
}
