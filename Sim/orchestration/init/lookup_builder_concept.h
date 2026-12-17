#pragma once

#include <vector>
#include <concepts>
#include "shared_structures.h"

namespace particle_craft::lookup {

    template<typename LookupBuilder>
    concept LookupBuilderConcept = requires {
        typename LookupBuilder::ValueType;
        typename LookupBuilder::ArgType;
        { LookupBuilder::build(std::declval<const typename LookupBuilder::ArgType&>()) }
        -> std::same_as<typename LookupBuilder::ValueType>;
    };

    // Runtime-sized builders: one std::vector<ElementType> per catalog.
    template<typename ArrayBuilder>
    concept ArrayLookupBuilderConcept = requires {
        typename ArrayBuilder::ElementType;
        typename ArrayBuilder::ArgType;
        { ArrayBuilder::build(std::declval<const typename ArrayBuilder::ArgType&>()) }
        -> std::same_as<std::vector<typename ArrayBuilder::ElementType>>;
    };

}
