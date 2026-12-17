#pragma once

#include <type_traits>
#include "kernel_launcher/kernel_launcher_concepts.h"

namespace particle_craft::kernel_launcher {

    // Optional per-operation occupancy hint: an Operation may define
    // `static constexpr int MIN_BLOCKS_PER_SM` to drive __launch_bounds__ (register
    // clamping toward N resident blocks/SM). Default 1 = no real constraint.
    template<class Op, class = void>
    struct op_min_blocks_per_sm { static constexpr int value = 1; };
    template<class Op>
    struct op_min_blocks_per_sm<Op, std::void_t<decltype(Op::MIN_BLOCKS_PER_SM)>> {
        static constexpr int value = Op::MIN_BLOCKS_PER_SM;
    };

    // Optional block-cooperation declaration. Default TRUE (conservative): the
    // operation is assumed to use __syncthreads / block-wide collectives. An
    // operation that is fully sync-free may declare
    // `static constexpr bool BLOCK_COOPERATIVE = false;` to unlock the
    // non-block-uniform grid maps (see the static_assert below).
    template<class Op, class = void>
    struct op_block_cooperative { static constexpr bool value = true; };
    template<class Op>
    struct op_block_cooperative<Op, std::void_t<decltype(Op::BLOCK_COOPERATIVE)>> {
        static constexpr bool value = Op::BLOCK_COOPERATIVE;
    };

    // ========================================================================
    // Framework contract:
    //  - The domains_count guard below is the FRAMEWORK's job — operations must
    //    not re-check it (get_domain()==nullptr checks are theirs, this is not).
    //  - The guard is a PER-THREAD early exit. On a BLOCK_UNIFORM_DOMAIN grid
    //    map the whole block shares one domain, so the exit is block-uniform
    //    and any __syncthreads inside the operation stays legal. On a
    //    non-uniform map the exit is PARTIAL: a __syncthreads after it is UB
    //    (deadlock/undefined on sm_80). The static_assert makes that
    //    combination a compile error unless the operation explicitly declares
    //    itself sync-free (BLOCK_COOPERATIVE = false).
    // ========================================================================
    template<class Operation>
    requires OperationConcept<Operation>
    __global__ void __launch_bounds__(Operation::BLOCK_SIZE, op_min_blocks_per_sm<Operation>::value)
    generic_kernel(typename Operation::Data data, const int domains_count)
    {
        static_assert(Operation::GridMap::BLOCK_UNIFORM_DOMAIN
                   || !op_block_cooperative<Operation>::value,
            "Non-block-uniform grid map + block-cooperative operation: the per-thread "
            "domain guard exits partially, so a __syncthreads inside the operation is UB. "
            "Either use a BLOCK_UNIFORM_DOMAIN map or declare "
            "'static constexpr bool BLOCK_COOPERATIVE = false;' on the operation.");

        if (Operation::GridMap::domain_idx() >= domains_count) { return; }

        Operation::process(data, domains_count);
    }

}
