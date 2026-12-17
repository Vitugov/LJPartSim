#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include "physics/debug_flags.h"

// LJ force operations
#include "physics/lj/prep/4_update_lj_positions_operation.cuh"
#include "physics/lj/forces/lj_interaction_operation.cuh"
// The bond-world variant (variant Г P3): three walk loops, one launch.
#include "physics/bond/forces/bond_interaction_operation.cuh"


namespace particle_craft::physics_engine::lj::forces {

    struct LJForcesPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {
            using namespace preparation::update_positions;  // UpdateLJPositionsOperation

            // The debug gate (default true) exists ONLY for the F11 §5.3
            // gravity-only ΔP/ΔL measurement mode — a host-side launch skip,
            // not a kernel change.
            if (debug_flags::lj_interaction_enabled.load(std::memory_order_relaxed)) {
                // Bond worlds run the THREE-WALK variant (variant Г P3:
                // liq_pair·λ·LJ over all pairs + (1−liq_pair)·λ·WCA(ε_wall)
                // over the wca_list + the unweighted bond core over the
                // packs). Plain worlds keep the untouched LJInteraction —
                // bit-exact legacy (the m_bond_off gate, type-1).
                if (data.workspaces.m_bond_off != 0) {
                    launch<bond::forces::BondInteractionOperation>(data, domains_count, stream);
                    return;
                }
                // ONE fused pass: window positions computed in shared (stage 1b,
                // window_slot_position) + force + per-molecule warp-reduction
                // aggregation (force math shared via lj_force_math.cuh). No
                // UpdateLJPositions launch and no global window-position
                // write/read inside the narrow loop — prep owns the global
                // position array for the Stage/Prepared consumers.
                launch<LJInteractionOperation>(data, domains_count, stream);
                return;
            }

            // Gravity-only measurement mode: keep the window positions
            // refreshing exactly as the pre-fusion pipeline did.
            launch<UpdateLJPositionsOperation>(data, domains_count, stream);
        }
    };
}
