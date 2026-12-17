#include "scenarios/shmem_test.h"

#include <iostream>
#include <iomanip>
// Pulls in every LJ-prep + LJ-forces operation struct so we can read each
// kernel's compile-time DYNAMIC_SHARED_MEMORY_BYTES for the "shmem" gate report.
#include "physics/lj/prep/lj_preparation_phase.cuh"
#include "physics/molecules/prep/build_mol_window_refs_operation.cuh"
#include "physics/molecules/prep/build_type_palette_operation.cuh"
#include "physics/lj/pairlist/base_pairlist_build_phase.cuh"
#include "physics/lj/forces/lj_forces_phase.cuh"

// ============================================================================
// SHARED-MEMORY / LIMIT GATE REPORT.
// Prints the resolved density limits, derived buffer limits, and each affected
// kernel's compile-time DYNAMIC_SHARED_MEMORY_BYTES. Verifies (a) lj/molecules
// DENSITY_LIMIT resolve as expected and (b) no kernel exceeds the hard 48 KB
// dynamic-shared ceiling (there is NO opt-in for larger shared in this codebase).
// Runs on the host only — no GPU work, instant.
// ============================================================================
void PrintSharedMemReport() {
    using namespace particle_craft;
    namespace prep = physics_engine::lj::preparation;
    namespace pairlist_build = physics_engine::lj::pairlist_build;
    using LJInteraction = physics_engine::lj::forces::LJInteractionOperation;
    constexpr size_t GATE = 48 * 1024;  // 49152 B hard ceiling, no opt-in

    std::cout << "\n=== SHARED MEMORY / LIMITS REPORT ===" << std::endl;
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "lj::DENSITY_LIMIT          = " << core::config::lj::DENSITY_LIMIT << std::endl;
    std::cout << "molecules::DENSITY_LIMIT   = " << core::config::molecules::DENSITY_LIMIT << std::endl;
    std::cout << "WinH1 LJ_LIMIT             = " << core::operations::WinH1::LJ_LIMIT << std::endl;
    std::cout << "Dom   LJ_LIMIT (per-dom)   = " << core::operations::Dom::LJ_LIMIT << std::endl;
    std::cout << "WinH2 MOLECULES_LIMIT      = " << core::operations::WinH2::MOLECULES_LIMIT << std::endl;
    std::cout << "--- dynamic shared / block (hard gate = 49152 B) ---" << std::endl;

    bool all_ok = true;
    auto row = [&](const char* n, size_t b) {
        if (b > GATE) all_ok = false;
        std::cout << "  " << std::left << std::setw(28) << n << std::right
                  << std::setw(7) << b << " B  ("
                  << std::setprecision(1) << std::fixed << (b / 1024.0) << " KB)  "
                  << (b <= GATE ? "OK" : "*** OVER 48KB ***")
                  << std::setprecision(4) << std::endl;
    };
    row("BuildMolWindowRefs",        physics_engine::molecules::preparation::mol_refs::BuildMolWindowRefsOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("BuildTypePalette",          physics_engine::molecules::preparation::palette::BuildTypePaletteOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("BuildLJHistograms",         prep::histograms::BuildLJHistogramsOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("BuildLJScatter",            prep::scatter::BuildLJScatterOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("BuildDomainSpatialIndices", prep::domain_indices::BuildDomainSpatialIndicesOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("BuildLJTypeLambda",         prep::build_type_lambda::BuildLJTypeLambdaOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("UpdateLJPositions",         prep::update_positions::UpdateLJPositionsOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("BuildBasePairList",           pairlist_build::BuildBasePairListOperation::DYNAMIC_SHARED_MEMORY_BYTES);
    row("LJInteraction (fused)",     LJInteraction::DYNAMIC_SHARED_MEMORY_BYTES);
    std::cout << "GATE RESULT: " << (all_ok ? "ALL OK (<= 48KB)" : "*** AT LEAST ONE KERNEL OVER 48KB ***") << std::endl;
}
