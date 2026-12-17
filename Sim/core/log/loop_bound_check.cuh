#pragma once

#include <cstdint>
#include "core/configs/gpu_log_config_flags.h"
#include "core/log/gpu_log_entry.h"

// ============================================================================
//  Data-inconsistency loop-bound check (gated, loud).
//
//  Before a loop whose iteration count is a RUNTIME value (a particle/element
//  count read from a layout), assert that count <= the compile-time capacity of
//  the buffer the loop indexes. If it exceeds, the data is inconsistent and the
//  loop would walk off the buffer — we SHOUT into the GPU log instead of doing it
//  silently. The check is emitted by a single leader thread per block to avoid
//  flooding the log.
//
//  Gated on PC_LOG_DATA_INCONSISTENCY: when 0 the whole check compiles to nothing.
//  (push_fields itself is additionally a no-op when PC_GPU_LOG_ENABLED == 0.)
//
//  Usage (leader = one thread per block, e.g. threadIdx.x == 0):
//      PC_CHECK_LOOP_BOUND(thread_idx == 0, data.gpu_log, domain_idx,
//                          count, LIMIT, core::log::LBS_SOME_SITE);
// ============================================================================

namespace particle_craft::core::log
{
    // Call-site tags for LOOP_BOUND_EXCEEDED (field d). Grouped by kernel so a log
    // line uniquely identifies which loop tripped. Append new sites at the end.
    enum LoopBoundSite : uint32_t
    {
        LBS_UNKNOWN = 0,

        // Molecule integration / reflection / chunk histogram (bound: domain molecules_count,
        // limit: DomGrid MOLECULES_LIMIT)
        LBS_MOL_CHUNK_HISTOGRAM   = 1,
        LBS_MOL_INTEGRATION_0     = 2,
        LBS_MOL_REFLECTION_0      = 3,
        LBS_MOL_INTEGRATION_1     = 4,

        // Molecule transfer (bound: total_leaves_count, limit: DomGrid MOLECULES_LIMIT)
        LBS_TRANSFER_COUNT_DIRS   = 10,
        LBS_TRANSFER_COPY         = 11,

        // LJ preparation — molecular order (bound: total_mols_in_window, limit: WinH2 MOLECULES_LIMIT)
        LBS_LJ_HIST_MOLS          = 20,
        LBS_MOL_WINDOW_REFS       = 21,
        LBS_LJ_SCATTER_MOLS       = 22,
        LBS_MOL_COMPACTION_A      = 23,
        LBS_MOL_COMPACTION_B      = 24,

        // LJ preparation — per-molecule LJ sites (bound: lj_count, limit: lj PER_MOLECULE_LIMIT)
        LBS_LJ_HIST_SITES         = 30,
        LBS_LJ_SCATTER_SITES      = 31,

        // LJ preparation / force — spatial order (bound: total_lj / total_win_lj, limit: WinH1 LJ_LIMIT)
        LBS_LJ_TYPE_LAMBDA_BUILD  = 40,
        LBS_LJ_TYPE_LAMBDA_COPY   = 41,
        LBS_UPDATE_LJ_POS_BUILD   = 42,
        LBS_UPDATE_LJ_POS_COPY    = 43,
        LBS_VERLET_SPATIAL        = 44,
        LBS_LJ_FORCE_SPATIAL      = 45,

        // LJ — domain spatial order (bound: total_dom_lj / total_lj_in_domain, limit: lj PER_DOMAIN_LIMIT)
        LBS_VERLET_DOM            = 46,
        LBS_DOM_SPATIAL_INDICES   = 47,

        // Collision pass — window staging (bound: total_win_lj, limit: WinH1 LJ_LIMIT)
        LBS_COLLISION_PAIRING     = 48,

        // Bond resolve — H2 molecular order (bound: part_count, limit: WinH2 MOLECULES_LIMIT)
        LBS_BOND_DICT_MOLS        = 50,
        // Bond resolve — domain site rows (bound: dom total_elements, limit: Dom LJ_LIMIT)
        LBS_BOND_PACKS_SITES      = 51,

        // Bond liq bake — window sites (bound: total_lj, limit: WinH1 LJ_LIMIT)
        LBS_LIQ_BAKE              = 52,
        // Bond WallList build — domain site rows (bound: dom total_elements, limit: Dom LJ_LIMIT)
        LBS_WALL_LIST_SITES       = 53,
        // Bond WCA filter — domain site rows (bound: dom total_elements, limit: Dom LJ_LIMIT)
        LBS_WCA_LIST_SITES        = 54,
        // Bond formation notes — window sites (bound: total_lj, limit: WinH1 LJ_LIMIT)
        LBS_FORMATION_NOTES       = 55,
        // Bond thermal verdict (pass-1) — domain site rows (bound: dom total_elements, limit: Dom LJ_LIMIT)
        LBS_BOND_THERMAL_SITES    = 56,
        // Bond fade accumulation — domain site rows (bound: dom total_elements, limit: Dom LJ_LIMIT)
        LBS_BOND_FADE_SITES       = 57,
        // Bond force pass — window staging (bound: total_win_lj, limit: WinH1 LJ_LIMIT)
        LBS_BOND_FORCE_SPATIAL    = 58,
        // Bond meter pair pass — window staging (bound: total_win_lj, limit: WinH1 LJ_LIMIT)
        LBS_BOND_METER_SPATIAL    = 59,
    };
}

// Log-only excess report (gated). `leader` should be true on exactly one thread per block.
#if PC_LOG_DATA_INCONSISTENCY
#define PC_LOG_BOUND_EXCESS(leader, gpu_log, domain_idx, count, limit, site)               \
    do {                                                                                   \
        if ((leader) && static_cast<int>(count) > static_cast<int>(limit)) {               \
            (gpu_log).push_fields(::particle_craft::core::log::LOOP_BOUND_EXCEEDED,         \
                static_cast<uint32_t>(domain_idx), static_cast<uint32_t>(count),            \
                static_cast<uint32_t>(limit), static_cast<uint32_t>(site));                 \
        }                                                                                  \
    } while (0)
#else
#define PC_LOG_BOUND_EXCESS(leader, gpu_log, domain_idx, count, limit, site) ((void)0)
#endif

// Back-compat alias: log-only check (no clamp).
#define PC_CHECK_LOOP_BOUND(leader, gpu_log, domain_idx, count, limit, site) \
    PC_LOG_BOUND_EXCESS(leader, gpu_log, domain_idx, count, limit, site)

// Declares `int name = min(count, limit)` — a MEMORY-SAFE loop bound (max index = limit-1) that is
// ALWAYS applied (memory safety does not depend on the diagnostics flag) — and additionally LOGS the
// excess when count > limit (gated on PC_LOG_DATA_INCONSISTENCY). A local density spike (count > limit)
// then never walks off the array, yet still raises a signal in the log. Use `name` as the loop bound.
// `count` is evaluated EXACTLY ONCE (cached into a local) — so passing a global-memory expression does
// not issue repeated global loads in the expansion.
#define PC_SAFE_LOOP_BOUND(name, leader, gpu_log, domain_idx, count, limit, site)          \
    const int name##_cnt = static_cast<int>(count);                                        \
    PC_LOG_BOUND_EXCESS(leader, gpu_log, domain_idx, name##_cnt, limit, site);             \
    const int name = (name##_cnt < static_cast<int>(limit))                                \
                   ? name##_cnt : static_cast<int>(limit)
