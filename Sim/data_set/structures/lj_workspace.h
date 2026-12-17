#pragma once

#include <cuda_runtime.h>
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/basic_pairlist.h"
#include "data_set/structures/lj_type_lambda.h"
#include "data_set/structures/lj_potential.h"
#include "data_set/structures/type_palette.h"


namespace particle_craft::data_set {
    // The LJ instance of the packed partner-list family (basic_pairlist.h).
    using BasePairList = BasicPairList<lj_config::PARTNERS_LIMIT, lj_config::PER_DOMAIN_LIMIT>;

    // --- LJ Spatial: window (8x8 = 64 chunks) ---

    // LJ sites in the 8x8 window, partitioned by chunks
    struct LjSpDataH1 {
        using Grid = WinH1;
        using Layout = FixedPartitionLayout<Grid::CHUNKS_COUNT>;

        Layout layout;

        lj_pos_t     position      [Grid::LJ_LIMIT];     // LJ site positions
        LjTypeLambda lj_type_lambda[Grid::LJ_LIMIT];     // Types and lambdas
        mol_lj_ref   molecule_ref  [Grid::LJ_LIMIT];     // Reference to the molecule (carries lj_rank via get_lj_id())
        uint8_t      chunk_idx     [Grid::LJ_LIMIT];     // Chunk index
    };

    // --- LJ Spatial: domain (6x6 = 36 chunks) ---

    // LJ sites in the 6x6 domain, partitioned by chunks
    struct LjSpDataH0 {
        using Grid = Dom;
        using Layout = FixedPartitionLayout<Grid::CHUNKS_COUNT>;

        Layout layout;

        uint16_t        to_win_spatial[Grid::LJ_LIMIT];   // Mapping domain → win_spatial
        mol_scatter_ref to_molecule   [Grid::LJ_LIMIT];   // Mapping domain → molecule (mol_ref + lj_rank + mol_type)
    };

    // --- LJ Molecular: grouping LJ sites by molecules ---

    // LJ sites from the 8x8 window, grouped by molecules from the 10x10 window.
    // The layout is dynamic: the number of groups (molecules) is determined at runtime.
    // FULL element space (bond prep §2, restored 2026-07-17): every H2 molecule's
    // span covers ALL its lj_count sites in lj-rank order (dense slots), capacity
    // sized for the H2 window — so (H2 mol, lj rank) -> element slot is DIRECT
    // addressing: slot = layout.chunks[h2].start + rank. In-H1-window sites carry
    // their win_spatial index in to_win_spatial; out-of-window (or overflow-dropped)
    // sites carry the sentinel TO_WIN_SPATIAL_NONE.
    struct LjDataH1ByMolH2 {
        using ElementsGrid = WinH1;                                       // Window of LJ sites (8x8)
        using GroupsGrid   = WinH2;                                       // Window of molecules (10x10)
        using Layout = DynamicPartitionLayout<GroupsGrid::MOLECULES_LIMIT>;

        static constexpr uint16_t TO_WIN_SPATIAL_NONE = 0xFFFF;          // site not in the H1 window
        static_assert(GroupsGrid::LJ_LIMIT < 0xFFFF,
            "TO_WIN_SPATIAL_NONE must stay outside the valid molecular-slot range");

        Layout layout;
        mol_ref  mol_refs      [Layout::MAX_PARTS];                       // References to molecules
        uint16_t to_win_spatial[GroupsGrid::LJ_LIMIT];                    // Mapping molecular slot -> win_spatial (or NONE)
    };

    // The collision tail's OLD-STATE stash (bonds × reactions inheritance,
    // bond_inheritance_plan.md находка-1): symmetric 2→2 execution and the
    // E2b bond bookings need the pre-event attributes of molecules that other
    // domains mutate CONCURRENTLY — the E2a0 snapshot pass records every
    // verdict-carrying molecule's old state, the later tail passes read it
    // race-free (kernel-launch boundaries are the barriers). Positions are
    // NOT stashed: a mutation never moves a molecule and the compaction that
    // does is barrier-separated (E3).
    struct TailStash {
        float2   vel  [molecules_config::PER_DOMAIN_LIMIT];
        float    omega[molecules_config::PER_DOMAIN_LIMIT];
        uint32_t e_int[molecules_config::PER_DOMAIN_LIMIT];
        uint16_t type [molecules_config::PER_DOMAIN_LIMIT];
        uint16_t liq  [molecules_config::PER_DOMAIN_LIMIT];
    };

    struct LJWorkspace {
        LjSpDataH1 win_spatial;              // Spatial partition of the window
        LjSpDataH0 dom_spatial;              // Spatial partition of the domain
        LjDataH1ByMolH2 win_molecular;       // Molecular data of the window (all molecules)
        // The window's type palette (docs/type_palette_plan.md): rebuilt by
        // the molecules prep after the mol refs; win_mol_pal is parallel to
        // win_molecular.mol_refs.
        TypePalette     palette;

        // BasePairLists (LJ prep .. narrow loop). ONE sanctioned time-share:
        // the collision tail's TailStash (above) aliases this slot for the
        // TAIL ONLY — the pair lists are dead from the end of the narrow
        // loop until the next Stage build, and the stash lives strictly
        // inside that gap (E2a0 writes it, E2b last reads it, both after the
        // Loop). The F13 staged ReactionWorkspace union died with the
        // propose machinery — this is a NEW, disjoint lifetime.
        BasePairList base_pairlist;

        __host__ __device__ __forceinline__ TailStash* tail_stash() {
            return reinterpret_cast<TailStash*>(&base_pairlist);
        }
        static_assert(sizeof(TailStash) <= sizeof(BasePairList),
            "the tail stash must fit the BasePairList slot it aliases");

        // Collision pipeline v2 (docs/collision_pipeline_plan.md §4a/§5/§6) —
        // per-OWN-molecule scratch, one update each:
        //   notes:   one packed pairing note (atomicMin target for the area
        //            owners; sentinel = no partner);
        //   verdict: one packed decision (slot-array — a compact list would
        //            be an arrival-order compaction, the D1-forbidden class);
        //   dead:    tail-executor consumption marks, consumed by the
        //            barrier-separated compaction kernel.
        // notes/verdict live from the post-pairlist-build decision through the
        // narrow loop into the tail — i.e. while base_pairlist is alive —
        // so none of these may union with it. Formats: collision_format.cuh.
        uint32_t collision_notes  [molecules_config::PER_DOMAIN_LIMIT];
        uint32_t collision_verdict[molecules_config::PER_DOMAIN_LIMIT];
        uint8_t  collision_dead   [molecules_config::PER_DOMAIN_LIMIT];
        // Per-domain event flag (owner directive 2026-07-28: event kernels
        // must exit early on the 99% of updates with nothing to do). K2
        // zeroes it at block start and sets it when writing any non-NONE
        // verdict; every tail pass (E2a0/E2a1/E2b/E3) reads it first and
        // returns. NOT in the stash alias: K2 writes it while base_pairlist
        // is still alive (the narrow loop follows the decision).
        int collision_has_events;

        // E2 exchange scratch (energy design §5.1) — the compute/apply split
        // of the ISOLATED X1/X2 system: X1 computes the whole pair
        // transaction read-only and writes ONLY its own molecule's slots
        // (velocity delta + the new buffer value); X2 applies them to own
        // molecules after the stream barrier. One writer per slot, no
        // atomics. Lives within one update (X1 -> X2); apply is written
        // unconditionally by X1 for every own molecule — no init pass.
        float    exch_dv_x [molecules_config::PER_DOMAIN_LIMIT];
        float    exch_dv_y [molecules_config::PER_DOMAIN_LIMIT];
        uint32_t exch_e    [molecules_config::PER_DOMAIN_LIMIT];
        uint8_t  exch_apply[molecules_config::PER_DOMAIN_LIMIT];
    };
}
