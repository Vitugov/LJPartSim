#pragma once

#include <cstdint>
#include <type_traits>

namespace particle_craft::core::log
{
    /**
     * POD struct for the GPU log (32 bytes)
     * Transferred from GPU to CPU without formatting
     */
    struct alignas(8) GpuLogEntry {
        uint32_t code;     // Event type (see GpuLogCode)
        uint32_t tick;     // Simulation frame/iteration
        uint32_t block;    // blockIdx packed: (x | y<<16)
        uint32_t thread;   // threadIdx packed: (x | y<<16)
        uint32_t a;        // User data
        uint32_t b;
        uint32_t c;
        uint32_t d;
    };

    static_assert(sizeof(GpuLogEntry) == 32, "GpuLogEntry must be exactly 32 bytes");
    static_assert(alignof(GpuLogEntry) == 8, "GpuLogEntry must be aligned to 8 bytes");
    static_assert(std::is_trivially_copyable_v<GpuLogEntry>, "GpuLogEntry must be trivially copyable");

    /**
     * Event codes for the GPU log
     */
    enum GpuLogCode : uint32_t {
        GPU_LOG_UNKNOWN = 0,
        GPU_LOG_TRANSFER_START = 1,
        GPU_LOG_TRANSFER_END = 2,
        GPU_LOG_DOMAIN_ACTIVATE = 3,
        GPU_LOG_DOMAIN_DEACTIVATE = 4,
        GPU_LOG_KERNEL_START = 5,
        GPU_LOG_KERNEL_END = 6,
        FOCUS_DOMAIN_SET = 7,

        // BuildMoleculesIWOperation diagnostics
        IW_DIAG_NEIGHBORS_DIR_0_1 = 10,   // a=domain_idx, b=has_neighbor_bits, c=dir_idx[0], d=dir_idx[1]
        IW_DIAG_DIR_2_5           = 11,   // a=dir_idx[2], b=dir_idx[3], c=dir_idx[4](SELF), d=dir_idx[5]
        IW_DIAG_DIR_6_8           = 12,   // a=dir_idx[6], b=dir_idx[7], c=dir_idx[8], d=0

        // Clamp diagnostics: a=float_as_uint(pos.x), b=float_as_uint(pos.y), c=raw_xy|clamped_xy packed, d=0
        CHUNK_CLAMP_MOL_GRID      = 20,
        CHUNK_CLAMP_MOL_WIN       = 21,
        CHUNK_CLAMP_LJ_GRID       = 22,
        CHUNK_CLAMP_LJ_WIN        = 23,

        // BasePairList diagnostics: a=domain_idx, b=dom_idx, c=partner_count, d=win_spatial_idx
        DIAG_VERLET_PARTNER_COUNT = 30,
        // PairList distance outside cutoff: a=domain_idx, b=dom_idx, c=float_as_uint(distance), d=float_as_uint(cutoff)
        DIAG_VERLET_DISTANCE_FAIL = 31,

        // LJ Interaction diagnostics
        DIAG_LJ_FORCE_PER_POTENTIAL = 40, // a=dom_idx, b=win_spatial_idx, c=float_as_uint(force.x), d=float_as_uint(force.y)
        DIAG_LJ_MOL_SITE_FORCE     = 41, // a=mol_local_idx, b=win_spatial_idx, c=float_as_uint(force.x), d=float_as_uint(force.y)
        DIAG_LJ_MOL_ACCELERATION   = 42, // a=mol_local_idx, b=float_as_uint(linear_acc.x), c=float_as_uint(linear_acc.y), d=float_as_uint(angular_acc)

        // Molecule focus diagnostics
        DIAG_FOCUS_MOL_CHUNK0     = 43, // a=domain_idx, b=chunk0_start, c=chunk0_length, d=total_molecules_count

        // BuildMoleculesIWOperation diagnostics for window chunk
        DIAG_MOL_IW_CHUNK         = 44, // a=chunk_linear_index | (domain_direction << 16), b=chunk_start_index, c=destination_offset, d=chunk_particle_count

        // compacted mol_refs diagnostics: SELF molecules in the compacted list
        DIAG_COMPACTED_SELF_MOL   = 45, // a=compacted_idx, b=mol_local_idx, c=lj_start, d=lj_count
        // General information about the compacted list
        DIAG_COMPACTED_SUMMARY    = 46, // a=total_compacted, b=total_molecules_in_window, c=0, d=0

        // Histogram diagnostics: molecule details in BuildLJHistogramsOperation
        DIAG_HIST_MOL_DETAIL      = 47, // a=mol_win_idx, b=mol_local_idx | (domain_direction << 16), c=float_as_uint(pos.x), d=float_as_uint(pos.y)
        DIAG_HIST_MOL_RESULT      = 48, // a=mol_win_idx, b=mol_local_idx, c=lj_count_from_lookup, d=mol_lj_count_in_window

        // full.mol_refs diagnostics after offsets
        DIAG_FULL_MOL_REF         = 49, // a=mol_win_idx, b=mol_local_idx | (domain_direction << 16), c=layout.start, d=layout.length

        // win_spatial_idx coverage diagnostics during aggregation
        DIAG_WIN_SPATIAL_COVERAGE_ERROR   = 52, // a=win_spatial_idx, b=count, c=total_win_lj, d=total_molecules
        DIAG_WIN_SPATIAL_COVERAGE_SUMMARY = 53, // a=total_win_lj, b=zeros (skipped), c=ones (correct), d=more (duplicates)

        // Buffer capacity overflow (diagnostics for a hard-to-reproduce crash after long runtime).
        // Fires at the moment the atomically-incremented index counter exceeds the buffer limit — BEFORE the OOB write.
        CAP_OVERFLOW_MOL_TRANSFER = 60, // a=receiver_domain_idx, b=slot_start, c=count, d=limit (MOL_PER_DOMAIN)
        CAP_OVERFLOW_MOL_SCATTER  = 61, // a=domain_idx, b=chunk_id, c=new_position, d=limit (MOL_PER_DOMAIN)
        CAP_OVERFLOW_LJ_SCATTER   = 62, // a=domain_idx, b=lj_window_chunk_id, c=win_spatial_offset, d=limit (WIN_LJ)
        CAP_OVERFLOW_VERLET       = 63, // a=domain_idx, b=dom_idx, c=block_counter, d=limit (PARTNERS_STRUCT)
        // Decoded neighbor index from the BasePairList went out of the window bounds in the force kernel.
        // Cause: during assembly relative_idx did not fit in the 10-bit encoding (|delta|>511) and wrapped around.
        VERLET_READ_OOB           = 64, // a=domain_idx, b=win_spatial_idx, c=neighbor_win_idx(decoded), d=total_win_lj
        // get_domain(...) returned nullptr, but the domain is dereferenced without a check → null-deref → illegal access.
        NULL_SRC_DOMAIN_UPDATE_LJ = 65, // UpdateLJPositions: a=domain_idx, b=source_domain_idx, c=domain_direction, d=mol_local_idx
        NULL_SRC_DOMAIN_LJ_FORCE  = 66, // LJInteraction: has_neighbor[dir]==FALSE. a=domain_idx, b=domain_direction, c=has_neighbor_mask[0..8], d=neighbor_indices[dir]
        NULL_SRC_DOMAIN_LJ_PTR    = 67, // LJInteraction: has_neighbor==TRUE, but get_domain==null (dangling neighbor_indices). a=domain_idx, b=domain_direction, c=mol_local_idx, d=mol_idx
        NULL_SRC_DOMAIN_HIST      = 68, // BuildLJHistograms (phase B): a window molecule references a direction with no neighbor / null. a=domain_idx, b=domain_direction, c=has_neighbor_mask, d=neighbor_indices[dir]
        // Number of LJ sites in the DOMAIN exceeded LJ_PER_DOMAIN_LIMIT (dom_spatial/pairlist buffers) → OOB.
        // Not caught by the window-level CAP_OVERFLOW_LJ_SCATTER (its window limit is larger). Clustering during churn.
        CAP_OVERFLOW_DOM_LJ       = 69, // a=domain_idx, b=total_dom_lj, c=LJ_PER_DOMAIN_LIMIT, d=0

        // to_win_spatial[src_idx] returned a garbage win_spatial_idx >= total_win_lj (churn inconsistency).
        STALE_WIN_SPATIAL_IDX     = 71, // a=domain_idx, b=mol_idx, c=win_spatial_idx, d=total_win_lj
        // Scatter STAGE 2: the window LJ total (win_spatial.total_elements) exceeded the window LJ buffer
        // capacity (LJ_LIMIT). The copy loop would OOB-read the shared buffers. Memory-safety net clamps the
        // loop, but this is a HARD anomaly (over-limit or upstream-corrupted count) — never swallow it silently.
        CAP_OVERFLOW_LJ_WIN_TOTAL = 72, // a=domain_idx, b=total_win_lj, c=LJ_LIMIT, d=total_mols_in_window
        // Generic pre-loop bound check: a runtime iteration count exceeded the buffer capacity it indexes.
        // d (site_tag) identifies the call site — see LoopBoundSite in loop_bound_check.cuh.
        LOOP_BOUND_EXCEEDED       = 73, // a=domain_idx, b=count, c=limit, d=site_tag (LoopBoundSite)
        // A linear acceleration was NaN/Inf before integration; sanitized to (0,0). c/d = bit patterns.
        NONFINITE_ACCELERATION    = 74, // a=domain_idx, b=mol_idx, c=float_as_uint(acc.x), d=float_as_uint(acc.y)
        // PairList build: relative_idx does not fit the partner encoding
        // (PairListPartners6::delta_in_range) — the mask would wrap it into a
        // valid-looking WRONG partner (silent force corruption; VERLET_READ_OOB
        // is the downstream net in the force kernel). The pair is DROPPED: a
        // missing interaction is local and detectable, a wrong one is neither.
        VERLET_ENCODE_OOR         = 75, // a=domain_idx, b=dom_idx, c=int_as_uint(relative_idx), d=win_spatial_idx
        // Frozen-skin diagonal hole (L6): a leaving batch points at a direction
        // with NO receiver domain — nobody pulls it and the chunk sort compacts
        // the molecules out of the sender → SILENT world-content loss. The
        // cardinal-only skin freezes W/E/S/N seams; a concave corner still lets
        // molecules exit diagonally. Observability (7a step 1) — the
        // skin-extension decision rides on this data.
        MOL_LEAVE_NO_RECEIVER     = 76, // a=domain_idx, b=direction(0..8), c=lost_count, d=has_neighbor bitmask
        // Compact: the per-domain leaving list is full. The molecule keeps its
        // leave flag but gets no transfer slot -> the chunk sort compacts it out
        // and nobody pulls it: overflow LOSES the molecule (same class as
        // MOL_LEAVE_NO_RECEIVER). Was a silent device printf.
        CAP_OVERFLOW_LEAVE_LIST   = 77, // a=domain_idx, b=particle_idx, c=DOMAIN_TRANSFER_LIMIT, d=0
        // ROOT (high-density single-site): the H2 molecule window aggregated more molecules than its buffer
        // (MOLECULES_LIMIT). Without a cap the loader would write past the buffer and corrupt adjacent
        // workspace fields (e.g. win_spatial.layout.total_elements). Capped here; the excess is dropped.
        CAP_OVERFLOW_MOL_WINDOW   = 78, // a=domain_idx, b=aggregated_total, c=MOLECULES_LIMIT, d=0

        // F12 charge machinery caps (code-77 convention: never a silent drop).
        // Window build: aggregated charge sites exceeded the window buffer —
        // excess chunks truncated (missing pair forces, local + detectable).
        CAP_OVERFLOW_CHARGE_WIN   = 79, // a=domain_idx, b=aggregated_total, c=CHARGE_WIN_LIMIT, d=0
        // Own-domain target list full — excess sites receive no pair forces.
        CAP_OVERFLOW_CHARGE_DOM   = 80, // a=domain_idx, b=attempted_index, c=CHARGE_DOM_LIMIT, d=0
        // ChargePairList partner list full for a site — excess partners dropped.
        CAP_OVERFLOW_CHARGE_VERLET= 81, // a=domain_idx, b=dom_site_idx, c=found_count, d=CHARGE_PARTNERS_LIMIT
        // F13 reactions: a committed event was cancelled for capacity (P3 —
        // whole-event cancel, reactants survive).
        REACTION_DROP_CAPACITY    = 82, // a=domain_idx, b=owned_mol_idx, c=needed_slots, d=MOLECULES_LIMIT

        // Mech objects (tunnel / axis / pin, M10). domain_idx carries the D7
        // layer bit where a layer is meaningful.
        // A twin was lost: rebind found no bit-match (reacted / capacity drop /
        // open-boundary exit / spawn fail / stale-domain overrun).
        MECH_OBJ_DIED             = 83, // a=body_slot, b=layer, c=reason, d=0
        // Rebind saw >1 exact bit-match in the chunk (physically near-impossible);
        // the minimal slot was taken.
        MECH_BIT_COLLISION        = 84, // a=domain_idx, b=body_slot, c=match_count, d=layer
        // A twin spawn was dropped (host validation / GPU capacity) — the
        // object will die on its first rebind (unified DYING path).
        MECH_SPAWN_FAIL           = 85, // a=body_slot, b=layer, c=status, d=0
        // Tunnel jump commit cancelled: receiver pool or jump buffer full.
        TUNNEL_JUMP_CAP           = 86, // a=domain_idx, b=tunnel_id, c=attempted, d=cap
        // Both twins' domains paged out (both table entries stale) — the body
        // parks DORMANT and auto-resurrects on page-in (tracked design §3).
        MECH_OBJ_DORMANT          = 87, // a=body_slot, b=tracked_id, c=0, d=0
        // A fresh table entry whose pair id has no live registry body — the
        // orphan scrub zeroed the molecule's tracked_id (tombstone ghosts).
        MECH_ORPHAN_SCRUBBED      = 88, // a=pair_id, b=layer, c=domain_idx, d=slot

        // E1 energy buffers (energy design §3.2/§4.1) — cap markers, never a
        // silent loss; the E3 ledger scenario scans these.
        // A deposit saturated the uint32 buffer (deposits stack faster than
        // any future drain): the written value clamped to the cap.
        E_INT_SATURATED           = 89, // a=domain_idx, b=slot, c=lost_quanta, d=0
        // An event pool came out negative (endothermic ΔE vs the post-cycle
        // ledger, design open q.5 default): clamped to zero, the deficit is a
        // legalized leak in a rare corner.
        E_INT_POOL_NEGATIVE       = 90, // a=domain_idx, b=slot, c=deficit_quanta, d=0

        // Energymeter P-pass: a pair's |u| exceeded METER_PAIR_U_CLIP (close
        // contact at the force floor) — clipped and counted in the report's
        // `saturations` column; never silent (design §9.3).
        METER_PAIR_U_CLIPPED      = 91, // a=domain_idx, b=dom_site_idx, c=float_as_uint(|u|), d=0
        // ChargePairList build: the window-index delta does not fit the 10-bit
        // partner encoding (the VERLET_ENCODE_OOR twin for the Coulomb list).
        // The pair is DROPPED — missing is local and detectable, wrong is neither.
        CHARGE_ENCODE_OOR         = 92, // a=domain_idx, b=dom_site_idx, c=int_as_uint(relative_idx), d=win_idx
        // Charge-window chunk clamp (the CHUNK_CLAMP_LJ_WIN twin).
        CHUNK_CLAMP_CHARGE_WIN    = 93,

        IW_ERR_SELF_NO_NEIGHBOR   = 99,   // a=domain_idx, b=SELF(4), c=0, d=0
        IW_ERR_SELF_IDX_MISMATCH  = 100,  // a=domain_idx, b=actual_self_idx, c=SELF(4), d=0

        CAP_OVERFLOW_BOND_TRANSFER = 101, // a=domain_idx, b=molecule_idx, c=rows_needed, d=BOND_TRANSFER_ROWS_LIMIT
        CAP_OVERFLOW_WALL_LIST     = 102, // a=domain_idx, b=dom_site, c=n_kept, d=WALL_PARTNERS_LIMIT
        BOND_DELTA_OVERFLOW        = 103, // a=domain_idx, b=dom_site, c=delta(int16 as u32), d=partner_tag — impossible by construction under rupture (§B3)
        BOND_THERMAL_P_CLAMP       = 104, // a=domain_idx, b=dom_site, c=p*2^24 (u32), d=partner_tag — the О4 rate clamp p := min(p, P_MAX) fired (spec §6.2.2); pushed by the canonical lower endpoint only
        BOND_EINT_SATURATE         = 105, // a=domain_idx, b=molecule, c=credit quanta — a booking credit saturated the u32 e_int ceiling (О8 cap-room class)
        BOND_PHASE_STALL           = 106, // a=domain_idx, b=molecule, c=unpaid quanta (DEFERRED, not injected), d=latch target (liq_new·LIQ_FULL) — Б′ stall: an unpayable latch debit paid down to the 1-quantum floor; INFORMATIONAL (the Д10 clamp/injection is dead; nothing feeds u_fade_shortfall)
        BOND_BIRTH_HOT             = 107, // a=domain_idx, b=slot, c=e_int quanta, d=site tag — a molecule was BORN with e_int > 0 in a bond world: the liq₈ lazy birth rule (e == 0 ⇔ birth ledger, spec §7.3) is violated — whoever lifted В7/О9/О10 or added spawn-with-temperature MUST revisit the rule (Ф′3 tripwire; dead by construction today)
        // A molecule holding LIVE bond records was REMOVED from the world by
        // the mech removal path (RemoveMechObject / body decay). Its partners
        // survive — their records die by resolve-miss next update — but the
        // wells' energy Σ(1−liq)·|U_Bond| leaves the ledger UNPAID: unlike the
        // 2σ cut (partners already far, well ≈ 0 → free) and unlike melting
        // (the latch books it), a welded payload deleted at equilibrium
        // distance is a real, bounded step in E_total. Owner decision
        // 2026-07-28 (the О9 lift): ACCEPT the leak, but never silently — a
        // metered run must be able to point at this marker and explain its
        // step. One event per removed welded molecule.
        MECH_BONDED_REMOVAL        = 108, // a=domain_idx, b=mol_slot, c=0, d=0
        // The obituary list of a domain overflowed BOND_OBITUARY_CAPACITY
        // (solid authoring S3): the WHOLE list is ignored for this update —
        // the affected partners sleep (deterministic soft degradation)
        // instead of dropping. One event per domain per overflow.
        BOND_OBITUARY_CAP          = 109, // a=domain_idx, b=mol_slot, c=first lost tag, d=0
        // RETIRED (part B, inheritance): a bonded death in the tail is LEGAL
        // now — the 2→1 dying side pays the rupture debt and publishes its
        // obituary. The value is not reused (the guard-site precedent).
        BOND_REACT_BONDED_DEATH    = 110, // retired — no writer since part B
        // Part B: a mutant's net bond booking (re-parameterization − the
        // dying partner's rupture debt) could not be paid from its e_int —
        // floored at 0, the remainder is a LOGGED leak (the POOL_NEGATIVE
        // class; the Δσ validator cap keeps it rare and small).
        BOND_REPARAM_SHORTFALL     = 111, // a=domain_idx, b=mol_slot, c=unpaid quanta, d=0
        // Type palette (docs/type_palette_plan.md §4): the window exceeded a
        // palette limit — WARNING: a=domain_idx, b=OVERFLOW_* bits (1 mol
        // slots, 2 site rows, 4 lj slots), c=present-but-not-admitted types,
        // d=window molecules left without sites this update (PAL_NONE).
        PALETTE_OVERFLOW           = 112,
        // Feed / sink zones (docs/feed_sink_zones_plan.md).
        // A feed birth was refused: the owner domain's pool is at its
        // headroom line (the REACTION_DROP_CAPACITY precedent — never a crash).
        FEED_DROP_CAPACITY         = 113, // a=domain_idx, b=zone id, c=molecules_count, d=MOLECULES_LIMIT
        // The layer's sink removal list is full for this update: the molecule
        // stays and is removed by the next evaluation.
        SINK_REMOVAL_CAP           = 114, // a=domain_idx, b=zone id, c=attempted, d=SINK_MAX_REMOVALS
    };

    /**
     * Decode the event code into a string
     */
    inline const char* decode_gpu_log_code(uint32_t code) {
        switch (code) {
        case GPU_LOG_TRANSFER_START: return "TRANSFER_START";
        case GPU_LOG_TRANSFER_END: return "TRANSFER_END";
        case GPU_LOG_DOMAIN_ACTIVATE: return "DOMAIN_ACTIVATE";
        case GPU_LOG_DOMAIN_DEACTIVATE: return "DOMAIN_DEACTIVATE";
        case GPU_LOG_KERNEL_START: return "KERNEL_START";
        case GPU_LOG_KERNEL_END: return "KERNEL_END";
		case FOCUS_DOMAIN_SET: return "FOCUS_DOMAIN_SET";
        case IW_DIAG_NEIGHBORS_DIR_0_1: return "IW_DIAG_NEIGHBORS_DIR_0_1";
        case IW_DIAG_DIR_2_5: return "IW_DIAG_DIR_2_5";
        case IW_DIAG_DIR_6_8: return "IW_DIAG_DIR_6_8";
        case IW_ERR_SELF_NO_NEIGHBOR: return "IW_ERR_SELF_NO_NEIGHBOR";
        case IW_ERR_SELF_IDX_MISMATCH: return "IW_ERR_SELF_IDX_MISMATCH";
        case CAP_OVERFLOW_BOND_TRANSFER: return "CAP_OVERFLOW_BOND_TRANSFER";
        case CAP_OVERFLOW_WALL_LIST: return "CAP_OVERFLOW_WALL_LIST";
        case BOND_DELTA_OVERFLOW: return "BOND_DELTA_OVERFLOW";
        case BOND_THERMAL_P_CLAMP: return "BOND_THERMAL_P_CLAMP";
        case BOND_EINT_SATURATE: return "BOND_EINT_SATURATE";
        case BOND_PHASE_STALL: return "BOND_PHASE_STALL";
        case BOND_BIRTH_HOT: return "BOND_BIRTH_HOT";
        case MECH_BONDED_REMOVAL: return "MECH_BONDED_REMOVAL";
        case BOND_OBITUARY_CAP: return "BOND_OBITUARY_CAP";
        case BOND_REACT_BONDED_DEATH: return "BOND_REACT_BONDED_DEATH";
        case BOND_REPARAM_SHORTFALL: return "BOND_REPARAM_SHORTFALL";
        case PALETTE_OVERFLOW: return "PALETTE_OVERFLOW";
        case FEED_DROP_CAPACITY: return "FEED_DROP_CAPACITY";
        case SINK_REMOVAL_CAP: return "SINK_REMOVAL_CAP";
        case CHUNK_CLAMP_MOL_GRID: return "CHUNK_CLAMP_MOL_GRID";
        case CHUNK_CLAMP_MOL_WIN: return "CHUNK_CLAMP_MOL_WIN";
        case CHUNK_CLAMP_LJ_GRID: return "CHUNK_CLAMP_LJ_GRID";
        case CHUNK_CLAMP_LJ_WIN: return "CHUNK_CLAMP_LJ_WIN";
        case DIAG_VERLET_PARTNER_COUNT: return "DIAG_VERLET_PARTNER_COUNT";
        case DIAG_VERLET_DISTANCE_FAIL: return "DIAG_VERLET_DISTANCE_FAIL";
        case DIAG_LJ_FORCE_PER_POTENTIAL: return "DIAG_LJ_FORCE_PER_POTENTIAL";
        case DIAG_LJ_MOL_SITE_FORCE: return "DIAG_LJ_MOL_SITE_FORCE";
        case DIAG_LJ_MOL_ACCELERATION: return "DIAG_LJ_MOL_ACCELERATION";
        case DIAG_FOCUS_MOL_CHUNK0: return "DIAG_FOCUS_MOL_CHUNK0";
        case DIAG_MOL_IW_CHUNK: return "DIAG_MOL_IW_CHUNK";
        case DIAG_COMPACTED_SELF_MOL: return "DIAG_COMPACTED_SELF_MOL";
        case DIAG_COMPACTED_SUMMARY: return "DIAG_COMPACTED_SUMMARY";
        case DIAG_HIST_MOL_DETAIL: return "DIAG_HIST_MOL_DETAIL";
        case DIAG_HIST_MOL_RESULT: return "DIAG_HIST_MOL_RESULT";
        case DIAG_FULL_MOL_REF: return "DIAG_FULL_MOL_REF";
        case DIAG_WIN_SPATIAL_COVERAGE_ERROR: return "DIAG_WIN_SPATIAL_COVERAGE_ERROR";
        case DIAG_WIN_SPATIAL_COVERAGE_SUMMARY: return "DIAG_WIN_SPATIAL_COVERAGE_SUMMARY";
        case CAP_OVERFLOW_MOL_TRANSFER: return "CAP_OVERFLOW_MOL_TRANSFER";
        case CAP_OVERFLOW_MOL_SCATTER: return "CAP_OVERFLOW_MOL_SCATTER";
        case CAP_OVERFLOW_LJ_SCATTER: return "CAP_OVERFLOW_LJ_SCATTER";
        case CAP_OVERFLOW_VERLET: return "CAP_OVERFLOW_VERLET";
        case VERLET_READ_OOB: return "VERLET_READ_OOB";
        case NULL_SRC_DOMAIN_UPDATE_LJ: return "NULL_SRC_DOMAIN_UPDATE_LJ";
        case NULL_SRC_DOMAIN_LJ_FORCE: return "NULL_SRC_DOMAIN_LJ_FORCE";
        case NULL_SRC_DOMAIN_LJ_PTR: return "NULL_SRC_DOMAIN_LJ_PTR";
        case NULL_SRC_DOMAIN_HIST: return "NULL_SRC_DOMAIN_HIST";
        case CAP_OVERFLOW_DOM_LJ: return "CAP_OVERFLOW_DOM_LJ";
        case STALE_WIN_SPATIAL_IDX: return "STALE_WIN_SPATIAL_IDX";
        case CAP_OVERFLOW_LJ_WIN_TOTAL: return "CAP_OVERFLOW_LJ_WIN_TOTAL";
        case LOOP_BOUND_EXCEEDED: return "LOOP_BOUND_EXCEEDED";
        case NONFINITE_ACCELERATION: return "NONFINITE_ACCELERATION";
        case VERLET_ENCODE_OOR: return "VERLET_ENCODE_OOR";
        case MOL_LEAVE_NO_RECEIVER: return "MOL_LEAVE_NO_RECEIVER";
        case CAP_OVERFLOW_LEAVE_LIST: return "CAP_OVERFLOW_LEAVE_LIST";
        case CAP_OVERFLOW_MOL_WINDOW: return "CAP_OVERFLOW_MOL_WINDOW";
        case CAP_OVERFLOW_CHARGE_WIN: return "CAP_OVERFLOW_CHARGE_WIN";
        case CAP_OVERFLOW_CHARGE_DOM: return "CAP_OVERFLOW_CHARGE_DOM";
        case CAP_OVERFLOW_CHARGE_VERLET: return "CAP_OVERFLOW_CHARGE_VERLET";
        case REACTION_DROP_CAPACITY: return "REACTION_DROP_CAPACITY";
        case MECH_OBJ_DIED: return "MECH_OBJ_DIED";
        case MECH_BIT_COLLISION: return "MECH_BIT_COLLISION";
        case MECH_SPAWN_FAIL: return "MECH_SPAWN_FAIL";
        case TUNNEL_JUMP_CAP: return "TUNNEL_JUMP_CAP";
        case MECH_OBJ_DORMANT: return "MECH_OBJ_DORMANT";
        case MECH_ORPHAN_SCRUBBED: return "MECH_ORPHAN_SCRUBBED";
        case E_INT_SATURATED: return "E_INT_SATURATED";
        case E_INT_POOL_NEGATIVE: return "E_INT_POOL_NEGATIVE";
        case METER_PAIR_U_CLIPPED: return "METER_PAIR_U_CLIPPED";
        case CHARGE_ENCODE_OOR: return "CHARGE_ENCODE_OOR";
        case CHUNK_CLAMP_CHARGE_WIN: return "CHUNK_CLAMP_CHARGE_WIN";
        default: return "UNKNOWN";
        }
    }

}
