#include "physics/world_simulation_manager.h"

#include "core/domain_offset.h"
#include "physics/molecules/prep/molecules_preparation_phase.cuh"
#include "physics/bond/bond_consolidation_phase.cuh"
#include "physics/bond/bond_death_drop.cuh"
#include "physics/bond/bond_wall_list_phase.cuh"
#include "physics/bond/bond_liq_bake_phase.cuh"
#include "physics/bond/bond_preparation_phase.cuh"
#include "physics/molecules/integration/molecules_integration_phase.cuh"
#include "physics/molecules/integration/zero_accumulators_operation.cuh"
#include "physics/lj/prep/lj_preparation_phase.cuh"
#include "physics/lj/pairlist/base_pairlist_build_phase.cuh"
#include "physics/lj/forces/lj_forces_phase.cuh"
#include "physics/tools/thermostat_phase.cuh"
#include "physics/tools/force_hand_operation.cuh"
#include "physics/fields/fields_preparation_phase.cuh"
#include "physics/fields/fields_apply_phase.cuh"
#include "physics/molecules/lambda_tick.cuh"
#include "physics/molecules/lambda_state.h"
#include "physics/collisions/collision_pass.cuh"
#include "physics/collisions/collision_tail_execute.cuh"
#include "physics/energy/exchange_phase.cuh"
#include "physics/measurement/energymeter_phase.cuh"
#include "physics/measurement/energymeter_fields.cuh"
#include "physics/measurement/energymeter_bond_pass.cuh"
#include "physics/mech/registry_refresh_operation.cuh"
#include "physics/mech/body_resolve_operation.cuh"
#include "physics/mech/spark_operation.cuh"
#include "physics/mech/apply_removals_operation.cuh"
#include "physics/zones/zones_census_operation.cuh"
#include "physics/zones/zones_sink_operation.cuh"
#include "physics/zones/zones_commit_operation.cuh"
#include "domains/content/remove_rects_operation.cuh"   // S3: pending-rect removals
#include "physics/mech/tunnel_weigh_operation.cuh"
#include "physics/mech/tunnel_commit_operation.cuh"
#include "physics/debug_flags.h"
#include "core/configs/simulation_core_config.h"
#include "gcore/cuda_error_check.h"
#include "core/common/nvtx_profiling.h"
#include <vector>
#include <string>
#include <fstream>
#include <iterator>   // std::size — the ring tables derive their counts (Ф′3)
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cassert>

// ============================================================================
// DEBUG_PER_PHASE_SYNC: adds cudaDeviceSynchronize + CUDA-error check
// after each phase in update(). When some phase writes OOB, the sync surfaces
// the error immediately (with the file:line of this sync) instead of later in flush_if_needed.
// Cost: ~5x slowdown to the update step. Enabled by defining the macro as 1 —
// keep it 0 for production.
// ============================================================================
#define DEBUG_PER_PHASE_SYNC 0

#if DEBUG_PER_PHASE_SYNC
    #define PHASE_SYNC() CHECK_CUDA_ERROR(cudaDeviceSynchronize())
#else
    #define PHASE_SYNC() ((void)0)
#endif


namespace particle_craft::physics_engine
{
    // D7: high bit tags the back layer in any logged domain index (format
    // unchanged). Active-slot indices are small, so the bit is always free.
    static constexpr uint32_t GPU_LOG_BACK_LAYER_BIT = 0x80000000u;

    // Debug-only: zero per-molecule accelerations across all active domains so a
    // standalone LJ pass (no integrator) starts from a clean slate. One block per domain.
    namespace {
        __global__ void debugZeroAccelKernel(void** domains, int domains_count)
        {
            const int d = blockIdx.x;
            if (d >= domains_count) return;
            data_set::Domain* dom = static_cast<data_set::Domain*>(domains[d]);
            if (dom == nullptr) return;
            const int n = static_cast<int>(dom->molecules_count);
            for (int i = threadIdx.x; i < n; i += blockDim.x) {
                dom->molecules.acceleration_x[i] = 0;
                dom->molecules.acceleration_y[i] = 0;
                dom->molecules.angular_acceleration[i] = 0;
            }
        }
    }

    WorldSimulationManager::WorldSimulationManager(
        std::shared_ptr<const data_set::LookupTables> tables,
        std::shared_ptr<core::log::GpuLogSession> gpu_log,
        cudaStream_t sim_stream,
        bool open_boundary)
        : iteration_count(0)
        , lookup_tables(std::move(tables))
        , gpu_log_session(std::move(gpu_log))
        , m_sim_stream(sim_stream)
        , m_open_boundary(open_boundary)
    {
    }

    // ------------------------------------------------------------------------
    // 4A step 6: stable wiring + the update bracket.
    // ------------------------------------------------------------------------

    void WorldSimulationManager::wire(const SystemsWiring& wiring)
    {
        m_wiring = wiring;
        for (int L = 0; L < wiring.layer_count; ++L) {
            m_data_set[L] = KernelDataSet{
                .domain_accessor = wiring.accessor[L],
                .workspaces = wiring.workspace[L],
                .domains_neighbors = wiring.neighbors,
                .lookup_tables = *lookup_tables,
                .gpu_log = {},                 // refreshed per update part
                .open_boundary = m_open_boundary ? 1 : 0,
                .bond_cut = 1,                 // always on in a real update (Б′)
                .bond_formation = wiring.bond_formation,
                .tracked_entries = m_tracked_table.entries(L),
                .tracked_epoch = 0             // set via begin_prep per prep launch
            };
        }
        m_wired = true;
    }

    void WorldSimulationManager::refresh_data_set_log(int layer)
    {
        auto gpu_log_desc = gpu_log_session->get_descriptor(iteration_count);
        gpu_log_desc.layer_bit = (layer == 1) ? GPU_LOG_BACK_LAYER_BIT : 0u;   // D7
        m_data_set[layer].gpu_log = gpu_log_desc;
    }

    void WorldSimulationManager::begin_update(const int domains_count, const BeginKind kind)
    {
        // PAUSE INVARIANT (TZ §2.5): Settle + Prepare only — no writer of
        // authoritative state, no events; pause/refresh/PauseLive call
        // exactly this. Latches the count for the paired stage/finish_update.
        m_domains_count = (m_wired && domains_count > 0) ? domains_count : 0;
        if (m_domains_count <= 0) return;
        UpdateContext ctx = make_begin_context(kind);
        {
            PC_NVTX_SCOPE("WorldSim.prep");
            for (int L = 0; L < m_wiring.layer_count; ++L) refresh_data_set_log(L);
            // Settle accepts the between-update entry states: Settled (a
            // completed update), Viewable (a paused refresh ran begin +
            // StageView), Prepared (a debug path ran begin only) and Raw
            // arrivals (spawns/load/page-in — not a tracked value).
            m_world_state = WorldState::Settled;
            for (int t = 0; t < RING_BEGIN_COUNT; ++t)
                run_transition(RING_BEGIN[t], ctx);
        }
    }

    void WorldSimulationManager::view_update(const int domains_count)
    {
        begin_update(domains_count, BeginKind::Refresh);
        if (!m_wired || m_domains_count <= 0) return;
        UpdateContext ctx = make_view_context();
        {
            PC_NVTX_SCOPE("WorldSim.view");
            for (int t = 0; t < RING_VIEW_COUNT; ++t)
                run_transition(RING_VIEW[t], ctx);
        }
        // A pause is not an update: its launches must not leak into the next
        // real update's launch-count audit.
        m_launch_count = 0;
    }

    void WorldSimulationManager::stage_update(const UpdateActivity& activity)
    {
        m_stage_open = false;
        if (!m_wired || m_domains_count <= 0) return;
        // The completion context of THIS update: built once here (the
        // counters advance), consumed by the paired finish_update.
        m_completion_ctx = make_context(activity);
        {
            PC_NVTX_SCOPE("WorldSim.stage");
            for (int L = 0; L < m_wiring.layer_count; ++L) {
                refresh_data_set_log(L);
                // S4: stamp this update's forced-formation zones (the tools
                // wiring is event-updated; count 0 = nothing forced).
                m_data_set[L].bond_zone_count = (m_wiring.bond_zones != nullptr)
                    ? m_wiring.bond_zones->count[L] : 0;
                m_data_set[L].bond_zone_entries = (m_wiring.bond_zones != nullptr)
                    ? m_wiring.bond_zones->entries[L] : nullptr;
            }
            for (int t = 0; t < RING_STAGE_COUNT; ++t)
                run_transition(RING_STAGE[t], m_completion_ctx);
        }
        m_stage_open = true;
    }

    void WorldSimulationManager::finish_update()
    {
        // Paired with a stage_update of the same update; a skipped stage
        // (unwired / empty set) skips the finish too — as the old single
        // complete_update returned early as a whole.
        if (!m_stage_open) return;
        m_stage_open = false;
        {
            PC_NVTX_SCOPE("WorldSim.finish");
            for (int t = 0; t < RING_FINISH_COUNT; ++t)
                run_transition(RING_FINISH[t], m_completion_ctx);
        }
        // End-of-update tail (the old end_update): once per WORLD update —
        // per-layer passes share one gpu-log tick; the counter counts world
        // updates, not layer passes.
        {
            PC_NVTX_SCOPE("gpu_log.flush");
            gpu_log_session->flush_if_needed();
        }
        // Launch-count sanity (step-7 gate): fired-record count per update.
        // Verified 2026-07-14 against the pre-ring structure analytically:
        // d0_star 68, mech_tunnel 86, react_energy 39 — constant per update.
        // Re-audited 2026-10-22 (snapshot plan step 1, the stage/finish split)
        // against a HEAD-baseline build: 68 / 85 / 39 on BOTH sides —
        // mech_tunnel's 86 had drifted to 85 before the split.
        // The counter stays (cheap); re-enable the print to re-audit.
        // std::printf("[ring-dbg] update %d: launches=%d\n", iteration_count, m_launch_count);
        m_launch_count = 0;
        iteration_count++;
    }

    // ------------------------------------------------------------------------
    // 4A step 7: the executable six-transition ring (TZ §2.2/§2.8).
    // The bodies below are the pre-ring launch code, one record each; order
    // edges live ONLY on group boundaries. Sweeps are chosen to reproduce
    // the pre-ring linearization where it matters and the group-major target
    // where the members/layers commute (independent layers — the bit-exact
    // ALL gate verifies every choice).
    // ------------------------------------------------------------------------

    bool WorldSimulationManager::gate_lambda(const UpdateContext&, int) const
    {
        return lambda_state::ramp_possible.load(std::memory_order_relaxed);
    }

    // ---- Settle records -----------------------------------------------------
    void WorldSimulationManager::rec_mol_prep1(const UpdateContext& c, int layer)
    {
        KernelDataSet& set = m_data_set[layer];
        PC_NVTX_SCOPE("mol.prep.1");
        set.tracked_epoch = m_tracked_table.begin_prep(layer);
        // S3: the pending-rect leg of the unified death channel (content
        // removals) shares the mech hook slot — the SAME post-transfer /
        // pre-sort point every removal must ride.
        auto* removals = m_wiring.content_removals;
        const bool rects_on = removals != nullptr && removals->pending[layer] > 0;
        if (c.mech_on || rects_on) {
            // M5: consume this layer's object-removal buffer (produced by the
            // PREVIOUS update's CollectDying) AFTER the transfer and BEFORE
            // the chunk sort. The buffers self-clear; empty = no-op launch.
            molecules::PreparationPhase::execute(set, m_domains_count, m_sim_stream,
                [&] {
                    if (c.mech_on) {
                        mech::ApplyRemovalsLaunch::execute(
                            c.mech.obj_removals[layer],
                            c.mech.obj_removal_counts + layer,
                            m_wiring.workspace[layer], m_wiring.accessor[layer],
                            m_domains_count, m_data_set[layer].gpu_log, m_sim_stream);
                    }
                    if (rects_on) {
                        domains_management::content::RemoveRectsLaunch::execute(
                            removals->rects[layer], removals->pending[layer],
                            m_wiring.workspace[layer], m_wiring.accessor[layer],
                            m_wiring.offsets, m_wiring.neighbors,
                            m_domains_count, m_open_boundary,
                            m_data_set[layer].gpu_log, m_sim_stream);
                    }
                });
            if (rects_on) removals->pending[layer] = 0;   // consumed (owner thread)
        } else {
            molecules::PreparationPhase::execute(set, m_domains_count, m_sim_stream);
        }
        PHASE_SYNC();   // PHASE A: molecules::PreparationPhase (1st)

        // Bond catalog follows the sort (bond_storage_plan §3). Type-1 gate:
        // the accessor's bond offset IS the world's bond mode — disabled =>
        // ZERO launches (bit-exact dormancy).
        if (set.workspaces.m_bond_off != 0) {
            bond::BondConsolidationPhase::execute(set, m_domains_count, m_sim_stream);
            PHASE_SYNC();   // PHASE A2: bond::BondConsolidationPhase (1st)
            // Death drop (вариант 1, owner 2026-07-28): the prep-#1
            // publishers' obituaries (rect removals, obj-removals, transit)
            // are consumed and cleared HERE — same begin_update half, so a
            // paused refresh (which never reaches the tail) leaves nothing
            // behind and BondWorkspace carries no state across boundaries.
            bond::BondDeathDropPhase::execute(set, m_domains_count, m_sim_stream);
            PHASE_SYNC();   // PHASE A3: bond::BondDeathDropPhase (1st)
        }
    }

    void WorldSimulationManager::rec_registry_refresh(const UpdateContext& c, int)
    {
        // MechRefreshPhase (ONCE, 4A step 8 / TZ §2.4): legal only after the
        // preps of ALL layers — the group-major driver gives that for free,
        // so the pair classification finalizes naturally for BOTH layers
        // (pre-step-8 layer 0 refreshed against a stale layer-1 epoch by
        // call-order history and only layer 1 finalized).
        // Tracked design §4: validate the registry against the fresh
        // entries + materialize bit A; scrub disk-ghost orphans.
        for (int L = 0; L < m_wiring.layer_count; ++L) {
            mech::RegistryRefreshLaunch::execute(c.mech, m_wiring.accessor[L], L,
                m_tracked_table.last_prep_epoch(0), m_tracked_table.last_prep_epoch(1),
                /*finalize*/ true, m_data_set[L].gpu_log, m_sim_stream);
            mech::OrphanScrubLaunch::execute(c.mech, m_wiring.accessor[L], L,
                m_tracked_table.last_prep_epoch(L), m_data_set[L].gpu_log, m_sim_stream);
        }
        PHASE_SYNC();   // PHASE A0m: mech::MechRefreshPhase (once, post preps)
    }

    // ---- Prepare records ----------------------------------------------------
    void WorldSimulationManager::rec_lj_prep(const UpdateContext&, int layer)
    {
        PC_NVTX_SCOPE("lj.prep");
        lj::PreparationPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B: lj::PreparationPhase
    }

    // ---- Stage records ------------------------------------------------------
    void WorldSimulationManager::rec_thermostat(const UpdateContext& c, int layer)
    {
        (void)c;
        tools::ThermostatPhase::execute(*m_wiring.tools[layer],
            m_wiring.accessor[layer], m_wiring.neighbors, m_wiring.offsets,
            *lookup_tables, m_wiring.workspace[layer], layer, m_domains_count,
            m_open_boundary ? 1 : 0, m_sim_stream);
        PHASE_SYNC();   // PHASE B0: tools::ThermostatPhase (Stage head)
    }

    void WorldSimulationManager::rec_fields_prep(const UpdateContext& c, int layer)
    {
        (void)c;
        fields::FieldsPreparationPhase::execute(*m_wiring.fields[layer],
            m_data_set[layer], m_wiring.offsets, m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B1: fields::FieldsPreparationPhase (Stage head)
    }

    void WorldSimulationManager::rec_base_pairlist(const UpdateContext&, int layer)
    {
        PC_NVTX_SCOPE("pairlist.build");
        lj::BasePairListBuildPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B2: lj::BasePairListBuildPhase
    }

    void WorldSimulationManager::rec_spark(const UpdateContext& c, int layer)
    {
        // Spark plug (docs/spark_plug_plan.md §3): tops up the energy buffers
        // of every pair-list partner of each sparking electrode to the body's
        // level. Right after the Verlet build (the lists ARE the reach),
        // before the measurement group and the exchange. Writer of
        // persistent state (e_int + the meter flow) — absent from StageView.
        mech::SparkLaunch::execute(c.mech, m_data_set[layer], layer,
            m_tracked_table.last_prep_epoch(layer), m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B2s: mech::Spark
    }

    void WorldSimulationManager::rec_wall_list(const UpdateContext&, int layer)
    {
        // The r-half of the splitter (dynamics plan §A4): WallList from the
        // fresh Verlet list, before K0/K1. Bond-gated dormant product.
        bond::BondWallListPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B3w: bond::BondWallListPhase
    }

    void WorldSimulationManager::rec_liq_bake(const UpdateContext&, int layer)
    {
        // The liq bake = the LATCH (schema Б′, order (б) — owner 2026-07-27):
        // rides AFTER the resolve block, because (1) the S_i bond leg walks
        // THIS update's packs — the exact mirror of the applied-force
        // composition — and (2) the latch must see e_int after X1/X2 AND
        // after this update's birth credits. The WCA filter follows in the
        // same record: its membership must read the SAME applied weight the
        // force kernel will read. The liq plane is filled ONCE per update,
        // by the bake's distributor tail — always the post-bake value.
        bond::BondLiqBakePhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        bond::BondWcaListPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B5l: bond::BondLiqBakePhase + WcaList
    }

    void WorldSimulationManager::rec_bond_prepare(const UpdateContext&, int layer)
    {
        // Bond resolve (bond_preparation_plan §4; order (б) puts it BEFORE
        // the bake): catalog -> window-space structures (tag dictionary +
        // partner packs) + the composition EVENTS (cut, formation) booking
        // at the OLD liq peer-read from the home catalogs. Sits AFTER the
        // exchange; K2 stays last.
        bond::BondPreparationPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B5': bond::BondPreparationPhase
    }

    // ---- StageView records (the pause table, docs/snapshot_staged_plan.md
    //      step 3) -------------------------------------------------------------
    void WorldSimulationManager::rec_bond_prepare_view(const UpdateContext&, int layer)
    {
        // The resolve on the VIEW data set: dictionary + packs only. With
        // bond_cut = 0 the mutual prune is skipped and the fused kernel cuts
        // nothing; with formation and zones off nothing is appended — the
        // catalog rows are left byte-identical (dirty-skip write-back).
        KernelDataSet set = make_view_data_set(layer);
        assert(set.bond_cut == 0 && set.bond_formation == 0 && set.bond_zone_count == 0);
        bond::BondPreparationPhase::execute(set, m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE V5': bond::BondPreparationPhase (view)
    }

    void WorldSimulationManager::rec_liq_distribute_view(const UpdateContext&, int layer)
    {
        // The liq bake is a WRITER (liq + the e_int booking) — the pause runs
        // only its read-only distributor tail: the window plane from the
        // persistent liq. On a pause e_int is frozen, so the plane equals
        // what the bake would give. WCA follows as in the live record.
        bond::BondLiqDistributePhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        bond::BondWcaListPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE V5l: bond::BondLiqDistributePhase + WcaList (view)
    }

    // ---- Measurement records (energymeter — the observer group right after
    //      the Verlet build; design §2.3, plan §A П.1) ----------------------
    void WorldSimulationManager::rec_meter_zero(const UpdateContext&, int layer)
    {
        // C0 п.5: the stock fields are fully rewritten each measured update —
        // zeroed here, before the passes, ahead of the finalize aggregation.
        measurement::EnergymeterPhase::execute_zero(
            m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B3a: measurement::MeterZero
    }

    void WorldSimulationManager::rec_meter_mpass(const UpdateContext& c, int layer)
    {
        // Columns 1-4 (kinetics / e_buf / u_ext); (gx, gy) ride the meter POD
        // (event-mirrored from the gravity register) — the kernel reads no
        // optional state (§2.4).
        measurement::EnergymeterPhase::execute_mpass(
            m_data_set[layer], m_wiring.offsets,
            make_float2(c.energymeter.gx, c.energymeter.gy),
            m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B3m: measurement::MPass
    }

    void WorldSimulationManager::rec_meter_ppass(const UpdateContext&, int layer)
    {
        // Column 5 (u_lj): the pair pass over the freshly built BasePairLists
        // (the group sits right after lj.base_pairlist — zero drift).
        measurement::EnergymeterPhase::execute_ppass(
            m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B3p: measurement::PPass
    }

    void WorldSimulationManager::rec_meter_bond(const UpdateContext&, int layer)
    {
        // Variant Г P3: the bond-world pair-potential measurement — rides
        // AFTER the bond block (fresh liq plane + packs of THIS update);
        // folded into the u_lj accumulator (the meter file schema stays v1).
        measurement::EnergymeterBondPassPhase::execute(
            m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B3pb: measurement::BondPPass
    }

    void WorldSimulationManager::rec_meter_fields(const UpdateContext&, int layer)
    {
        // v1.5 columns 7/8 (u_grav / u_coulomb): φ convolution + U samples
        // over the force prep's fresh products (ρ splats, quarter COMs) of
        // THIS update. The POD's active flags pick the sub-launches; the
        // record itself rides the double gate (meter && fields).
        measurement::EnergymeterFieldsPhase::execute(*m_wiring.fields[layer],
            m_data_set[layer], m_wiring.offsets, m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B3f: measurement::FieldsU
    }

    void WorldSimulationManager::rec_meter_finalize(const UpdateContext& c, int layer)
    {
        // Host-composed fingerprint context (design §2.4 — every record is
        // self-contained); the kernel fills the device-summed slots and
        // pushes the W record into the meter channel.
        namespace meter = measurement;
        uint32_t sys_flags = 0;
        if (c.activity.thermostat[layer]) sys_flags |= meter::WFLAG_THERMOSTAT;
        if (c.activity.hand[layer])       sys_flags |= meter::WFLAG_FORCEHAND;
        const fields::FieldsTickInput* f = m_wiring.fields[layer];
        if (f != nullptr && f->gravity.active) sys_flags |= meter::WFLAG_GRAVITY;
        if (f != nullptr && f->coulomb.active) sys_flags |= meter::WFLAG_COULOMB;
        if (c.reactions_on)                    sys_flags |= meter::WFLAG_REACTIONS;
        if (c.reactions_on && c.reactions.energy_enabled)
                                               sys_flags |= meter::WFLAG_ENERGY_E1;
        if (c.exchange_on)                     sys_flags |= meter::WFLAG_EXCHANGE;
        if (c.mech_on)                         sys_flags |= meter::WFLAG_MECH;
        if (m_open_boundary)                   sys_flags |= meter::WFLAG_OPEN_BOUNDARY;
        if (lambda_state::ramp_possible.load(std::memory_order_relaxed))
                                               sys_flags |= meter::WFLAG_LAMBDA_RAMP;

        const auto f32_bits = [](const float v) -> long long {
            uint32_t bits;
            std::memcpy(&bits, &v, sizeof(bits));
            return static_cast<long long>(bits);
        };
        const float grav_g = (f != nullptr) ? f->gravity.g : 0.0f;

        meter::MeterFinalizeContext ctx{};
        ctx.values[meter::W_SYS_FLAGS]   = static_cast<long long>(sys_flags);
        ctx.values[meter::W_STRIDE]      = c.energymeter.stride;
        ctx.values[meter::W_LAYERS]      = c.energymeter.layers_mask;
        ctx.values[meter::W_BETA]        = f32_bits(m_wiring.exchange_beta);
        ctx.values[meter::W_G]           = f32_bits(grav_g);
        ctx.values[meter::W_GX]          = f32_bits(c.energymeter.gx);
        ctx.values[meter::W_GY]          = f32_bits(c.energymeter.gy);
        ctx.values[meter::W_N_DOMAINS]   = m_domains_count;
        ctx.values[meter::W_ZONE_X0]     = c.energymeter.zone_x0;
        ctx.values[meter::W_ZONE_Y0]     = c.energymeter.zone_y0;
        ctx.values[meter::W_ZONE_X1]     = c.energymeter.zone_x1;
        ctx.values[meter::W_ZONE_Y1]     = c.energymeter.zone_y1;

        core::log::GpuLogBufferDesc channel{};
#if PC_GPU_LOG_ENABLED
        channel.dev_entries = c.energymeter.channel_entries;
        channel.dev_tail    = c.energymeter.channel_tail;
        channel.dev_dropped = c.energymeter.channel_dropped;
        channel.capacity    = c.energymeter.channel_capacity;
        channel.tick        = static_cast<uint32_t>(iteration_count);
#endif
        measurement::EnergymeterPhase::execute_finalize(
            m_data_set[layer], m_domains_count, ctx, channel, layer, m_sim_stream);
        PHASE_SYNC();   // PHASE B3b: measurement::MeterFinalize
    }

    void WorldSimulationManager::rec_systems_pairlist(const UpdateContext&, int layer)
    {
        collisions::SystemsPairListBuildPhase::execute(m_data_set[layer],
            m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B4: collisions::SystemsPairListBuildPhase
    }

    void WorldSimulationManager::rec_exchange(const UpdateContext& c, int layer)
    {
        energy::ExchangePass::execute(c.exchange, m_data_set[layer],
            m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B5: energy::ExchangePass (X1 -> X2)
    }

    void WorldSimulationManager::rec_decision(const UpdateContext& c, int layer)
    {
        collisions::ReactionsDecisionPhase::execute(c.reactions,
            m_data_set[layer], m_wiring.offsets, m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE B6: collisions::ReactionsDecisionPhase
    }

    // ---- Loop records (×NARROW, §3 bus protocol) ---------------------------
    void WorldSimulationManager::rec_zero_accum(const UpdateContext&, int layer)
    {
        // §6.1: zero at the iteration START (rotated ring: start of the Z-A
        // half) — the LAST iteration's values survive past the loop for the
        // TAIL tunnel weigh (4A step 4) AND past the update boundary: since
        // the (ж) rotation the boundary-resident a(x(t)) is STATE — the X1/X2
        // sync frame and the next update's first Couple+Consume read it.
        molecules::integration::ZeroAccumulatorsPhase::execute(
            m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE C0: molecules::ZeroAccumulators
    }

    void WorldSimulationManager::rec_lj_forces(const UpdateContext&, int layer)
    {
        lj::ForcesPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE C: lj::ForcesPhase
    }

    void WorldSimulationManager::rec_force_hand(const UpdateContext& c, int layer)
    {
        (void)c;
        tools::ForceHandLaunch::execute(m_wiring.accessor[layer],
            m_wiring.neighbors, *lookup_tables, layer,
            m_open_boundary ? 1 : 0, m_sim_stream);
        PHASE_SYNC();   // PHASE C2: tools::ForceHand
    }

    void WorldSimulationManager::rec_fields_apply(const UpdateContext& c, int layer)
    {
        (void)c;
        fields::FieldsApplyPhase::execute(*m_wiring.fields[layer],
            m_data_set[layer], m_wiring.offsets, m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE C3: fields::FieldsApplyPhase
    }

    void WorldSimulationManager::rec_exchange_narrow(const UpdateContext& c, int layer)
    {
        // Narrow-placement MEASUREMENT branch (remedy-1 check, 2026-07-13):
        // X1/X2 inside iteration 0, after every acceleration writer. OFF in
        // production; single-layer path only (the gate enforces both).
        // NOTE (rotation (ж), 2026-08-05): iteration 0's Accumulate now runs
        // AFTER its Integrate — this branch's "post-writer" placement sees
        // a(x1), one drift past the Stage state it was designed to probe.
        // Debug-only; reinterpret before using it for new measurements.
        (void)layer;
        energy::ExchangePass::execute(c.exchange, m_data_set[0],
            m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE C3x: energy::ExchangePass (narrow)
    }

    void WorldSimulationManager::rec_body_resolve(const UpdateContext& c, int)
    {
        // Mech body-resolve slot: both layers' accelerations are accumulated
        // and no integrator has consumed them yet (the sub-step protocol keeps
        // no last-iteration special case — footnote F1 stays dead). The
        // kernel mixes the free DOF (Sigma convention) and applies the anchor
        // constraints of every live body.
        mech::BodyResolveLaunch::execute(c.mech,
            m_wiring.accessor[0], m_wiring.accessor[1],
            m_wiring.workspace[0], m_wiring.workspace[1], *lookup_tables,
            m_tracked_table.last_prep_epoch(0),
            m_tracked_table.last_prep_epoch(1), m_sim_stream);
        PHASE_SYNC();   // PHASE C4m: mech::BodyResolve
    }

    void WorldSimulationManager::rec_integrate(const UpdateContext&, int layer)
    {
        molecules::IntegrationPhase::execute(m_data_set[layer], m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE D: molecules::IntegrationPhase
    }

    // ---- Tail records -------------------------------------------------------
    void WorldSimulationManager::rec_tail_executor(const UpdateContext& c, int layer)
    {
        // Collision tail executor (plan §6): event physics from the post-
        // cycle state, mutations before the trailing prep re-canonicalizes.
        collisions::CollisionTailPhase::execute(c.reactions,
            m_data_set[layer], m_wiring.offsets, m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE D2: collisions::CollisionTailPhase
    }

    void WorldSimulationManager::rec_lambda_tick(const UpdateContext&, int layer)
    {
        // λ tick — the TAIL position (4A step 3, TZ §2.7b): after the
        // executor (newborn products get exactly one tick before their first
        // force exposure), before the trailing prep (λ staging in lj prep).
        // Declared shift §5.2. Mature molecules are never written.
        molecules::LambdaTickLaunch::execute(m_wiring.accessor[layer],
            m_domains_count, m_sim_stream);
        PHASE_SYNC();   // PHASE D3: molecules::LambdaTick (tail)
    }

    void WorldSimulationManager::rec_tunnel(const UpdateContext& c, int)
    {
        // Mech tunnel — the TAIL position (4A step 4, TZ §2.7c; the §2.7c
        // verification list is recorded at the step-4 commit). The weigh
        // hashes DRIFTED position bits + the WSM draw-salt (declared §5.3).
        PC_NVTX_SCOPE("mech.tunnel.tail");
        CHECK_CUDA_ERROR(cudaMemsetAsync(c.mech.jump_counts, 0,
            sizeof(int) * 2, m_sim_stream));
        // Both accessors + the domain offsets ride in: the aperture center is
        // resolved from the CARRIER's fresh pose, which may live in either
        // layer (v2 §7 — a mobile portal follows its matter).
        for (int L = 0; L < 2; ++L) {
            mech::TunnelWeighLaunch::execute(c.mech, m_wiring.accessor[L],
                m_wiring.accessor[0], m_wiring.accessor[1], m_wiring.offsets,
                m_wiring.neighbors, L, m_open_boundary ? 1 : 0,
                m_tracked_table.last_prep_epoch(0), m_tracked_table.last_prep_epoch(1),
                m_data_set[L].gpu_log, m_sim_stream);
        }
        PHASE_SYNC();   // PHASE D4m: mech::TunnelWeigh (tail)
        mech::TunnelCommitLaunch::execute(c.mech, m_wiring.accessor[0],
            m_wiring.accessor[1], m_domains_count, m_data_set[0].gpu_log, m_sim_stream);
        PHASE_SYNC();   // PHASE D5m: mech::TunnelCommit (tail)
    }

    void WorldSimulationManager::rec_zones(const UpdateContext& c, int layer)
    {
        // Feed / sink zones (docs/feed_sink_zones_plan.md §2): the LAST Tail
        // record — positions are the final x(t), the executors and the
        // tunnel commit are done, nothing else writes molecules before the
        // trailing prep. Z1 census (counts + birth clearance + ownership) ->
        // Zs sink marks (removal list, consumed by THIS update's trailing
        // prep hook) -> Z2 serial birth commit. A Tail record cannot run on
        // a pause (RING_VIEW has no Tail) — structural, not by discipline.
        PC_NVTX_SCOPE("zones.tail");
        const zones::ZonesTickInput& in = *m_wiring.zone_runtime;
        const KernelDataSet& set = m_data_set[layer];
        zones::ZonesCensusLaunch::execute(in, set, layer, m_wiring.offsets,
            m_domains_count, m_sim_stream);
        if (c.activity.zones_sink[layer]) {
            zones::ZonesSinkLaunch::execute(in, set, layer, m_wiring.offsets,
                m_domains_count, m_sim_stream);
        }
        if (c.activity.zones_feed[layer]) {
            zones::ZonesCommitLaunch::execute(in, set, layer, m_wiring.offsets,
                m_domains_count, m_sim_stream);
        }
        PHASE_SYNC();   // PHASE D6z: zones (tail)
    }

    // ---- TrailingSettle records --------------------------------------------
    void WorldSimulationManager::rec_trailing_prep(const UpdateContext& c, int layer)
    {
        KernelDataSet& set = m_data_set[layer];
        PC_NVTX_SCOPE("mol.prep.2");
        set.tracked_epoch = m_tracked_table.begin_prep(layer);
        // Sink zones: THIS update's sink marks ride the same seam through the
        // same generic removal kernel (leave_flags + obituaries — the unified
        // death channel); the sink kernel's is_outside guard keeps the marked
        // molecules in-bounds, exactly as the tunnel commit does.
        const bool sink_on = m_wiring.zone_runtime != nullptr && c.activity.zones_sink[layer];
        if (c.mech_on || sink_on) {
            // T3 (4A step 4): consume THIS update's tunnel removals — the
            // same post-Transfer/pre-ChunkSort seam obj removals use on
            // prep #1 (marked molecules are in-bounds by the commit's
            // is_outside guard, so the Transfer never relocates them).
            molecules::PreparationPhase::execute(set, m_domains_count, m_sim_stream,
                [&] {
                    if (c.mech_on) {
                        mech::ApplyRemovalsLaunch::execute(
                            c.mech.tunnel_removals[layer],
                            c.mech.tunnel_removal_counts + layer,
                            m_wiring.workspace[layer], m_wiring.accessor[layer],
                            m_domains_count, m_data_set[layer].gpu_log, m_sim_stream);
                    }
                    if (sink_on) {
                        mech::ApplyRemovalsLaunch::execute(
                            m_wiring.zone_runtime->removals[layer],
                            m_wiring.zone_runtime->removal_counts + layer,
                            m_wiring.workspace[layer], m_wiring.accessor[layer],
                            m_domains_count, m_data_set[layer].gpu_log, m_sim_stream);
                    }
                },
                /*build_palette*/ false);   // the next Settle builds it (type_palette_plan step 7)
        } else {
            molecules::PreparationPhase::execute(set, m_domains_count, m_sim_stream,
                /*build_palette*/ false);
        }
        PHASE_SYNC();   // PHASE E: molecules::PreparationPhase (2nd)

        // Bond catalog follows the trailing sort too — the settled state the
        // update leaves behind (save/dump/paging) is bond-consistent, and the
        // KD-3 boundary canonicalization has its hook here.
        if (set.workspaces.m_bond_off != 0) {
            bond::BondConsolidationPhase::execute(set, m_domains_count, m_sim_stream);
            PHASE_SYNC();   // PHASE E2: bond::BondConsolidationPhase (2nd)
            // Death drop (вариант 1): consumes the Tail's reaction deaths and
            // the trailing-prep publishers (tunnel removals, transit) — every
            // obituary of this update dies WITH this update.
            bond::BondDeathDropPhase::execute(set, m_domains_count, m_sim_stream);
            PHASE_SYNC();   // PHASE E3b: bond::BondDeathDropPhase (2nd)
        }
    }

    void WorldSimulationManager::rec_trailing_refresh(const UpdateContext& c, int)
    {
        // MechRefreshPhase (ONCE, 4A step 8): after BOTH trailing preps —
        // layer 0 now validates against layer 1 TRAILING epoch (was the
        // prep#1 epoch by call-order history; both entries are fresh either
        // way — mech gates verify zero delta, divergence = stop-and-review).
        for (int L = 0; L < m_wiring.layer_count; ++L) {
            mech::RegistryRefreshLaunch::execute(c.mech, m_wiring.accessor[L], L,
                m_tracked_table.last_prep_epoch(0), m_tracked_table.last_prep_epoch(1),
                /*finalize*/ true, m_data_set[L].gpu_log, m_sim_stream);
            mech::OrphanScrubLaunch::execute(c.mech, m_wiring.accessor[L], L,
                m_tracked_table.last_prep_epoch(L), m_data_set[L].gpu_log, m_sim_stream);
        }
        PHASE_SYNC();   // PHASE E0m: mech::MechRefreshPhase (once, trailing)
    }

    void WorldSimulationManager::rec_pose_stamp(const UpdateContext& c, int)
    {
        // v2 telemetry: stamp the current pose of every live body into the
        // registry, right after the trailing refresh — the registry mirror
        // carries it to the host for GetMechObjects. Observer only.
        mech::PoseStampLaunch::execute(c.mech,
            m_wiring.accessor[0], m_wiring.accessor[1], m_wiring.offsets,
            m_tracked_table.last_prep_epoch(0), m_tracked_table.last_prep_epoch(1),
            m_sim_stream);
        PHASE_SYNC();   // PHASE E1m: mech::PoseStamp
    }

    void WorldSimulationManager::rec_collect_dying(const UpdateContext& c, int)
    {
        // M5: drain DYING bodies at the update boundary — the trailing preps
        // just re-stamped the table; nothing re-sorts before the next prep
        // consumes the removal buffers.
        mech::CollectDyingLaunch::execute(c.mech,
            m_tracked_table.last_prep_epoch(0), m_tracked_table.last_prep_epoch(1),
            m_sim_stream);
        PHASE_SYNC();   // PHASE E2m: mech::CollectDying
    }

    // ---- ring tables --------------------------------------------------------
    // (Requires/Guarantees per constitution part A; groups ordered, members
    // permutable. The Settle/Prepare pair executes LAYER-MAJOR via the
    // step-7 scaffold — removed by step 8.)
    namespace {
        using W = WorldSimulationManager;
    }

    static const W::PhaseRecord REC_MOL_PREP1[] = {
        { "molecules.prep1", W::Card::PerLayer, &W::gate_always, &W::rec_mol_prep1 },
    };
    static const W::PhaseRecord REC_REGISTRY[] = {
        { "mech.registry_refresh", W::Card::Once, &W::gate_mech, &W::rec_registry_refresh },
    };
    static const W::PhaseRecord REC_LJ_PREP[] = {
        { "lj.prep", W::Card::PerLayer, &W::gate_always, &W::rec_lj_prep },
    };
    static const W::GroupDesc SETTLE_GROUPS[] = {
        { REC_MOL_PREP1, static_cast<int>(std::size(REC_MOL_PREP1)), W::Sweep::LayerInner },   // mol prep f, b (group-major)
        { REC_REGISTRY, static_cast<int>(std::size(REC_REGISTRY)), W::Sweep::LayerInner },    // MechRefresh (once)
    };
    static const W::GroupDesc PREPARE_GROUPS[] = {
        { REC_LJ_PREP, static_cast<int>(std::size(REC_LJ_PREP)), W::Sweep::LayerInner },     // lj prep f, b (group-major)
    };

    static const W::PhaseRecord REC_SYSTEMS_PREP[] = {
        // Permutable pair (SystemsPreparationPhase, §2.2): the thermostat
        // writes velocities, the fields prep reads only positions.
        { "tools.thermostat", W::Card::PerLayer, &W::gate_thermostat, &W::rec_thermostat },
        { "fields.prep", W::Card::PerLayer, &W::gate_fields, &W::rec_fields_prep },
    };
    static const W::PhaseRecord REC_BASE_PAIRLIST[] = {
        { "lj.base_pairlist", W::Card::PerLayer, &W::gate_always, &W::rec_base_pairlist },
    };
    static const W::PhaseRecord REC_SPARK[] = {
        // Spark plug (docs/spark_plug_plan.md §3): a writer of e_int + the
        // meter flow, gated on "any spark on" (false = zero launches). Needs
        // the fresh lists (after the Verlet build); the measurement group and
        // the exchange must see its deposit (before both).
        { "mech.spark", W::Card::PerLayer, &W::gate_spark, &W::rec_spark },
    };
    static const W::PhaseRecord REC_WALL_LIST[] = {
        { "bond.wall_list", W::Card::PerLayer, &W::gate_bond, &W::rec_wall_list },
    };
    static const W::PhaseRecord REC_LIQ_BAKE[] = {
        { "bond.liq_bake", W::Card::PerLayer, &W::gate_bond, &W::rec_liq_bake },
    };
    static const W::PhaseRecord REC_BOND_PREP[] = {
        { "bond.prepare", W::Card::PerLayer, &W::gate_bond, &W::rec_bond_prepare },
    };
    static const W::PhaseRecord REC_ENERGYMETER[] = {
        // The measurement group (observer, zero writers of simulation state):
        // RIGHT AFTER the Verlet build — lists at zero drift, LJ sites fresh
        // from the prep tail, the exchange/decision of THIS update have not
        // run yet (design §2.3, 3rd edition + owner 2026-07-15). RecordInner
        // sweep = the full per-layer chain Zero -> M -> P; no record ever
        // touches both layers. The record push (Finalize) rides the END of
        // the update — the single collection slot for all measurement data
        // (owner 2026-07-15; the v2 flow deltas will land there too).
        { "measure.zero", W::Card::PerLayer, &W::gate_energymeter, &W::rec_meter_zero },
        { "measure.mpass", W::Card::PerLayer, &W::gate_energymeter, &W::rec_meter_mpass },
        { "measure.ppass", W::Card::PerLayer, &W::gate_meter_ppass, &W::rec_meter_ppass },
        // v1.5: the field-potential columns (double-gated — meter && fields).
        { "measure.fields", W::Card::PerLayer, &W::gate_meter_fields, &W::rec_meter_fields },
    };
    static const W::PhaseRecord REC_SYSTEMS_PAIRLIST[] = {
        { "collisions.systems_pairlist", W::Card::PerLayer, &W::gate_pairing, &W::rec_systems_pairlist },
    };
    static const W::PhaseRecord REC_EXCHANGE[] = {
        { "energy.exchange", W::Card::PerLayer, &W::gate_exchange_head, &W::rec_exchange },
    };
    static const W::PhaseRecord REC_MEASURE_BOND[] = {
        // Variant Г P3: the bond-world pair pass — double-gated (meter &&
        // bond), right after the bond block so the applied-force liq/packs
        // of THIS update are what gets booked.
        { "measure.bond", W::Card::PerLayer, &W::gate_meter_bond, &W::rec_meter_bond },
    };
    static const W::PhaseRecord REC_DECISION[] = {
        { "collisions.decision", W::Card::PerLayer, &W::gate_reactions, &W::rec_decision },
    };
    static const W::GroupDesc STAGE_GROUPS[] = {
        { REC_SYSTEMS_PREP, static_cast<int>(std::size(REC_SYSTEMS_PREP)), W::Sweep::RecordInner },   // th f, fp f, th b, fp b
        { REC_BASE_PAIRLIST, static_cast<int>(std::size(REC_BASE_PAIRLIST)), W::Sweep::LayerInner },
        { REC_SPARK, static_cast<int>(std::size(REC_SPARK)), W::Sweep::LayerInner },               // spark top-up (lists fresh, meter/exchange after)
        { REC_ENERGYMETER, static_cast<int>(std::size(REC_ENERGYMETER)), W::Sweep::RecordInner },    // zero, M, P, fields per layer
        // WallList (r-half of the splitter) BEFORE K0/K1 — the §4 final
        // chain slot: chemistry/exchange migrate onto it with the forces
        // package; today it is a bond-gated dormant product.
        { REC_WALL_LIST, static_cast<int>(std::size(REC_WALL_LIST)), W::Sweep::LayerInner },       // r-filter over the Verlet list
        { REC_SYSTEMS_PAIRLIST, static_cast<int>(std::size(REC_SYSTEMS_PAIRLIST)), W::Sweep::LayerInner },
        { REC_EXCHANGE, static_cast<int>(std::size(REC_EXCHANGE)), W::Sweep::LayerInner },
        // Bond block LAST before the decision (order (б), owner 2026-07-27):
        // resolve FIRST (events book the composition change at the OLD liq —
        // peer-read from the catalogs, the plane is not consulted), then the
        // liq bake = the latch (the S_i bond leg walks the fresh packs; the
        // latch sees e_int after X1/X2 and after the birth credits) with the
        // WCA filter and the ONE plane fill in its tail; K2 stays LAST (the
        // future bond-debt gate must see the post-mutation catalog).
        { REC_BOND_PREP, static_cast<int>(std::size(REC_BOND_PREP)), W::Sweep::LayerInner },       // resolve: dictionary -> events -> packs
        { REC_LIQ_BAKE, static_cast<int>(std::size(REC_LIQ_BAKE)), W::Sweep::LayerInner },        // the latch + WCA + plane fill
        { REC_MEASURE_BOND, static_cast<int>(std::size(REC_MEASURE_BOND)), W::Sweep::LayerInner },    // bond-world pair pass (blend)
        { REC_DECISION, static_cast<int>(std::size(REC_DECISION)), W::Sweep::LayerInner },
    };

    static const W::PhaseRecord REC_ZERO[] = {
        { "molecules.zero_accum", W::Card::PerLayer, &W::gate_always, &W::rec_zero_accum },
    };
    static const W::PhaseRecord REC_ACCUMULATE[] = {
        // Permutable set (the Accumulate group, §3: integer atomics commute
        // bit-exactly); the narrow-placement exchange is a debug member.
        { "lj.forces", W::Card::PerLayer, &W::gate_always, &W::rec_lj_forces },
        { "tools.force_hand", W::Card::PerLayer, &W::gate_hand, &W::rec_force_hand },
        { "fields.apply", W::Card::PerLayer, &W::gate_fields, &W::rec_fields_apply },
        { "energy.exchange_narrow", W::Card::PerLayer, &W::gate_exchange_narrow, &W::rec_exchange_narrow },
    };
    static const W::PhaseRecord REC_COUPLE[] = {
        { "mech.body_resolve", W::Card::Once, &W::gate_mech, &W::rec_body_resolve },
    };
    static const W::PhaseRecord REC_CONSUME[] = {
        { "molecules.integrate", W::Card::PerLayer, &W::gate_always, &W::rec_integrate },
    };
    // ROTATED LOOP (candidate (ж), owner 2026-08-05 — docs/loop_rotation_plan.md):
    // [Couple -> Consume -> Zero -> Accumulate] — the update ENDS with a force
    // pass over the FINAL x(t), so the boundary-resident accumulators are an
    // EXACT a(x(t)) — STATE now, not scratch (they persist: full copy_from
    // through sort/transfer/E3, whole-Domain paging/saves). Boundary consumers:
    // the X1/X2 sync frame (exact reconstruction — the stale-sync leak's cure),
    // the Tail tunnel weigh (a now CONSISTENT with the drifted positions it
    // hashes), and the next update's first Couple+Consume. The physical op
    // sequence ...C-I-Z-A... is unchanged — only the update cut moved; every
    // Integrate still consumes the a its preceding Couple mixed, every Couple
    // still mixes the latest Accumulate's output (across the boundary for
    // iteration 0 — same pairing, the boundary machinery between them only
    // permutes/carries the columns; reaction products/spawns re-stamp a=0 and
    // ride their intro-λ shield for the one boundary kick). The GUARD budget
    // covers the force pass at x10 exactly: MAX_TRANSLATION_PER_STEP =
    // GUARD/(10*2) is sized for 10 drifts (owner confirmation 2026-08-05 —
    // bond lists too). Fresh worlds: worldgen stamps a=0 — the first-ever kick
    // is a defined a=0 convention (no priming pass by design).
    static const W::GroupDesc LOOP_GROUPS[] = {
        { REC_COUPLE, static_cast<int>(std::size(REC_COUPLE)), W::Sweep::LayerInner },
        { REC_CONSUME, static_cast<int>(std::size(REC_CONSUME)), W::Sweep::LayerInner },     // integrate f, integrate b
        { REC_ZERO, static_cast<int>(std::size(REC_ZERO)), W::Sweep::LayerInner },        // zero f, zero b
        { REC_ACCUMULATE, static_cast<int>(std::size(REC_ACCUMULATE)), W::Sweep::RecordInner }, // per-layer force chain
    };

    static const W::PhaseRecord REC_TAIL_EXEC[] = {
        { "collisions.tail_executor", W::Card::PerLayer, &W::gate_reactions, &W::rec_tail_executor },
    };
    static const W::PhaseRecord REC_LAMBDA[] = {
        { "molecules.lambda_tick", W::Card::PerLayer, &W::gate_lambda, &W::rec_lambda_tick },
    };
    static const W::PhaseRecord REC_TUNNEL[] = {
        { "mech.tunnel", W::Card::Once, &W::gate_tunnels, &W::rec_tunnel },
    };
    static const W::PhaseRecord REC_ZONES[] = {
        // Feed / sink zones (docs/feed_sink_zones_plan.md): a writer of
        // molecules (births) + the sink removal list, gated on "a zone of
        // this layer is due" (false = zero launches). LAST in the Tail: after
        // the executors (E3 settled the slots) and the tunnel commit (its
        // arrivals are matter the clearance must see); the trailing prep
        // sorts the newborns in and consumes the removal list. Tail-only by
        // construction — absent from the pause.
        { "zones.evaluate", W::Card::PerLayer, &W::gate_zones, &W::rec_zones },
    };
    static const W::GroupDesc TAIL_GROUPS[] = {
        { REC_TAIL_EXEC, static_cast<int>(std::size(REC_TAIL_EXEC)), W::Sweep::LayerInner },
        { REC_LAMBDA, static_cast<int>(std::size(REC_LAMBDA)), W::Sweep::LayerInner },
        { REC_TUNNEL, static_cast<int>(std::size(REC_TUNNEL)), W::Sweep::LayerInner },
        { REC_ZONES, static_cast<int>(std::size(REC_ZONES)), W::Sweep::LayerInner },
    };

    static const W::PhaseRecord REC_TRAILING_PREP[] = {
        { "molecules.prep2", W::Card::PerLayer, &W::gate_always, &W::rec_trailing_prep },
    };
    static const W::PhaseRecord REC_TRAILING_REFRESH[] = {
        { "mech.registry_refresh.trailing", W::Card::Once, &W::gate_mech, &W::rec_trailing_refresh },
    };
    static const W::PhaseRecord REC_COLLECT[] = {
        // v2 telemetry stamp BEFORE the drain: a body that dies this update
        // still reports its last pose to the client that asks next update.
        { "mech.pose_stamp", W::Card::Once, &W::gate_mech, &W::rec_pose_stamp },
        { "mech.collect_dying", W::Card::Once, &W::gate_mech, &W::rec_collect_dying },
    };
    static const W::PhaseRecord REC_METER_FINALIZE[] = {
        // End-of-update measurement collection (owner 2026-07-15): sums the
        // per-domain meter sections (written at the Stage point; untouched by
        // the trailing prep — layer sums are invariant to slot reshuffles)
        // and pushes the W record. Lives HERE so future v2 flow deltas share
        // the same collection slot.
        { "measure.finalize", W::Card::PerLayer, &W::gate_energymeter, &W::rec_meter_finalize },
    };
    static const W::GroupDesc TRAILING_GROUPS[] = {
        { REC_TRAILING_PREP, static_cast<int>(std::size(REC_TRAILING_PREP)), W::Sweep::LayerInner },     // prep f, b (group-major)
        { REC_TRAILING_REFRESH, static_cast<int>(std::size(REC_TRAILING_REFRESH)), W::Sweep::LayerInner },  // MechRefresh (once)
        { REC_COLLECT, static_cast<int>(std::size(REC_COLLECT)), W::Sweep::LayerInner },
        { REC_METER_FINALIZE, static_cast<int>(std::size(REC_METER_FINALIZE)), W::Sweep::LayerInner },
    };

    // Group counts are DERIVED from the arrays (Ф′3, owner 2026-07-22) — the
    // hardcoded-count trap is dead by construction. Tombstone (the P3 ring
    // bug): a literal «9» here survived the measure.bond group's addition and
    // silently DROPPED the last Stage group (REC_DECISION) — reactions/mech/
    // tracked/energymeter went red while determinism stayed green (the plain
    // pipeline never needed K2). A count that cannot drift cannot drop groups.
    const W::TransitionDesc W::RING_BEGIN[] = {
        { "Settle", WorldState::Settled, WorldState::Settled,
          SETTLE_GROUPS, static_cast<int>(std::size(SETTLE_GROUPS)), false },
        { "Prepare", WorldState::Settled, WorldState::Prepared,
          PREPARE_GROUPS, static_cast<int>(std::size(PREPARE_GROUPS)), false },
    };
    const int W::RING_BEGIN_COUNT = static_cast<int>(std::size(W::RING_BEGIN));

    // Step 1 of docs/snapshot_staged_plan.md: the completion is two tables —
    // stage_update runs RING_STAGE, finish_update runs RING_FINISH (the
    // drive may gather a snapshot on Staged between them).
    const W::TransitionDesc W::RING_STAGE[] = {
        { "Stage", WorldState::Prepared, WorldState::Staged,
          STAGE_GROUPS, static_cast<int>(std::size(STAGE_GROUPS)), false },
    };
    const int W::RING_STAGE_COUNT = static_cast<int>(std::size(W::RING_STAGE));

    const W::TransitionDesc W::RING_FINISH[] = {
        { "Loop", WorldState::Staged, WorldState::Drifted,
          LOOP_GROUPS, static_cast<int>(std::size(LOOP_GROUPS)), true },
        { "Tail", WorldState::Drifted, WorldState::Mutated,
          TAIL_GROUPS, static_cast<int>(std::size(TAIL_GROUPS)), false },
        { "TrailingSettle", WorldState::Mutated, WorldState::Settled,
          TRAILING_GROUPS, static_cast<int>(std::size(TRAILING_GROUPS)), false },
    };
    const int W::RING_FINISH_COUNT = static_cast<int>(std::size(W::RING_FINISH));

    // ---- StageView: the pause table (docs/snapshot_staged_plan.md §1.3) ----
    // STAGE_GROUPS with every writer of PERSISTENT state struck out — kept in
    // the live group order. OUT: tools.thermostat (velocities),
    // mech.spark (e_buf + the meter flow — docs/spark_plug_plan.md §3),
    // energy.exchange (velocities + e_buf), the measurement group and
    // measure.bond (ledger producers — a pause emits no record), bond.liq_bake
    // (liq + the e_int booking; replaced by its read-only distributor), and
    // the catalog mutations of bond.prepare (prune / cut / formation — the
    // view data set turns them off). IN: every pure builder (workspace only):
    // fields.prep, the Verlet build, WallList, K0/K1, the resolve's
    // dictionary + packs, the liq distributor + WCA, K2 (reads bit A, writes
    // verdicts the never-run Tail would consume). A writer added to the live
    // Stage does NOT appear here unless listed explicitly — the structural
    // half of the pause invariant.
    static const W::PhaseRecord REC_VIEW_SYSTEMS_PREP[] = {
        { "fields.prep", W::Card::PerLayer, &W::gate_fields, &W::rec_fields_prep },
    };
    static const W::PhaseRecord REC_VIEW_BOND_PREP[] = {
        { "bond.prepare.view", W::Card::PerLayer, &W::gate_bond, &W::rec_bond_prepare_view },
    };
    static const W::PhaseRecord REC_VIEW_LIQ[] = {
        { "bond.liq_distribute.view", W::Card::PerLayer, &W::gate_bond, &W::rec_liq_distribute_view },
    };
    static const W::GroupDesc VIEW_GROUPS[] = {
        { REC_VIEW_SYSTEMS_PREP, static_cast<int>(std::size(REC_VIEW_SYSTEMS_PREP)), W::Sweep::RecordInner },
        { REC_BASE_PAIRLIST, static_cast<int>(std::size(REC_BASE_PAIRLIST)), W::Sweep::LayerInner },
        { REC_WALL_LIST, static_cast<int>(std::size(REC_WALL_LIST)), W::Sweep::LayerInner },
        { REC_SYSTEMS_PAIRLIST, static_cast<int>(std::size(REC_SYSTEMS_PAIRLIST)), W::Sweep::LayerInner },
        { REC_VIEW_BOND_PREP, static_cast<int>(std::size(REC_VIEW_BOND_PREP)), W::Sweep::LayerInner },
        { REC_VIEW_LIQ, static_cast<int>(std::size(REC_VIEW_LIQ)), W::Sweep::LayerInner },
        { REC_DECISION, static_cast<int>(std::size(REC_DECISION)), W::Sweep::LayerInner },
    };

    const W::TransitionDesc W::RING_VIEW[] = {
        { "StageView", WorldState::Prepared, WorldState::Viewable,
          VIEW_GROUPS, static_cast<int>(std::size(VIEW_GROUPS)), false },
    };
    const int W::RING_VIEW_COUNT = static_cast<int>(std::size(W::RING_VIEW));

    // ---- driver -------------------------------------------------------------
    void WorldSimulationManager::run_record(const PhaseRecord& rec, UpdateContext& ctx)
    {
        if (!(this->*rec.gate)(ctx, 0)) return;
        ++m_launch_count;
        (this->*rec.launch)(ctx, 0);
    }

    void WorldSimulationManager::run_transition(const TransitionDesc& t, UpdateContext& ctx)
    {
        // Requires/Guarantees: the automaton of part A, executable. (Settle
        // accepts Raw too — between-update spawns/load/page-in; Raw is not a
        // tracked enum value, the boundary is always Settled by construction.)
        assert(m_world_state == t.requires_state);
        const int repeats = t.repeat_narrow
            ? core::config::base::NARROW_PHASE_ITERATIONS : 1;
        for (int rep = 0; rep < repeats; ++rep) {
            m_loop_iteration = rep;
            for (int g = 0; g < t.group_count; ++g) {
                const GroupDesc& group = t.groups[g];
                if (group.sweep == Sweep::RecordInner) {
                    // for layer { for record } — the per-layer chain sweep.
                    for (int L = 0; L < m_wiring.layer_count; ++L) {
                        for (int r = 0; r < group.count; ++r) {
                            const PhaseRecord& rec = group.records[r];
                            if (rec.card == Card::Once && L > 0) continue;
                            if (!(this->*rec.gate)(ctx, L)) continue;
                            ++m_launch_count;
                            (this->*rec.launch)(ctx, L);
                        }
                    }
                } else {
                    // for record { for layer } — the group-major sweep.
                    for (int r = 0; r < group.count; ++r) {
                        const PhaseRecord& rec = group.records[r];
                        if (rec.card == Card::Once) {
                            run_record(rec, ctx);
                            continue;
                        }
                        for (int L = 0; L < m_wiring.layer_count; ++L) {
                            if (!(this->*rec.gate)(ctx, L)) continue;
                            ++m_launch_count;
                            (this->*rec.launch)(ctx, L);
                        }
                    }
                }
            }
        }
        m_world_state = t.guarantees_state;
    }

    // The begin-part context: mech wiring copy only — NO counter advances
    // (the draw-salt/update-index counters belong to the completion's
    // make_context; a paused refresh must not consume them). The mech
    // update_index is STAMPED with the counter's current value (unadvanced):
    // the Settle refresh materializes bit A as a pure function of
    // (update_index, layer) — the E4 parity — and must agree with the
    // completion of the SAME update (which stamps the same value and then
    // advances). A begin-context of zero here silently pinned the parity to
    // "front always eligible" (caught at step 8's stop-and-review).
    // A paused refresh (BeginKind::Refresh) is NOT the begin of any update:
    // it re-stamps the LAST completion's index, so its Settle re-materializes
    // exactly the bit A the trailing refresh already wrote — the pause writes
    // nothing new (pauseinv). The next real begin still stamps the counter.
    WorldSimulationManager::UpdateContext WorldSimulationManager::make_begin_context(
        const BeginKind kind)
    {
        UpdateContext ctx{};
        ctx.mech_on = m_wiring.mech != nullptr && m_mech_content;
        if (ctx.mech_on) {
            ctx.mech = *m_wiring.mech;
            ctx.mech.update_index = (kind == BeginKind::Refresh)
                ? m_mech_last_stamp        // re-stamp the settled boundary
                : m_mech_update_index;     // stamp, no advance
        }
        return ctx;
    }

    WorldSimulationManager::UpdateContext WorldSimulationManager::make_context(
        const UpdateActivity& activity)
    {
        UpdateContext ctx{};
        ctx.activity = activity;
        ctx.mech_on = m_wiring.mech != nullptr && m_mech_content;
        if (ctx.mech_on) {
            ctx.mech = *m_wiring.mech;
            m_mech_last_stamp = m_mech_update_index;
            ctx.mech.update_index = m_mech_update_index++;
        }
        if (m_wiring.reactions != nullptr && activity.reactions) {
            ctx.reactions = *m_wiring.reactions;
            ctx.reactions.active = true;
            ctx.reactions.update_index = m_reactions_update_index++;
            ctx.reactions.thermal_threshold_scale = debug_flags
                ::thermal_fission_threshold_scale.load(std::memory_order_relaxed);
            ctx.reactions.thermal_prefactor = debug_flags
                ::thermal_fission_prefactor.load(std::memory_order_relaxed);
            ctx.reactions_on = true;
        }
        // β = 0 ⇒ the exchange is DORMANT (owner 2026-08-05, the honest-zero
        // probe): X1/X2 never launch — a false gate = ZERO launches, and with
        // reactions off pairing_on drops too (K0/K1 notes have no consumer).
        // The influence is exactly zero, not epsilon.
        if (m_wiring.exchange_present && m_wiring.exchange_beta > 0.0f) {
            ctx.exchange.beta = m_wiring.exchange_beta;
            ctx.exchange.sync_frame = debug_flags::exchange_sync_frame
                .load(std::memory_order_relaxed) ? 1 : 0;
            ctx.exchange.narrow_placement = debug_flags::exchange_narrow_placement
                .load(std::memory_order_relaxed) ? 1 : 0;
            ctx.exchange_on = true;
        }
        for (int L = 0; L < m_wiring.layer_count; ++L) {
            ctx.fields_on[L] = m_wiring.fields[L] != nullptr
                && (m_wiring.fields[L]->gravity.active
                    || m_wiring.fields[L]->coulomb.active);
        }
        ctx.pairing_on = ctx.reactions_on || ctx.exchange_on;
        if (m_wiring.energymeter != nullptr
            && (activity.energymeter[0] || activity.energymeter[1])) {
            ctx.energymeter = *m_wiring.energymeter;
            for (int L = 0; L < m_wiring.layer_count; ++L) {
                ctx.energymeter_on[L] = activity.energymeter[L];
            }
        }
        return ctx;
    }

    // The StageView context: the make_context composition MINUS the activity
    // and the counter advances. Every gate is a wiring fact:
    //  - reactions: the runtime block exists iff the catalog is non-empty
    //    (ReactionsController::runtime() — init-fixed), which is exactly
    //    activity.reactions; update_index is STAMPED unadvanced (the verdicts
    //    feed a Tail that never runs on a pause — no salt is consumed);
    //  - exchange: wired with beta > 0 enables only the K0/K1 PAIRING here —
    //    X1/X2 themselves are not in the view table (exchange_on stays false);
    //  - fields: the same wiring-active test as make_context;
    //  - mech / thermostat / hand / tunnels / energymeter: none of their
    //    records is in the view table — left off.
    WorldSimulationManager::UpdateContext WorldSimulationManager::make_view_context()
    {
        UpdateContext ctx{};
        if (m_wiring.reactions != nullptr) {
            ctx.reactions = *m_wiring.reactions;
            ctx.reactions.active = true;
            ctx.reactions.update_index = m_reactions_update_index;   // stamp, no advance
            ctx.reactions.thermal_threshold_scale = debug_flags
                ::thermal_fission_threshold_scale.load(std::memory_order_relaxed);
            ctx.reactions.thermal_prefactor = debug_flags
                ::thermal_fission_prefactor.load(std::memory_order_relaxed);
            ctx.reactions_on = true;
        }
        const bool exchange_wired = m_wiring.exchange_present && m_wiring.exchange_beta > 0.0f;
        for (int L = 0; L < m_wiring.layer_count; ++L) {
            ctx.fields_on[L] = m_wiring.fields[L] != nullptr
                && (m_wiring.fields[L]->gravity.active
                    || m_wiring.fields[L]->coulomb.active);
        }
        ctx.pairing_on = ctx.reactions_on || exchange_wired;
        return ctx;
    }

    KernelDataSet WorldSimulationManager::make_view_data_set(const int layer) const
    {
        KernelDataSet set = m_data_set[layer];
        set.bond_cut = 0;              // no cut, no mutual prune
        set.bond_formation = 0;        // no appends
        set.bond_zone_count = 0;       // no forced formation (zones burn per real update)
        set.bond_zone_entries = nullptr;
        return set;
    }

    void WorldSimulationManager::debug_run_fields_prep(
        const fields::FieldsTickInput& fields_input,
        data_set::DomainAccessor front_accessor,
        data_set::DomainWorkspaceAccessor front_workspace,
        igw::DomainNeighbors* neighbors,
        igw::DomainOffsets** offsets,
        int domains_count)
    {
        if (front_accessor.domains == nullptr || front_workspace.m_base == nullptr ||
            neighbors == nullptr || offsets == nullptr || domains_count <= 0) {
            return;
        }
        auto gpu_log_desc = gpu_log_session->get_descriptor(iteration_count);
        KernelDataSet front_data_set{
            .domain_accessor = front_accessor,
            .workspaces = front_workspace,
            .domains_neighbors = neighbors,
            .lookup_tables = *lookup_tables,
            .gpu_log = gpu_log_desc,
            .open_boundary = m_open_boundary ? 1 : 0
        };
        fields::FieldsPreparationPhase::execute(fields_input, front_data_set,
            offsets, domains_count, m_sim_stream);
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));
    }

    void WorldSimulationManager::debug_build_palette(
        data_set::DomainAccessor front_accessor,
        data_set::DomainWorkspaceAccessor front_workspace,
        igw::DomainNeighbors* neighbors,
        int domains_count)
    {
        if (front_accessor.domains == nullptr || front_workspace.m_base == nullptr ||
            neighbors == nullptr || domains_count <= 0) {
            return;
        }
        auto gpu_log_desc = gpu_log_session->get_descriptor(iteration_count);
        KernelDataSet front_data_set{
            .domain_accessor = front_accessor,
            .workspaces = front_workspace,
            .domains_neighbors = neighbors,
            .lookup_tables = *lookup_tables,
            .gpu_log = gpu_log_desc,
            .open_boundary = m_open_boundary ? 1 : 0,
            .bond_cut = 0,
            .bond_formation = 0
        };
        // The trailing prep left the mol refs fresh and the palette stale (one
        // build per update); the dump needs the palette index-aligned with
        // the current arrays. Workspace-only, Domain bytes untouched.
        launch<molecules::preparation::palette::BuildTypePaletteOperation>(
            front_data_set, domains_count, m_sim_stream);
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));
    }

    void WorldSimulationManager::debug_resolve_bonds(
        data_set::DomainAccessor front_accessor,
        data_set::DomainWorkspaceAccessor front_workspace,
        igw::DomainNeighbors* neighbors,
        int domains_count)
    {
        if (front_accessor.domains == nullptr || front_workspace.m_base == nullptr ||
            neighbors == nullptr || domains_count <= 0 ||
            front_workspace.m_bond_off == 0) {
            return;
        }
        auto gpu_log_desc = gpu_log_session->get_descriptor(iteration_count);
        KernelDataSet front_data_set{
            .domain_accessor = front_accessor,
            .workspaces = front_workspace,
            .domains_neighbors = neighbors,
            .lookup_tables = *lookup_tables,
            .gpu_log = gpu_log_desc,
            .open_boundary = m_open_boundary ? 1 : 0,
            .bond_cut = 0,        // a DUMP must never mutate the catalog (§B2)
            .bond_formation = 0   // ...nor append to it (§C4)
        };
        // The FULL canonical prep chain, not just LJ prep: a freshly paged-in
        // domain that has not been through a Settle yet carries a STALE H2
        // window in its workspace (ghost molecule indices — hard-caught by the
        // bondstorage G gate after the paging round-trip). Molecules prep on
        // already-canonical content is the identity permutation (D1: the
        // layout is a pure function of the state bits), so Domain bytes are
        // unchanged; the consolidation rides it like in the ring (the catalog
        // follows every sort). The debug_prepare_lj precedent.
        molecules::PreparationPhase::execute(front_data_set, domains_count, m_sim_stream);
        bond::BondConsolidationPhase::execute(front_data_set, domains_count, m_sim_stream);
        lj::PreparationPhase::execute(front_data_set, domains_count, m_sim_stream);
        // LBNP v2 (dynamics plan §A7, Q&A В10): the canonical HALF-STAGE —
        // the Verlet build feeds the WallList, the liq bake feeds the WCA
        // filter inside the resolve phase. Same idempotency argument as
        // above: workspace-only writes, Domain bytes untouched.
        lj::BasePairListBuildPhase::execute(front_data_set, domains_count, m_sim_stream);
        bond::BondWallListPhase::execute(front_data_set, domains_count, m_sim_stream);
        // The DEBUG chain runs the DISTRIBUTOR ONLY — the full bake WRITES
        // liq and BOOKS e_int (the latch), and a dump must never mutate
        // state (the same discipline as the forced bond_cut/bond_formation
        // zeros above). The persistent value is canonical from the live
        // update; distribution is idempotent and read-only on the Domain.
        // The WCA filter follows resolve here like it follows the bake in
        // the live chain — same plane, same packs, same membership.
        bond::BondLiqDistributePhase::execute(front_data_set, domains_count, m_sim_stream);
        bond::BondPreparationPhase::execute(front_data_set, domains_count, m_sim_stream);
        bond::BondWcaListPhase::execute(front_data_set, domains_count, m_sim_stream);
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));
    }

    void WorldSimulationManager::debug_prepare_lj(
        data_set::DomainAccessor front_accessor,
        data_set::DomainWorkspaceAccessor front_workspace,
        igw::DomainNeighbors* neighbors,
        int domains_count)
    {
        if (front_accessor.domains == nullptr || front_workspace.m_base == nullptr ||
            neighbors == nullptr || domains_count <= 0) {
            return;
        }
        auto gpu_log_desc = gpu_log_session->get_descriptor(iteration_count);
        KernelDataSet front_data_set{
            .domain_accessor = front_accessor,
            .workspaces = front_workspace,
            .domains_neighbors = neighbors,
            .lookup_tables = *lookup_tables,
            .gpu_log = gpu_log_desc,
            .open_boundary = m_open_boundary ? 1 : 0
        };
        // Run molecule + LJ preparation ONCE. This freezes molecule indexing
        // (the chunk-sort assigns mol_local_idx via atomics -> a fresh prep would
        // reshuffle indices, making per-index A/B comparison meaningless) and the
        // BasePairLists. Subsequent debug_run_lj_and_dump calls reuse this exact state,
        // mirroring production (lj prep once -> lj integration N times in the loop).
        molecules::PreparationPhase::execute(front_data_set, domains_count);
        lj::PreparationPhase::execute(front_data_set, domains_count);
        lj::BasePairListBuildPhase::execute(front_data_set, domains_count);
        CHECK_CUDA_ERROR(cudaDeviceSynchronize());
    }

    bool WorldSimulationManager::debug_run_lj_and_dump(
        data_set::DomainAccessor front_accessor,
        data_set::DomainWorkspaceAccessor front_workspace,
        igw::DomainNeighbors* neighbors,
        int domains_count,
        const char* path)
    {
        if (front_accessor.domains == nullptr || front_workspace.m_base == nullptr ||
            neighbors == nullptr || domains_count <= 0 || path == nullptr) {
            return false;
        }

        auto gpu_log_desc = gpu_log_session->get_descriptor(iteration_count);
        KernelDataSet front_data_set{
            .domain_accessor = front_accessor,
            .workspaces = front_workspace,
            .domains_neighbors = neighbors,
            .lookup_tables = *lookup_tables,
            .gpu_log = gpu_log_desc,
            .open_boundary = m_open_boundary ? 1 : 0
        };

        // Reuse the prep from debug_prepare_lj: just zero accel and run ONE LJ pass.
        // lj::ForcesPhase = the fused LJInteraction (window positions recomputed
        // into shared from unchanged molecule positions -- bit-identical to the
        // prep-written array). No molecule prep here -> indexing identical across
        // variants. No integrator -> positions frozen, so back-to-back calls see
        // identical input.
        debugZeroAccelKernel<<<domains_count, 256>>>(front_accessor.domains, domains_count);
        lj::ForcesPhase::execute(front_data_set, domains_count);
        CHECK_CUDA_ERROR(cudaDeviceSynchronize());

        // ---- read per-molecule accelerations to host and write the dump ----
        std::vector<void*> hdomains(domains_count);
        cudaMemcpy(hdomains.data(), front_accessor.domains,
                   sizeof(void*) * domains_count, cudaMemcpyDeviceToHost);

        std::ofstream f(path, std::ios::binary);
        if (!f) {
            return false;
        }
        const int32_t magic = 0x4341434C;   // "LCAC"
        const int32_t version = 1;
        const int32_t dc = domains_count;
        f.write(reinterpret_cast<const char*>(&magic), 4);
        f.write(reinterpret_cast<const char*>(&version), 4);
        f.write(reinterpret_cast<const char*>(&dc), 4);

        const uint32_t max_count = static_cast<uint32_t>(DomOps::Cfg::MOLECULES_LIMIT);
        std::vector<data_set::accel_accum_t> qx, qy, qang;
        std::vector<float> ax, ay, ang;
        for (int d = 0; d < domains_count; ++d) {
            data_set::Domain* dptr = static_cast<data_set::Domain*>(hdomains[d]);
            uint32_t count = 0;
            if (dptr != nullptr) {
                cudaMemcpy(&count, &dptr->molecules_count, sizeof(uint32_t), cudaMemcpyDeviceToHost);
                if (count > max_count) count = max_count;
            }
            f.write(reinterpret_cast<const char*>(&count), 4);
            if (dptr == nullptr || count == 0) continue;

            // D2: the accumulators are int32 fixed point — decode to float on
            // the host so the dump format and `cmp` stay unchanged (decoded
            // floats are exact images of the ints; the scale is a power of 2).
            qx.resize(count); qy.resize(count); qang.resize(count);
            ax.resize(count); ay.resize(count); ang.resize(count);
            cudaMemcpy(qx.data(),   dptr->molecules.acceleration_x,       sizeof(data_set::accel_accum_t) * count, cudaMemcpyDeviceToHost);
            cudaMemcpy(qy.data(),   dptr->molecules.acceleration_y,       sizeof(data_set::accel_accum_t) * count, cudaMemcpyDeviceToHost);
            cudaMemcpy(qang.data(), dptr->molecules.angular_acceleration, sizeof(data_set::accel_accum_t) * count, cudaMemcpyDeviceToHost);
            for (uint32_t i = 0; i < count; ++i) {
                ax[i]  = static_cast<float>(qx[i])   * core::config::physics::ACCEL_FIXED_INV_SCALE;
                ay[i]  = static_cast<float>(qy[i])   * core::config::physics::ACCEL_FIXED_INV_SCALE;
                ang[i] = static_cast<float>(qang[i]) * core::config::physics::ANG_ACCEL_FIXED_INV_SCALE;
            }
            f.write(reinterpret_cast<const char*>(ax.data()),  sizeof(float) * count);
            f.write(reinterpret_cast<const char*>(ay.data()),  sizeof(float) * count);
            f.write(reinterpret_cast<const char*>(ang.data()), sizeof(float) * count);
        }
        f.close();
        return true;
    }

}
