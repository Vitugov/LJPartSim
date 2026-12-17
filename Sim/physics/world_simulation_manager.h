#pragma once

#include "physics/physics_aliases.h"
#include "physics/kernel_data_set.h"
#include "physics/update_activity.h"
#include "physics/tools/tools_state.h"
#include "physics/fields/fields_state.h"
#include "physics/reactions/reactions_state.h"
#include "physics/energy/exchange_state.h"
#include "physics/mech/mech_state.h"
#include "physics/zones/zones_state.h"
#include "physics/measurement/energymeter_state.h"
#include "physics/tracking/tracked_table.h"
#include "domains/content/content_removals.h"   // S3: pending-rect runtime
#include "core/log/gpu_log_session.h"
#include "core/domain_offset.h"


namespace particle_craft::physics_engine
{
    // 4A step 6 (TZ §2.5): the stable-wiring block, passed ONCE via
    // WorldSimulationManager::wire(). Per-system runtime blocks are OPTIONAL:
    // a block passed => the system exists => its entries are materialized;
    // absent => neither wiring nor entries (presence IS the wiring — no
    // boolean list). The pointed-to PODs are controller-owned and mutated
    // ONLY at event points (command drain / rebuild hook) on the owner
    // thread; WSM reads them at launch on the same thread.
    struct SystemsWiring {
        // Stable layer views (igw fixed-capacity allocations: an overflowing
        // rebuild returns −1 and is NOT applied — verified).
        data_set::DomainAccessor accessor[2];
        data_set::DomainWorkspaceAccessor workspace[2];
        igw::DomainNeighbors* neighbors = nullptr;
        igw::DomainOffsets** offsets = nullptr;
        int layer_count = 1;
        // Tools (F5): per-layer runtime blocks (gates + stable buffers).
        const tools::ThermostatTickInput* tools[2] = { nullptr, nullptr };
        // Fields (F11/F12): per-layer planes; type-1 system (present =>
        // works every update; the POD's active flags are event-updated).
        const fields::FieldsTickInput* fields[2] = { nullptr, nullptr };
        // Reactions (F13): catalog tables (event-updated on SetReactions).
        const reactions::ReactionsTickInput* reactions = nullptr;
        // Mech (two-layer only): registry/tunnel device arrays + counts.
        const mech::MechTickInput* mech = nullptr;
        // Energymeter (observer): channel pointers + fingerprint context.
        // Launches are gated by the drive-owned activity bits, never by the
        // POD contents.
        const measurement::EnergymeterTickInput* energymeter = nullptr;
        // Energy exchange (E2): present iff enabled at init; the launch POD
        // is composed at the launch site (knobs here + debug_flags reads).
        bool  exchange_present = false;
        float exchange_beta = 0.0f;
        // Bond formation (BondSettings.formation, init-time — dynamics plan
        // §C1): threaded into every KernelDataSet like open_boundary.
        // (bond_rupture / bond_thermal / bond_thermal_presample died with
        // schema Б′: the 2.5σ cut is the only reaper and is always on — its
        // dump-hygiene switch KernelDataSet::bond_cut is set at the launch
        // site, not plumbed from settings.)
        int bond_formation = 0;
        // Content removals (solid authoring S3, the unified death channel):
        // the editor's pending-rect runtime. MUTABLE — the Settle hook zeroes
        // pending[layer] after consuming (drain and update share the owner
        // thread). nullptr / pending == 0 => ZERO launches.
        domains_management::content::ContentRemovalsRuntime* content_removals = nullptr;
        // BondZones (solid authoring S4): the tools controller's event-updated
        // forced-formation zone lists; stamped into the KernelDataSet per
        // update. nullptr / count == 0 => nothing is forced.
        const bond::BondZonesTickInput* bond_zones = nullptr;
        // Feed / sink zones (docs/feed_sink_zones_plan.md): the zone
        // controller's runtime block (device registry + evaluation buffers +
        // the clock). Launches are gated by the drive-owned activity bits.
        const zones::ZonesTickInput* zone_runtime = nullptr;
    };

    // Physics simulation manager - manages the physics update
    class WorldSimulationManager {
    private:
        int iteration_count;

        std::shared_ptr<const data_set::LookupTables> lookup_tables;
        std::shared_ptr<core::log::GpuLogSession> gpu_log_session;

        // The dedicated sim stream (created by SimulationInitializer in D1a; owned by
        // MainController in D1b). All step phases launch on it. Non-owning handle.
        cudaStream_t m_sim_stream;

        // Open-boundary mode (generalSettings.openBoundary, fixed at init):
        // threaded into every KernelDataSet and the raw-launch tool phases —
        // the frozen skin dissolves and boundary leavers vanish.
        bool m_open_boundary;

        // Tracked table (docs/tracked_molecules_design.md §3): per-layer entry
        // arrays + prep-epoch counter + the host id pool. The scatter maintains
        // the entries (KernelDataSet.tracked_entries/tracked_epoch, bumped via
        // begin_prep before EVERY molecules prep launch); mech reads addresses
        // and drives the pool policy.
        tracking::TrackedTable m_tracked_table;

        // ---- 4A step 6: stable wiring + bracket state (see the public block) ----
        SystemsWiring m_wiring{};
        // Per-layer latched KernelDataSet instances (wire()): only .gpu_log
        // and .tracked_epoch mutate per update — the six literal assemblies
        // are dead.
        KernelDataSet m_data_set[2]{};
        bool m_wired = false;
        bool m_mech_content = false;      // drive-latched (§2.5 v3.1)
        int  m_domains_count = 0;         // latched by begin_update for the update
        // Reactions update-index (WSM-internal, like tracked_epoch): advances
        // exactly when the reactions legs launch — preserves the old
        // controller-side counter sequence bit-exactly.
        uint32_t m_reactions_update_index = 0;
        // Mech draw-salt counter (WSM-internal): advances once per update
        // when the mech system is live (same condition the old controller
        // tick was issued under).
        uint32_t m_mech_update_index = 0;
        // The index the LAST completion stamped (its trailing RegistryRefresh
        // materialized bit A from it). A paused refresh re-stamps THIS value,
        // not the unadvanced counter: the counter is already the NEXT update's
        // index, and stamping it made the pause pre-write the next Settle's
        // bit-A parity — a persistent-state write (pauseinv step 0, 2026-10-22).
        // Before the first mech completion it equals the counter (0): the
        // first real Settle stamps the same value.
        uint32_t m_mech_last_stamp = 0;

    public:
        // Which half-bracket entry runs the Settle: a real update (stamps the
        // upcoming update's mech index) or a paused refresh (re-stamps the last
        // completed one — the pause writes nothing new).
        enum class BeginKind { Update, Refresh };
        // ---- 4A step 7: the executable six-transition ring (TZ §2.2/§2.8) ----
        // PUBLIC: the ring tables live at namespace scope in the .cu (static
        // storage referencing these types + the record/gate members) — the
        // executable constitution IS the class's public shape.
        // The world-state automaton of the constitution part A, tracked and
        // ASSERTED by the driver: Requires/Guarantees per transition.
        // Viewable (docs/snapshot_staged_plan.md step 3): Prepared + every
        // PURE Stage builder ran (StageView), no writer of persistent state
        // ran — the paused refresh's snapshot state. Not Staged: the Loop
        // requires Staged, so a loop can never start from it.
        enum class WorldState { Settled, Prepared, Staged, Drifted, Mutated, Viewable };

        // Per-update launch context: the activity copy + the launch PODs
        // composed once per stage_update (wiring copies + WSM counters +
        // debug_flags reads) + derived gates.
        struct UpdateContext {
            UpdateActivity activity{};
            reactions::ReactionsTickInput reactions{};
            bool reactions_on = false;
            energy::ExchangeTickInput exchange{};
            bool exchange_on = false;
            mech::MechTickInput mech{};
            bool mech_on = false;       // wiring present AND the content latch
            bool fields_on[2] = { false, false };
            bool pairing_on = false;    // reactions_on || exchange_on
            measurement::EnergymeterTickInput energymeter{};
            bool energymeter_on[2] = { false, false };
        };

        // A phase record: {gate, launch, cardinality} — a permutable member
        // of a group. Gates read the context (or a WSM latch); order edges
        // exist ONLY between groups (two records with an edge cannot share a
        // group — TZ §2.8).
        enum class Card { Once, PerLayer };
        // Group layer sweep (both are legal linearizations of a permutable
        // group over independent layers — the sweep only picks one):
        //   RecordInner: for layer { for record }  (a per-layer chain)
        //   LayerInner:  for record { for layer }  (the group-major target)
        enum class Sweep { RecordInner, LayerInner };
        struct PhaseRecord {
            const char* name;
            Card card;
            bool (WorldSimulationManager::*gate)(const UpdateContext&, int layer) const;
            void (WorldSimulationManager::*launch)(const UpdateContext&, int layer);
        };
        struct GroupDesc {
            const PhaseRecord* records;
            int count;
            Sweep sweep;
        };
        struct TransitionDesc {
            const char* name;
            WorldState requires_state;
            WorldState guarantees_state;
            const GroupDesc* groups;
            int group_count;
            bool repeat_narrow;   // Loop: run the groups ×NARROW_PHASE_ITERATIONS
        };

        // The ring tables (static storage, defined in the .cu).
        static const TransitionDesc RING_BEGIN[];    // Settle, Prepare
        static const TransitionDesc RING_STAGE[];    // Stage
        static const TransitionDesc RING_FINISH[];   // Loop, Tail, TrailingSettle
        static const TransitionDesc RING_VIEW[];     // StageView (the pause table)
        static const int RING_BEGIN_COUNT;
        static const int RING_STAGE_COUNT;
        static const int RING_FINISH_COUNT;
        static const int RING_VIEW_COUNT;

        // Driver: execute one transition's groups for the current context.
        void run_transition(const TransitionDesc& t, UpdateContext& ctx);
        void run_record(const PhaseRecord& rec, UpdateContext& ctx);

        // Compose the per-update launch context (activity + local PODs; the
        // draw-salt/update-index counters advance HERE — once per completion).
        UpdateContext make_context(const UpdateActivity& activity);
        // The begin-part context: mech wiring copy only, NO counter advances
        // (a paused refresh must not consume salts).
        UpdateContext make_begin_context(BeginKind kind);

        // The StageView context (the pause table): NO activity, NO counter
        // advances — gates from WIRING presence only (fields active, the
        // reactions runtime present = catalog non-empty, exchange wired with
        // beta > 0 for the K0/K1 pairing); counters STAMPED unadvanced.
        UpdateContext make_view_context();
        // The bond records' data set on the pause: a copy of m_data_set[L]
        // with the three catalog mutations OFF (bond_cut, bond_formation,
        // bond zones) — the ONE place the view guarantee is a value, not
        // structure (the fused resolve is a single kernel; the
        // debug_resolve_bonds precedent).
        KernelDataSet make_view_data_set(int layer) const;

        // The completion context, built ONCE by stage_update (make_context
        // advances the counters there) and consumed by the paired
        // finish_update — the two halves of one update share it.
        UpdateContext m_completion_ctx{};
        bool m_stage_open = false;   // stage_update ran, finish_update pending

        WorldState m_world_state = WorldState::Settled;
        int m_loop_iteration = 0;      // narrow-loop index (record gates read it)
        // Debug sanity (step-7 gate): launches counted per update when > 0 —
        // the "launch count per update did not change" check.
        int m_launch_count = 0;

        // ---- record gates (pure context reads; a false gate = ZERO launches,
        //      the launch-count sanity counts only fired records) ----
        bool gate_always(const UpdateContext&, int) const { return true; }
        bool gate_mech(const UpdateContext& c, int) const { return c.mech_on; }
        bool gate_tunnels(const UpdateContext& c, int) const { return c.mech_on && c.activity.tunnels; }
        // Spark (docs/spark_plug_plan.md §3): >= 1 live body with a spark on.
        bool gate_spark(const UpdateContext& c, int) const { return c.mech_on && c.activity.spark; }
        // Feed / sink zones: this update evaluates a zone of this layer.
        bool gate_zones(const UpdateContext& c, int layer) const {
            return m_wiring.zone_runtime != nullptr
                && (c.activity.zones_feed[layer] || c.activity.zones_sink[layer]);
        }
        bool gate_reactions(const UpdateContext& c, int) const { return c.reactions_on; }
        bool gate_exchange_head(const UpdateContext& c, int) const {
            return c.exchange_on && c.exchange.narrow_placement == 0;
        }
        bool gate_exchange_narrow(const UpdateContext& c, int) const {
            return c.exchange_on && c.exchange.narrow_placement != 0
                && m_loop_iteration == 0 && m_wiring.layer_count == 1;
        }
        bool gate_pairing(const UpdateContext& c, int) const { return c.pairing_on; }
        // Bond resolve: wiring presence (type-1) — the accessor's bond offset
        // IS the world's bond mode, false = ZERO launches (bit-exact dormancy).
        bool gate_bond(const UpdateContext&, int layer) const {
            return m_data_set[layer].workspaces.m_bond_off != 0;
        }
        bool gate_lambda(const UpdateContext&, int) const;   // reads the ramp latch
        bool gate_thermostat(const UpdateContext& c, int layer) const {
            return c.activity.thermostat[layer] && m_wiring.tools[layer] != nullptr;
        }
        bool gate_hand(const UpdateContext& c, int layer) const {
            return c.activity.hand[layer] && m_wiring.tools[layer] != nullptr;
        }
        bool gate_fields(const UpdateContext& c, int layer) const {
            return c.fields_on[layer];
        }
        bool gate_energymeter(const UpdateContext& c, int layer) const {
            return c.energymeter_on[layer];
        }
        // Variant Г P3: in BOND worlds the pair-potential measurement moves
        // to a record AFTER the bond block (this update's liq plane + packs
        // are born after X1/X2 — the Verlet-slot P-pass would book a stale
        // liq). Positions do not move inside the Stage — same measurement
        // point. Plain worlds keep the Verlet-slot P-pass bit-exactly.
        bool gate_meter_ppass(const UpdateContext& c, int layer) const {
            return c.energymeter_on[layer]
                && m_data_set[layer].workspaces.m_bond_off == 0;
        }
        bool gate_meter_bond(const UpdateContext& c, int layer) const {
            return c.energymeter_on[layer]
                && m_data_set[layer].workspaces.m_bond_off != 0;
        }
        // v1.5: field-potential columns — DOUBLE gate (meter on AND any field
        // active on this layer); per-system selection rides the POD's active
        // flags inside the record body (the fields-prep pattern).
        bool gate_meter_fields(const UpdateContext& c, int layer) const {
            return c.energymeter_on[layer] && c.fields_on[layer];
        }

        // ---- record launches (the old phase bodies, one method each) ----
        void rec_mol_prep1(const UpdateContext& c, int layer);
        void rec_registry_refresh(const UpdateContext& c, int layer);
        void rec_lj_prep(const UpdateContext& c, int layer);
        void rec_thermostat(const UpdateContext& c, int layer);
        void rec_fields_prep(const UpdateContext& c, int layer);
        void rec_base_pairlist(const UpdateContext& c, int layer);
        void rec_spark(const UpdateContext& c, int layer);
        void rec_wall_list(const UpdateContext& c, int layer);
        void rec_liq_bake(const UpdateContext& c, int layer);
        void rec_bond_prepare(const UpdateContext& c, int layer);
        // StageView-only records (the pause table, plan step 3).
        void rec_bond_prepare_view(const UpdateContext& c, int layer);
        void rec_liq_distribute_view(const UpdateContext& c, int layer);
        void rec_meter_zero(const UpdateContext& c, int layer);
        void rec_meter_mpass(const UpdateContext& c, int layer);
        void rec_meter_ppass(const UpdateContext& c, int layer);
        void rec_meter_bond(const UpdateContext& c, int layer);
        void rec_meter_fields(const UpdateContext& c, int layer);
        void rec_meter_finalize(const UpdateContext& c, int layer);
        void rec_systems_pairlist(const UpdateContext& c, int layer);
        void rec_exchange(const UpdateContext& c, int layer);
        void rec_decision(const UpdateContext& c, int layer);
        void rec_zero_accum(const UpdateContext& c, int layer);
        void rec_lj_forces(const UpdateContext& c, int layer);
        void rec_force_hand(const UpdateContext& c, int layer);
        void rec_fields_apply(const UpdateContext& c, int layer);
        void rec_exchange_narrow(const UpdateContext& c, int layer);
        void rec_body_resolve(const UpdateContext& c, int layer);
        void rec_integrate(const UpdateContext& c, int layer);
        void rec_tail_executor(const UpdateContext& c, int layer);
        void rec_lambda_tick(const UpdateContext& c, int layer);
        void rec_tunnel(const UpdateContext& c, int layer);
        void rec_zones(const UpdateContext& c, int layer);
        void rec_trailing_prep(const UpdateContext& c, int layer);
        void rec_trailing_refresh(const UpdateContext& c, int layer);
        void rec_pose_stamp(const UpdateContext& c, int layer);
        void rec_collect_dying(const UpdateContext& c, int layer);

    private:
        // Refresh the per-update mutable KernelDataSet fields of `layer`.
        void refresh_data_set_log(int layer);

    public:
        // Constructor
        WorldSimulationManager(
            std::shared_ptr<const data_set::LookupTables> tables,
            std::shared_ptr<core::log::GpuLogSession> gpu_log,
            cudaStream_t sim_stream,
            bool open_boundary);

        // ====================================================================
        // 4A step 6 (TZ §2.5) — STABLE WIRING + THE UPDATE BRACKET.
        //
        // Every unit of kernel data is in exactly one of two boxes:
        //  box 1 — stable references, wired ONCE via wire(): the layers'
        //          slot/aux views, neighbors, offsets, and per-system runtime
        //          blocks (const pointers to controller-owned PODs that are
        //          mutated ONLY at event points — command drain / rebuild
        //          hook; WSM reads them at launch on the same owner thread);
        //  box 2а — exactly two per-update arguments: begin_update's
        //          domains_count (latched for the whole update) and
        //          stage_update's activity (a by-value POD);
        //  box 2б — device-readable runtime rides lookup channels (ToolsLookup,
        //          PhysicsConstants) — invisible here.
        // tracked_epoch, the gpu-log descriptor, the reactions update_index
        // counter and the debug_flags reads are WSM-internal.
        //
        // The update bracket:
        //   begin_update(domains_count)  — Settle + Prepare (mol prep + lj
        //       prep per layer). PAUSE INVARIANT: creates no new physics —
        //       no velocity/λ writers, no events.
        //   view_update(domains_count)   — the PAUSE (pause/refresh/
        //       PauseLive): begin_update(BeginKind::Refresh) + StageView
        //       (the Stage minus every writer) -> Viewable (+gather). No
        //       activity in the signature, so a pause physically cannot
        //       enable a system; Refresh re-stamps the last completed mech
        //       index, so the pause leaves the content blocks byte-identical
        //       (pauseinv).
        //   stage_update(activity)       — Stage (the completion context is
        //       built here: counters advance once per update).
        //   [drive: snapshot gather on Staged (real update) | Viewable
        //       (paused refresh) — docs/snapshot_staged_plan.md]
        //   finish_update()              — Loop + Tail + TrailingSettle + the
        //       end-of-update tail (gpu-log flush, iteration++).
        //       [drive: tools/mech readbacks after]
        // (docs/snapshot_staged_plan.md step 1: the old complete_update split
        // in two; the launch sequence of a real update is unchanged.)
        // ====================================================================

        // Second init phase (controllers are built after the WSM — TZ §2.5
        // sanctions the two-phase wire()). Latches the per-layer KernelDataSet
        // instances; per update only their gpu_log descriptor and
        // tracked_epoch fields mutate — the six literal assemblies are dead.
        void wire(const SystemsWiring& wiring);

        // The mech "registry non-empty" latch (§2.5 v3.1) — the SINGLE source
        // for every registry-gated entry (RegistryRefresh ×2, both removal
        // hooks, CollectDying, AccelExchange). Written by the DRIVE at event
        // points; CONSERVATIVE semantics: true ⇔ bodies in ANY state ∨
        // pending removals ∨ tombstones — the Settle leg must run on pause
        // (removal buffers die with a re-sort; twins need the rebind).
        void set_mech_content(bool has_content) { m_mech_content = has_content; }

        // Settle + Prepare for every layer (order preserved from the
        // pre-bracket code; the six-transition re-binning is step 7).
        // `kind` = Refresh for the paused refresh (see BeginKind).
        void begin_update(const int domains_count, BeginKind kind);

        // Stage only (Prepared -> Staged). Builds the update's completion
        // context from `activity` (the counters advance here, once per
        // update). Consumes the latched domains_count of the paired
        // begin_update.
        void stage_update(const UpdateActivity& activity);

        // Loop + Tail + TrailingSettle (Staged -> Settled) + gpu-log flush +
        // iteration++, on the context of the paired stage_update.
        void finish_update();

        // The paused refresh (plan step 3): Settle + Prepare (re-stamping the
        // last completed mech index — BeginKind::Refresh) + StageView, the
        // Stage with every writer of persistent state struck out ->
        // Viewable. Takes NO activity: the table holds no writer and its
        // gates come from wiring presence, so a pause physically cannot
        // enable a system nor mutate state (pauseinv is the witness).
        void view_update(const int domains_count);

        // The automaton state the last transition guaranteed — the drive
        // asserts the snapshot point on it (Staged in a real update,
        // Viewable on a paused refresh).
        WorldState world_state() const { return m_world_state; }

        // Tracked-table access (mech registry refresh, id pool, debug seams).
        tracking::TrackedTable& tracked_table() { return m_tracked_table; }

        // ====================================================================
        // DEBUG/MEASUREMENT (LJ accel-dump harness).
        // debug_prepare_lj: run molecule + LJ preparation ONCE to freeze molecule
        //   indexing (chunk-sort is atomic-ordered -> re-prep reshuffles indices)
        //   and the BasePairLists.
        // debug_run_lj_and_dump: zero accel + run ONE lj::ForcesPhase reusing the
        //   frozen prep, then dump per-molecule acceleration_x/y/angular of all
        //   active domains. No integrator -> positions frozen, so back-to-back calls
        //   on the same prep see identical input (valid self-variance / cross-build
        //   dump comparison via `SimTests.exe cmp`).
        // ====================================================================
        void debug_prepare_lj(
            data_set::DomainAccessor front_accessor,
            data_set::DomainWorkspaceAccessor front_workspace,
            igw::DomainNeighbors* neighbors,
            int domains_count
        );

        bool debug_run_lj_and_dump(
            data_set::DomainAccessor front_accessor,
            data_set::DomainWorkspaceAccessor front_workspace,
            igw::DomainNeighbors* neighbors,
            int domains_count,
            const char* path
        );

        // debug_run_fields_prep: run the fields preparation chain ONCE on the
        // current canonical arrays and block until done. Used by the debug
        // field-accel dump so the cache is index-aligned with a molecule dump
        // taken at the same moment (the trailing molecules prep of the last
        // update re-sorted indices after the tick's cache was built).
        void debug_run_fields_prep(
            const fields::FieldsTickInput& fields_input,
            data_set::DomainAccessor front_accessor,
            data_set::DomainWorkspaceAccessor front_workspace,
            igw::DomainNeighbors* neighbors,
            igw::DomainOffsets** offsets,
            int domains_count
        );

        // debug_build_palette: rebuild the window type palette on the CURRENT
        // mol refs (the trailing prep leaves it stale — one build per update);
        // the LPAL dump calls it first. Workspace-only.
        void debug_build_palette(
            data_set::DomainAccessor front_accessor,
            data_set::DomainWorkspaceAccessor front_workspace,
            igw::DomainNeighbors* neighbors,
            int domains_count);

        // debug_resolve_bonds: re-run LJ prep + the bond resolve phase ONCE on
        // the current canonical arrays and block until done. Used by the LBNP
        // dump: the trailing molecules prep of the last update re-sorted
        // molecule indices AFTER the Stage built the packs, so the rebuild
        // makes the LBNP/LBND/LMOL trio self-consistent (the field-dump
        // precedent). Workspace-only writes — Domain state is untouched.
        void debug_resolve_bonds(
            data_set::DomainAccessor front_accessor,
            data_set::DomainWorkspaceAccessor front_workspace,
            igw::DomainNeighbors* neighbors,
            int domains_count
        );
    };
}
