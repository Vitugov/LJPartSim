#pragma once

#include <cstdint>
#include <cuda_runtime.h>
#include "physics/world_simulation_manager.h"
#include "infinite_gpu_world.h"
#include "orchestration/controllers/tempo_controller.h"
#include "orchestration/controllers/tracked_debug_query.h"
#include "data_set/structures/physics_constants_lookup.h"
#include "data_set/structures/current_domains_data.h"
#include "shared_structures.h"

namespace particle_craft { namespace visual { enum class DisplayModeId : int; class SnapshotPublisher; } }

namespace particle_craft::orchestration {
    class DomainSetController;
    class ToolsController;
    class FieldsController;
    class ReactionsController;
    class MechController;
    class EnergymeterController;
    class ZonesController;

    // Simulation controller — the engine role of the owner loop: the full tick
    // (update = prep -> snapshot publish -> completion) and the paused-state
    // visual refresh (prep -> publish only, no integration). Bounds the host's
    // run-ahead over the GPU with a small ring of completion events.
    class SimulationController {
    private:
        igw::InfiniteGpuWorld* m_world;   // source of the typed active-set view
        physics_engine::WorldSimulationManager* world_simulation_manager;

        // Snapshot build (owner->render channel) is driven between the step's
        // preparation and completion phases. Non-owning; NULL until the graphics
        // step attaches it (G1: owner-thread attach_publisher via the inbox) —
        // headless runs never get one.
        visual::SnapshotPublisher* snapshot_publisher = nullptr;
        DomainSetController* domain_set_controller = nullptr;   // source of the applied camera

        // Display mode cache: a mode posted before/without graphics is applied to
        // the publisher at attach (owner-thread state).
        visual::DisplayModeId m_display_mode{};

        // Bounded in-flight (D1b): the owner enqueues at most INFLIGHT_LIMIT
        // ticks ahead of the GPU — wait on the event of tick (i - K) at entry,
        // record on the sim stream at the end of each tick/refresh. Bounds the
        // host run-ahead (latency spikes, command-buffer growth) without ever
        // draining the pipeline.
        static constexpr int INFLIGHT_LIMIT = 2;
        cudaStream_t m_sim_stream;
        // F6: host->device physics-constants writer (runtime gravity). Non-owning
        // (the initializer owns it); written on the owner thread only.
        data_set::PhysicsConstantsChannel* m_physics_constants_channel = nullptr;
        // F5: runtime region tools (zones/brush/hand + temperature field).
        // Non-owning; consulted per tick on the owner thread.
        ToolsController* m_tools = nullptr;
        // F11/F12: field module (self-gravity + Coulomb). Non-owning;
        // refresh_runtime at the tick boundary; dormancy = both active flags off.
        FieldsController* m_fields = nullptr;
        // F13: reactions. Non-owning; activity.reactions gates the legs.
        ReactionsController* m_reactions = nullptr;
        // Mech objects (M2/M4). Non-owning; the WSM latch + activity.tunnels
        // gate the legs. Two-layer drive only.
        MechController* m_mech = nullptr;
        // Energymeter (observer). Non-owning; the stride counter advances
        // ONCE per real update (never on a paused refresh) and yields the
        // per-layer activity bits; after_update amortizes the channel drain.
        EnergymeterController* m_energymeter = nullptr;
        // Feed / sink zones (docs/feed_sink_zones_plan.md). Non-owning; the
        // per-update due bits gate the Tail record, the clock advances ONCE
        // per real update (never on a paused refresh).
        ZonesController* m_zones = nullptr;
        // 4A step 6 (TZ §2.5): the drive-owned activity POD — the SINGLE
        // writer recomputes it at event points (refresh_activity); update()
        // hands a copy into stage_update.
        physics_engine::UpdateActivity m_activity{};
        // Two-layer simulation (DomainTopology at init): the back layer runs
        // the same pipeline per update (D1 order: prep front -> prep back ->
        // snapshot -> completion front -> completion back). false = the back
        // pass does not exist (single-layer path structurally unchanged).
        bool m_two_layers = false;
        // Bond section offsets (bond has no controller yet — the initializer
        // computes the layouts and hands the offsets in by value; 0 = bonds
        // disabled for the world, the sections are never read then).
        uint32_t m_bond_ws_off = 0;        // BondWorkspace in the aux slot-block
        uint32_t m_bond_catalog_off = 0;   // BondCatalog in the content block
        // Layer frozen by the last debug_prepare_lj — debug_run_lj_and_dump
        // reuses it so the paired harness never mixes layers.
        int m_debug_lj_layer = 0;
        cudaEvent_t  m_inflight_events[INFLIGHT_LIMIT] = {};
        uint64_t     m_tick_index = 0;

        // Simulation tempo (D5): speed-limit schedule + measured-rate readout.
        // update() itself is NEVER paced (make_step / SimTests untouched) — the
        // Running loop consults time_until_next_tick() and waits on the inbox.
        TempoController m_tempo;

        void inflight_wait();
        void inflight_record();

        // Build CurrentDomainsData from a raw view, stamping the feature-section
        // offsets (D4b fields from the FieldsController + the bond offsets held
        // here) so the accessors reach gravity(i)/coulomb(i)/bond(i)/
        // bond_catalog(i). Offsets are 0 when a feature is disabled.
        data_set::CurrentDomainsData current_domains_data(const igw::RawActiveView& view) const;

    public:
        SimulationController(igw::InfiniteGpuWorld* world, physics_engine::WorldSimulationManager* simulation_manager,
            cudaStream_t sim_stream,
            DomainSetController* domain_set_controller,
            data_set::PhysicsConstantsChannel* physics_constants_channel,
            ToolsController* tools_controller,
            FieldsController* fields_controller,
            ReactionsController* reactions_controller,
            MechController* mech_controller,
            EnergymeterController* energymeter_controller,
            ZonesController* zones_controller,
            bool two_layers,
            uint32_t bond_ws_off = 0,
            uint32_t bond_catalog_off = 0);
        ~SimulationController();

        SimulationController(const SimulationController&) = delete;
        SimulationController& operator=(const SimulationController&) = delete;

        // Full tick (begin_update -> stage_update -> snapshot gather on Staged -> finish_update)
        void update();

        // 4A step 6: recompute the activity POD + the WSM mech latch from the
        // controllers' accessors (and settle their event-updated runtime
        // PODs). Called by the owner loop at the end of EVERY inbox drain and
        // after an applied rebuild — never mid-update.
        void refresh_activity();

        // Paused-state visual refresh: preparation + snapshot publish only, no
        // integration (the PauseLive step body) — keeps the snapshot covering
        // camera moves / spawns / removes while the physics is frozen.
        void refresh();

        // Display mode forwarded to the snapshot publisher (which mode to gather);
        // cached so a mode set before the graphics step survives until attach.
        void set_display_mode(visual::DisplayModeId mode);

        // F6: runtime gravity, OWNER THREAD ONLY (inbox-routed). Enqueues the
        // H2D on the sim stream — applied from the next update.
        void set_gravity(float gravity_x, float gravity_y) {
            if (m_physics_constants_channel != nullptr) {
                m_physics_constants_channel->set_gravity(
                    make_float2(gravity_x, gravity_y), m_sim_stream);
            }
        }

        // G1 graphics step, OWNER THREAD ONLY (routed via the inbox attach command):
        // wire the publisher into the tick; applies the cached display mode.
        void attach_publisher(visual::SnapshotPublisher* publisher);

        // Tempo forwarders (D5), unit = integrations/s. set_speed_limit: owner
        // thread (inbox-routed); time_until_next_tick: owner (the Running loop's
        // pacing wait); integrations_per_second: any thread (the
        // SimAPI_GetSimulationSpeed readout).
        void set_speed_limit(int integrations_per_second) { m_tempo.set_speed_limit(integrations_per_second); }
        TempoController::clock::duration time_until_next_tick() const { return m_tempo.time_until_next_tick(); }
        int integrations_per_second() const { return m_tempo.integrations_per_second(); }

        // DEBUG (LJ accel-dump harness): freeze `layer`'s prep, then isolated LJ
        // pass + dump. debug_prepare_lj latches the layer; debug_run_lj_and_dump
        // reuses THAT frozen layer (no layer arg — a mismatch would reindex a
        // stale layer). 0 = front, 1 = back.
        void debug_prepare_lj(int layer);
        bool debug_run_lj_and_dump(const char* path);

        // DEBUG (field/reaction numeric harnesses, owner thread, Paused only):
        // dump per-molecule state (positions/velocities/types/orientation) and
        // the field module's cached per-unit-G acceleration of all active
        // domains of `layer` (0 = front, 1 = back) to binary files ("LMOL"/
        // "LFLD" formats, see the .cu).
        bool debug_dump_molecules(const char* path, int layer);
        bool debug_dump_field_accel(const char* path, int layer);
        // Bond catalog dump ("LBND" v1): tags + mappings + the live row
        // prefix of every active domain. Requires a bond-enabled world.
        bool debug_dump_bonds(const char* path, int layer);
        // Bond resolve dump ("LBNP" v1): re-runs LJ prep + the resolve phase
        // on the current canonical arrays (self-consistency with LMOL/LBND
        // taken now — the field-dump precedent), then dumps per domain the
        // own-site tables (own window index + to_molecule ref + the 2 pack
        // words) and the win-site -> (direction, mol, rank) ref table.
        bool debug_dump_bond_prep(const char* path, int layer);
        // Raw content-block dump ("LCNT" v1): the persistent [Domain |
        // BondCatalog?] bytes of every active domain of `layer`, sorted by
        // grid offset — the pause-invariance witness (pauseinv).
        bool debug_dump_content(const char* path, int layer);
        // Type palette dump ("LPAL" v1, docs/type_palette_plan.md step 2): per
        // active domain of `layer` the workspace palette (header, mol/lj
        // palettes, the site CSR, scalars) + the window ref list with its
        // palette slots. Index-aligned with LMOL while Paused.
        bool debug_dump_palette(const char* path, int layer);
        // Bond segments of the last published snapshot ("LBSG" v1, bond render
        // plan §5). Requires the graphics step with a bond snapshot.
        bool debug_dump_bond_segments(const char* path, int layer);
        // `count` paused refreshes, synchronously (the PauseLive body the
        // owner otherwise runs only on visual_dirty). false when headless —
        // refresh() needs the publisher.
        bool debug_refresh(int count);

        // DEBUG (tracked-table tripwire, owner thread, Paused only).
        // stamp: write `id` into the tracked_id column of the molecule nearest
        //   to world (x, y) on `layer` (test seam — production ids come from
        //   the mech registry). The table entry appears on the NEXT prep.
        // query: read the table entry of `id` on `layer` + the layer's
        //   freshness anchor, and dereference the address: the molecule's
        //   world position + its tracked_id column (tripwire cross-check).
        bool debug_stamp_tracked(int layer, double x, double y, uint16_t id);
        bool debug_query_tracked(int layer, uint16_t id, TrackedDebugQuery& out);

        // DEBUG (collision plan step 3, owner thread, Paused only): cumulative
        // collision event counters { committed, dropped } since init, read
        // synchronously from the device pair; false when the catalog is empty.
        bool debug_collision_counters(unsigned& committed, unsigned& dropped);

        // DEBUG (E1 plumbing tripwire, owner thread, Paused only): overwrite
        // the e_int column of EVERY molecule in the active domains of `layer`
        // with a deterministic nonzero pattern (hash of position bits + salt).
        // The Σ e_int conformance scenario seeds once and asserts the world
        // sum is bit-exact constant across transfer/paging/save-load (the
        // field has no writers while the energy gate is off). Returns the
        // number of molecules seeded (0 = failure / empty view).
        int debug_seed_e_int(int layer, unsigned salt);
    };
}
