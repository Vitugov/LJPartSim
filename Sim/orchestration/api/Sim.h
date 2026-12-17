#pragma once

#include <memory>
#include "shared_structures.h"
#include "core/substances/substances_data.h"

namespace particle_craft::substances { class SubstanceCatalog; class ReactionCatalog; }
namespace particle_craft::visual { class UnityBufferFiller; }

namespace particle_craft::orchestration {
    class SimulationInitializer;
    class SimulationController;
    class MainController;
    class ToolsController;

    // Shared-type aliases (local shorthands for the core::shared interop types — an
    // alias redeclaration of the same type is legal). Sim.h deliberately
    // includes NO internal headers beyond the shared structures: it is the
    // type sim_api.cpp holds, and its include graph is the interop build
    // surface.
    using SimSettings           = core::shared::SimSettings;
    using SimVisualSettings     = core::shared::SimVisualSettings;
    using UnityRenderSettings   = core::shared::UnityRenderSettings;
    using SpawnMoleculeRequest  = core::shared::SpawnMoleculeRequest;
    using SpawnResult           = core::shared::SpawnResult;
    using SpawnBondRequest      = core::shared::SpawnBondRequest;

    // Thin DLL-facing facade over SimulationInitializer — the SINGLE owner
    // of every subsystem. Sim caches no subsystem pointers (one source of
    // truth about lifetime): every method resolves its controller through
    // the initializer's getters at call time, so a partially torn-down
    // initializer can never leave a dangling copy here.
    class Sim {
    private:
        std::unique_ptr<SimulationInitializer> simulation_initializer;
        // Substances view (pointers into the API-owned catalog, which outlives Sim).
        // Used for the rare UI queries (spacing/density) and spawn type-validation.
        substances::SubstancesData m_substances_data{};

    public:
        Sim();
        ~Sim();

        // Initialize the simulation
        bool initialize(SimSettings settings, const substances::SubstanceCatalog& catalog,
                        const substances::ReactionCatalog& reactions);

        // True only after a fully successful initialize() (cleared by shutdown).
        // The API's check_initialization tests this, not just the instance pointer.
        bool is_initialized() const { return m_initialized; }

        // Release resources
        void shutdown();

        // Save the current simulation state to a folder. Blocks only on the
        // GPU snapshot; file writes finish on a background thread
        // (save_in_progress; write errors are sticky via ApiErrorState).
        bool save(const char* path);

        // Is the background phase of the last save() still running?
        bool save_in_progress() const;

        // Seed domain pages from a save folder. Call after initialize(),
        // before any update_camera().
        bool load_worlds(const char* path);

        // make_step: one full tick on the owner thread, blocking (Paused only;
        // while Running it is a no-op — the loop ticks by itself).
        void update();

        // Self-driven stepping on/off (the owner loop run state).
        void play();
        void pause();

        // Simulation tempo (D5): upper bound for the self-driven loop + the
        // measured rate readout — both in INTEGRATION timesteps per second
        // (one update = NARROW_PHASE_ITERATIONS integrations, so the effective
        // cap/readout are quantized to whole updates). Default: unlimited.
        void set_simulation_speed_limit(int integrations_per_second);
        int get_simulation_speed() const;

        // G1 graphics step (optional second init): create the visual stack
        // (snapshot channel + Unity buffer filler) and register the interop
        // buffers. Null buffers = snapshot-only mode (tests). One-shot.
        bool register_graphics_buffer(UnityRenderSettings render_settings,
                                      SimVisualSettings visual_settings);

        // Update the camera
        int update_camera(double worldX, double worldY, double viewportWidth, double viewportHeight);

        void update_unity_buffer();

        void set_display_mode(int mode);

        // Layer display (validated 0..2 at the API surface): cached here and
        // forwarded to the render filler (under g_api_mutex — the render path
        // runs under the same guard); a filler created later receives it.
        void set_layer_display(int mode);

        // F6: runtime gravity vector (validated at the API surface). Posts the
        // latest-wins register; applied from the next update. The host mirror
        // feeds the save path (a tilted world reloads tilted).
        void set_gravity(float gravity_x, float gravity_y);

        // F5 runtime region tools, per LAYER (0 = front, 1 = back; D3). Zone
        // calls block for the owner-side result (stamped/cleared count, -1 on
        // error); brush/hand are latest-wins posts. Monitoring is global (not
        // one of the D3 7). Values already validated/converted (kin units) at
        // the API surface (which also rejects a bad layer before these run).
        int  add_thermo_zone(int layer, double x1, double y1, double x2, double y2,
                             float target_kin, float coupling);
        int  clear_thermo_zones();
        int  clear_thermo_zones_in_rect(int layer, double x1, double y1, double x2, double y2);
        void set_thermo_brush(int layer, int active, float cx, float cy, float radius,
                              float target_kin, float coupling);
        void set_force_hand(int layer, int active, float cx, float cy, float radius, float strength);
        void set_temperature_monitoring(bool enabled);
        // Non-blocking readback of the last completed temperature field of `layer`.
        int  get_domain_temperatures(int layer, double x1, double y1, double x2, double y2,
                                     float* out, int capacity);

        // Mech objects (M8): layer-AGNOSTIC by definition (they couple both
        // layers) and two-layer-only — the API surface rejects a one-layer
        // world before these run. Blocking owner-side results: add -> object
        // id (> 0) | 0 on reject; remove -> 1 | 0.
        int add_mech_body(double cx, double cy, float theta0, int anchor_mask,
                          int type_front, int type_back, double aperture_d);
        int remove_mech_object(int object_id);
        // Telemetry snapshot (v2 §9): buffer = core::shared::MechObjectInfo*.
        int get_mech_objects(void* buffer, int capacity);
        // Drive (v2 §6): set/replace or clear a body's regulator (1 | 0).
        int set_mech_drive(int object_id, int dof, float target, float gain);
        int clear_mech_drive(int object_id);
        int set_mech_spark(int object_id, float energy, int updates);
        int clear_mech_spark(int object_id);
        // mech.json restore (SimAPI_Load, after load_worlds; absent = empty).
        bool load_mech_objects(const char* path);

        // Feed / sink zones (docs/feed_sink_zones_plan.md): blocking owner-
        // side results. kind: 1 = feed, 2 = sink. add -> zone id (> 0) | 0.
        int add_zone(int kind, int layer, double x1, double y1, double x2, double y2,
                     const core::shared::ZoneEntry* entries, int entry_count,
                     float velocity_x, float velocity_y, float thermal_speed,
                     float buffer_temperature, int period);
        int set_zone_entries(int zone_id, const core::shared::ZoneEntry* entries, int entry_count);
        int set_zone_enabled(int zone_id, int enabled);
        int remove_zone(int zone_id);
        int clear_zones();
        int get_zones(core::shared::ZoneInfo* buffer, int capacity);
        int get_zone_entries(int zone_id, core::shared::ZoneEntryInfo* buffer, int capacity);
        // zones.json restore (SimAPI_Load, after load_worlds; absent = none).
        bool load_zones(const char* path);

        // Energymeter (SetEnergyMeter): blocking owner-side result (1 = ok,
        // 0 = reject). stride 0 = disable; layers validated at the API surface.
        int set_energymeter(int stride, int layers, const char* path);

        // Placing molecules into the simulation on `layer`. S2: an optional
        // bond list (one record per bond, batch indices) or autoBonds != 0
        // (host pair sweep over the formation window); (nullptr, 0, 0) = the
        // plain spawn. Any bond error rejects the WHOLE call (statuses
        // SPAWN_INVALID_BOND + sticky error + return 0).
        int spawn_molecules(int layer, const SpawnMoleculeRequest* requests, int count, SpawnResult* results,
                            const SpawnBondRequest* bonds, int bondCount, int autoBonds);

        // Removing molecules in a rectangular area on `layer`.
        int remove_molecules(int layer, double x1, double y1, double x2, double y2);

        // S4: forced-formation zone (BondZone) on `layer`; returns covered
        // active cells (> 0) or 0 (plain world / budget / nothing covered).
        int add_bond_zone(int layer, double x1, double y1, double x2, double y2);

        // Number of simulation layers (1 or 2). The API validates the layer
        // argument against this (valid layer in [0, layer_count)).
        int layer_count() const;
        // Bond subsystem presence (О9: mech API rejects on bond worlds).
        bool bond_world() const;

        // Get the optimal hex-packing distance for a molecule type
        float get_molecule_spacing(int moleculeTypeId);

        // Get the maximum fill number-density for a molecule type
        float get_max_fill_density(int moleculeTypeId);

        // Constant-active domain zones (world-coordinate rect, snapped to the
        // covering domain grid). Return the number of (un)marked domains, -1 on error.
        int set_domains_constant_active(double x1, double y1, double x2, double y2);
        int clear_domains_constant_active(double x1, double y1, double x2, double y2);
        int clear_all_constant_active();
        int get_constant_active_count();

        // DEBUG (LJ accel-dump harness): freeze `layer`'s prep, then isolated LJ
        // pass + dump. Owner-executed inbox commands; rejected unless Paused.
        // RunLJAndDump reuses the layer latched by PrepareLJ.
        void debug_prepare_lj(int layer);
        bool debug_run_lj_and_dump(const char* path);

        // DEBUG (field/reaction numeric harnesses): molecule-state and
        // field-accel-cache dumps of `layer` (0 = front, 1 = back).
        // Owner-executed, Paused only.
        bool debug_dump_molecules(const char* path, int layer);
        bool debug_dump_field_accel(const char* path, int layer);
        bool debug_dump_bonds(const char* path, int layer);
        bool debug_dump_bond_prep(const char* path, int layer);
        bool debug_dump_content(const char* path, int layer);
        // Type palette dump ("LPAL" v1, docs/type_palette_plan.md step 2): per
        // active domain of `layer` the workspace palette (header, mol/lj
        // palettes, the site CSR, scalars) + the window ref list with its
        // palette slots. Index-aligned with LMOL while Paused.
        bool debug_dump_palette(const char* path, int layer);
        bool debug_dump_bond_segments(const char* path, int layer);
        // Bond draw count (landed visible bond segments; 0 without a bond snapshot).
        int bond_count() const;
        bool debug_refresh(int count);

        // DEBUG (tracked-table tripwire seam). Owner-executed, Paused only.
        // Flat out-params (Sim.h carries no internal types by design).
        bool debug_stamp_tracked(int layer, double x, double y, unsigned id);
        bool debug_query_tracked(int layer, unsigned id,
            int* domain_idx, int* slot, unsigned* epoch, unsigned* anchor,
            double* mol_x, double* mol_y, unsigned* mol_tracked_id);

        // DEBUG (collision event counters, plan step 3). Owner-executed,
        // Paused only: cumulative { committed, dropped } since init.
        bool debug_collision_counters(unsigned* committed, unsigned* dropped);

        // DEBUG (E1 plumbing tripwire). Owner-executed, Paused only: seed the
        // e_int column of every active molecule of `layer` with a deterministic
        // nonzero pattern. Returns the seeded count (0 = failure).
        int debug_seed_e_int(int layer, unsigned salt);

        // F11: runtime self-gravity strength G (0 = fully dormant). Posted as
        // a latest-wins inbox register; the mirror feeds the save path.
        // Returns false (rejected) when the world was initialized with gravity
        // disabled (D8): the feature is statically dead, no section exists.
        bool set_gravity_g(float g);

    private:
        // Controller resolution through the single owner (nullptr while not
        // initialized / after shutdown).
        MainController* main_controller() const;
        SimulationController* simulation_controller() const;
        visual::UnityBufferFiller* buffer_filler() const;
        ToolsController* tools_controller() const;

        bool m_initialized = false;
        // F6: last requested gravity (API-side mirror under g_api_mutex; the
        // applied value lags <= 1 update — irrelevant for persistence).
        float m_gravity_x = 0.0f;
        float m_gravity_y = 0.0f;
        // F11: last requested self-gravity G (mirror for the save path).
        float m_gravity_g = 0.0f;
        // F11/D8: gravity feature switch resolved at init (SetGravityG reject).
        bool  m_gravity_enabled = false;
        // Layer display mode (0 front / 1 back / 2 front over back = default).
        int   m_layer_display = 2;
    };
}
