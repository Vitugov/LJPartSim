#pragma once

#include <atomic>
#include <thread>
#include "orchestration/controllers/command_inbox.h"
#include "orchestration/controllers/tracked_debug_query.h"

namespace particle_craft::orchestration
{
	class DomainSetController;
	class SimulationController;
	class ToolsController;
	class FieldsController;
	class MechController;
	class EnergymeterController;
	class ZonesController;

	// ========================================================================
	// MainController — the owner thread (the single writer of domain state) and
	// the command router. API threads post commands through the CommandInbox;
	// the owner loop drains them, applies rebuilds / content edits between
	// ticks, and steps + publishes via the SimulationController (sim stream).
	//
	// Run states (initial = Paused):
	//  - Paused:  the loop sleeps on the inbox; commands that change what render
	//    should show (camera / spawn / remove / display mode) trigger a one-shot
	//    refresh (prep + publish, no integration) — the world is explorable and
	//    editable while the physics is frozen, 0% GPU when idle.
	//  - Running: the loop ticks continuously (SimAPI_Play), bounded in-flight.
	// make_step (SimAPI_Update) = one full tick on the owner thread, Paused only.
	// ========================================================================
	class MainController {
	public:
		MainController(DomainSetController* domain_set, SimulationController* simulation,
		               ToolsController* tools, FieldsController* fields,
		               MechController* mech, EnergymeterController* energymeter,
		               ZonesController* zones);
		~MainController();   // stop() if still running

		MainController(const MainController&) = delete;
		MainController& operator=(const MainController&) = delete;

		// Lifecycle: start spawns the owner thread (Paused); stop = alive=false ->
		// wake -> join (idempotent; called FIRST in shutdown, before the GPU drain).
		void start();
		void stop();

		// --- API post side (called under g_api_mutex) ---
		void post_camera(double world_x, double world_y, double viewport_w, double viewport_h);
		void post_display_mode(visual::DisplayModeId mode);
		void post_speed_limit(int integrations_per_second);   // D5: latest-wins register
		void post_gravity(float gravity_x, float gravity_y);  // F6: latest-wins register
		void post_gravity_g(float g);                         // F11: latest-wins register
		// F5 tool channels (latest-wins PER LAYER; a held tool posts every render
		// frame). layer: 0 = front, 1 = back (D3). Monitoring is global.
		void post_brush(int layer, const physics_engine::tools::BrushState& state);
		void post_hand(int layer, const physics_engine::tools::HandState& state);
		void post_monitoring(bool enabled);
		void play();
		void pause();

		// One tick on the owner thread; blocks until the step's host-side work
		// completes (future). While Running it is a no-op + warning (steps flow anyway).
		void make_step();

		// Content edits on `layer` (0 = front, 1 = back; D3): enqueue + return
		// (validated by the API side; the world->domain resolve happens
		// owner-side and may silently no-op).
		void spawn(int layer, std::vector<core::shared::SpawnMoleculeRequest>&& requests,
		           std::vector<core::shared::SpawnBondRequest>&& bonds = {});
		void remove(int layer, double x1, double y1, double x2, double y2);
		// S4: forced-formation zone (synchronous covered-cell count | 0).
		int add_bond_zone(int layer, double x1, double y1, double x2, double y2);

		// Constant-active zones: enqueue + block for the owner-side result
		// (number of (un)marked domains, -1 on error). Rect in world coordinates.
		int set_constant_active(double x1, double y1, double x2, double y2);
		int clear_constant_active(double x1, double y1, double x2, double y2);
		int clear_all_constant_active();
		int constant_active_count() const { return m_const_active_count.load(std::memory_order_relaxed); }

		// F5 thermostat zones on `layer` (0 = front, 1 = back; D3): enqueue +
		// block for the owner-side result (stamped/cleared domain count, -1 on
		// error). Rect in world coords; target already in kin units (target²,
		// converted at the API surface). clear_thermo_zones (ClearAll) spans all
		// layers (no layer param — it is a global reset, not one of the D3 7).
		int add_thermo_zone(int layer, double x1, double y1, double x2, double y2,
		                    float target_kin, float coupling);
		int clear_thermo_zones();
		int clear_thermo_zones_in_rect(int layer, double x1, double y1, double x2, double y2);

		// M8 mech objects (layer-agnostic; two-layer validated at the API
		// surface): enqueue + block for the owner-side result (object id > 0,
		// 0 on reject; remove: 1 | 0).
		int add_mech_body(double cx, double cy, float theta0, int anchor_mask,
		                  int type_front, int type_back, double aperture_d);
		int remove_mech_object(int object_id);
		// Telemetry snapshot (v2 §9): buffer = core::shared::MechObjectInfo*,
		// filled on the owner thread; returns the record count.
		int get_mech_objects(void* buffer, int capacity);
		// Drive (v2 §6): set/replace or clear the body's regulator (1 | 0).
		int set_mech_drive(int object_id, int dof, float target, float gain);
		int clear_mech_drive(int object_id);
		// Spark (docs/spark_plug_plan.md): set/replace or clear the body's
		// spark (1 | 0); energy in catalog units, updates = auto-off countdown.
		int set_mech_spark(int object_id, float energy, int updates);
		int clear_mech_spark(int object_id);

		// Feed / sink zones (docs/feed_sink_zones_plan.md): enqueue + block
		// for the owner-side result (the ZoneCommand contract).
		int post_zone(ZoneCommand&& cmd);

		// Energymeter (SetEnergyMeter): enqueue + block for the owner-side
		// result (1 = ok, 0 = reject). stride 0 = disable; layers validated
		// at the API surface against the world's layer count.
		int set_energymeter(int stride, int layers, const char* path);

		// Barrier command: the owner flushes all pages between ticks; blocks the
		// calling API thread until the flush completes.
		bool save(const std::filesystem::path& dir);

		// Debug pair (LJ accel-dump harness): enqueue + block for the owner-side
		// result. The owner gates on the APPLIED run state — rejected (0) unless
		// Paused. 1 = ok.
		// LJ accel-dump harness (0 = front, 1 = back). PrepareLJ latches the
		// layer; RunLJAndDump reuses it (no layer arg).
		int debug_prepare_lj(int layer);
		int debug_run_lj_and_dump(const char* path);
		// Debug dumps for the field/reaction numeric harnesses (Paused only);
		// both layer-aware (0 = front, 1 = back).
		int debug_dump_molecules(const char* path, int layer);
		int debug_dump_field_accel(const char* path, int layer);
		int debug_dump_bonds(const char* path, int layer);
		int debug_dump_bond_prep(const char* path, int layer);
		int debug_dump_content(const char* path, int layer);
		int debug_dump_palette(const char* path, int layer);
		int debug_dump_bond_segments(const char* path, int layer);
		// `count` synchronous paused refreshes (Paused only; 0 when headless).
		int debug_refresh(int count);
		// Tracked-table tripwire seam (Paused only): stamp an id onto the
		// molecule nearest (x, y) on `layer`; query the id's table entry +
		// freshness anchor + a deref of the address.
		int debug_stamp_tracked(int layer, double x, double y, unsigned id);
		int debug_query_tracked(int layer, unsigned id, TrackedDebugQuery& out);
		// Collision event counters (collision plan step 3, Paused only):
		// cumulative { committed, dropped } since init.
		int debug_collision_counters(unsigned* committed, unsigned* dropped);
		// E1 plumbing tripwire (Paused only): seed the e_int column of every
		// active molecule of `layer` with a deterministic nonzero pattern.
		// Returns the seeded molecule count (0 = failure).
		int debug_seed_e_int(int layer, unsigned salt);

		// G1 graphics step: attach the publisher to the tick on the owner thread;
		// blocks until applied (the owner is normally paused-idle here -> instant).
		void attach_visuals(visual::SnapshotPublisher* publisher);

	private:
		void run();            // the owner loop (wait + failure barrier)
		void run_iteration(InboxSnapshot& snap);   // one owner iteration body
		void apply_spawn(SpawnCommand& command);
		int post_constant_active(ConstantActiveCommand::Op op,
		                       double x1, double y1, double x2, double y2);
		int post_debug(DebugCommand::Op op, const char* path, int layer = 0);
		int post_thermo_zone(ThermoZoneCommand::Op op, int layer,
		                     double x1, double y1, double x2, double y2,
		                     float target_kin, float coupling);
		int post_mech(MechCommand&& cmd);

		enum class RunState { Paused, Running };

		CommandInbox      m_inbox;
		std::thread       m_thread;
		std::atomic<bool> m_alive{ false };
		std::atomic<bool> m_running_requested{ false };
		// Owner-updated mirror for the lock-free API-side count getter.
		std::atomic<int>  m_const_active_count{ 0 };
		RunState          m_state = RunState::Paused;   // owner-thread-local

		DomainSetController*  m_domain_set;
		SimulationController* m_simulation;
		ToolsController*      m_tools;
		FieldsController*     m_fields;
		MechController*       m_mech;
		EnergymeterController* m_energymeter;
		ZonesController*      m_zones;
	};
}
