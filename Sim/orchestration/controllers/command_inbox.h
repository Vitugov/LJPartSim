#pragma once

#include <chrono>
#include <condition_variable>
#include <deque>
#include <filesystem>
#include <future>
#include <mutex>
#include <optional>
#include <string>
#include <variant>
#include <vector>
#include "shared_structures.h"   // core::shared::SpawnMoleculeRequest
#include "core/common/display_mode.h"        // visual::DisplayModeId
#include "physics/tools/tools_state.h"       // tools::BrushState / HandState (F5)

namespace particle_craft::visual { class SnapshotPublisher; }

namespace particle_craft::orchestration
{
	// Per-slot simulation layers (D3/D5): front (0) + optional back (1). The
	// tool channels keep an independent latest-wins register per layer.
	static constexpr int INBOX_MAX_LAYERS = 2;

	// Absolute camera target (latest-wins). The owner computes deltas against the
	// REAL applied state, so coalescing to the last target is always correct —
	// incremental deltas could not be coalesced (see the design doc).
	struct CameraTarget {
		double world_x    = 0.0;
		double world_y    = 0.0;
		double viewport_w = 0.0;
		double viewport_h = 0.0;
	};

	// Gravity vector target (F6, latest-wins): a slider drag posts many, only
	// the last one matters before the next tick.
	struct GravityTarget {
		float x = 0.0f;
		float y = 0.0f;
	};

	// FIFO one-shot commands (strict order, never coalesced).
	// S2: bonds — the API-validated bond list of the batch (batch indices +
	// site ordinals; empty = plain spawn). A bonded batch is ATOMIC and born
	// mature; the editor stamps the catalog halves.
	struct SpawnCommand  {
		std::vector<core::shared::SpawnMoleculeRequest> requests;
		int layer = 0;
		std::vector<core::shared::SpawnBondRequest> bonds;
	};
	struct RemoveCommand { double x1, y1, x2, y2; int layer = 0; };
	// BondZone (solid authoring S4): a one-shot forced-formation zone
	// (BOND_ZONE_UPDATES lifetime). Synchronous result = covered active
	// cells (> 0) | 0 on reject (plain world / budget / nothing covered).
	struct BondZoneCommand {
		int layer = 0;
		double x1 = 0.0, y1 = 0.0, x2 = 0.0, y2 = 0.0;
		std::promise<int> done;
	};
	struct SaveCommand   { std::filesystem::path dir; std::promise<bool> done; };
	struct StepCommand   { std::promise<void> done; };
	// G1 graphics step: wire the (API-thread-created) publisher into the tick ON THE
	// OWNER THREAD — the tick reads the pointer every iteration (single-writer).
	struct AttachVisualsCommand { visual::SnapshotPublisher* publisher; std::promise<void> done; };
	// Constant-active zone edit (world-coordinate rect; ClearAll ignores the rect).
	// Synchronous result: the number of (un)marked domains, -1 on error.
	struct ConstantActiveCommand {
		enum class Op { Set, Clear, ClearAll };
		Op op = Op::Set;
		double x1 = 0.0, y1 = 0.0, x2 = 0.0, y2 = 0.0;
		std::promise<int> done;
	};
	// Debug pair (LJ accel-dump harness), owner-executed: the gate checks the
	// APPLIED run state (must be Paused) on the owner thread — single-writer,
	// no race with an in-flight tick (L12). Result: 1 = ok, 0 = failed/rejected.
	struct DebugCommand {
		enum class Op { PrepareLJ, RunLJAndDump, DumpMolecules, DumpFieldAccel,
		                DumpBonds, DumpBondPrep, DumpContent, DumpBondSegments, DumpPalette,
		                StampTracked, QueryTracked, CollisionCounters, SeedEInt,
		                Refresh };
		Op op = Op::PrepareLJ;
		std::string path;          // dump ops only
		int layer = 0;             // layer-aware ops (D9 exception); others front-only
		int count = 0;             // Refresh: number of paused refreshes
		// Tracked-table tripwire seam (StampTracked / QueryTracked only):
		double x = 0.0, y = 0.0;   // stamp target (world coords)
		unsigned tracked_id = 0;   // id to stamp / query; SeedEInt: the salt
		void* out = nullptr;       // QueryTracked: TrackedDebugQuery*;
		                           // CollisionCounters: unsigned[2] {committed, dropped}
		std::promise<int> done;
	};
	// Thermostat zone stamps (F5): FIFO — order matters vs clears. Rect in
	// world coordinates; target already converted to kin units (target²) at the
	// API surface. Synchronous result: stamped/cleared domain count, -1 on error.
	struct ThermoZoneCommand {
		enum class Op { Add, ClearAll, ClearRect };
		Op op = Op::Add;
		int layer = 0;             // 0 = front, 1 = back (D3); ClearAll spans all layers
		double x1 = 0.0, y1 = 0.0, x2 = 0.0, y2 = 0.0;
		float target_kin = 0.0f;
		float coupling = 0.0f;
		std::promise<int> done;
	};
	// Mech objects (M8, generalized in mech v2): FIFO one-shot commands, layer-
	// AGNOSTIC by definition (the objects couple both layers — a one-layer
	// world is rejected at the API surface before posting). Synchronous
	// result: AddX -> object id (> 0) | 0; Remove/SetDrive/ClearDrive/
	// SetSpark/ClearSpark -> 1 | 0.
	struct MechCommand {
		enum class Op { AddBody, Remove, SetDrive, ClearDrive, SetSpark, ClearSpark, Query };
		Op op = Op::AddBody;
		// AddBody: the install point, the initial orientation, the anchor mask,
		// a molecule type per layer (-1 = no payload) and the aperture diameter.
		double cx = 0.0, cy = 0.0;
		float theta0 = 0.0f;
		uint32_t anchor_mask = 0;
		int type_front = -1, type_back = -1;
		double aperture_d = 0.0;
		int object_id = 0;    // Remove / SetDrive / ClearDrive
		// Drive (v2 §6): dof = MechDriveDof, target in molecule velocity /
		// angular-velocity units, gain = the regulator stiffness c.
		uint32_t drive_dof = 0;
		float drive_target = 0.0f;
		float drive_gain = 0.0f;
		// Spark (docs/spark_plug_plan.md): level in catalog energy units +
		// simulated updates until auto-off (0 = until Clear).
		float spark_energy = 0.0f;
		int   spark_updates = 0;
		// Query (v2 §9 telemetry snapshot): the caller's buffer, filled on the
		// owner thread from the registry host mirror (the DebugCommand
		// out-pointer precedent); the result is the record count written.
		void* out = nullptr;              // core::shared::MechObjectInfo*
		int   capacity = 0;
		std::promise<int> done;
	};
	// Energymeter (SetEnergyMeter): FIFO one-shot — ordering vs make_step in
	// the same drain snapshot matters (enable-then-step tests). Synchronous
	// result: 1 = ok, 0 = reject (file open failure / disabled build).
	struct EnergymeterCommand {
		int stride = 0;            // 0 = disable
		int layers = 0;            // 0 = front, 1 = back, 2 = both
		std::string path;          // FULL file path (ignored when stride = 0)
		std::promise<int> done;
	};
	// Feed / sink zones (docs/feed_sink_zones_plan.md): FIFO one-shot commands
	// (ordering vs make_step in the same drain snapshot matters — the valve).
	// Synchronous result: Add -> zone id (> 0) | 0; SetEntries / SetEnabled /
	// Remove -> 1 | 0; ClearAll -> zones removed; Query / QueryEntries ->
	// records written.
	struct ZoneCommand {
		enum class Op { Add, SetEntries, SetEnabled, Remove, ClearAll, Query, QueryEntries };
		Op op = Op::Add;
		unsigned kind = 0;         // physics_engine::zones::ZoneKind (Add)
		int layer = 0;
		double x1 = 0.0, y1 = 0.0, x2 = 0.0, y2 = 0.0;
		std::vector<core::shared::ZoneEntry> entries;   // Add / SetEntries
		float velocity_x = 0.0f, velocity_y = 0.0f;
		float thermal_speed = 0.0f;
		float buffer_temperature = 0.0f;
		int period = 1;
		int zone_id = 0;           // SetEntries / SetEnabled / Remove / QueryEntries
		int enabled = 1;           // SetEnabled
		// Query: core::shared::ZoneInfo*; QueryEntries: ZoneEntryInfo* — the
		// caller's buffer, filled on the owner thread (the MechCommand precedent).
		void* out = nullptr;
		int   capacity = 0;
		std::promise<int> done;
	};
	using Command = std::variant<SpawnCommand, RemoveCommand, SaveCommand, StepCommand,
	                             AttachVisualsCommand, ConstantActiveCommand, DebugCommand,
	                             ThermoZoneCommand, MechCommand, EnergymeterCommand,
	                             BondZoneCommand, ZoneCommand>;

	// Atomic drain target: one drain_all() snapshots every dirty settings
	// register AND the FIFO under a SINGLE lock. A setting posted before a
	// make_step is therefore captured in the same snapshot as that make_step —
	// closing the settings-vs-FIFO ordering window in the owner loop (a split
	// drain let a tick run with a stale register). The owner reuses one instance
	// across iterations; reset() clears it (the deque keeps its blocks).
	struct InboxSnapshot {
		std::optional<bool>                              run_state;
		std::optional<int>                               speed_limit;
		std::optional<GravityTarget>                     gravity;        // F6
		std::optional<float>                             gravity_g;      // F11
		std::optional<visual::DisplayModeId>             display_mode;
		std::optional<CameraTarget>                      camera;
		// Per-layer tool channels (D5): brush/hand are independent per layer.
		std::optional<physics_engine::tools::BrushState> brush[INBOX_MAX_LAYERS];
		std::optional<physics_engine::tools::HandState>  hand[INBOX_MAX_LAYERS];
		std::optional<bool>                              monitoring;   // global (applied to all layers)
		std::deque<Command>                              events;

		void reset() {
			run_state.reset();   speed_limit.reset(); gravity.reset();
			gravity_g.reset();   display_mode.reset(); camera.reset();
			for (int L = 0; L < INBOX_MAX_LAYERS; ++L) { brush[L].reset(); hand[L].reset(); }
			monitoring.reset();
			events.clear();
		}
	};

	// ========================================================================
	// CommandInbox — pure transport between the API threads (post side) and the
	// owner thread (drain side); no dispatch here (MainController is the router).
	//
	// Three latest-wins registers (camera / display mode / run state) + the event
	// FIFO. One mutex guards it all — posts are tiny and rare relative to ticks.
	// The condition variable wakes a paused owner on any post; the activity flag
	// is consumed by wait_for_activity (a post landing after the consume re-sets it,
	// so wakeups are never lost).
	// ========================================================================
	class CommandInbox {
	public:
		// --- post side (API threads; brief lock) ---

		void post_camera(const CameraTarget& target) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_camera = target;
				m_camera_dirty = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		void post_display_mode(visual::DisplayModeId mode) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_display_mode = mode;
				m_display_mode_dirty = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		void post_run_state(bool running) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_running = running;
				m_running_dirty = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		void post_speed_limit(int integrations_per_second) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_speed_limit = integrations_per_second;
				m_speed_limit_dirty = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		void post_gravity(const GravityTarget& target) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_gravity = target;
				m_gravity_dirty = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		// F11 self-gravity G (latest-wins: a strength slider posts many).
		void post_gravity_g(float g) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_gravity_g = g;
				m_gravity_g_dirty = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		// F5 tool channels (latest-wins PER LAYER: a 144 fps client posts many
		// per tick, the owner consumes the last before each update). An
		// out-of-range layer is dropped (the API validates first).
		void post_brush(int layer, const physics_engine::tools::BrushState& state) {
			if (layer < 0 || layer >= INBOX_MAX_LAYERS) return;
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_brush[layer] = state;
				m_brush_dirty[layer] = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		void post_hand(int layer, const physics_engine::tools::HandState& state) {
			if (layer < 0 || layer >= INBOX_MAX_LAYERS) return;
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_hand[layer] = state;
				m_hand_dirty[layer] = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		void post_monitoring(bool enabled) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_monitoring = enabled;
				m_monitoring_dirty = true;
				m_activity = true;
			}
			m_cv.notify_one();
		}

		void post_event(Command&& command) {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_events.push_back(std::move(command));
				m_activity = true;
			}
			m_cv.notify_one();
		}

		// Shutdown: wake a paused owner so it can observe the stop flag.
		void wake() {
			{
				std::lock_guard<std::mutex> lock(m_mutex);
				m_activity = true;
			}
			m_cv.notify_all();
		}

		// --- drain side (owner thread) ---

		// Atomic snapshot of every dirty settings register + the whole FIFO
		// under ONE lock hold. Replaces the per-register take_* drains: those
		// released the lock between registers and again before the FIFO, so a
		// setting + a make_step landing in that gap were split across two
		// iterations (the tick ran with a stale register). `out` is reused by
		// the owner across iterations.
		void drain_all(InboxSnapshot& out) {
			out.reset();
			std::lock_guard<std::mutex> lock(m_mutex);
			if (m_running_dirty)      { out.run_state    = m_running;      m_running_dirty = false; }
			if (m_speed_limit_dirty)  { out.speed_limit  = m_speed_limit;  m_speed_limit_dirty = false; }
			if (m_gravity_dirty)      { out.gravity      = m_gravity;      m_gravity_dirty = false; }
			if (m_gravity_g_dirty)    { out.gravity_g    = m_gravity_g;    m_gravity_g_dirty = false; }
			if (m_display_mode_dirty) { out.display_mode = m_display_mode; m_display_mode_dirty = false; }
			if (m_camera_dirty)       { out.camera       = m_camera;       m_camera_dirty = false; }
			for (int L = 0; L < INBOX_MAX_LAYERS; ++L) {
				if (m_brush_dirty[L]) { out.brush[L] = m_brush[L]; m_brush_dirty[L] = false; }
				if (m_hand_dirty[L])  { out.hand[L]  = m_hand[L];  m_hand_dirty[L]  = false; }
			}
			if (m_monitoring_dirty)   { out.monitoring   = m_monitoring;   m_monitoring_dirty = false; }
			while (!m_events.empty()) {
				out.events.push_back(std::move(m_events.front()));
				m_events.pop_front();
			}
		}

		void drain_events(std::deque<Command>& out) {
			std::lock_guard<std::mutex> lock(m_mutex);
			while (!m_events.empty()) {
				out.push_back(std::move(m_events.front()));
				m_events.pop_front();
			}
		}

		// Block until any post since the last consume (paused owner idle wait).
		void wait_for_activity() {
			std::unique_lock<std::mutex> lock(m_mutex);
			m_cv.wait(lock, [this] { return m_activity; });
			m_activity = false;
		}

		// Bounded variant (D5 pacing wait): returns at the deadline OR immediately
		// on any post — commands stay responsive under a speed cap. Consumes the
		// activity flag only if it was set.
		void wait_for_activity_until(std::chrono::steady_clock::time_point deadline) {
			std::unique_lock<std::mutex> lock(m_mutex);
			if (m_cv.wait_until(lock, deadline, [this] { return m_activity; })) {
				m_activity = false;
			}
		}

	private:
		std::mutex              m_mutex;
		std::condition_variable m_cv;
		bool                    m_activity = false;

		CameraTarget          m_camera;
		bool                  m_camera_dirty = false;
		visual::DisplayModeId m_display_mode{};
		bool                  m_display_mode_dirty = false;
		bool                  m_running = false;
		bool                  m_running_dirty = false;
		int                   m_speed_limit = 0;
		bool                  m_speed_limit_dirty = false;
		GravityTarget         m_gravity;
		bool                  m_gravity_dirty = false;
		float                 m_gravity_g = 0.0f;
		bool                  m_gravity_g_dirty = false;
		physics_engine::tools::BrushState m_brush[INBOX_MAX_LAYERS];
		bool                  m_brush_dirty[INBOX_MAX_LAYERS] = {};
		physics_engine::tools::HandState  m_hand[INBOX_MAX_LAYERS];
		bool                  m_hand_dirty[INBOX_MAX_LAYERS] = {};
		bool                  m_monitoring = false;
		bool                  m_monitoring_dirty = false;

		std::deque<Command> m_events;
	};
}
