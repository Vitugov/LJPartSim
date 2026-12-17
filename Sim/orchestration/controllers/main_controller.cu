#include "orchestration/controllers/main_controller.h"
#include "domains/domain_set_controller.h"
#include "orchestration/controllers/simulation_controller.h"
#include "orchestration/controllers/tools_controller.h"
#include "orchestration/controllers/fields_controller.h"
#include "orchestration/controllers/mech_controller.h"
#include "orchestration/controllers/energymeter_controller.h"
#include "orchestration/controllers/zones_controller.h"
#include "orchestration/api/api_error_state.h"
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include "core/common/nvtx_profiling.h"
#include <chrono>

namespace particle_craft::orchestration
{
	namespace {
		// Fail every not-yet-processed command's promise so no API thread is left
		// waiting on a broken future (owner-loop exception / loop exit).
		void failPendingCommands(std::deque<Command>& events)
		{
			for (Command& command : events) {
				try {
					if (auto* save_cmd = std::get_if<SaveCommand>(&command)) {
						save_cmd->done.set_value(false);
					}
					else if (auto* step_cmd = std::get_if<StepCommand>(&command)) {
						step_cmd->done.set_value();
					}
					else if (auto* attach_cmd = std::get_if<AttachVisualsCommand>(&command)) {
						attach_cmd->done.set_value();
					}
					else if (auto* const_cmd = std::get_if<ConstantActiveCommand>(&command)) {
						const_cmd->done.set_value(-1);
					}
					else if (auto* dbg_cmd = std::get_if<DebugCommand>(&command)) {
						dbg_cmd->done.set_value(0);
					}
					else if (auto* zone_cmd = std::get_if<ThermoZoneCommand>(&command)) {
						zone_cmd->done.set_value(-1);
					}
					else if (auto* mech_cmd = std::get_if<MechCommand>(&command)) {
						mech_cmd->done.set_value(0);
					}
					else if (auto* meter_cmd = std::get_if<EnergymeterCommand>(&command)) {
						meter_cmd->done.set_value(0);
					}
					else if (auto* bz_cmd = std::get_if<BondZoneCommand>(&command)) {
						bz_cmd->done.set_value(0);
					}
					else if (auto* fz_cmd = std::get_if<ZoneCommand>(&command)) {
						fz_cmd->done.set_value(0);
					}
				}
				catch (const std::future_error&) {
					// Promise already satisfied (the command that threw mid-dispatch).
				}
			}
			events.clear();
		}
	}
	MainController::MainController(DomainSetController* domain_set, SimulationController* simulation,
	                               ToolsController* tools, FieldsController* fields,
	                               MechController* mech, EnergymeterController* energymeter,
	                               ZonesController* zones)
		: m_domain_set(domain_set)
		, m_simulation(simulation)
		, m_tools(tools)
		, m_fields(fields)
		, m_mech(mech)
		, m_energymeter(energymeter)
		, m_zones(zones)
	{
	}

	MainController::~MainController()
	{
		stop();
	}

	void MainController::start()
	{
		if (m_thread.joinable()) return;
		m_alive.store(true, std::memory_order_relaxed);
		m_thread = std::thread(&MainController::run, this);
	}

	void MainController::stop()
	{
		if (!m_thread.joinable()) return;
		m_alive.store(false, std::memory_order_relaxed);
		m_inbox.wake();
		m_thread.join();
	}

	// ------------------------------------------------------------------------
	// API post side (thin wrappers; called under g_api_mutex)
	// ------------------------------------------------------------------------

	void MainController::post_camera(double world_x, double world_y, double viewport_w, double viewport_h)
	{
		m_inbox.post_camera(CameraTarget{ world_x, world_y, viewport_w, viewport_h });
	}

	void MainController::post_display_mode(visual::DisplayModeId mode)
	{
		m_inbox.post_display_mode(mode);
	}

	void MainController::post_speed_limit(int integrations_per_second)
	{
		m_inbox.post_speed_limit(integrations_per_second);
	}

	void MainController::post_gravity(float gravity_x, float gravity_y)
	{
		m_inbox.post_gravity(GravityTarget{ gravity_x, gravity_y });
	}

	void MainController::post_gravity_g(float g)
	{
		m_inbox.post_gravity_g(g);
	}

	void MainController::post_brush(int layer, const physics_engine::tools::BrushState& state)
	{
		m_inbox.post_brush(layer, state);
	}

	void MainController::post_hand(int layer, const physics_engine::tools::HandState& state)
	{
		m_inbox.post_hand(layer, state);
	}

	void MainController::post_monitoring(bool enabled)
	{
		m_inbox.post_monitoring(enabled);
	}

	int MainController::post_thermo_zone(ThermoZoneCommand::Op op, int layer,
	                                     double x1, double y1, double x2, double y2,
	                                     float target_kin, float coupling)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::post_thermo_zone: owner thread is not running");
			return -1;
		}
		ThermoZoneCommand cmd;
		cmd.op = op;
		cmd.layer = layer;
		cmd.x1 = x1; cmd.y1 = y1; cmd.x2 = x2; cmd.y2 = y2;
		cmd.target_kin = target_kin;
		cmd.coupling = coupling;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();   // the owner drains every iteration and fails leftovers at exit
	}

	int MainController::add_thermo_zone(int layer, double x1, double y1, double x2, double y2,
	                                    float target_kin, float coupling)
	{
		return post_thermo_zone(ThermoZoneCommand::Op::Add, layer, x1, y1, x2, y2, target_kin, coupling);
	}

	int MainController::clear_thermo_zones()
	{
		// ClearAll spans every layer (global reset) — layer field ignored.
		return post_thermo_zone(ThermoZoneCommand::Op::ClearAll, 0, 0.0, 0.0, 0.0, 0.0, 0.0f, 0.0f);
	}

	int MainController::clear_thermo_zones_in_rect(int layer, double x1, double y1, double x2, double y2)
	{
		return post_thermo_zone(ThermoZoneCommand::Op::ClearRect, layer, x1, y1, x2, y2, 0.0f, 0.0f);
	}

	int MainController::add_bond_zone(int layer, double x1, double y1, double x2, double y2)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::add_bond_zone: owner thread is not running");
			return 0;
		}
		BondZoneCommand cmd;
		cmd.layer = layer;
		cmd.x1 = x1; cmd.y1 = y1; cmd.x2 = x2; cmd.y2 = y2;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();   // the owner drains every iteration and fails leftovers at exit
	}

	int MainController::post_mech(MechCommand&& cmd)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::post_mech: owner thread is not running");
			return 0;
		}
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();   // the owner drains every iteration and fails leftovers at exit
	}

	int MainController::post_zone(ZoneCommand&& cmd)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::post_zone: owner thread is not running");
			return 0;
		}
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();   // the owner drains every iteration and fails leftovers at exit
	}

	int MainController::set_energymeter(int stride, int layers, const char* path)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::set_energymeter: owner thread is not running");
			return 0;
		}
		EnergymeterCommand cmd;
		cmd.stride = stride;
		cmd.layers = layers;
		cmd.path = (path != nullptr) ? path : "";
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();
	}

	int MainController::add_mech_body(double cx, double cy, float theta0,
	                                  int anchor_mask, int type_front, int type_back,
	                                  double aperture_d)
	{
		MechCommand cmd;
		cmd.op = MechCommand::Op::AddBody;
		cmd.cx = cx; cmd.cy = cy;
		cmd.theta0 = theta0;
		cmd.anchor_mask = static_cast<uint32_t>(anchor_mask);
		cmd.type_front = type_front;
		cmd.type_back = type_back;
		cmd.aperture_d = aperture_d;
		return post_mech(std::move(cmd));
	}

	int MainController::get_mech_objects(void* buffer, int capacity)
	{
		MechCommand cmd;
		cmd.op = MechCommand::Op::Query;
		cmd.out = buffer;
		cmd.capacity = capacity;
		return post_mech(std::move(cmd));
	}

	int MainController::remove_mech_object(int object_id)
	{
		MechCommand cmd;
		cmd.op = MechCommand::Op::Remove;
		cmd.object_id = object_id;
		return post_mech(std::move(cmd));
	}

	int MainController::set_mech_drive(int object_id, int dof, float target, float gain)
	{
		MechCommand cmd;
		cmd.op = MechCommand::Op::SetDrive;
		cmd.object_id = object_id;
		cmd.drive_dof = static_cast<uint32_t>(dof);
		cmd.drive_target = target;
		cmd.drive_gain = gain;
		return post_mech(std::move(cmd));
	}

	int MainController::clear_mech_drive(int object_id)
	{
		MechCommand cmd;
		cmd.op = MechCommand::Op::ClearDrive;
		cmd.object_id = object_id;
		return post_mech(std::move(cmd));
	}

	int MainController::set_mech_spark(int object_id, float energy, int updates)
	{
		MechCommand cmd;
		cmd.op = MechCommand::Op::SetSpark;
		cmd.object_id = object_id;
		cmd.spark_energy = energy;
		cmd.spark_updates = updates;
		return post_mech(std::move(cmd));
	}

	int MainController::clear_mech_spark(int object_id)
	{
		MechCommand cmd;
		cmd.op = MechCommand::Op::ClearSpark;
		cmd.object_id = object_id;
		return post_mech(std::move(cmd));
	}

	void MainController::play()
	{
		m_running_requested.store(true, std::memory_order_relaxed);
		m_inbox.post_run_state(true);
	}

	void MainController::pause()
	{
		m_running_requested.store(false, std::memory_order_relaxed);
		m_inbox.post_run_state(false);
	}

	void MainController::make_step()
	{
		// Liveness guard: posting to a dead owner would block on the future forever.
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::make_step: owner thread is not running");
			return;
		}
		StepCommand step;
		std::future<void> done = step.done.get_future();
		m_inbox.post_event(Command{ std::move(step) });
		done.wait();   // the owner drains every iteration and fails leftovers at exit
	}

	void MainController::spawn(int layer, std::vector<core::shared::SpawnMoleculeRequest>&& requests,
	                           std::vector<core::shared::SpawnBondRequest>&& bonds)
	{
		m_inbox.post_event(Command{ SpawnCommand{ std::move(requests), layer, std::move(bonds) } });
	}

	void MainController::remove(int layer, double x1, double y1, double x2, double y2)
	{
		m_inbox.post_event(Command{ RemoveCommand{ x1, y1, x2, y2, layer } });
	}

	int MainController::post_constant_active(ConstantActiveCommand::Op op,
	                                       double x1, double y1, double x2, double y2)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::post_constant_active: owner thread is not running");
			return -1;
		}
		ConstantActiveCommand cmd;
		cmd.op = op;
		cmd.x1 = x1; cmd.y1 = y1; cmd.x2 = x2; cmd.y2 = y2;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();   // the owner drains every iteration and fails leftovers at exit
	}

	int MainController::set_constant_active(double x1, double y1, double x2, double y2)
	{
		return post_constant_active(ConstantActiveCommand::Op::Set, x1, y1, x2, y2);
	}

	int MainController::clear_constant_active(double x1, double y1, double x2, double y2)
	{
		return post_constant_active(ConstantActiveCommand::Op::Clear, x1, y1, x2, y2);
	}

	int MainController::clear_all_constant_active()
	{
		return post_constant_active(ConstantActiveCommand::Op::ClearAll, 0.0, 0.0, 0.0, 0.0);
	}

	int MainController::post_debug(DebugCommand::Op op, const char* path, int layer)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::post_debug: owner thread is not running");
			return 0;
		}
		DebugCommand cmd;
		cmd.op = op;
		cmd.layer = layer;
		if (path != nullptr) cmd.path = path;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();   // the owner drains every iteration and fails leftovers at exit
	}

	int MainController::debug_prepare_lj(int layer)
	{
		return post_debug(DebugCommand::Op::PrepareLJ, nullptr, layer);
	}

	int MainController::debug_run_lj_and_dump(const char* path)
	{
		return post_debug(DebugCommand::Op::RunLJAndDump, path);
	}

	int MainController::debug_dump_molecules(const char* path, int layer)
	{
		return post_debug(DebugCommand::Op::DumpMolecules, path, layer);
	}

	int MainController::debug_dump_field_accel(const char* path, int layer)
	{
		return post_debug(DebugCommand::Op::DumpFieldAccel, path, layer);
	}

	int MainController::debug_dump_bonds(const char* path, int layer)
	{
		return post_debug(DebugCommand::Op::DumpBonds, path, layer);
	}

	int MainController::debug_dump_bond_prep(const char* path, int layer)
	{
		return post_debug(DebugCommand::Op::DumpBondPrep, path, layer);
	}

	int MainController::debug_dump_content(const char* path, int layer)
	{
		return post_debug(DebugCommand::Op::DumpContent, path, layer);
	}

	int MainController::debug_dump_palette(const char* path, int layer)
	{
		return post_debug(DebugCommand::Op::DumpPalette, path, layer);
	}

	int MainController::debug_dump_bond_segments(const char* path, int layer)
	{
		return post_debug(DebugCommand::Op::DumpBondSegments, path, layer);
	}

	int MainController::debug_refresh(int count)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::debug_refresh: owner thread is not running");
			return 0;
		}
		DebugCommand cmd;
		cmd.op = DebugCommand::Op::Refresh;
		cmd.count = count;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();
	}

	int MainController::debug_stamp_tracked(int layer, double x, double y, unsigned id)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::debug_stamp_tracked: owner thread is not running");
			return 0;
		}
		DebugCommand cmd;
		cmd.op = DebugCommand::Op::StampTracked;
		cmd.layer = layer;
		cmd.x = x; cmd.y = y;
		cmd.tracked_id = id;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();
	}

	int MainController::debug_query_tracked(int layer, unsigned id, TrackedDebugQuery& out)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::debug_query_tracked: owner thread is not running");
			return 0;
		}
		DebugCommand cmd;
		cmd.op = DebugCommand::Op::QueryTracked;
		cmd.layer = layer;
		cmd.tracked_id = id;
		cmd.out = &out;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();
	}

	int MainController::debug_seed_e_int(int layer, unsigned salt)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::debug_seed_e_int: owner thread is not running");
			return 0;
		}
		DebugCommand cmd;
		cmd.op = DebugCommand::Op::SeedEInt;
		cmd.layer = layer;
		cmd.tracked_id = salt;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		return done.get();
	}

	int MainController::debug_collision_counters(unsigned* committed, unsigned* dropped)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::debug_collision_counters: owner thread is not running");
			return 0;
		}
		unsigned out[2] = { 0, 0 };
		DebugCommand cmd;
		cmd.op = DebugCommand::Op::CollisionCounters;
		cmd.out = out;
		std::future<int> done = cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(cmd) });
		const int ok = done.get();
		if (committed != nullptr) *committed = out[0];
		if (dropped != nullptr) *dropped = out[1];
		return ok;
	}

	bool MainController::save(const std::filesystem::path& dir)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::save: owner thread is not running");
			return false;
		}
		SaveCommand save_cmd;
		save_cmd.dir = dir;
		std::future<bool> done = save_cmd.done.get_future();
		m_inbox.post_event(Command{ std::move(save_cmd) });
		return done.get();
	}

	void MainController::attach_visuals(visual::SnapshotPublisher* publisher)
	{
		if (!m_alive.load(std::memory_order_relaxed)) {
			LOG_ERROR("MainController::attach_visuals: owner thread is not running");
			return;
		}
		AttachVisualsCommand attach{ publisher, {} };
		std::future<void> done = attach.done.get_future();
		m_inbox.post_event(Command{ std::move(attach) });
		done.wait();
	}

	// ------------------------------------------------------------------------
	// Owner loop
	// ------------------------------------------------------------------------

	void MainController::apply_spawn(SpawnCommand& command)
	{
		const int count = static_cast<int>(command.requests.size());
		if (count == 0) return;
		// Results are owner-side scratch: the API already returned its optimistic
		// statuses at post time (enqueue + return contract, decoupling iter1).
		std::vector<core::shared::SpawnResult> scratch(count);
		m_domain_set->spawn_molecules(command.layer, command.requests.data(), count, scratch.data(),
			command.bonds.empty() ? nullptr : command.bonds.data(),
			static_cast<int>(command.bonds.size()));
	}

	void MainController::run()
	{
		LOG_MESSAGE("MainController: owner thread started (Paused)");
		// Reused across iterations (no per-iteration allocation) — drain_all
		// resets it and refills; the deque keeps its blocks.
		InboxSnapshot snap;

		while (m_alive.load(std::memory_order_relaxed)) {
			// Paused idle: sleep until any post (play/step/camera/content/save/stop).
			// While a rebuild load is in flight the swap completes with NO inbox
			// activity — keep polling with a short nap instead of sleeping. Same for
			// staged-but-not-started rebuild input (constant-active changes land in
			// the FIFO after the poll step of their iteration).
			if (m_state == RunState::Paused) {
				if (m_domain_set->rebuild_in_flight() || m_domain_set->rebuild_pending()) {
					std::this_thread::sleep_for(std::chrono::milliseconds(1));
				} else {
					m_inbox.wait_for_activity();
				}
				if (!m_alive.load(std::memory_order_relaxed)) break;
			}

			// Owner-loop failure barrier: an escaping exception (a CUDA error in a
			// tick, storage I/O, ...) must not kill the thread. Record it as the
			// sticky last-error, fail this iteration's pending commands, and drop
			// to Paused — the world stays alive and observable; the client sees
			// the error via SimAPI_GetLastError.
			try {
				run_iteration(snap);
			}
			catch (const gcore::CudaError& e) {
				LOG_ERROR(std::string("MainController: owner iteration failed: ") + e.what());
				core::ApiErrorState::instance().set(static_cast<int>(e.code()), e.what());
				failPendingCommands(snap.events);
				m_state = RunState::Paused;
				m_running_requested.store(false, std::memory_order_relaxed);
			}
			catch (const std::exception& e) {
				LOG_ERROR(std::string("MainController: owner iteration failed: ") + e.what());
				core::ApiErrorState::instance().set(-1, e.what());
				failPendingCommands(snap.events);
				m_state = RunState::Paused;
				m_running_requested.store(false, std::memory_order_relaxed);
			}
		}

		// Loop exit: commands posted after the last drain would otherwise leave
		// API threads waiting on broken futures.
		snap.events.clear();
		m_inbox.drain_events(snap.events);
		failPendingCommands(snap.events);

		LOG_MESSAGE("MainController: owner thread stopped");
	}

	void MainController::run_iteration(InboxSnapshot& snap)
	{
		PC_NVTX_SCOPE("owner_iteration");

			// Did anything change what render should show? (paused-state refresh)
			bool visual_dirty = false;

			// Atomic drain: every dirty settings register AND the FIFO in ONE
			// snapshot under a single lock. A setting posted before a make_step is
			// captured together with it, so the tick never runs with a stale
			// register (closes the settings-vs-FIFO ordering window that let e.g.
			// SetGravityG(0) apply one step late).
			m_inbox.drain_all(snap);

			// -- settings registers (latest-wins), applied in the prior order --
			if (snap.run_state) {
				m_state = *snap.run_state ? RunState::Running : RunState::Paused;
			}
			if (snap.speed_limit) {
				m_simulation->set_speed_limit(*snap.speed_limit);
			}
			if (snap.gravity) {
				// F6: enqueue the H2D on the sim stream — applied from the next
				// update (never mid-update; physics only, no visual refresh).
				m_simulation->set_gravity(snap.gravity->x, snap.gravity->y);
				// Energymeter context mirror (u_ext fingerprint rides every
				// W record) — same event point as the physics write.
				if (m_energymeter != nullptr) {
					m_energymeter->set_gravity(snap.gravity->x, snap.gravity->y);
				}
			}
			// F11: runtime self-gravity G (host scalar; applied at the next
			// tick's fields prepare/apply — no device write needed).
			if (snap.gravity_g && m_fields != nullptr) {
				m_fields->set_gravity_g(*snap.gravity_g);
			}
			// F5 tool channels (D3/D5): latch the latest state per layer (consumed
			// by the next tick). Monitoring is global — applied to every layer.
			if (m_tools != nullptr) {
				for (int L = 0; L < INBOX_MAX_LAYERS; ++L) {
					if (snap.brush[L]) m_tools->set_brush(L, *snap.brush[L]);
					if (snap.hand[L])  m_tools->set_hand(L, *snap.hand[L]);
				}
				if (snap.monitoring) {
					for (int L = 0; L < m_tools->layer_count(); ++L)
						m_tools->set_monitoring(L, *snap.monitoring);
				}
			}

			if (snap.display_mode) {
				m_simulation->set_display_mode(*snap.display_mode);
				visual_dirty = true;
			}

			if (snap.camera) {
				// D3: store the absolute target (latest-wins); the machine below
				// starts/completes the rebuild without blocking on storage.
				m_domain_set->request_rebuild(snap.camera->world_x, snap.camera->world_y,
				                             snap.camera->viewport_w, snap.camera->viewport_h);
			}

			// Drive the deferred-rebuild machine EVERY iteration (an in-flight load
			// completes without any inbox activity). A swap changes what render
			// should show -> refresh while paused.
			{
				PC_NVTX_SCOPE("owner_rebuild_poll");
				if (m_domain_set->poll_and_apply()) {
					visual_dirty = true;
					// F5: active-set indices changed — the compact stamp list is
					// stale (refreshed on the next tick's prepare).
					if (m_tools != nullptr) m_tools->on_rebuild_applied();
					// M3: mech residency (bodies + tunnel footprints) re-resolves
					// on the next tick's prepare, same lazy pattern.
					if (m_mech != nullptr) m_mech->on_rebuild_applied();
					// Zones: coverage + active areas re-resolve the same way.
					if (m_zones != nullptr) m_zones->on_rebuild_applied();
				}
			}

			// -- event FIFO (strict order; from the same atomic snapshot) --
			for (Command& command : snap.events) {
				if (auto* spawn_cmd = std::get_if<SpawnCommand>(&command)) {
					apply_spawn(*spawn_cmd);
					visual_dirty = true;
				}
				else if (auto* remove_cmd = std::get_if<RemoveCommand>(&command)) {
					m_domain_set->remove_molecules(remove_cmd->layer,
					                              remove_cmd->x1, remove_cmd->y1,
					                              remove_cmd->x2, remove_cmd->y2);
					visual_dirty = true;
				}
				else if (auto* bz_cmd = std::get_if<BondZoneCommand>(&command)) {
					// S4: forced-formation zone — synchronous covered-cell count
					// (0 = plain world / budget / nothing covered).
					const int covered = (m_tools != nullptr)
						? m_tools->add_bond_zone(bz_cmd->layer,
							bz_cmd->x1, bz_cmd->y1, bz_cmd->x2, bz_cmd->y2)
						: 0;
					bz_cmd->done.set_value(covered);
				}
				else if (auto* save_cmd = std::get_if<SaveCommand>(&command)) {
					// M9: mech.json with a FRESH pose readback, inside the same
					// barrier (owner thread, no tick in between).
					if (m_mech != nullptr) m_mech->save_to(save_cmd->dir);
					// zones.json with fresh totals + the zone clock, same barrier.
					if (m_zones != nullptr) m_zones->save_to(save_cmd->dir);
					// Barrier up to the D2H snapshot (sim does not step meanwhile);
					// compression + file writes continue on a background thread.
					save_cmd->done.set_value(m_domain_set->save_worlds(save_cmd->dir));
				}
				else if (auto* step_cmd = std::get_if<StepCommand>(&command)) {
					if (m_state == RunState::Paused) {
						m_simulation->update();
						visual_dirty = false;   // the tick published; later events re-set it
					} else {
						LOG_WARNING("MainController: make_step ignored while Running");
					}
					step_cmd->done.set_value();
				}
				else if (auto* attach_cmd = std::get_if<AttachVisualsCommand>(&command)) {
					// G1: wire the publisher into the tick (single-writer: only here,
					// on the owner). Refresh so the snapshot covers the current world.
					m_simulation->attach_publisher(attach_cmd->publisher);
					visual_dirty = true;
					attach_cmd->done.set_value();
				}
				else if (auto* const_cmd = std::get_if<ConstantActiveCommand>(&command)) {
					// Constant-active zone edit: the registry/pending update is
					// synchronous; the activation/removal itself rides the next
					// rebuild (the paused-wait condition polls while one is pending).
					int result = 0;
					switch (const_cmd->op) {
					case ConstantActiveCommand::Op::Set:
						result = m_domain_set->set_constant_active(
							const_cmd->x1, const_cmd->y1, const_cmd->x2, const_cmd->y2);
						break;
					case ConstantActiveCommand::Op::Clear:
						result = m_domain_set->clear_constant_active(
							const_cmd->x1, const_cmd->y1, const_cmd->x2, const_cmd->y2);
						break;
					case ConstantActiveCommand::Op::ClearAll:
						result = m_domain_set->clear_all_constant_active();
						break;
					}
					m_const_active_count.store(m_domain_set->constant_active_count(),
					                           std::memory_order_relaxed);
					const_cmd->done.set_value(result);
				}
				else if (auto* zone_cmd = std::get_if<ThermoZoneCommand>(&command)) {
					// F5 zone stamps: synchronous map mutation (the device list
					// refreshes on the next tick's prepare). No visual refresh —
					// zones are a physics boundary condition, not render state.
					int result = -1;
					if (m_tools != nullptr) {
						switch (zone_cmd->op) {
						case ThermoZoneCommand::Op::Add:
							result = m_tools->add_zone(zone_cmd->layer, zone_cmd->x1, zone_cmd->y1,
								zone_cmd->x2, zone_cmd->y2,
								zone_cmd->target_kin, zone_cmd->coupling);
							break;
						case ThermoZoneCommand::Op::ClearRect:
							result = m_tools->clear_zones_in_rect(zone_cmd->layer, zone_cmd->x1, zone_cmd->y1,
								zone_cmd->x2, zone_cmd->y2);
							break;
						case ThermoZoneCommand::Op::ClearAll:
							// Global reset: clear every layer, sum the counts.
							result = 0;
							for (int L = 0; L < m_tools->layer_count(); ++L)
								result += m_tools->clear_all_zones(L);
							break;
						}
					}
					zone_cmd->done.set_value(result);
				}
				else if (auto* mech_cmd = std::get_if<MechCommand>(&command)) {
					// M8 mech objects: synchronous registry mutation on the owner
					// (two-layer validated at the API surface; the controller
					// validates residency / capacity / type). No visual refresh —
					// bodies materialize via spawn (M2) which refreshes itself.
					int result = 0;
					if (m_mech != nullptr) {
						switch (mech_cmd->op) {
						case MechCommand::Op::AddBody:
							result = m_mech->add_body(mech_cmd->anchor_mask,
								mech_cmd->cx, mech_cmd->cy, mech_cmd->theta0,
								mech_cmd->type_front, mech_cmd->type_back,
								mech_cmd->aperture_d);
							break;
						case MechCommand::Op::Query:
							result = m_mech->query_objects(
								static_cast<core::shared::MechObjectInfo*>(mech_cmd->out),
								mech_cmd->capacity);
							break;
						case MechCommand::Op::Remove:
							result = m_mech->remove_object(mech_cmd->object_id);
							break;
						case MechCommand::Op::SetDrive:
							result = m_mech->set_drive(mech_cmd->object_id,
								mech_cmd->drive_dof, mech_cmd->drive_target,
								mech_cmd->drive_gain);
							break;
						case MechCommand::Op::ClearDrive:
							result = m_mech->clear_drive(mech_cmd->object_id);
							break;
						case MechCommand::Op::SetSpark:
							result = m_mech->set_spark(mech_cmd->object_id,
								mech_cmd->spark_energy, mech_cmd->spark_updates);
							break;
						case MechCommand::Op::ClearSpark:
							result = m_mech->clear_spark(mech_cmd->object_id);
							break;
						}
					}
					mech_cmd->done.set_value(result);
				}
				else if (auto* fz_cmd = std::get_if<ZoneCommand>(&command)) {
					// Feed / sink zones: synchronous registry mutation on the
					// owner (pure-math validation at the API surface; identity,
					// types, capacity and the density caps in the controller).
					// The device registry re-uploads at the tick-boundary
					// refresh. No visual refresh — a boundary condition.
					int result = 0;
					if (m_zones != nullptr) {
						switch (fz_cmd->op) {
						case ZoneCommand::Op::Add:
							result = m_zones->add_zone(fz_cmd->kind, fz_cmd->layer,
								fz_cmd->x1, fz_cmd->y1, fz_cmd->x2, fz_cmd->y2,
								fz_cmd->entries.data(), static_cast<int>(fz_cmd->entries.size()),
								fz_cmd->velocity_x, fz_cmd->velocity_y, fz_cmd->thermal_speed,
								fz_cmd->buffer_temperature, fz_cmd->period);
							break;
						case ZoneCommand::Op::SetEntries:
							result = m_zones->set_entries(fz_cmd->zone_id,
								fz_cmd->entries.data(), static_cast<int>(fz_cmd->entries.size()));
							break;
						case ZoneCommand::Op::SetEnabled:
							result = m_zones->set_enabled(fz_cmd->zone_id, fz_cmd->enabled);
							break;
						case ZoneCommand::Op::Remove:
							result = m_zones->remove_zone(fz_cmd->zone_id);
							break;
						case ZoneCommand::Op::ClearAll:
							result = m_zones->clear_all();
							break;
						case ZoneCommand::Op::Query:
							result = m_zones->query(
								static_cast<core::shared::ZoneInfo*>(fz_cmd->out), fz_cmd->capacity);
							break;
						case ZoneCommand::Op::QueryEntries:
							result = m_zones->query_entries(fz_cmd->zone_id,
								static_cast<core::shared::ZoneEntryInfo*>(fz_cmd->out),
								fz_cmd->capacity);
							break;
						}
					}
					fz_cmd->done.set_value(result);
				}
				else if (auto* meter_cmd = std::get_if<EnergymeterCommand>(&command)) {
					// Energymeter: synchronous owner-side apply (file open/close,
					// flow reset, POD update). FIFO — ordered vs make_step in the
					// same snapshot. No visual refresh (pure observer).
					const int result = (m_energymeter != nullptr)
						? m_energymeter->apply(meter_cmd->stride, meter_cmd->layers,
						                       meter_cmd->path)
						: 0;
					meter_cmd->done.set_value(result);
				}
				else if (auto* dbg_cmd = std::get_if<DebugCommand>(&command)) {
					// L12: the gate tests the APPLIED owner state (not the requested
					// atomic) — running here, between ticks, restores single-writer:
					// no in-flight tick can race the prep freeze / debug launches.
					if (m_state != RunState::Paused) {
						LOG_ERROR("MainController: debug command requires Paused (call SimAPI_Pause first)");
						dbg_cmd->done.set_value(0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::PrepareLJ) {
						m_simulation->debug_prepare_lj(dbg_cmd->layer);
						dbg_cmd->done.set_value(1);
					}
					else if (dbg_cmd->op == DebugCommand::Op::DumpMolecules) {
						dbg_cmd->done.set_value(
							m_simulation->debug_dump_molecules(dbg_cmd->path.c_str(), dbg_cmd->layer) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::DumpFieldAccel) {
						dbg_cmd->done.set_value(
							m_simulation->debug_dump_field_accel(dbg_cmd->path.c_str(), dbg_cmd->layer) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::DumpBonds) {
						dbg_cmd->done.set_value(
							m_simulation->debug_dump_bonds(dbg_cmd->path.c_str(), dbg_cmd->layer) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::DumpBondPrep) {
						dbg_cmd->done.set_value(
							m_simulation->debug_dump_bond_prep(dbg_cmd->path.c_str(), dbg_cmd->layer) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::DumpContent) {
						dbg_cmd->done.set_value(
							m_simulation->debug_dump_content(dbg_cmd->path.c_str(), dbg_cmd->layer) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::DumpPalette) {
						dbg_cmd->done.set_value(
							m_simulation->debug_dump_palette(dbg_cmd->path.c_str(), dbg_cmd->layer) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::DumpBondSegments) {
						dbg_cmd->done.set_value(
							m_simulation->debug_dump_bond_segments(dbg_cmd->path.c_str(), dbg_cmd->layer) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::Refresh) {
						dbg_cmd->done.set_value(
							m_simulation->debug_refresh(dbg_cmd->count) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::StampTracked) {
						dbg_cmd->done.set_value(
							m_simulation->debug_stamp_tracked(dbg_cmd->layer, dbg_cmd->x, dbg_cmd->y,
								static_cast<uint16_t>(dbg_cmd->tracked_id)) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::QueryTracked) {
						auto* out = static_cast<TrackedDebugQuery*>(dbg_cmd->out);
						dbg_cmd->done.set_value(out != nullptr &&
							m_simulation->debug_query_tracked(dbg_cmd->layer,
								static_cast<uint16_t>(dbg_cmd->tracked_id), *out) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::CollisionCounters) {
						auto* out = static_cast<unsigned*>(dbg_cmd->out);
						dbg_cmd->done.set_value(out != nullptr &&
							m_simulation->debug_collision_counters(out[0], out[1]) ? 1 : 0);
					}
					else if (dbg_cmd->op == DebugCommand::Op::SeedEInt) {
						dbg_cmd->done.set_value(
							m_simulation->debug_seed_e_int(dbg_cmd->layer, dbg_cmd->tracked_id));
					}
					else {
						dbg_cmd->done.set_value(
							m_simulation->debug_run_lj_and_dump(dbg_cmd->path.c_str()) ? 1 : 0);
					}
				}
			}

			// -- step / paused refresh --
			if (m_state == RunState::Running) {
				const auto wait = m_simulation->time_until_next_tick();
				if (wait > std::chrono::steady_clock::duration::zero()) {
					// Speed cap (D5): responsive bounded wait — any post wakes us to
					// process commands immediately; the slice caps the oversleep and
					// keeps the rebuild machine polled while a load is in flight.
					const auto slice = m_domain_set->rebuild_in_flight()
						? std::chrono::milliseconds(1)
						: std::chrono::milliseconds(10);
					const auto bounded = (wait < std::chrono::steady_clock::duration(slice)) ? wait
					                   : std::chrono::steady_clock::duration(slice);
					m_inbox.wait_for_activity_until(std::chrono::steady_clock::now() + bounded);
				} else {
					m_simulation->update();
				}
			}
			else if (visual_dirty) {
				// One-shot PauseLive body: prep + publish (no integration) so the
				// snapshot covers the new camera / edited content while frozen.
				m_simulation->refresh();
			}
	}
}
