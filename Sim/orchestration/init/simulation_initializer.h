#pragma once

#include "infinite_gpu_world.h"
#include "physics/world_simulation_manager.h"
#include "domains/domain_set_controller.h"
#include <memory>
#include "orchestration/controllers/simulation_controller.h"
#include "orchestration/controllers/main_controller.h"
#include "orchestration/controllers/tools_controller.h"
#include "orchestration/controllers/fields_controller.h"
#include "orchestration/controllers/reactions_controller.h"
#include "orchestration/controllers/mech_controller.h"
#include "orchestration/controllers/energymeter_controller.h"
#include "orchestration/controllers/zones_controller.h"
#include "shared_structures.h"
#include "gcore/log_session.h"
#include "orchestration/init/lookup_manager.h"
#include "data_set/structures/lookup_tables.h"
#include "core/log/gpu_log_session.h"
#include "core/substances/substances_data.h"
#include "data_set/structures/workspace_layout.h"
#include "data_set/structures/content_layout.h"

namespace particle_craft::substances { class SubstanceCatalog; class ReactionCatalog; }
namespace particle_craft::visual { class SnapshotBuffer; class SnapshotPublisher; class UnityBufferFiller; }
namespace particle_craft::domains_management::content { class DomainContentEditor; }

namespace particle_craft::orchestration
{
	class SimulationInitializer {
	private:
		bool initialized;
		// Dedicated sim stream (D1a): all step phases + spawn/remove + gather run on it.
		// Created and owned here (D1b Q8 decision); injected into the consumers.
		cudaStream_t m_sim_stream = nullptr;
		// Per-slot render layer count (from DomainTopology at init) — needed when the
		// visual stack is created later, at graphics-init time (G1).
		int m_layer_count = 1;
		// The settings this world was initialized with (plain copy; the worldgen
		// JSON pointer inside is dead after initialize and must not be read).
		// Kept for the graphics step's VRAM gate (vram_budget.h).
		core::shared::SimSettings m_settings{};
		std::unique_ptr<gcore::log::LogSession> log_session;
		std::shared_ptr<core::log::GpuLogSession> gpu_log_session;
		std::unique_ptr<lookup::LookupManager> lookup_manager;
		std::shared_ptr<data_set::LookupTables> lookup_tables;
		// F6: host->device writer for the physics constants (runtime gravity).
		// Owned here (lifetime = the lookup block's); used by SimulationController.
		std::unique_ptr<data_set::PhysicsConstantsChannel> m_physics_constants_channel;
		std::unique_ptr<physics_engine::WorldSimulationManager> simulation_mgr;
		// The domain system lives behind the library facade (Block 4): shared
		// active tables + per-world paged storage + the rebuild machine.
		std::unique_ptr<igw::InfiniteGpuWorld> m_world;
		// The slot-block layouts computed at initialize_world from the settings
		// enabled flags (bond has no controller yet — its section offsets live
		// here and are handed to the wiring + SimulationController; the field
		// sections keep their FieldsController home).
		data_set::WorkspaceLayout m_workspace_layout;
		data_set::ContentLayout m_content_layout;
		std::unique_ptr<domains_management::content::DomainContentEditor> domain_content_editor;
		std::unique_ptr<DomainSetController> domain_set_controller;
		// F5 runtime region tools (zones/brush/hand + temperature field).
		std::unique_ptr<ToolsController> tools_controller;
		// F11/F12 field module (self-gravity + Coulomb): tables, grid buffers,
		// runtime G. Consumed per tick by SimulationController.
		std::unique_ptr<FieldsController> fields_controller;
		// F13 reactions: rule tables + per-domain workspaces.
		std::unique_ptr<ReactionsController> reactions_controller;
		// Mech objects (tunnel / axis / pin, M3): world registry + mech.json.
		std::unique_ptr<MechController> mech_controller;
		// Feed / sink zones: world registry + zones.json.
		std::unique_ptr<ZonesController> zones_controller;
		// Energymeter: the meter channel (second gpu_log session) + output
		// file + stride/layers state; accumulators live in DomainWorkspace.
		std::unique_ptr<EnergymeterController> energymeter_controller;
		std::unique_ptr<visual::SnapshotBuffer> snapshot_buffer;
		std::unique_ptr<visual::SnapshotPublisher> snapshot_publisher;
		std::unique_ptr<visual::UnityBufferFiller> unity_buffer_filler;
		std::unique_ptr<SimulationController> simulation_controller;
		std::unique_ptr<MainController> main_controller;

		void initialize_log_manager();
		void initialize_gpu_log_manager();
		void initialize_lookup_tables(const substances::SubstancesData& substances_data);
		void initialize_world(const core::shared::WorldGenerationSettings worldGenerationSettings,
			const substances::SubstancesData& substances_data, bool two_layers, int active_max,
			bool gravity_enabled, bool coulomb_enabled, bool bond_enabled);
		void initialize_simulation_manager(bool open_boundary);
		void initialize_domain_set_controller(
			domains_management::content::DomainContentEditor* content_editor,
			int invisible_halo_margin
		);
		void initialize_simulation_controller(
			physics_engine::WorldSimulationManager* simulation_manager,
			DomainSetController* camera
		);
		// Write substances.json + settings.json into the cache folder (after the
		// storage controller — and therefore the cache dir — exist).
		void persist_session_files(const core::shared::SimSettings& settings,
			const substances::SubstanceCatalog& catalog,
			const substances::ReactionCatalog& reactions);

	public:
		SimulationInitializer();
		~SimulationInitializer();

		void initialize(const core::shared::SimSettings& settings,
			const substances::SubstanceCatalog& catalog,
			const substances::ReactionCatalog& reactions);
		void shutdown();

		// G1 graphics step: create the visual stack (SnapshotBuffer + SnapshotPublisher +
		// UnityBufferFiller) and register the interop buffers (null buffers legal —
		// snapshot-only mode for tests). One-shot; returns the publisher for the owner-side
		// attach, or nullptr if already created. Runs on the API thread (allocations only;
		// the publisher pointer is attached to the tick on the owner thread by the caller).
		visual::SnapshotPublisher* create_visuals(
			const core::shared::UnityRenderSettings& render_settings,
			const core::shared::SimVisualSettings& visual_settings);

		physics_engine::WorldSimulationManager* get_simulation_manager() const { return simulation_mgr.get(); }
		igw::InfiniteGpuWorld* get_world() const { return m_world.get(); }
		DomainSetController* get_domain_set_controller() const { return domain_set_controller.get(); }
		visual::UnityBufferFiller* get_unity_buffer_filler() const { return unity_buffer_filler.get(); }
		SimulationController* get_simulation_controller() const { return simulation_controller.get(); }
		MainController* get_main_controller() const { return main_controller.get(); }
		ToolsController* get_tools_controller() const { return tools_controller.get(); }
		FieldsController* get_fields_controller() const { return fields_controller.get(); }
		MechController* get_mech_controller() const { return mech_controller.get(); }
		ZonesController* get_zones_controller() const { return zones_controller.get(); }
		core::log::GpuLogSession* get_gpu_log_session() const { return gpu_log_session.get(); }
		int get_layer_count() const { return m_layer_count; }
		// Bond subsystem presence (init-time; the content-layout offset IS the
		// flag — the m_bond_off gate convention). Consumers: the О9 mech-API
		// reject (bonds × mech is out of scope until the tunnel carries the
		// bond payload).
		bool bond_enabled() const { return m_content_layout.bond_off != 0; }

		bool is_initialized() const { return initialized; }
	};
}
