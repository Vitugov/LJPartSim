#pragma once

#include <filesystem>
#include <vector>
#include <cstdint>
#include "core/common/global_position.h"
#include "core/common/camera_info.h"
#include "core/domain_grid_rect.h"
#include "shared_structures.h"
#include "infinite_gpu_world.h"


// Forward declaration (pointer member only)
namespace particle_craft::domains_management::content { class DomainContentEditor; }


namespace particle_craft::orchestration
{
	// CAMERA ADAPTER over the igw::InfiniteGpuWorld facade (Block 4): owns the
	// applied camera state and translates CameraInfo -> active-domain rect
	// (halo margin applied here — the library contract is "what you request is
	// what is active"); molecule content edits are delegated to DomainContentEditor.
	//
	// The D3 deferred-rebuild state machine lives INSIDE the library now
	// (request_target / poll_and_apply); this adapter maps the library's target
	// tickets back to the cameras they were built from, so set_camera_info is
	// stamped exactly on the swap that applied that camera's rect (latest-wins
	// coalescing preserved: superseded tickets never apply and are pruned).
	class DomainSetController {
	private:
		igw::InfiniteGpuWorld* m_world;                                     // non-owning
		domains_management::content::DomainContentEditor* content_editor;  // molecule content edits (delegate)
		int invisible_halo_domains_margin;

		// Applied set-camera: the camera the CURRENT active set was built for (the
		// publisher's set_camera stamp). Updated on successful swap only.
		core::common::CameraInfo set_camera_info;
		int current_world_index;

		// Ticket -> camera of the requested target (pending + in-flight; pruned
		// on apply). Bounded: one pending + one flight at any time.
		std::vector<std::pair<uint64_t, core::common::CameraInfo>> m_ticket_cameras;

		uint64_t post_target(const core::common::CameraInfo& camera, int world_index);

	public:
		DomainSetController(
			igw::InfiniteGpuWorld* world,
			domains_management::content::DomainContentEditor* content_editor,
			const int invisible_halo_margin,
			const int world_index = 0
		);

		// Store the latest absolute camera target (latest-wins; the library
		// coalesces naturally — deltas are computed against the applied state).
		void request_rebuild(double world_x, double world_y, double viewport_width, double viewport_height);

		// Drive the library machine one step; stamp set_camera_info when a swap
		// applied. Called every owner iteration. Returns true if a swap was
		// applied (render-visible change).
		bool poll_and_apply();

		// True while a load is in flight — the owner must keep polling instead of
		// sleeping on the inbox.
		bool rebuild_in_flight() const { return m_world->rebuild_in_flight(); }

		// True when the machine has staged input it has not consumed yet — the
		// paused owner must keep polling instead of sleeping on the inbox.
		bool rebuild_pending() const { return m_world->rebuild_pending(); }

		// Constant-active zones (owner thread). The rect is given in WORLD coordinates
		// (any two opposite corners) and snapped to the covering domain grid here;
		// the library takes domain-grid rects.
		int set_constant_active(double x1, double y1, double x2, double y2);
		int clear_constant_active(double x1, double y1, double x2, double y2);
		int clear_all_constant_active();
		int constant_active_count() const { return m_world->constant_active_count(); }

		// Molecule content edits on `layer` (0 = front, 1 = back; D3) — delegated
		// to the DomainContentEditor (single writer of domain content). Kept as
		// thin forwarders so the API/Sim talk only to this controller.
		int spawn_molecules(int layer, const core::shared::SpawnMoleculeRequest* requests, int count, core::shared::SpawnResult* results,
		                    const core::shared::SpawnBondRequest* bonds = nullptr, int bond_count = 0);
		int remove_molecules(int layer, double x1, double y1, double x2, double y2);

		// Blocking flush of all worlds' pages (active GPU pages + cache) into the
		// folder. Runs on the owner thread as a barrier command (D1b): sim does not
		// step during the flush.
		bool save_worlds(const std::filesystem::path& dir);

		const core::common::CameraInfo& get_set_camera_info() const { return set_camera_info; }
		int get_current_world_index() const { return current_world_index; }
	};
}
