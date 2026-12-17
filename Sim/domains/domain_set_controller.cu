#include "domains/domain_set_controller.h"
#include "domains/content/domain_content_editor.h"
#include "gcore/log_macro.h"
#include "core/common/nvtx_profiling.h"
#include <algorithm>

namespace particle_craft::orchestration
{
	// World-coordinate rect (any two opposite corners) -> covering domain rect
	// (every domain whose area intersects the rect; same convention as the
	// camera-viewport igw::GridRect).
	static igw::GridRect worldRectToDomains(double x1, double y1, double x2, double y2)
	{
		const double xmin = std::min(x1, x2), xmax = std::max(x1, x2);
		const double ymin = std::min(y1, y2), ymax = std::max(y1, y2);
		const core::common::GlobalPosition min_pos(make_double2(xmin, ymin));
		const core::common::GlobalPosition max_pos(make_double2(xmax, ymax));
		return igw::GridRect(min_pos.domainPosition, max_pos.domainPosition);
	}

	DomainSetController::DomainSetController(
		igw::InfiniteGpuWorld* world,
		domains_management::content::DomainContentEditor* content_editor,
		const int invisible_halo_margin,
		const int world_index
	)
		: m_world(world)
		, content_editor(content_editor)
		, invisible_halo_domains_margin(invisible_halo_margin)
		, set_camera_info()
		, current_world_index(world_index)
	{
	}

	int DomainSetController::spawn_molecules(int layer, const core::shared::SpawnMoleculeRequest* requests, int count, core::shared::SpawnResult* results,
	                                         const core::shared::SpawnBondRequest* bonds, int bond_count)
	{
		if (content_editor == nullptr) return 0;
		return content_editor->spawn_molecules(layer, requests, count, results, 0, bonds, bond_count);
	}

	int DomainSetController::remove_molecules(int layer, double x1, double y1, double x2, double y2)
	{
		if (content_editor == nullptr) return 0;
		return content_editor->remove_molecules(layer, x1, y1, x2, y2);
	}

	// ========================================================================
	// Constant-active zones — WORLD-coordinate rects snapped to the domain
	// grid here; policy (registry, staging, capacity checks) lives in the library.
	// ========================================================================

	int DomainSetController::set_constant_active(double x1, double y1, double x2, double y2)
	{
		return m_world->set_constant_active(worldRectToDomains(x1, y1, x2, y2), current_world_index);
	}

	int DomainSetController::clear_constant_active(double x1, double y1, double x2, double y2)
	{
		return m_world->clear_constant_active(worldRectToDomains(x1, y1, x2, y2), current_world_index);
	}

	int DomainSetController::clear_all_constant_active()
	{
		return m_world->clear_all_constant_active(current_world_index);
	}

	bool DomainSetController::save_worlds(const std::filesystem::path& dir)
	{
		if (m_world == nullptr) return false;
		// save_worlds syncs storage first (joins threads, flushes any collected
		// eviction batch into the cache, D3), then blocks only on the D2H snapshot
		// of the resident pages; compression + file writes continue on a background
		// thread after this returns (poll save_in_progress; write errors are sticky
		// via SimAPI_GetLastError). Load / a second Save / shutdown join it first.
		m_world->save_worlds(dir);
		return true;
	}

	// ========================================================================
	// Camera targets over the library's rebuild machine
	// ========================================================================

	uint64_t DomainSetController::post_target(const core::common::CameraInfo& camera, int world_index)
	{
		const igw::GridRect active_rect = core::common::grid_rect_for(camera, invisible_halo_domains_margin);
		const uint64_t ticket = m_world->request_target(active_rect, world_index);
		m_ticket_cameras.emplace_back(ticket, camera);
		return ticket;
	}

	void DomainSetController::request_rebuild(
		double world_x, double world_y, double viewport_width, double viewport_height)
	{
		post_target(core::common::CameraInfo(make_double2(world_x, world_y), viewport_width, viewport_height),
			current_world_index);
	}

	bool DomainSetController::poll_and_apply()
	{
		PC_NVTX_SCOPE("rebuild_poll");

		const uint64_t applied = m_world->poll_and_apply();
		if (applied == 0) return false;

		// Stamp the camera the applied rect was built from, then prune this and
		// every superseded (older) ticket — they will never apply.
		for (const auto& [ticket, camera] : m_ticket_cameras) {
			if (ticket == applied) {
				set_camera_info = camera;
				break;
			}
		}
		m_ticket_cameras.erase(
			std::remove_if(m_ticket_cameras.begin(), m_ticket_cameras.end(),
				[applied](const auto& tc) { return tc.first <= applied; }),
			m_ticket_cameras.end());
		return true;
	}
}
