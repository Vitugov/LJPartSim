#include "orchestration/controllers/mech_controller.h"
#include "orchestration/controllers/mech_persistence.h"
#include "infinite_gpu_world.h"
#include "core/common/global_position.h"
#include "core/configs/domains_config.h"
#include "domains/content/domain_content_editor.h"
#include "shared_structures.h"
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include <algorithm>
#include <cmath>

namespace particle_craft::orchestration
{
	namespace mech = physics_engine::mech;
	namespace mech_cfg = core::config::mech;
	using core::common::GlobalPosition;

	namespace {
		// World-space rect (any two opposite corners) -> covering domain grid rect.
		igw::GridRect domain_rect_for(double x1, double y1, double x2, double y2)
		{
			const GlobalPosition lo(make_double2(std::min(x1, x2), std::min(y1, y2)));
			const GlobalPosition hi(make_double2(std::max(x1, x2), std::max(y1, y2)));
			return igw::GridRect(lo.domainPosition, hi.domainPosition);
		}
	}

	MechController::MechController(igw::InfiniteGpuWorld* world,
	                               domains_management::content::DomainContentEditor* editor,
	                               physics_engine::tracking::TrackedTable* tracked_table,
	                               int molecule_types_count,
	                               const float* type_mass, const float* type_moment,
	                               bool two_layers, bool buffers_on, cudaStream_t sim_stream)
		: m_world(world)
		, m_editor(editor)
		, m_tracked(tracked_table)
		, m_types_count(molecule_types_count)
		, m_type_mass(type_mass, type_mass + molecule_types_count)
		, m_type_moment(type_moment, type_moment + molecule_types_count)
		, m_two_layers(two_layers)
		, m_buffers_on(buffers_on)
		, m_sim_stream(sim_stream)
		, m_bodies(mech_cfg::MAX_BODIES)
	{
		// v2 step 7: the registry and its buffers are allocated in EVERY world.
		// A one-layer world hosts single-payload bodies (anchors, rails,
		// drives) — only the inter-LAYER features (a second payload, an
		// aperture) still need two layers. The cost is ~60 KB of device memory
		// for a feature that may stay unused; the zero-RUNTIME-allocations
		// invariant (what the old gate actually protected) is untouched.
		{
			m_gpu_registry.allocate(static_cast<size_t>(mech_cfg::MAX_BODIES));
			CHECK_CUDA_ERROR(cudaMemsetAsync(m_gpu_registry.data(), 0,
				sizeof(mech::MechBodyGpu) * mech_cfg::MAX_BODIES, m_sim_stream));
			// Orphan-scrub report bitmask (d_array zero-fills) + host staging.
			constexpr size_t SCRUB_WORDS =
				(physics_engine::tracking::TRACKED_POOL_CAPACITY + 31) / 32;
			m_scrubbed_flags.allocate(SCRUB_WORDS);
			for (int i = 0; i < MIRROR_SLOTS; ++i) {
				m_mirror[i].allocate(static_cast<size_t>(mech_cfg::MAX_BODIES));
				m_scrub_mirror[i].allocate(SCRUB_WORDS);
				CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&m_mirror_event[i],
					cudaEventDisableTiming));
			}
			// M5: object-removal buffers (per layer) + reaction protected list.
			for (int L = 0; L < 2; ++L) {
				m_obj_removals[L].allocate(static_cast<size_t>(mech_cfg::MAX_BODIES));
			}
			m_obj_removal_counts.allocate(2);
			CHECK_CUDA_ERROR(cudaMemsetAsync(m_obj_removal_counts.data(), 0,
				sizeof(int) * 2, m_sim_stream));
			// M6/M7: aperture footprint + jump pipeline.
			m_tunnel_entries.allocate(static_cast<size_t>(mech_cfg::MAX_APERTURE_CELLS));
			m_tunnel_staging.allocate(static_cast<size_t>(mech_cfg::MAX_APERTURE_CELLS));
			for (int L = 0; L < 2; ++L) {
				m_jump_proposals[L].allocate(static_cast<size_t>(mech_cfg::MAX_JUMPS_PER_UPDATE));
				m_tunnel_removals[L].allocate(static_cast<size_t>(mech_cfg::MAX_JUMPS_PER_UPDATE));
			}
			m_jump_counts.allocate(2);
			m_tunnel_removal_counts.allocate(2);
			CHECK_CUDA_ERROR(cudaMemsetAsync(m_jump_counts.data(), 0,
				sizeof(int) * 2, m_sim_stream));
			CHECK_CUDA_ERROR(cudaMemsetAsync(m_tunnel_removal_counts.data(), 0,
				sizeof(int) * 2, m_sim_stream));
		}
	}

	MechController::~MechController()
	{
		// Destroyed after the owner thread stopped and the device drained.
		for (int i = 0; i < MIRROR_SLOTS; ++i) {
			if (m_mirror_event[i] != nullptr) cudaEventDestroy(m_mirror_event[i]);
		}
	}

	// ------------------------------------------------------------------------
	// Owner-thread mutations (MechCommand dispatch)
	// ------------------------------------------------------------------------

	bool MechController::rect_in_active(double x1, double y1, double x2, double y2) const
	{
		const igw::GridRect rect = domain_rect_for(x1, y1, x2, y2);
		for (int y = rect.y_min(); y <= rect.y_max(); ++y) {
			for (int x = rect.x_min(); x <= rect.x_max(); ++x) {
				if (m_world->domain_index(make_int2(x, y), 0) < 0) return false;
			}
		}
		return true;
	}

	// The GPU entry of a live host body (creation and load share it): state,
	// mask, drive and the per-layer payload type + ANCHOR pose. The anchor
	// replicates the editor's exact world->local conversion (GlobalPosition +
	// float cast) — the re-pin holds the masked DOF at these bits forever.
	mech::MechBodyGpu MechController::compose_entry(const mech::MechBodyHost& b) const
	{
		const GlobalPosition pos(make_double2(b.world_x, b.world_y));
		mech::MechBodyGpu entry{};
		entry.state = mech::MECH_BODY_ALIVE;
		entry.anchor_mask = b.anchor_mask;
		entry.object_id = static_cast<uint32_t>(b.id);   // mirror generation guard
		entry.tracked_id = b.tracked_id;
		entry.aperture_d = static_cast<float>(b.aperture_d);
		entry.drive = b.drive;
		entry.spark_energy_q = b.spark.energy_q;
		for (int L = 0; L < 2; ++L) {
			entry.twin[L].pose_position = make_float2(
				static_cast<float>(pos.localPosition.x),
				static_cast<float>(pos.localPosition.y));
			entry.twin[L].pose_domain = pos.domainPosition;
			entry.twin[L].pose_orientation = b.orientation_raw;
			entry.twin[L].type_id = b.type_id[L];
		}
		return entry;
	}

	bool MechController::spawn_payloads(int body_slot)
	{
		mech::MechBodyHost& body = m_bodies[body_slot];
		if (!body.any_payload()) return true;   // pure aperture: no matter to spawn

		// Pair id BEFORE spawning: the spawn wire delivers it into the payload
		// molecules' tracked_id column; the next prep publishes the table
		// entries and RegistryRefresh validates the pair (design §2.2/§4).
		const data_set::tracked_id_t pair_id = m_tracked->allocate();
		if (pair_id == 0) {
			LOG_ERROR("MechController: tracked id pool exhausted");
			return false;
		}

		// Front first, then back: host-side validation (bounds / frozen skin /
		// type) is position-based and identical for both layers, so a reject
		// fires on the FIRST spawned layer before anything else is spawned. A
		// GPU-side capacity drop stays silent by design — the first refresh
		// then sees a stale entry and the body dies through the unified DYING
		// path.
		bool any_spawned = false;
		for (int layer = 0; layer < 2; ++layer) {
			if (!body.has_payload(layer)) continue;
			// theta0 rides the existing spawn field (v2 §8: gears need a
			// meshing phase); the anchor carries the same angle.
			const core::shared::SpawnMoleculeRequest req{
				body.type_id[layer], body.world_x, body.world_y,
				0.0f, 0.0f,
				data_set::orient_t(body.orientation_raw).radians(), 0.0f };
			core::shared::SpawnResult res{};
			const int spawned = m_editor->spawn_molecules(layer, &req, 1, &res, pair_id);
			if (spawned != 1 || res.status != core::shared::SPAWN_OK) {
				LOG_ERROR("MechController: payload spawn rejected (layer "
					+ std::to_string(layer) + ", status "
					+ std::to_string(res.status) + ")");
				// Nothing spawned yet = no molecule reached the GPU, the id is
				// clean. Otherwise an earlier layer holds a GHOST carrying the
				// id with no registry body — tombstone it: the orphan scrub
				// reclaims the ghost and reports, only then does the id return
				// to the pool.
				if (!any_spawned) m_tracked->free(pair_id);
				else m_tombstones.push_back(pair_id);
				return false;
			}
			any_spawned = true;
		}
		body.tracked_id = pair_id;
		return true;
	}

	// The generalized create (v2 §8) — the ONE creation path behind
	// SimAPI_AddMechBody. COMPOSITIONAL validation (invariants, not per-kind
	// rules), structural first, residency second:
	//   * at least one payload, OR an aperture with a FULL anchor (design §7:
	//     a matterless aperture has nothing to move it);
	//   * payload types valid;
	//   * install point / aperture footprint inside the active set;
	//   * registry capacity.
	// The API surface already rejected non-finite args, a bad mask, a bad
	// diameter and (until step 7) a one-layer world.
	int MechController::add_body(uint32_t anchor_mask, double cx, double cy,
	                             float theta0, int type_front, int type_back,
	                             double aperture_d)
	{
		const bool has_payload = (type_front != mech::MECH_NO_PAYLOAD)
		                      || (type_back  != mech::MECH_NO_PAYLOAD);
		const bool has_aperture = aperture_d > 0.0;
		if (!has_payload && !(has_aperture && anchor_mask == mech::MECH_ANCHOR_ALL)) {
			LOG_ERROR("MechController::add_body: a body needs a payload, or an "
				"aperture with a full anchor mask");
			return 0;
		}
		// A MOBILE aperture is covered with a drift margin, and that whole
		// footprint must fit inside one domain — otherwise its coverage can
		// need 3x3 cells, overflow the per-body budget and (being resolved
		// from the async mirror) make the scanned-cell set wall-clock
		// dependent. An anchored aperture carries no margin and may be full
		// domain size.
		if (has_aperture && has_payload && aperture_d > mech_cfg::MAX_MOBILE_APERTURE_D) {
			LOG_ERROR("MechController::add_body: a MOBILE aperture is limited to d <= "
				+ std::to_string(mech_cfg::MAX_MOBILE_APERTURE_D)
				+ " (its conservative footprint must fit one domain)");
			return 0;
		}
		auto slot = std::find_if(m_bodies.begin(), m_bodies.end(),
			[](const mech::MechBodyHost& b) { return b.id == 0; });
		if (slot == m_bodies.end()) {
			LOG_ERROR("MechController::add_body: registry full ("
				+ std::to_string(mech_cfg::MAX_BODIES) + ")");
			return 0;
		}
		const int types[2] = { type_front, type_back };
		for (int L = 0; L < 2; ++L) {
			if (types[L] == mech::MECH_NO_PAYLOAD) continue;
			if (types[L] < 0 || types[L] >= m_types_count) {
				LOG_ERROR("MechController::add_body: invalid type id "
					+ std::to_string(types[L]));
				return 0;
			}
		}
		// Residency: the install point plus, for an aperture, its whole
		// footprint (the circle's bounding box).
		const double r = 0.5 * aperture_d;
		if (has_aperture
			? !rect_in_active(cx - r, cy - r, cx + r, cy + r)
			: !rect_in_active(cx, cy, cx, cy)) {
			LOG_ERROR("MechController::add_body: the body footprint is outside the active set");
			return 0;
		}

		const int body_slot = static_cast<int>(slot - m_bodies.begin());
		*slot = mech::MechBodyHost{};
		slot->id = m_next_object_id++;
		slot->anchor_mask = anchor_mask;
		slot->type_id[0] = type_front;
		slot->type_id[1] = type_back;
		slot->world_x = cx;
		slot->world_y = cy;
		slot->orientation_raw = data_set::orient_t(theta0).raw();
		slot->aperture_d = aperture_d;
		if (!spawn_payloads(body_slot)) {
			// Host-side spawn reject (skin / bounds): no object at all. The id
			// stays burned — ids are never reused within a session.
			*slot = mech::MechBodyHost{};
			return 0;
		}
		upload_body(body_slot, compose_entry(m_bodies[body_slot]));
		m_residency_dirty = true;
		persist();
		LOG_MESSAGE("MechController: body id={} mask={} types=({},{}) theta0={} aperture_d={} added",
			m_bodies[body_slot].id, anchor_mask, type_front, type_back, theta0, aperture_d);
		return m_bodies[body_slot].id;
	}

	// Telemetry snapshot (v2 §9): the library is the single truth about
	// existence and pose, in WORLD coordinates; the client owns everything
	// about the screen. Served from the host mirror cache (staleness = one
	// update, documented at the API), on the owner thread, under the same
	// synchronous inbox command as every other mech call.
	int MechController::query_objects(core::shared::MechObjectInfo* out, int capacity) const
	{
		if (out == nullptr || capacity <= 0) return 0;
		int count = 0;
		for (const mech::MechBodyHost& b : m_bodies) {
			if (b.id == 0 || b.dying != 0) continue;   // condemned = already gone for the client
			if (count >= capacity) break;
			core::shared::MechObjectInfo& info = out[count++];
			info.id = b.id;
			info.anchorMask = b.anchor_mask;
			info.typeFront = b.type_id[0];
			info.typeBack = b.type_id[1];
			// A body that has never been stamped (created this update, or a
			// matterless aperture) reports its ANCHOR — the install point.
			info.worldX = b.pose_valid ? b.pose_x : b.world_x;
			info.worldY = b.pose_valid ? b.pose_y : b.world_y;
			info.orientation = b.pose_valid
				? b.pose_theta
				: data_set::orient_t(b.orientation_raw).radians();
			info.angularVelocity = b.pose_valid ? b.pose_omega : 0.0f;
			info.apertureD = static_cast<float>(b.aperture_d);
			info.state = b.pose_valid ? b.last_state : mech::MECH_BODY_ALIVE;
			info.driveDof = b.drive.dof;
			info.driveTarget = b.drive.target;
			info.driveGain = b.drive.gain;
		}
		return count;
	}

	int MechController::remove_object(int object_id)
	{
		if (object_id <= 0) return 0;
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			if (m_bodies[i].id != object_id) continue;
			if (m_bodies[i].dying != 0) return 0;   // already condemned

			// Payload-less body (a static aperture): no matter to drain — the
			// slot is released immediately (the v1 tunnel-removal semantics).
			if (!m_bodies[i].any_payload()) {
				{
					const uint32_t empty = mech::MECH_BODY_EMPTY;
					CHECK_CUDA_ERROR(cudaMemcpy(
						reinterpret_cast<char*>(m_gpu_registry.data() + i)
							+ offsetof(mech::MechBodyGpu, state),
						&empty, sizeof(uint32_t), cudaMemcpyHostToDevice));
				}
				m_bodies[i] = mech::MechBodyHost{};
				m_residency_dirty = true;
				persist();
				LOG_MESSAGE("MechController: aperture body id={} removed", object_id);
				return 1;
			}
			// Tombstone path (design §3): a DORMANT body's payloads live only
			// in paged-out content — nothing can drain them now. Clear the
			// registry (host + device EMPTY) and QUARANTINE the pair id;
			// the orphan scrub reclaims the disk ghosts on page-in and its
			// report releases the id.
			if (m_bodies[i].dormant != 0) {
				const uint16_t pair_id = m_bodies[i].tracked_id;
				const uint32_t empty = mech::MECH_BODY_EMPTY;
				CHECK_CUDA_ERROR(cudaMemcpy(
					reinterpret_cast<char*>(m_gpu_registry.data() + i)
						+ offsetof(mech::MechBodyGpu, state),
					&empty, sizeof(uint32_t), cudaMemcpyHostToDevice));
				if (pair_id != 0) m_tombstones.push_back(pair_id);
				m_bodies[i] = mech::MechBodyHost{};
				m_residency_dirty = true;
				persist();
				LOG_MESSAGE("MechController: dormant body id={} tombstoned (pair id {} quarantined)",
					object_id, pair_id);
				return 1;
			}
			// M5: condemn the body — write DYING into the GPU slot. The
			// refreshes keep the state; collect_dying enqueues the payloads
			// into the removal buffers at the update boundary, and the
			// mirror's EMPTY (under the matching id) frees the host slot
			// (+ the pair id, cooldown). Until then the body stays listed.
			m_bodies[i].dying = 1;
			m_removals_pending = true;
			{
				const uint32_t dying = mech::MECH_BODY_DYING;
				CHECK_CUDA_ERROR(cudaMemcpy(
					reinterpret_cast<char*>(m_gpu_registry.data() + i)
						+ offsetof(mech::MechBodyGpu, state),
					&dying, sizeof(uint32_t), cudaMemcpyHostToDevice));
			}
			persist();   // a condemned body no longer travels with saves
			LOG_MESSAGE("MechController: body id={} removal requested", object_id);
			return 1;
		}
		LOG_ERROR("MechController::remove_object: unknown id " + std::to_string(object_id));
		return 0;
	}

	// ------------------------------------------------------------------------
	// Drive (v2 §6): a runtime property, not identity — Set replaces, Clear
	// removes, both are point writes into the GPU slot (upload_body's null-
	// stream memcpy ordering) plus a persist (the drive travels with saves).
	// ------------------------------------------------------------------------

	int MechController::set_drive(int object_id, uint32_t dof, float target, float gain)
	{
		if (object_id <= 0 || dof == mech::MECH_DRIVE_NONE) {
			LOG_ERROR("MechController::set_drive: bad id or dof");
			return 0;
		}
		if (!std::isfinite(target) || !std::isfinite(gain) || gain <= 0.0f) {
			LOG_ERROR("MechController::set_drive: target must be finite and gain > 0");
			return 0;
		}
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			mech::MechBodyHost& b = m_bodies[i];
			if (b.id != object_id) continue;
			if (b.dying != 0) {
				LOG_ERROR("MechController::set_drive: body id="
					+ std::to_string(object_id) + " is condemned");
				return 0;
			}
			// A drive on an ANCHORED degree of freedom is a contradiction
			// (the constraint would overwrite it every gap) — loud reject.
			const uint32_t anchored_bit = (dof == mech::MECH_DRIVE_X) ? mech::MECH_ANCHOR_X
				: (dof == mech::MECH_DRIVE_Y) ? mech::MECH_ANCHOR_Y : mech::MECH_ANCHOR_THETA;
			if ((b.anchor_mask & anchored_bit) != 0) {
				LOG_ERROR("MechController::set_drive: dof is anchored on body id="
					+ std::to_string(object_id));
				return 0;
			}
			// Sigma mass / inertia over the EXISTING payloads (design §4).
			float sigma_m = 0.0f;
			float sigma_i = 0.0f;
			for (int L = 0; L < 2; ++L) {
				if (!b.has_payload(L)) continue;
				const int t = b.type_id[L];
				if (t >= 0 && t < static_cast<int>(m_type_mass.size())) {
					sigma_m += m_type_mass[t];
					sigma_i += m_type_moment[t];
				}
			}
			const float sigma = (dof == mech::MECH_DRIVE_THETA) ? sigma_i : sigma_m;
			if (!(sigma > 0.0f)) {
				LOG_ERROR("MechController::set_drive: body id=" + std::to_string(object_id)
					+ " cannot perform this dof (zero Sigma mass / inertia)");
				return 0;
			}
			// Stability ceiling: the regulator relaxes with the time constant
			// Sigma/c, integrated explicitly at TIME_STEP (§6).
			const float ratio = gain * core::config::base::TIME_STEP / sigma;
			if (ratio > mech_cfg::DRIVE_STABILITY_CAP) {
				LOG_ERROR("MechController::set_drive: gain " + std::to_string(gain)
					+ " exceeds the stability ceiling (c*dt/Sigma = " + std::to_string(ratio)
					+ " > " + std::to_string(mech_cfg::DRIVE_STABILITY_CAP) + ")");
				return 0;
			}
			b.drive.dof = dof;
			b.drive.target = target;
			b.drive.gain = gain;
			upload_drive(static_cast<int>(i), b.drive);
			persist();
			LOG_MESSAGE("MechController: body id={} drive set (dof={}, target={}, gain={})",
				object_id, dof, target, gain);
			return 1;
		}
		LOG_ERROR("MechController::set_drive: unknown id " + std::to_string(object_id));
		return 0;
	}

	int MechController::clear_drive(int object_id)
	{
		if (object_id <= 0) return 0;
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			mech::MechBodyHost& b = m_bodies[i];
			if (b.id != object_id) continue;
			if (b.dying != 0) return 0;
			b.drive = mech::MechDrive{};
			upload_drive(static_cast<int>(i), b.drive);
			persist();
			LOG_MESSAGE("MechController: body id={} drive cleared", object_id);
			return 1;
		}
		LOG_ERROR("MechController::clear_drive: unknown id " + std::to_string(object_id));
		return 0;
	}

	// ------------------------------------------------------------------------
	// Spark (docs/spark_plug_plan.md §4): the drive pattern — a runtime
	// property, point write of the level into the GPU slot + persist. The
	// countdown is host-side (sparks_on_update), counted in SIMULATED updates.
	// ------------------------------------------------------------------------

	int MechController::set_spark(int object_id, float energy, int updates)
	{
		if (object_id <= 0) {
			LOG_ERROR("MechController::set_spark: bad id");
			return 0;
		}
		if (!m_buffers_on) {
			LOG_ERROR("MechController::set_spark: the world has no energy buffers "
				"(energy.enabled = 0) — a spark has nothing to write");
			return 0;
		}
		if (!std::isfinite(energy) || energy <= 0.0f
			|| energy > mech_cfg::SPARK_ENERGY_LIMIT || updates < 0) {
			LOG_ERROR("MechController::set_spark: energy must be in (0, "
				+ std::to_string(mech_cfg::SPARK_ENERGY_LIMIT) + "], updates >= 0");
			return 0;
		}
		// Quantize to the e_int grid (round to nearest; the bound keeps the
		// product far below the uint32 range). A level below one quantum
		// rounds to zero = "off" — reject it rather than accept a no-op.
		const double q = std::round(static_cast<double>(energy)
			* static_cast<double>(core::config::energy::E_INT_INV_QUANTUM));
		if (q < 1.0) {
			LOG_ERROR("MechController::set_spark: energy below one e_int quantum (2^-7)");
			return 0;
		}
		const uint32_t energy_q = static_cast<uint32_t>(q);
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			mech::MechBodyHost& b = m_bodies[i];
			if (b.id != object_id) continue;
			if (b.dying != 0) {
				LOG_ERROR("MechController::set_spark: body id="
					+ std::to_string(object_id) + " is condemned");
				return 0;
			}
			if (!b.any_payload()) {
				LOG_ERROR("MechController::set_spark: body id="
					+ std::to_string(object_id) + " has no payload (no electrode)");
				return 0;
			}
			b.spark.energy_q = energy_q;
			b.spark.remaining = updates;
			upload_spark(static_cast<int>(i), energy_q);
			persist();
			LOG_MESSAGE("MechController: body id={} spark set (energy={} = {} quanta, updates={})",
				object_id, energy, energy_q, updates);
			return 1;
		}
		LOG_ERROR("MechController::set_spark: unknown id " + std::to_string(object_id));
		return 0;
	}

	int MechController::clear_spark(int object_id)
	{
		if (object_id <= 0) return 0;
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			mech::MechBodyHost& b = m_bodies[i];
			if (b.id != object_id) continue;
			if (b.dying != 0) return 0;
			b.spark = mech::MechSpark{};
			upload_spark(static_cast<int>(i), 0u);
			persist();
			LOG_MESSAGE("MechController: body id={} spark cleared", object_id);
			return 1;
		}
		LOG_ERROR("MechController::clear_spark: unknown id " + std::to_string(object_id));
		return 0;
	}

	bool MechController::spark_active() const
	{
		for (const mech::MechBodyHost& b : m_bodies) {
			if (b.id != 0 && b.dying == 0 && b.spark.energy_q != 0u) return true;
		}
		return false;
	}

	void MechController::sparks_on_update()
	{
		bool changed = false;
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			mech::MechBodyHost& b = m_bodies[i];
			if (b.id == 0 || b.spark.energy_q == 0u || b.spark.remaining <= 0) continue;
			if (--b.spark.remaining > 0) continue;
			b.spark = mech::MechSpark{};
			upload_spark(static_cast<int>(i), 0u);
			changed = true;
			LOG_MESSAGE("MechController: body id={} spark expired", b.id);
		}
		if (changed) persist();
	}

	// ------------------------------------------------------------------------
	// Tick assembly (owner thread, before the prep windows)
	// ------------------------------------------------------------------------

	void MechController::upload_body(int body_slot, const mech::MechBodyGpu& entry)
	{
		// Null-stream H2D: ordered against the BLOCKING sim stream, so no
		// in-flight tick can race the slot rewrite (spawn-editor precedent).
		CHECK_CUDA_ERROR(cudaMemcpy(m_gpu_registry.data() + body_slot, &entry,
			sizeof(mech::MechBodyGpu), cudaMemcpyHostToDevice));
	}

	void MechController::upload_drive(int body_slot, const mech::MechDrive& drive)
	{
		// POINT write of the drive field only: a full entry upload would carry
		// state = ALIVE and resurrect a DORMANT/DYING body (the remove_object
		// offsetof precedent). Null-stream H2D — ordered against the blocking
		// sim stream, so no in-flight update can race the field.
		CHECK_CUDA_ERROR(cudaMemcpy(
			reinterpret_cast<char*>(m_gpu_registry.data() + body_slot)
				+ offsetof(mech::MechBodyGpu, drive),
			&drive, sizeof(mech::MechDrive), cudaMemcpyHostToDevice));
	}

	void MechController::upload_spark(int body_slot, uint32_t energy_q)
	{
		// Same discipline as upload_drive: the level word only.
		CHECK_CUDA_ERROR(cudaMemcpy(
			reinterpret_cast<char*>(m_gpu_registry.data() + body_slot)
				+ offsetof(mech::MechBodyGpu, spark_energy_q),
			&energy_q, sizeof(uint32_t), cudaMemcpyHostToDevice));
	}

	void MechController::publish_mirror()
	{
		if (m_mirror_inflight < 0) return;
		if (cudaEventQuery(m_mirror_event[m_mirror_inflight]) != cudaSuccess) return;
		const mech::MechBodyGpu* mirror = m_mirror[m_mirror_inflight].data();
		bool drained = false;
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			if (m_bodies[i].id == 0) continue;
			const mech::MechBodyGpu& e = mirror[i];
			// Generation guard: a readback in flight across an add would show
			// the slot's PREVIOUS occupant — trust only a matching object id.
			if (e.object_id != static_cast<uint32_t>(m_bodies[i].id)) continue;
			// Telemetry cache (v2 §9): the pose PoseStamp wrote in the trailing
			// gap rides this very mirror — convert to world coordinates here
			// (the GlobalPosition inverse) so the query is pure formatting.
			m_bodies[i].last_state = e.state;
			if (e.state != mech::MECH_BODY_EMPTY && e.telemetry.valid != 0u) {
				m_bodies[i].pose_valid = 1;
				m_bodies[i].pose_x = static_cast<double>(e.telemetry.domain.x)
					* core::config::domains::WIDTH + e.telemetry.position.x;
				m_bodies[i].pose_y = static_cast<double>(e.telemetry.domain.y)
					* core::config::domains::HEIGHT + e.telemetry.position.y;
				m_bodies[i].pose_theta = data_set::orient_t(e.telemetry.orientation).radians();
				m_bodies[i].pose_omega = e.telemetry.angular_velocity;
			}
			if (e.state == mech::MECH_BODY_ALIVE) {
				m_bodies[i].dormant = 0;
			}
			else if (e.state == mech::MECH_BODY_DORMANT) {
				// Both twins paged out — the body waits (design §3); the host
				// remembers so remove_object takes the tombstone path.
				m_bodies[i].dormant = 1;
			}
			else if (e.state == mech::MECH_BODY_DYING) {
				// A twin was lost (reaction / capacity / boundary): condemned;
				// collect_dying drains it at the next update boundary.
				m_bodies[i].dying = 1;
				m_removals_pending = true;
			}
			else {   // MECH_BODY_EMPTY under a matching id = drain confirmed
				LOG_MESSAGE("MechController: body id={} died and was drained", m_bodies[i].id);
				// Observed death (design §3): the loss was seen resident — the
				// molecules exist nowhere, including disk. The pair id returns
				// to the pool with a one-update cooldown.
				if (m_bodies[i].tracked_id != 0) {
					m_free_cooldown.push_back(m_bodies[i].tracked_id);
				}
				m_bodies[i] = mech::MechBodyHost{};
				drained = true;
				// The drain filled the removal buffers — keep the tick alive
				// until a prep#1 consumes them (harmless if already consumed).
				m_removals_pending = true;
			}
		}
		// Tombstone reclaim: the orphan scrub reported these pair ids' disk
		// ghosts zeroed — release them (cooldown) and clear the device bits
		// (owner thread is serial; no scrub is in flight here).
		if (!m_tombstones.empty()) {
			const unsigned* flags = m_scrub_mirror[m_mirror_inflight].data();
			bool any = false;
			for (size_t t = 0; t < m_tombstones.size(); ) {
				const uint16_t id = m_tombstones[t];
				if ((flags[id >> 5] & (1u << (id & 31))) != 0) {
					LOG_MESSAGE("MechController: tombstoned pair id {} scrubbed and released", id);
					m_free_cooldown.push_back(id);
					m_tombstones[t] = m_tombstones.back();
					m_tombstones.pop_back();
					any = true;
				} else {
					++t;
				}
			}
			if (any) {
				CHECK_CUDA_ERROR(cudaMemset(m_scrubbed_flags.data(), 0,
					m_scrubbed_flags.size() * sizeof(unsigned)));
				persist();   // the quarantine list travels with saves
			}
		}
		m_mirror_inflight = -1;
		if (drained) persist();
	}

	void MechController::refresh_runtime()
	{
		// (4A step 6: the old drain-only-tick decision — bodies ∨ cells ∨
		// pending removals ∨ tombstones — IS the mech-content latch now:
		// has_content() computes it, the drive writes it into the WSM, and
		// mark_removals_consumed() replaces the reset-at-issue. The runtime
		// block itself is always assembled: "data is always ready".)

		// M6/v2 §7: resident aperture footprint cells. The record carries the
		// cell's GRID coords and the body's registry slot — the exact circle
		// test runs on the device against the carrier's FRESH pose. What the
		// host computes here is a CONSERVATIVE launch gate, nothing else:
		//   * an ANCHORED aperture (no payloads) cannot move — its footprint
		//     changes only on add/remove/load/rebuild (the dirty flag);
		//   * a MOBILE aperture (a carrier with matter) is re-resolved EVERY
		//     refresh from the stale mirror pose, grown by APERTURE_COVER_MARGIN
		//     so the cells the carrier could have drifted into are covered.
		// THE INVARIANT THIS MUST HOLD (determinism, v2 §7): the coverage is a
		// guaranteed SUPERSET of the true circle footprint IN EVERY RUN. Extra
		// cells are free (the device test rejects their molecules); a MISSING
		// cell is NOT — the molecules inside the true circle there would never
		// be proposed, and since the mobile footprint is resolved from the
		// ASYNC mirror, whether it is missing depends on the wall clock. That
		// is why the margin exists AND why the aperture sizes are bounded so
		// the per-body budget (4 cells) can never clip: the clip below is a
		// tripwire, and it shouts.
		bool has_mobile_aperture = false;
		for (const mech::MechBodyHost& b : m_bodies) {
			if (b.id != 0 && b.has_aperture() && b.any_payload()) {
				has_mobile_aperture = true;
				break;
			}
		}
		if (m_residency_dirty || has_mobile_aperture) {
			int cells = 0;
			int clipped = 0;
			mech::MechApertureEntry* tstaging = m_tunnel_staging.data();
			for (size_t bi = 0; bi < m_bodies.size(); ++bi) {
				const mech::MechBodyHost& b = m_bodies[bi];
				if (b.id == 0 || !b.has_aperture()) continue;
				// A condemned or dormant carrier has no portal (design §7:
				// decay is inherited — the aperture collapses with its body).
				if (b.dying != 0 || b.dormant != 0) continue;
				const bool mobile = b.any_payload();
				const double cx = (mobile && b.pose_valid) ? b.pose_x : b.world_x;
				const double cy = (mobile && b.pose_valid) ? b.pose_y : b.world_y;
				const double reach = 0.5 * b.aperture_d
					+ (mobile ? mech_cfg::APERTURE_COVER_MARGIN : 0.0);
				const igw::GridRect rect = domain_rect_for(
					cx - reach, cy - reach, cx + reach, cy + reach);
				for (int y = rect.y_min(); y <= rect.y_max(); ++y) {
					for (int x = rect.x_min(); x <= rect.x_max(); ++x) {
						const int idx = m_world->domain_index(make_int2(x, y), 0);
						if (idx < 0) continue;
						if (cells >= mech_cfg::MAX_APERTURE_CELLS) {
							// NO SILENT CAPS (project rule): reaching this line
							// means the coverage is no longer a superset of the
							// true footprints and the jump physics has become
							// run-dependent. It is unreachable while the size
							// bounds hold — so it is a bug report, not a mode.
							++clipped;
							continue;
						}
						tstaging[cells].domain_idx = idx;
						tstaging[cells].body_id = b.id;
						tstaging[cells].body_slot = static_cast<int>(bi);
						tstaging[cells].cell_grid = make_int2(x, y);
						tstaging[cells].r2 = static_cast<float>(
							0.25 * b.aperture_d * b.aperture_d);
						++cells;
					}
				}
			}
			if (clipped > 0) {
				LOG_ERROR("MechController: aperture coverage CLIPPED — "
					+ std::to_string(clipped) + " cell(s) dropped over the capacity "
					+ std::to_string(mech_cfg::MAX_APERTURE_CELLS)
					+ "; the coverage is no longer a superset of the true footprints "
					"and jump physics becomes run-dependent (mech v2 invariant)");
			}
			if (cells > 0) {
				CHECK_CUDA_ERROR(cudaMemcpy(m_tunnel_entries.data(), tstaging,
					sizeof(mech::MechApertureEntry) * cells, cudaMemcpyHostToDevice));
			}
			m_tick.tunnel_entry_count = cells;
			m_residency_dirty = false;
		}
		// Registry kernels iterate the whole array but only bodies with matter
		// have anything to do — gate on the payload count (a payload-less
		// aperture body must not wake the refresh/resolve legs).
		m_tick.body_count = payload_body_count();   // scrub launches gate on scrubbed_flags, not this
		m_tick.registry = m_gpu_registry.data();
		m_tick.entries[0] = m_tracked->entries(0);
		m_tick.entries[1] = m_tracked->entries(1);
		m_tick.scrubbed_flags = m_scrubbed_flags.data();
		m_tick.obj_removals[0] = m_obj_removals[0].data();
		m_tick.obj_removals[1] = m_obj_removals[1].data();
		m_tick.obj_removal_counts = m_obj_removal_counts.data();
		m_tick.tunnel_entries = m_tunnel_entries.data();
		// (update_index is stamped by the WSM onto its per-update copy — the
		// draw-salt counter is WSM-internal since 4A step 6.)
		m_tick.jump_proposals[0] = m_jump_proposals[0].data();
		m_tick.jump_proposals[1] = m_jump_proposals[1].data();
		m_tick.jump_counts = m_jump_counts.data();
		m_tick.tunnel_removals[0] = m_tunnel_removals[0].data();
		m_tick.tunnel_removals[1] = m_tunnel_removals[1].data();
		m_tick.tunnel_removal_counts = m_tunnel_removal_counts.data();
	}

	void MechController::enqueue_readback()
	{
		// 4A step 6 — the update-boundary bookkeeping moved here from the
		// old per-tick assembly (4A step 6). Cooldown flush FIRST (design §3): ids freed
		// during THIS update become allocatable from the next boundary on —
		// never within the update they were freed in.
		if (!m_free_cooldown.empty()) {
			for (const uint16_t id : m_free_cooldown) m_tracked->free(id);
			m_free_cooldown.clear();
		}
		// Publish a completed mirror (state sync + scrub-flag consumption).
		publish_mirror();

		if (body_count() == 0 && m_tombstones.empty()) return;
		if (m_mirror_inflight >= 0) return;   // previous copy not consumed yet
		const int slot = m_mirror_next;
		CHECK_CUDA_ERROR(cudaMemcpyAsync(m_mirror[slot].data(), m_gpu_registry.data(),
			sizeof(mech::MechBodyGpu) * mech_cfg::MAX_BODIES,
			cudaMemcpyDeviceToHost, m_sim_stream));
		// Scrub-flag report rides the same event (tombstone reclaim).
		CHECK_CUDA_ERROR(cudaMemcpyAsync(m_scrub_mirror[slot].data(), m_scrubbed_flags.data(),
			m_scrub_mirror[slot].size() * sizeof(unsigned),
			cudaMemcpyDeviceToHost, m_sim_stream));
		CHECK_CUDA_ERROR(cudaEventRecord(m_mirror_event[slot], m_sim_stream));
		m_mirror_inflight = slot;
		m_mirror_next = (slot + 1) % MIRROR_SLOTS;
	}

	// ------------------------------------------------------------------------
	// Persistence (mech.json in the world cache; travels with saves)
	// ------------------------------------------------------------------------

	void MechController::persist() const
	{
		if (m_world == nullptr) return;
		mech_persistence::write(m_world->cache_dir() / "mech.json",
			m_bodies, m_tombstones, m_next_object_id);
	}

	void MechController::save_to(const std::filesystem::path& save_dir)
	{
		if (body_count() == 0 && m_tombstones.empty()) return;
		// No pose readback (design §7): payload state lives in the domain
		// content (saved with the pages); mech.json carries identity (pair id),
		// the anchor (install point — never moves), the aperture, the drive and
		// the quarantine list.
		persist();   // refresh the cache copy too
		mech_persistence::write(save_dir / "mech.json",
			m_bodies, m_tombstones, m_next_object_id);
	}

	bool MechController::load(const std::filesystem::path& dir)
	{
		std::vector<mech::MechBodyHost> bodies;
		std::vector<uint16_t> tombstones;
		int next_id = 1;
		if (!mech_persistence::read(dir / "mech.json", bodies, tombstones, next_id)) {
			return false;
		}
		if (bodies.empty() && tombstones.empty()) {
			return true;   // no section — nothing to restore
		}
		if (bodies.size() > static_cast<size_t>(mech_cfg::MAX_BODIES)) {
			LOG_ERROR("MechController::load: mech.json exceeds the registry capacity");
			return false;
		}
		// v2 step 7: per-PAYLOAD validation replaces the global one-layer
		// reject — a body whose payload (or aperture) needs a layer this world
		// does not have is dropped LOUDLY, the rest of the registry loads. The
		// matter is intact either way; only the objects are affected.
		// An oversized MOBILE aperture would break the coverage-superset
		// invariant (see refresh_runtime) — a file that carries one was hand
		// edited or written under a different margin; drop it loudly.
		{
			const size_t before = bodies.size();
			bodies.erase(std::remove_if(bodies.begin(), bodies.end(),
				[](const mech::MechBodyHost& b) {
					return b.has_aperture() && b.any_payload()
						&& b.aperture_d > mech_cfg::MAX_MOBILE_APERTURE_D;
				}), bodies.end());
			if (bodies.size() != before) {
				LOG_ERROR("MechController::load: " + std::to_string(before - bodies.size())
					+ " mech bodies carry a MOBILE aperture above the coverage bound ("
					+ std::to_string(mech_cfg::MAX_MOBILE_APERTURE_D) + ") and were dropped");
			}
		}
		if (!m_two_layers) {
			const size_t before = bodies.size();
			bodies.erase(std::remove_if(bodies.begin(), bodies.end(),
				[](const mech::MechBodyHost& b) {
					return b.has_payload(1) || b.has_aperture();
				}), bodies.end());
			if (bodies.size() != before) {
				LOG_ERROR("MechController::load: " + std::to_string(before - bodies.size())
					+ " mech bodies need a second layer (back payload / aperture) and were "
					"dropped in this one-layer world");
			}
			if (bodies.empty() && tombstones.empty()) return false;
		}
		// A spark needs buffers (set_spark's precondition): in a world that
		// has none the body loads, the spark is dropped loudly.
		if (!m_buffers_on) {
			int dropped = 0;
			for (mech::MechBodyHost& b : bodies) {
				if (b.spark.energy_q == 0u) continue;
				b.spark = mech::MechSpark{};
				++dropped;
			}
			if (dropped > 0) {
				LOG_ERROR("MechController::load: " + std::to_string(dropped)
					+ " spark(s) dropped — this world has no energy buffers");
			}
		}
		std::copy(bodies.begin(), bodies.end(), m_bodies.begin());
		m_tombstones = std::move(tombstones);
		m_next_object_id = next_id;
		m_residency_dirty = true;

		// Rebuild the id pool: every live body's pair id + every quarantined
		// tombstone id is taken; everything else below the high-water mark is
		// free. Deterministic — once, inside the fixed load schedule.
		{
			std::vector<data_set::tracked_id_t> used;
			for (const mech::MechBodyHost& b : m_bodies) {
				if (b.id != 0 && b.tracked_id != 0) used.push_back(b.tracked_id);
			}
			for (const uint16_t id : m_tombstones) used.push_back(id);
			m_tracked->reset_reservations(used);
		}

		// GPU registry restore: identity = the persisted pair id (NO position
		// matching — design §7: the payloads carry tracked_id in the loaded
		// domain content; the first prep populates the table and the refresh
		// validates the pair). The anchor restores from the install point —
		// the SAME GlobalPosition + float-cast conversion the spawn used
		// (exact double round-trip for |world| << 2^29).
		for (size_t i = 0; i < m_bodies.size(); ++i) {
			if (m_bodies[i].id == 0) continue;
			upload_body(static_cast<int>(i), compose_entry(m_bodies[i]));
		}
		persist();   // the cache copy must exist for the next save
		LOG_MESSAGE("MechController: loaded {} bodies ({} with matter, {} with an aperture), "
			"{} tombstones (next id {})",
			body_count(), payload_body_count(), aperture_count(),
			static_cast<int>(m_tombstones.size()), m_next_object_id);
		return true;
	}

	int MechController::body_count() const
	{
		return static_cast<int>(std::count_if(m_bodies.begin(), m_bodies.end(),
			[](const mech::MechBodyHost& b) { return b.id != 0; }));
	}

	int MechController::payload_body_count() const
	{
		return static_cast<int>(std::count_if(m_bodies.begin(), m_bodies.end(),
			[](const mech::MechBodyHost& b) { return b.id != 0 && b.any_payload(); }));
	}

	int MechController::aperture_count() const
	{
		return static_cast<int>(std::count_if(m_bodies.begin(), m_bodies.end(),
			[](const mech::MechBodyHost& b) { return b.id != 0 && b.has_aperture(); }));
	}
}
