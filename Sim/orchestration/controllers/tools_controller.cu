#include "orchestration/controllers/tools_controller.h"
#include "infinite_gpu_world.h"
#include "core/common/global_position.h"
#include "core/configs/domains_config.h"
#include "core/configs/bond_wca_config.h"   // S4: BOND_ZONE_UPDATES
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include <algorithm>
#include <cmath>
#include <vector>


namespace particle_craft::orchestration
{
	namespace dom_cfg = core::config::domains;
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

	ToolsController::ToolsController(igw::InfiniteGpuWorld* world, int active_capacity,
	                                 bool two_layers, cudaStream_t sim_stream,
	                                 core::common::DeviceSpan<data_set::ToolsLookup> tools_span)
		: m_world(world)
		, m_sim_stream(sim_stream)
		, m_capacity(active_capacity)
		, m_lookup_channel(tools_span)
	{
		// D5: one full tool-state set per layer (back allocated only when the
		// world is two-layer — the one-layer path keeps a single LayerState).
		m_layer_count = two_layers ? 2 : 1;
		for (int L = 0; L < m_layer_count; ++L) {
			LayerState& ls = m_layers[L];
			ls.accum.allocate(static_cast<size_t>(active_capacity));
			ls.records.allocate(static_cast<size_t>(active_capacity));
			ls.stamps.allocate(static_cast<size_t>(active_capacity));
			ls.brush_accum.allocate(1);
			ls.stamp_staging.allocate(static_cast<size_t>(active_capacity));
			CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&ls.staging_event, cudaEventDisableTiming));
			for (int i = 0; i < MIRROR_SLOTS; ++i) {
				ls.mirror[i].allocate(static_cast<size_t>(active_capacity));
				CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&ls.mirror_event[i], cudaEventDisableTiming));
			}
		}
		// 4A step 6: materialize the runtime blocks once — the WSM wiring
		// points at stable addresses from init on ("data is always ready").
		for (int L = 0; L < m_layer_count; ++L) refresh_layer_runtime(L);
	}

	ToolsController::~ToolsController()
	{
		// The initializer destroys this AFTER the owner thread stopped and the
		// device drained — the events are safe to destroy.
		for (int L = 0; L < m_layer_count; ++L) {
			LayerState& ls = m_layers[L];
			if (ls.staging_event != nullptr) cudaEventDestroy(ls.staging_event);
			for (int i = 0; i < MIRROR_SLOTS; ++i) {
				if (ls.mirror_event[i] != nullptr) cudaEventDestroy(ls.mirror_event[i]);
			}
		}
	}

	// ------------------------------------------------------------------------
	// Stamp map mutations (owner thread)
	// ------------------------------------------------------------------------

	int ToolsController::add_zone(int layer, double x1, double y1, double x2, double y2,
	                              float target_kin, float coupling)
	{
		if (!valid_layer(layer)) return -1;
		LayerState& ls = m_layers[layer];
		const igw::GridRect rect = domain_rect_for(x1, y1, x2, y2);
		int stamped = 0;
		for (int y = rect.y_min(); y <= rect.y_max(); ++y) {
			for (int x = rect.x_min(); x <= rect.x_max(); ++x) {
				ls.stamp_map[{x, y}] = Stamp{ target_kin, coupling };   // last Add wins
				++stamped;
			}
		}
		if (stamped > 0) { ls.stamps_dirty = true; refresh_layer_runtime(layer); }
		return stamped;
	}

	int ToolsController::clear_zones_in_rect(int layer, double x1, double y1, double x2, double y2)
	{
		if (!valid_layer(layer)) return -1;
		LayerState& ls = m_layers[layer];
		const igw::GridRect rect = domain_rect_for(x1, y1, x2, y2);
		int cleared = 0;
		for (auto it = ls.stamp_map.begin(); it != ls.stamp_map.end(); ) {
			if (rect.contains(make_int2(it->first.first, it->first.second))) {
				it = ls.stamp_map.erase(it);
				++cleared;
			} else {
				++it;
			}
		}
		if (cleared > 0) { ls.stamps_dirty = true; refresh_layer_runtime(layer); }
		return cleared;
	}

	int ToolsController::clear_all_zones(int layer)
	{
		if (!valid_layer(layer)) return -1;
		LayerState& ls = m_layers[layer];
		const int cleared = static_cast<int>(ls.stamp_map.size());
		ls.stamp_map.clear();
		if (cleared > 0) { ls.stamps_dirty = true; refresh_layer_runtime(layer); }
		return cleared;
	}

	void ToolsController::set_brush(int layer, const phys_tools::BrushState& state)
	{
		if (!valid_layer(layer)) return;
		m_layers[layer].brush = state;
		// 4A step 5: ONE domain_index(center) per command event (§2.6).
		m_layers[layer].brush_anchor = (state.active != 0)
			? resolve_anchor(state.cx, state.cy) : data_set::ToolAnchor{};
		m_lookup_dirty = true;
		refresh_layer_runtime(layer);
	}

	void ToolsController::set_hand(int layer, const phys_tools::HandState& state)
	{
		if (!valid_layer(layer)) return;
		m_layers[layer].hand = state;
		m_layers[layer].hand_anchor = (state.active != 0)
			? resolve_anchor(state.cx, state.cy) : data_set::ToolAnchor{};
		m_lookup_dirty = true;
		refresh_layer_runtime(layer);
	}

	void ToolsController::set_monitoring(int layer, bool enabled)
	{
		if (!valid_layer(layer)) return;
		m_layers[layer].monitoring = enabled;
		refresh_layer_runtime(layer);
	}

	// ------------------------------------------------------------------------
	// BondZones (solid authoring S4): forced-formation zones with a countdown
	// ------------------------------------------------------------------------

	int ToolsController::add_bond_zone(int layer, double x1, double y1, double x2, double y2)
	{
		namespace bondwca_cfg = core::config::bondwca;
		if (!m_bond_zones_enabled || !valid_layer(layer)) return 0;
		if (static_cast<int>(m_bond_zones[layer].size()) >= MAX_BOND_ZONES) {
			LOG_ERROR("add_bond_zone: zone budget full ({} per layer) — refused",
				MAX_BOND_ZONES);
			return 0;
		}
		const int before = m_bond_zone_tick.count[layer];
		m_bond_zones[layer].push_back(BondZone{
			std::min(x1, x2), std::min(y1, y2), std::max(x1, x2), std::max(y1, y2),
			bondwca_cfg::BOND_ZONE_UPDATES });
		refresh_bond_zones(layer);
		const int covered = m_bond_zone_tick.count[layer] - before;
		if (covered <= 0) {
			// The rect covers no active domain — a stored zone would burn its
			// lifetime doing nothing; refuse instead.
			m_bond_zones[layer].pop_back();
			refresh_bond_zones(layer);
			return 0;
		}
		return covered;
	}

	void ToolsController::bond_zones_on_update()
	{
		// One SIMULATED update of lifetime burnt per zone (a paused world
		// burns nothing — this hook rides the completion boundary only).
		for (int L = 0; L < m_layer_count; ++L) {
			if (m_bond_zones[L].empty()) continue;
			bool changed = false;
			for (auto it = m_bond_zones[L].begin(); it != m_bond_zones[L].end(); ) {
				if (--(it->remaining) <= 0) {
					it = m_bond_zones[L].erase(it);
					changed = true;
				} else {
					++it;
				}
			}
			if (changed) refresh_bond_zones(L);
		}
	}

	void ToolsController::refresh_bond_zones(int layer)
	{
		namespace bond_pe = physics_engine::bond;
		if (m_bond_zone_dev[layer].size() == 0) {
			m_bond_zone_dev[layer].allocate(static_cast<size_t>(m_capacity));
			m_bond_zone_staging[layer].allocate(static_cast<size_t>(m_capacity));
		}
		int n = 0;
		for (const BondZone& z : m_bond_zones[layer]) {
			const igw::GridRect cells = domain_rect_for(z.x1, z.y1, z.x2, z.y2);
			for (int cy = cells.y_min(); cy <= cells.y_max(); ++cy) {
				for (int cx = cells.x_min(); cx <= cells.x_max(); ++cx) {
					const int idx = m_world->domain_index(make_int2(cx, cy), 0);
					if (idx < 0) continue;
					if (n >= m_capacity) {
						LOG_WARNING("refresh_bond_zones: entry list exceeds capacity — truncated");
						break;
					}
					// The domain-LOCAL rect (unclamped — halo positions of a
					// straddling pair are tested in this frame too, the mech
					// tunnel footprint idiom).
					m_bond_zone_staging[layer][n] = bond_pe::BondZoneEntry{
						idx,
						make_float4(
							static_cast<float>(z.x1 - cx * static_cast<double>(dom_cfg::WIDTH)),
							static_cast<float>(z.y1 - cy * static_cast<double>(dom_cfg::HEIGHT)),
							static_cast<float>(z.x2 - cx * static_cast<double>(dom_cfg::WIDTH)),
							static_cast<float>(z.y2 - cy * static_cast<double>(dom_cfg::HEIGHT))) };
					++n;
				}
			}
		}
		if (n > 0) {
			CHECK_CUDA_ERROR(cudaMemcpy(m_bond_zone_dev[layer].data(),
				m_bond_zone_staging[layer].data(),
				sizeof(bond_pe::BondZoneEntry) * static_cast<size_t>(n),
				cudaMemcpyHostToDevice));
		}
		m_bond_zone_tick.entries[layer] = m_bond_zone_dev[layer].data();
		m_bond_zone_tick.count[layer] = n;
	}

	void ToolsController::on_rebuild_applied()
	{
		// Active-set indices changed: every layer's compact stamp list AND
		// the tool anchors are stale (anchor_slot is an active-set index) —
		// re-resolve at the rebuild event (§2.6).
		for (int L = 0; L < m_layer_count; ++L) {
			LayerState& ls = m_layers[L];
			ls.stamps_dirty = true;
			if (ls.brush.active != 0)
				ls.brush_anchor = resolve_anchor(ls.brush.cx, ls.brush.cy);
			if (ls.hand.active != 0)
				ls.hand_anchor = resolve_anchor(ls.hand.cx, ls.hand.cy);
		}
		m_lookup_dirty = true;
		for (int L = 0; L < m_layer_count; ++L) refresh_layer_runtime(L);
		// S4: active-set indices in the zone entries are stale too.
		for (int L = 0; L < m_layer_count; ++L) {
			if (!m_bond_zones[L].empty()) refresh_bond_zones(L);
		}
	}

	// ------------------------------------------------------------------------
	// Per-tick assembly (owner thread)
	// ------------------------------------------------------------------------

	void ToolsController::refresh_stamps(LayerState& ls)
	{
		// Compact list = stamps whose domain is ACTIVE right now. Guard the
		// pinned staging against a still-queued previous upload (tiny copy,
		// early in the stream — effectively instant).
		CHECK_CUDA_ERROR(cudaEventSynchronize(ls.staging_event));

		int n = 0;
		for (const auto& [coord, stamp] : ls.stamp_map) {
			const int idx = m_world->domain_index(
				make_int2(coord.first, coord.second), 0);
			if (idx < 0) continue;
			if (n >= m_capacity) {
				LOG_WARNING("ToolsController: active stamp list exceeds capacity — truncated");
				break;
			}
			ls.stamp_staging[n] = phys_tools::ZoneStampEntry{
				idx, stamp.target_kin, stamp.coupling };
			++n;
		}
		if (n > 0) {
			CHECK_CUDA_ERROR(cudaMemcpyAsync(ls.stamps.data(), ls.stamp_staging.data(),
				sizeof(phys_tools::ZoneStampEntry) * static_cast<size_t>(n),
				cudaMemcpyHostToDevice, m_sim_stream));
			CHECK_CUDA_ERROR(cudaEventRecord(ls.staging_event, m_sim_stream));
		}
		ls.stamp_count = n;
		ls.stamps_dirty = false;
	}

	data_set::ToolAnchor ToolsController::resolve_anchor(float cx, float cy) const
	{
		// ONE world->domain resolve (4A step 5, §2.6). Declared shift §5.4:
		// a center in an inactive domain leaves the anchor INACTIVE — the
		// whole tool is a no-op, no fallback search of active neighbors.
		const GlobalPosition center(make_double2(cx, cy));
		const int2 coord = center.domainPosition;
		const int idx = m_world->domain_index(coord, 0);
		data_set::ToolAnchor a;
		if (idx < 0) return a;   // inactive center domain -> inactive anchor
		a.active = 1;
		a.anchor_slot = idx;
		a.center_local = make_float2(
			cx - static_cast<float>(coord.x) * dom_cfg::WIDTH_F,
			cy - static_cast<float>(coord.y) * dom_cfg::HEIGHT_F);
		return a;
	}

	void ToolsController::push_lookup()
	{
		data_set::ToolsLookup value{};
		for (int L = 0; L < m_layer_count; ++L) {
			const LayerState& ls = m_layers[L];
			value.hand[L].anchor = ls.hand_anchor;
			value.hand[L].radius = ls.hand.radius;
			value.hand[L].strength = ls.hand.strength;
			value.brush[L].anchor = ls.brush_anchor;
			value.brush[L].radius = ls.brush.radius;
			value.brush[L].target_kin = ls.brush.target_kin;
			value.brush[L].coupling = ls.brush.coupling;
			value.stamp_count[L] = ls.stamp_count;
		}
		m_lookup_channel.push(value, m_sim_stream);
		m_lookup_dirty = false;
	}

	void ToolsController::refresh_layer_runtime(int layer)
	{
		// 4A step 6: the runtime block is re-assembled ONLY here, from every
		// mutating event (commands, rebuild hook) — the update itself never
		// consults the controller.
		if (!valid_layer(layer)) return;
		LayerState& ls = m_layers[layer];
		if (ls.stamps_dirty) { refresh_stamps(ls); m_lookup_dirty = true; }
		if (m_lookup_dirty) push_lookup();

		ls.tick = phys_tools::ThermostatTickInput{};
		ls.tick.accum = ls.accum.data();
		ls.tick.records = ls.records.data();
		ls.tick.stamps = ls.stamps.data();
		ls.tick.stamp_capacity = m_capacity;
		ls.tick.brush_accum = ls.brush_accum.data();
		ls.tick.zones = ls.stamp_count > 0;
		ls.tick.brush = ls.brush.active != 0 && ls.brush_anchor.active != 0;
		ls.tick.measure = ls.monitoring || ls.tick.zones || ls.tick.brush;
	}

	void ToolsController::enqueue_readback(int layer)
	{
		if (!valid_layer(layer)) return;
		LayerState& ls = m_layers[layer];

		// Publish a completed readback (owner side of the mirror handshake;
		// the owner side of the mirror handshake, 4A step 6).
		if (ls.mirror_writing >= 0 &&
		    cudaEventQuery(ls.mirror_event[ls.mirror_writing]) == cudaSuccess) {
			std::lock_guard<std::mutex> lock(ls.mirror_mutex);
			ls.mirror_published = ls.mirror_writing;
			ls.mirror_writing = -1;
		}

		if (!ls.tick.measure) return;
		// One D2H in flight at most; never into the published slot.
		if (ls.mirror_writing >= 0) return;   // previous still in flight — skip this tick
		int slot = -1;
		{
			std::lock_guard<std::mutex> lock(ls.mirror_mutex);
			for (int i = 0; i < MIRROR_SLOTS; ++i) {
				if (i != ls.mirror_published) { slot = i; break; }
			}
		}
		const int n = m_world->active_count();
		if (slot < 0 || n <= 0) return;
		const int count = std::min(n, m_capacity);
		CHECK_CUDA_ERROR(cudaMemcpyAsync(ls.mirror[slot].data(), ls.records.data(),
			sizeof(phys_tools::DomainTempRecord) * static_cast<size_t>(count),
			cudaMemcpyDeviceToHost, m_sim_stream));
		CHECK_CUDA_ERROR(cudaEventRecord(ls.mirror_event[slot], m_sim_stream));
		ls.mirror_count[slot] = count;
		ls.mirror_writing = slot;
	}

	// ------------------------------------------------------------------------
	// API-thread readback
	// ------------------------------------------------------------------------

	int ToolsController::get_domain_temperatures(int layer, double x1, double y1, double x2, double y2,
	                                             float* out, int capacity) const
	{
		if (out == nullptr || capacity <= 0) return -1;
		if (!valid_layer(layer)) return -1;
		const LayerState& ls = m_layers[layer];
		const igw::GridRect rect = domain_rect_for(x1, y1, x2, y2);
		const int w = rect.width();
		const int h = rect.height();
		if (w <= 0 || h <= 0) return -1;
		if (w * h > capacity) return -2;

		std::lock_guard<std::mutex> lock(ls.mirror_mutex);
		if (ls.mirror_published < 0) return -3;   // nothing measured yet

		for (int i = 0; i < w * h; ++i) out[i] = -1.0f;
		const auto& mirror = ls.mirror[ls.mirror_published];
		const int n = ls.mirror_count[ls.mirror_published];
		for (int i = 0; i < n; ++i) {
			const phys_tools::DomainTempRecord& rec = mirror[static_cast<size_t>(i)];
			if (rec.t < 0.0f) continue;
			if (!rect.contains(rec.coord)) continue;
			out[(rec.coord.y - rect.y_min()) * w + (rec.coord.x - rect.x_min())] = rec.t;
		}
		return w * h;
	}
}
