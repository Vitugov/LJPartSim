#include "orchestration/controllers/zones_controller.h"
#include "orchestration/controllers/zones_persistence.h"
#include "infinite_gpu_world.h"
#include "core/configs/domains_config.h"
#include "core/configs/zones_config.h"
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include <algorithm>
#include <cmath>
#include <string>

namespace particle_craft::orchestration
{
	namespace zones = physics_engine::zones;
	namespace zcfg = core::config::zones;
	namespace dom_cfg = core::config::domains;

	namespace {
		int grid_of(const double world, const double size) {
			return static_cast<int>(std::floor(world / size));
		}
	}

	ZonesController::ZonesController(igw::InfiniteGpuWorld* world,
	                                 std::vector<uint8_t> type_site_counts,
	                                 bool two_layers, bool buffers_on, bool open_boundary,
	                                 cudaStream_t sim_stream)
		: m_world(world)
		, m_type_site_counts(std::move(type_site_counts))
		, m_layer_count(two_layers ? 2 : 1)
		, m_buffers_on(buffers_on)
		, m_open_boundary(open_boundary)
		, m_sim_stream(sim_stream)
		, m_stats_cache(static_cast<size_t>(MAX_LAYERS) * SLOTS)
	{
		// Preallocated in every world (~100 KB of device memory for a feature
		// that may stay unused) — the zero-RUNTIME-allocations invariant.
		const size_t total = static_cast<size_t>(MAX_LAYERS) * SLOTS;
		m_gpu_registry.allocate(total);
		m_gpu_stats.allocate(total);
		CHECK_CUDA_ERROR(cudaMemsetAsync(m_gpu_registry.data(), 0,
			sizeof(ZoneGpu) * total, m_sim_stream));
		CHECK_CUDA_ERROR(cudaMemsetAsync(m_gpu_stats.data(), 0,
			sizeof(ZoneStatsGpu) * total, m_sim_stream));
		m_removal_counts.allocate(2);
		CHECK_CUDA_ERROR(cudaMemsetAsync(m_removal_counts.data(), 0,
			sizeof(int) * 2, m_sim_stream));
		for (int L = 0; L < MAX_LAYERS; ++L) {
			m_scratch[L].allocate(static_cast<size_t>(zones::SCRATCH_INTS));
			m_removals[L].allocate(static_cast<size_t>(zcfg::SINK_MAX_REMOVALS));
			m_tick.zones[L] = m_gpu_registry.data() + L * SLOTS;
			m_tick.stats[L] = m_gpu_stats.data() + L * SLOTS;
			m_tick.scratch[L] = m_scratch[L].data();
			m_tick.removals[L] = m_removals[L].data();
		}
		m_tick.removal_counts = m_removal_counts.data();
		m_tick.clock = 0;
		for (int i = 0; i < MIRROR_SLOTS; ++i) {
			m_mirror[i].allocate(total);
			CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&m_mirror_event[i],
				cudaEventDisableTiming));
		}
	}

	ZonesController::~ZonesController()
	{
		// Destroyed after the owner thread stopped and the device drained.
		for (int i = 0; i < MIRROR_SLOTS; ++i) {
			if (m_mirror_event[i] != nullptr) cudaEventDestroy(m_mirror_event[i]);
		}
	}

	// ------------------------------------------------------------------------
	// Lookup
	// ------------------------------------------------------------------------

	ZonesController::ZoneHost* ZonesController::find(int zone_id)
	{
		if (zone_id <= 0) return nullptr;
		for (int L = 0; L < MAX_LAYERS; ++L)
			for (int s = 0; s < SLOTS; ++s)
				if (m_zones[L][s].id == zone_id) return &m_zones[L][s];
		return nullptr;
	}

	const ZonesController::ZoneHost* ZonesController::find(int zone_id) const
	{
		return const_cast<ZonesController*>(this)->find(zone_id);
	}

	int ZonesController::zone_count() const
	{
		int n = 0;
		for (int L = 0; L < MAX_LAYERS; ++L)
			for (int s = 0; s < SLOTS; ++s)
				if (m_zones[L][s].id != 0) ++n;
		return n;
	}

	// ------------------------------------------------------------------------
	// Validation
	// ------------------------------------------------------------------------

	bool ZonesController::apply_entries(ZoneHost& zone, const core::shared::ZoneEntry* entries,
	                                    int entry_count, const char* who) const
	{
		const bool feed = zone.kind == zones::ZONE_FEED;
		if (entry_count < (feed ? 1 : 0) || entry_count > zcfg::MAX_ENTRIES
			|| (entry_count > 0 && entries == nullptr)) {
			LOG_ERROR(std::string(who) + ": rejected (a feed zone needs 1.."
				+ std::to_string(zcfg::MAX_ENTRIES) + " entries, a sink zone 0.."
				+ std::to_string(zcfg::MAX_ENTRIES) + ")");
			return false;
		}
		const int types = static_cast<int>(m_type_site_counts.size());
		for (int e = 0; e < entry_count; ++e) {
			const int type = entries[e].moleculeTypeId;
			const float density = entries[e].density;
			if (type < 0 || type >= types) {
				LOG_ERROR(std::string(who) + ": rejected (unknown molecule type "
					+ std::to_string(type) + ")");
				return false;
			}
			if (!std::isfinite(density) || density < 0.0f) {
				LOG_ERROR(std::string(who) + ": rejected (a density must be finite and >= 0)");
				return false;
			}
			if (feed && m_type_site_counts[type] != 1) {
				LOG_ERROR(std::string(who) + ": rejected (molecule type " + std::to_string(type)
					+ " has " + std::to_string(m_type_site_counts[type])
					+ " LJ sites — a feed zone gives birth to single-site molecules only)");
				return false;
			}
			for (int p = 0; p < e; ++p) {
				if (entries[p].moleculeTypeId == type) {
					LOG_ERROR(std::string(who) + ": rejected (molecule type "
						+ std::to_string(type) + " is listed twice)");
					return false;
				}
			}
		}
		zone.entry_count = entry_count;
		for (int e = 0; e < zcfg::MAX_ENTRIES; ++e) {
			zone.entries[e].type_id = (e < entry_count) ? entries[e].moleculeTypeId : 0;
			zone.entries[e].density = (e < entry_count) ? entries[e].density : 0.0f;
		}
		return true;
	}

	bool ZonesController::density_fits(const ZoneHost& zone, const char* who) const
	{
		if (zone.kind != zones::ZONE_FEED) return true;
		// Owner decision 1: what the feed zones sharing an area ask for must
		// fit the engine's per-area limits (molecules per area, LJ sites per
		// area). Feed species are single-site, so both sums are the same
		// number; other matter in the area is not knowable here — its
		// overflow is the runtime FEED_DROP_CAPACITY path.
		float sum = 0.0f;
		for (int e = 0; e < zone.entry_count; ++e) sum += zone.entries[e].density;
		for (int s = 0; s < SLOTS; ++s) {
			const ZoneHost& other = m_zones[zone.layer][s];
			if (other.id == 0 || other.id == zone.id || other.kind != zones::ZONE_FEED) continue;
			if (other.x1 >= zone.x2 || other.x2 <= zone.x1
				|| other.y1 >= zone.y2 || other.y2 <= zone.y1) continue;
			for (int e = 0; e < other.entry_count; ++e) sum += other.entries[e].density;
		}
		const float limit = std::min(zcfg::DENSITY_LIMIT_MOLECULES, zcfg::DENSITY_LIMIT_LJ_SITES);
		if (sum > limit) {
			LOG_ERROR(std::string(who) + ": rejected (the summed target density "
				+ std::to_string(sum) + " of the feed zones sharing this area exceeds the "
				"engine's per-area limit " + std::to_string(limit) + " molecules per unit^2)");
			return false;
		}
		return true;
	}

	// ------------------------------------------------------------------------
	// Owner-thread mutations (ZoneCommand dispatch)
	// ------------------------------------------------------------------------

	int ZonesController::add_zone(uint32_t kind, int layer,
	                              double x1, double y1, double x2, double y2,
	                              const core::shared::ZoneEntry* entries, int entry_count,
	                              float velocity_x, float velocity_y, float thermal_speed,
	                              float buffer_temperature, int period)
	{
		const char* who = (kind == zones::ZONE_FEED) ? "AddFeedZone" : "AddSinkZone";
		if (kind != zones::ZONE_FEED && kind != zones::ZONE_SINK) return 0;
		if (!valid_layer(layer)) {
			LOG_ERROR(std::string(who) + ": rejected (layer " + std::to_string(layer)
				+ " does not exist in this world)");
			return 0;
		}
		if (!(x1 < x2) || !(y1 < y2)
			|| x2 - x1 > zcfg::MAX_EXTENT || y2 - y1 > zcfg::MAX_EXTENT) {
			LOG_ERROR(std::string(who) + ": rejected (the rect must satisfy x1 < x2, y1 < y2 "
				"and a side of at most " + std::to_string(zcfg::MAX_EXTENT) + ")");
			return 0;
		}
		if (period < 1 || period > zcfg::MAX_PERIOD) {
			LOG_ERROR(std::string(who) + ": rejected (period must be in [1, "
				+ std::to_string(zcfg::MAX_PERIOD) + "])");
			return 0;
		}
		if (kind == zones::ZONE_FEED && buffer_temperature != 0.0f && !m_buffers_on) {
			LOG_ERROR(std::string(who) + ": rejected (bufferTemperature != 0 in a world "
				"without energy buffers)");
			return 0;
		}
		int slot = -1;
		for (int s = 0; s < SLOTS; ++s) {
			if (m_zones[layer][s].id == 0) { slot = s; break; }
		}
		if (slot < 0) {
			LOG_ERROR(std::string(who) + ": rejected (the layer already holds "
				+ std::to_string(SLOTS) + " zones)");
			return 0;
		}

		ZoneHost zone;
		zone.kind = kind;
		zone.layer = layer;
		zone.enabled = 1;
		zone.period = period;
		zone.phase = m_tick.clock;   // first evaluation = the next simulated update
		zone.x1 = x1; zone.y1 = y1; zone.x2 = x2; zone.y2 = y2;
		zone.velocity_x = velocity_x;
		zone.velocity_y = velocity_y;
		zone.thermal_speed = thermal_speed;
		zone.buffer_temperature = buffer_temperature;
		if (!apply_entries(zone, entries, entry_count, who)) return 0;
		if (!density_fits(zone, who)) return 0;

		zone.id = m_next_zone_id++;
		zone.slot = slot;
		m_zones[layer][slot] = zone;
		// A fresh statistics record under the new uid (the mirror's
		// generation guard) — the slot may have served another zone.
		ZoneStatsGpu stats{};
		stats.uid = static_cast<uint32_t>(zone.id);
		upload_stats(layer, slot, stats);
		m_stats_cache[static_cast<size_t>(layer) * SLOTS + slot] = stats;
		// (No lambda latch: zone births are born mature.)
		m_dirty = true;
		return zone.id;
	}

	int ZonesController::set_entries(int zone_id, const core::shared::ZoneEntry* entries,
	                                 int entry_count)
	{
		ZoneHost* zone = find(zone_id);
		if (zone == nullptr) {
			LOG_ERROR("SetZoneEntries: rejected (unknown zone id " + std::to_string(zone_id) + ")");
			return 0;
		}
		ZoneHost next = *zone;
		if (!apply_entries(next, entries, entry_count, "SetZoneEntries")) return 0;
		if (!density_fits(next, "SetZoneEntries")) return 0;
		*zone = next;
		m_dirty = true;
		return 1;
	}

	int ZonesController::set_enabled(int zone_id, int enabled)
	{
		ZoneHost* zone = find(zone_id);
		if (zone == nullptr) {
			LOG_ERROR("SetZoneEnabled: rejected (unknown zone id " + std::to_string(zone_id) + ")");
			return 0;
		}
		const int value = (enabled != 0) ? 1 : 0;
		if (zone->enabled != value) {
			zone->enabled = value;
			m_dirty = true;
		}
		return 1;
	}

	int ZonesController::remove_zone(int zone_id)
	{
		ZoneHost* zone = find(zone_id);
		if (zone == nullptr) {
			LOG_ERROR("RemoveZone: rejected (unknown zone id " + std::to_string(zone_id) + ")");
			return 0;
		}
		*zone = ZoneHost{};
		m_dirty = true;
		return 1;
	}

	int ZonesController::clear_all()
	{
		const int n = zone_count();
		for (int L = 0; L < MAX_LAYERS; ++L)
			for (int s = 0; s < SLOTS; ++s)
				m_zones[L][s] = ZoneHost{};
		if (n > 0) m_dirty = true;
		return n;
	}

	// ------------------------------------------------------------------------
	// Telemetry
	// ------------------------------------------------------------------------

	int ZonesController::query(core::shared::ZoneInfo* out, int capacity)
	{
		if (out == nullptr || capacity <= 0) return 0;
		publish_mirror();
		int n = 0;
		for (int L = 0; L < MAX_LAYERS && n < capacity; ++L) {
			for (int s = 0; s < SLOTS && n < capacity; ++s) {
				const ZoneHost& z = m_zones[L][s];
				if (z.id == 0) continue;
				const ZoneStatsGpu& st = m_stats_cache[static_cast<size_t>(L) * SLOTS + s];
				const bool fresh = st.uid == static_cast<uint32_t>(z.id);
				core::shared::ZoneInfo info{};
				info.id = z.id;
				info.kind = static_cast<int>(z.kind);
				info.layer = z.layer;
				info.enabled = z.enabled;
				info.period = z.period;
				info.entryCount = z.entry_count;
				info.x1 = z.x1; info.y1 = z.y1; info.x2 = z.x2; info.y2 = z.y2;
				info.velocityX = z.velocity_x;
				info.velocityY = z.velocity_y;
				info.thermalSpeed = z.thermal_speed;
				info.bufferTemperature = z.buffer_temperature;
				info.activeArea = m_gpu_host[L][s].active_area;
				info.droppedCapacity = fresh ? st.dropped_capacity : 0u;
				info.bornTotal = static_cast<double>(fresh ? st.born_total : z.born_total);
				info.removedTotal = static_cast<double>(fresh ? st.removed_total : z.removed_total);
				int count = 0, deficit = 0;
				if (fresh) {
					for (int e = 0; e < zcfg::MAX_ENTRIES; ++e) {
						count += st.last_count[e];
						deficit += st.last_deficit[e];
					}
				}
				info.lastCount = count;
				info.lastDeficit = deficit;
				out[n++] = info;
			}
		}
		return n;
	}

	int ZonesController::query_entries(int zone_id, core::shared::ZoneEntryInfo* out,
	                                   int capacity)
	{
		if (out == nullptr || capacity <= 0) return 0;
		publish_mirror();
		for (int L = 0; L < MAX_LAYERS; ++L) {
			for (int s = 0; s < SLOTS; ++s) {
				const ZoneHost& z = m_zones[L][s];
				if (z.id != zone_id || z.id == 0) continue;
				const ZoneStatsGpu& st = m_stats_cache[static_cast<size_t>(L) * SLOTS + s];
				const bool fresh = st.uid == static_cast<uint32_t>(z.id);
				const int n = std::min(z.entry_count, capacity);
				for (int e = 0; e < n; ++e) {
					out[e].moleculeTypeId = z.entries[e].type_id;
					out[e].density = z.entries[e].density;
					out[e].lastCount = fresh ? st.last_count[e] : 0;
					out[e].lastDeficit = fresh ? st.last_deficit[e] : 0;
				}
				return n;
			}
		}
		return 0;
	}

	// ------------------------------------------------------------------------
	// Runtime block
	// ------------------------------------------------------------------------

	zones::ZoneGpu ZonesController::compose_entry(const ZoneHost& zone) const
	{
		ZoneGpu entry{};
		if (zone.id == 0) return entry;   // kind = ZONE_EMPTY
		entry.kind = zone.kind;
		entry.period = zone.period;
		entry.phase = zone.phase;
		entry.uid = static_cast<uint32_t>(zone.id);
		entry.entry_count = zone.entry_count;
		entry.velocity_x = zone.velocity_x;
		entry.velocity_y = zone.velocity_y;
		entry.thermal_speed = zone.thermal_speed;
		entry.buffer_temperature = zone.buffer_temperature;
		entry.x1 = zone.x1; entry.y1 = zone.y1; entry.x2 = zone.x2; entry.y2 = zone.y2;
		for (int e = 0; e < zcfg::MAX_ENTRIES; ++e) entry.entries[e] = zone.entries[e];

		// Coverage + the active area: rect ∩ active domains, minus the frozen
		// skin strips of every open side (the same band the device refuses
		// births in: the outer FROZEN_SKIN_CHUNKS chunks of a side with no
		// neighbour). Targets and floors are density * this area, so a zone
		// astride the active boundary asks only for what it can hold.
		const double skin_w = dom_cfg::FROZEN_SKIN_CHUNKS * (dom_cfg::WIDTH / 6.0);
		const double skin_h = dom_cfg::FROZEN_SKIN_CHUNKS * (dom_cfg::HEIGHT / 6.0);
		bool covered = false;
		double area = 0.0;
		if (m_world != nullptr) {
			const int gx0 = grid_of(zone.x1, dom_cfg::WIDTH);
			const int gx1 = grid_of(zone.x2, dom_cfg::WIDTH);
			const int gy0 = grid_of(zone.y1, dom_cfg::HEIGHT);
			const int gy1 = grid_of(zone.y2, dom_cfg::HEIGHT);
			for (int gy = gy0; gy <= gy1; ++gy) {
				for (int gx = gx0; gx <= gx1; ++gx) {
					if (m_world->domain_index(make_int2(gx, gy), 0) < 0) continue;
					double lo_x = gx * dom_cfg::WIDTH, hi_x = lo_x + dom_cfg::WIDTH;
					double lo_y = gy * dom_cfg::HEIGHT, hi_y = lo_y + dom_cfg::HEIGHT;
					if (std::min(zone.x2, hi_x) > std::max(zone.x1, lo_x)
						&& std::min(zone.y2, hi_y) > std::max(zone.y1, lo_y)) covered = true;
					if (!m_open_boundary) {
						if (m_world->domain_index(make_int2(gx - 1, gy), 0) < 0) lo_x += skin_w;
						if (m_world->domain_index(make_int2(gx + 1, gy), 0) < 0) hi_x -= skin_w;
						if (m_world->domain_index(make_int2(gx, gy - 1), 0) < 0) lo_y += skin_h;
						if (m_world->domain_index(make_int2(gx, gy + 1), 0) < 0) hi_y -= skin_h;
					}
					const double w = std::min(zone.x2, hi_x) - std::max(zone.x1, lo_x);
					const double h = std::min(zone.y2, hi_y) - std::max(zone.y1, lo_y);
					if (w > 0.0 && h > 0.0) area += w * h;
				}
			}
		}
		entry.active_area = static_cast<float>(area);
		entry.live = (zone.enabled != 0 && covered) ? 1u : 0u;
		return entry;
	}

	void ZonesController::refresh_runtime()
	{
		if (!m_dirty) return;
		for (int L = 0; L < MAX_LAYERS; ++L)
			for (int s = 0; s < SLOTS; ++s)
				m_gpu_host[L][s] = compose_entry(m_zones[L][s]);
		// Synchronous H2D on the owner thread (an event point, never per
		// update); ordered after any in-flight update on the blocking sim
		// stream — the mech point-upload precedent.
		CHECK_CUDA_ERROR(cudaMemcpy(m_gpu_registry.data(), &m_gpu_host[0][0],
			sizeof(ZoneGpu) * MAX_LAYERS * SLOTS, cudaMemcpyHostToDevice));
		m_dirty = false;
	}

	bool ZonesController::feed_due(int layer) const
	{
		if (!valid_layer(layer)) return false;
		for (int s = 0; s < SLOTS; ++s) {
			const ZoneGpu& z = m_gpu_host[layer][s];
			if (z.kind == zones::ZONE_FEED && zones::zone_due(z, m_tick.clock)) return true;
		}
		return false;
	}

	bool ZonesController::sink_due(int layer) const
	{
		if (!valid_layer(layer)) return false;
		for (int s = 0; s < SLOTS; ++s) {
			const ZoneGpu& z = m_gpu_host[layer][s];
			if (z.kind == zones::ZONE_SINK && zones::zone_due(z, m_tick.clock)) return true;
		}
		return false;
	}

	void ZonesController::upload_stats(int layer, int slot, const ZoneStatsGpu& stats)
	{
		CHECK_CUDA_ERROR(cudaMemcpy(m_gpu_stats.data() + layer * SLOTS + slot, &stats,
			sizeof(ZoneStatsGpu), cudaMemcpyHostToDevice));
	}

	void ZonesController::publish_mirror()
	{
		if (m_mirror_inflight < 0) return;
		if (cudaEventQuery(m_mirror_event[m_mirror_inflight]) != cudaSuccess) return;
		const ZoneStatsGpu* mirror = m_mirror[m_mirror_inflight].data();
		for (int L = 0; L < MAX_LAYERS; ++L) {
			for (int s = 0; s < SLOTS; ++s) {
				const size_t i = static_cast<size_t>(L) * SLOTS + s;
				ZoneHost& z = m_zones[L][s];
				// Generation guard: a readback in flight across a remove + add
				// shows the slot's previous occupant — trust a matching uid only.
				if (z.id == 0 || mirror[i].uid != static_cast<uint32_t>(z.id)) continue;
				m_stats_cache[i] = mirror[i];
				z.born_total = mirror[i].born_total;
				z.removed_total = mirror[i].removed_total;
			}
		}
		m_mirror_inflight = -1;
	}

	void ZonesController::on_update()
	{
		// One SIMULATED update passed: the clock is the evaluation schedule
		// and the candidate salt (persisted — a pause burns nothing).
		++m_tick.clock;
		publish_mirror();
		if (zone_count() == 0) return;
		if (m_mirror_inflight >= 0) return;   // previous copy not consumed yet
		const int slot = m_mirror_next;
		CHECK_CUDA_ERROR(cudaMemcpyAsync(m_mirror[slot].data(), m_gpu_stats.data(),
			sizeof(ZoneStatsGpu) * MAX_LAYERS * SLOTS,
			cudaMemcpyDeviceToHost, m_sim_stream));
		CHECK_CUDA_ERROR(cudaEventRecord(m_mirror_event[slot], m_sim_stream));
		m_mirror_inflight = slot;
		m_mirror_next = (slot + 1) % MIRROR_SLOTS;
	}

	// ------------------------------------------------------------------------
	// Persistence (zones.json in saves)
	// ------------------------------------------------------------------------

	void ZonesController::save_to(const std::filesystem::path& save_dir)
	{
		const std::filesystem::path file = save_dir / "zones.json";
		if (zone_count() == 0) {
			// No zones = no file; a stale one from an earlier save into the
			// same directory must not resurrect zones on load.
			std::error_code ec;
			std::filesystem::remove(file, ec);
			return;
		}
		// Fresh totals: a small synchronous readback (a cold path — the save
		// barrier already holds the owner thread between updates).
		std::vector<ZoneStatsGpu> stats(static_cast<size_t>(MAX_LAYERS) * SLOTS);
		CHECK_CUDA_ERROR(cudaMemcpy(stats.data(), m_gpu_stats.data(),
			sizeof(ZoneStatsGpu) * stats.size(), cudaMemcpyDeviceToHost));
		std::vector<ZoneHost> list;
		for (int L = 0; L < MAX_LAYERS; ++L) {
			for (int s = 0; s < SLOTS; ++s) {
				ZoneHost& z = m_zones[L][s];
				if (z.id == 0) continue;
				const ZoneStatsGpu& st = stats[static_cast<size_t>(L) * SLOTS + s];
				if (st.uid == static_cast<uint32_t>(z.id)) {
					z.born_total = st.born_total;
					z.removed_total = st.removed_total;
					m_stats_cache[static_cast<size_t>(L) * SLOTS + s] = st;
				}
				list.push_back(z);
			}
		}
		zones_persistence::write(file, list, m_next_zone_id, m_tick.clock);
	}

	bool ZonesController::load(const std::filesystem::path& dir)
	{
		std::vector<ZoneHost> list;
		int next_id = 1;
		uint32_t clock = 0;
		if (!zones_persistence::read(dir / "zones.json", list, next_id, clock)) {
			return false;
		}
		if (list.empty()) return true;   // no section — nothing to restore

		clear_all();
		int restored = 0, dropped = 0;
		for (const ZoneHost& src : list) {
			// The same rules as the Add path; a zone this world cannot host is
			// dropped LOUDLY and the rest of the registry loads.
			const bool kind_ok = src.kind == zones::ZONE_FEED || src.kind == zones::ZONE_SINK;
			core::shared::ZoneEntry entries[zcfg::MAX_ENTRIES] = {};
			for (int e = 0; e < src.entry_count && e < zcfg::MAX_ENTRIES; ++e) {
				entries[e].moleculeTypeId = src.entries[e].type_id;
				entries[e].density = src.entries[e].density;
			}
			ZoneHost zone = src;
			int slot = -1;
			if (kind_ok && valid_layer(src.layer)) {
				// The persisted slot first (the commit order is part of the
				// state a bit-exact continuation needs); a missing / taken
				// one falls back to the first free slot.
				if (src.slot >= 0 && src.slot < SLOTS && m_zones[src.layer][src.slot].id == 0) {
					slot = src.slot;
				} else {
					for (int s = 0; s < SLOTS; ++s) {
						if (m_zones[src.layer][s].id == 0) { slot = s; break; }
					}
				}
			}
			const bool ok = slot >= 0 && src.id > 0
				&& src.x1 < src.x2 && src.y1 < src.y2
				&& src.x2 - src.x1 <= zcfg::MAX_EXTENT && src.y2 - src.y1 <= zcfg::MAX_EXTENT
				&& src.period >= 1 && src.period <= zcfg::MAX_PERIOD
				&& std::isfinite(src.velocity_x) && std::isfinite(src.velocity_y)
				&& std::isfinite(src.thermal_speed) && src.thermal_speed >= 0.0f
				&& std::isfinite(src.buffer_temperature) && src.buffer_temperature >= 0.0f
				&& !(src.kind == zones::ZONE_FEED && src.buffer_temperature != 0.0f && !m_buffers_on)
				&& apply_entries(zone, entries, src.entry_count, "ZonesController::load");
			if (!ok) {
				LOG_ERROR("ZonesController::load: zone id " + std::to_string(src.id)
					+ " cannot live in this world and was dropped");
				++dropped;
				continue;
			}
			zone.slot = slot;
			m_zones[src.layer][slot] = zone;
			ZoneStatsGpu stats{};
			stats.uid = static_cast<uint32_t>(zone.id);
			stats.born_total = zone.born_total;
			stats.removed_total = zone.removed_total;
			upload_stats(src.layer, slot, stats);
			m_stats_cache[static_cast<size_t>(src.layer) * SLOTS + slot] = stats;
			++restored;
		}
		m_next_zone_id = std::max(next_id, 1);
		m_tick.clock = clock;
		m_dirty = true;
		LOG_MESSAGE("ZonesController: loaded {} zones ({} dropped), clock {}, next id {}",
			restored, dropped, clock, m_next_zone_id);
		return true;
	}
}
