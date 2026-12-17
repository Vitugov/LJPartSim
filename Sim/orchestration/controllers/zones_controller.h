#pragma once

#include <cuda_runtime.h>
#include <filesystem>
#include <vector>
#include "physics/zones/zones_state.h"
#include "shared_structures.h"
#include "gcore/d_array.h"
#include "gcore/h_array.h"

namespace igw { class InfiniteGpuWorld; }

namespace particle_craft::orchestration
{
	// ========================================================================
	// ZonesController — the world registry of feed / sink zones
	// (docs/feed_sink_zones_plan.md). Owner-thread mutations dispatched
	// through the CommandInbox (ZoneCommand); persistence = zones.json in
	// saves.
	//
	// ONE registry, ONE id space, zones stored per layer. The device registry
	// and every evaluation buffer are preallocated at init (zero runtime
	// allocations); the device entries are re-uploaded ONLY at event points
	// (add / retune / enable / remove / active-set rebuild / load). The clock
	// is the single per-update input: it advances once per SIMULATED update
	// and is read by the WSM at launch on the owner thread.
	//
	// No zones => the activity bits stay false => ZERO launches (dormancy).
	// ========================================================================
	class ZonesController {
	public:
		// type_site_counts: LJ sites per molecule type (a feed species must be
		// single-site — the v1 cap). buffers_on: energy.enabled — a feed
		// bufferTemperature != 0 is a loud reject without buffers.
		ZonesController(igw::InfiniteGpuWorld* world,
		                std::vector<uint8_t> type_site_counts,
		                bool two_layers, bool buffers_on, bool open_boundary,
		                cudaStream_t sim_stream);
		~ZonesController();

		ZonesController(const ZonesController&) = delete;
		ZonesController& operator=(const ZonesController&) = delete;

		// --- owner-thread mutations (ZoneCommand dispatch) -------------------
		// Returns the zone id (> 0) or 0 on a loud reject. `kind` is
		// physics_engine::zones::ZONE_FEED | ZONE_SINK. Pure-math argument
		// sanity is validated at the API surface; identity, types, capacity
		// and the density caps live here.
		int add_zone(uint32_t kind, int layer, double x1, double y1, double x2, double y2,
		             const core::shared::ZoneEntry* entries, int entry_count,
		             float velocity_x, float velocity_y, float thermal_speed,
		             float buffer_temperature, int period);
		// Retune a live zone (1 | 0). The kind's entry rules apply.
		int set_entries(int zone_id, const core::shared::ZoneEntry* entries, int entry_count);
		// The valve (1 | 0).
		int set_enabled(int zone_id, int enabled);
		int remove_zone(int zone_id);
		// Removes every zone; returns how many.
		int clear_all();
		// Telemetry: writes up to `capacity` records from the host registry +
		// the stats mirror; returns the count. Both queries first publish a
		// COMPLETED mirror copy (never wait for one) — so a client that lets
		// the device drain after an update reads that update's exact totals.
		int query(core::shared::ZoneInfo* out, int capacity);
		// Per-entry telemetry of one zone; returns the entry count written
		// (0 = unknown id).
		int query_entries(int zone_id, core::shared::ZoneEntryInfo* out, int capacity);

		// Active-set rebuild: coverage and the active areas re-resolve at the
		// next refresh_runtime (dirty flag, the tools / mech pattern).
		void on_rebuild_applied() { m_dirty = true; }

		// zones.json restore (SimAPI_Load; absent file = no zones).
		bool load(const std::filesystem::path& dir);
		// Save hook (owner thread, SaveCommand path): a small synchronous
		// stats readback, then zones.json into the save dir. No zones = no
		// file (a stale one is removed).
		void save_to(const std::filesystem::path& save_dir);

		// --- the event-updated runtime block + dumb accessors ----------------
		const physics_engine::zones::ZonesTickInput* runtime() const { return &m_tick; }
		// Re-resolve coverage / active areas and upload the device registry
		// when dirty (the drive calls it at every tick-boundary refresh).
		void refresh_runtime();

		// Activity (pure functions of host state + the clock): this update
		// evaluates >= 1 feed / sink zone of `layer`.
		bool feed_due(int layer) const;
		bool sink_due(int layer) const;

		// Update-boundary hook (drive, after finish_update): advance the
		// clock (a paused refresh burns nothing), publish a completed stats
		// mirror and start the next non-blocking readback.
		void on_update();

		int zone_count() const;

	private:
		using ZoneHost = physics_engine::zones::ZoneHost;
		using ZoneGpu = physics_engine::zones::ZoneGpu;
		using ZoneStatsGpu = physics_engine::zones::ZoneStatsGpu;
		static constexpr int SLOTS = core::config::zones::MAX_ZONES_PER_LAYER;
		static constexpr int MAX_LAYERS = 2;

		bool valid_layer(int layer) const { return layer >= 0 && layer < m_layer_count; }
		// Validate + copy an entry list into `zone` (loud reject = false).
		bool apply_entries(ZoneHost& zone, const core::shared::ZoneEntry* entries,
		                   int entry_count, const char* who) const;
		// Summed feed target density over the zones of `layer` overlapping
		// `zone` (itself included) must fit the engine's per-area caps.
		bool density_fits(const ZoneHost& zone, const char* who) const;
		ZoneHost* find(int zone_id);
		const ZoneHost* find(int zone_id) const;
		// Host -> device entry (coverage + active area resolved here).
		ZoneGpu compose_entry(const ZoneHost& zone) const;
		void upload_stats(int layer, int slot, const ZoneStatsGpu& stats);
		void publish_mirror();

		igw::InfiniteGpuWorld* m_world;
		std::vector<uint8_t> m_type_site_counts;
		int          m_layer_count;
		bool         m_buffers_on;
		bool         m_open_boundary;
		cudaStream_t m_sim_stream;
		bool         m_dirty = true;

		ZoneHost m_zones[MAX_LAYERS][SLOTS];
		ZoneGpu  m_gpu_host[MAX_LAYERS][SLOTS] = {};   // the last uploaded image
		int      m_next_zone_id = 1;

		// Device: registry + stats ([layer][slot] flattened), evaluation
		// scratch and removal list per layer, removal counts [2].
		gcore::d_array<ZoneGpu>      m_gpu_registry;
		gcore::d_array<ZoneStatsGpu> m_gpu_stats;
		gcore::d_array<int>          m_scratch[MAX_LAYERS];
		gcore::d_array<int2>         m_removals[MAX_LAYERS];
		gcore::d_array<int>          m_removal_counts;
		physics_engine::zones::ZonesTickInput m_tick;

		// Stats host mirror: 2-slot ping-pong, event-gated (the mech pattern);
		// m_stats_cache is the last published image.
		static constexpr int MIRROR_SLOTS = 2;
		gcore::h_array<ZoneStatsGpu> m_mirror[MIRROR_SLOTS];
		cudaEvent_t m_mirror_event[MIRROR_SLOTS] = {};
		int  m_mirror_next = 0;
		int  m_mirror_inflight = -1;
		std::vector<ZoneStatsGpu> m_stats_cache;
	};
}
