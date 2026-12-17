#pragma once

#include <cuda_runtime.h>
#include <map>
#include <mutex>
#include <utility>
#include <vector>
#include "physics/tools/tools_state.h"
#include "physics/bond/bond_zone_state.h"
#include "data_set/structures/tools_lookup.h"
#include "gcore/d_array.h"
#include "gcore/h_array.h"


namespace igw { class InfiniteGpuWorld; }

namespace particle_craft::orchestration
{
	namespace phys_tools = physics_engine::tools;

	// ========================================================================
	// ToolsController — owner-side home of the F5 runtime region tools:
	//  - thermostat zone stamps: a world-coordinate stamp MAP (domain-granular,
	//    last Add wins, lives until cleared) + a compact device list over the
	//    stamps whose domain is currently ACTIVE (refreshed on stamp-map change
	//    and on active-set rebuild; inactive stamps drop out of the list and
	//    return with their domain);
	//  - thermo brush / force hand: single latched channels (latest-wins);
	//    their ANCHOR (4A step 5, §2.6) is resolved ONCE per event — command
	//    or rebuild — and pushed through the ToolsLookup channel; kernels
	//    span the anchor's fixed 9 neighbor blocks;
	//  - temperature monitoring: per-domain measure field + a non-blocking
	//    pinned readback mirror (triple buffer + events — the count_event
	//    pattern, F5-R9) consumed by SimAPI_GetDomainTemperatures.
	//
	// Threading: everything except get_domain_temperatures runs on the OWNER
	// thread. The API-thread readback only touches the published mirror slot
	// under m_mirror_mutex; the owner never enqueues a D2H into the published
	// slot (triple buffer), so the DMA can never race the API-side copy.
	// ========================================================================
	class ToolsController {
	public:
		ToolsController(igw::InfiniteGpuWorld* world, int active_capacity,
		                bool two_layers, cudaStream_t sim_stream,
		                core::common::DeviceSpan<data_set::ToolsLookup> tools_span);
		~ToolsController();

		ToolsController(const ToolsController&) = delete;
		ToolsController& operator=(const ToolsController&) = delete;

		// --- owner thread: state mutations (drained from the inbox) ---
		// D5: every tool state is PER LAYER (0 = front, 1 = back). Monitoring may
		// be on for one layer and off for the other; the client names the layer
		// explicitly (validated at the API surface, D3). A back call in a
		// one-layer world is a no-op here (the API rejects it loudly first).

		// Stamp every domain the world-space rect intersects (last Add wins).
		// Returns the number of stamped domain cells.
		int add_zone(int layer, double x1, double y1, double x2, double y2,
		             float target_kin, float coupling);
		// Remove stamps inside the rect / all stamps. Return how many.
		int clear_zones_in_rect(int layer, double x1, double y1, double x2, double y2);
		int clear_all_zones(int layer);

		void set_brush(int layer, const phys_tools::BrushState& state);
		void set_hand(int layer, const phys_tools::HandState& state);
		void set_monitoring(int layer, bool enabled);

		// --- BondZones (solid authoring S4) ---
		// Enable at init for bond worlds only (a zone in a plain world is a
		// loud API reject upstream; this flag is the owner-side leg).
		void enable_bond_zones() { m_bond_zones_enabled = true; }
		// Add a forced-formation zone (world rect, BOND_ZONE_UPDATES lifetime).
		// Returns the number of covered ACTIVE domain cells (> 0), or 0 when
		// zones are disabled / the capacity is full / nothing is covered.
		int add_bond_zone(int layer, double x1, double y1, double x2, double y2);
		// Update-boundary tick (drive, after finish_update): burn one update
		// of every zone's lifetime; expired zones drop and the lists refresh.
		void bond_zones_on_update();
		// Stable pointer for the WSM wiring.
		const physics_engine::bond::BondZonesTickInput* bond_zone_runtime() const {
			return &m_bond_zone_tick;
		}

		// Active-set rebuild applied -> stamp indices are stale on EVERY layer
		// (re-resolved in on_rebuild_applied, same place the bridge remaps).
		void on_rebuild_applied();

		// --- 4A step 6: the event-updated runtime block + dumb accessors ---

		// Stable pointer to the layer's runtime block (gates + stable device
		// buffers) for the WSM wiring; nullptr for an absent layer. The block
		// is mutated ONLY at event points (commands / rebuild hook).
		const phys_tools::ThermostatTickInput* runtime(int layer) const {
			return valid_layer(layer) ? &m_layers[layer].tick : nullptr;
		}
		// Dumb activity accessors (pure functions of host state, TZ §2.5).
		bool thermostat_active(int layer) const {
			return valid_layer(layer) && m_layers[layer].tick.measure;
		}
		bool hand_active(int layer) const {
			return valid_layer(layer)
				&& m_layers[layer].hand.active != 0
				&& m_layers[layer].hand_anchor.active != 0;
		}

		// Update-boundary hook (drive, after finish_update): publish a
		// completed readback mirror, then start the next async D2H of the
		// records (FIFO-ordered after the measure kernel on the sim stream).
		void enqueue_readback(int layer);

		// --- API thread: non-blocking readback (F5-R9) ---
		// Rect snapped to the domain grid; out[] row-major (w×h), -1.0f for
		// inactive/unmeasured domains. Returns w*h entries written, or negative:
		// -1 invalid args, -2 capacity too small, -3 nothing measured yet.
		int get_domain_temperatures(int layer, double x1, double y1, double x2, double y2,
		                            float* out, int capacity) const;

		int layer_count() const { return m_layer_count; }

	private:
		static constexpr int MIRROR_SLOTS = 3;

		// Stamp map value.
		struct Stamp { float target_kin; float coupling; };

		// All per-layer tool state (D5): a full independent set per layer. A
		// LayerState carries its own device scratch, readback mirror and inbox-
		// latched channels — front and back never share a buffer.
		struct LayerState {
			// Stamp map keyed by domain grid coordinate (world-persistent for the
			// instance lifetime; NOT saved — the scenario re-applies after Load).
			std::map<std::pair<int, int>, Stamp> stamp_map;
			bool stamps_dirty = false;
			int  stamp_count = 0;           // compact device list length

			phys_tools::BrushState brush{};
			phys_tools::HandState  hand{};
			bool monitoring = false;
			// 4A step 5: event-resolved anchors (command / rebuild re-resolve).
			data_set::ToolAnchor brush_anchor{};
			data_set::ToolAnchor hand_anchor{};

			// Device buffers (sized to the active capacity once).
			gcore::d_array<phys_tools::DomainTempAccum>  accum;
			gcore::d_array<phys_tools::DomainTempRecord> records;
			gcore::d_array<phys_tools::ZoneStampEntry>   stamps;
			gcore::d_array<phys_tools::DomainTempAccum>  brush_accum;   // [1]
			// Pinned staging for the stamp upload; staging_event guards reuse
			// against a still-queued previous H2D.
			gcore::h_array<phys_tools::ZoneStampEntry>   stamp_staging;
			cudaEvent_t staging_event = nullptr;

			// 4A step 6: the event-updated runtime block (gates + stable
			// buffers) — the WSM wiring points at it; updates never assemble.
			phys_tools::ThermostatTickInput tick;

			// Readback mirror: triple buffer of pinned record arrays. The owner
			// writes into a non-published slot (one D2H in flight at most) and
			// publishes it once its event completes; the API thread copies out of
			// the published slot under the mutex.
			gcore::h_array<phys_tools::DomainTempRecord> mirror[MIRROR_SLOTS];
			cudaEvent_t mirror_event[MIRROR_SLOTS] = {};
			int         mirror_count[MIRROR_SLOTS] = {};   // records valid per slot
			int  mirror_writing = -1;       // owner-only: in-flight D2H slot
			mutable std::mutex mirror_mutex;
			int  mirror_published = -1;     // guarded by mirror_mutex
		};

		// S4: one bond zone (host state) + the per-layer resolve.
		struct BondZone { double x1, y1, x2, y2; int remaining; };
		void refresh_bond_zones(int layer);

		void refresh_stamps(LayerState& ls);
		// 4A step 6: re-assemble the layer's runtime block from host state
		// (called from every mutating event + the rebuild hook).
		void refresh_layer_runtime(int layer);
		// 4A step 5 (§2.6): ONE world->active-slot resolve per EVENT (user
		// command / rebuild); declared shift §5.4 — an inactive center domain
		// leaves the anchor inactive (tool no-op, no fallback).
		data_set::ToolAnchor resolve_anchor(float cx, float cy) const;
		// Push the assembled ToolsLookup through the channel (event points +
		// the drain-adjacent flush in refresh_layer_runtime).
		void push_lookup();
		// True when `layer` addresses an allocated LayerState.
		bool valid_layer(int layer) const { return layer >= 0 && layer < m_layer_count; }

		igw::InfiniteGpuWorld* m_world;   // non-owning (initializer owns both)
		cudaStream_t m_sim_stream;
		int m_capacity;
		int m_layer_count = 1;   // 1 (front only) or 2 (two layers)

		// 4A step 5: the tool-parameter channel into the lookup block; the
		// host-latched anchors live per layer below. Dirty = a push is due at
		// the next runtime refresh (event-coalesced, latest-wins).
		data_set::ToolsLookupChannel m_lookup_channel;
		bool m_lookup_dirty = true;   // initial push publishes the empty state

		static constexpr int MAX_LAYERS = 2;
		LayerState m_layers[MAX_LAYERS];

		// --- BondZones (S4): host zones + per-layer device entry lists ---
		static constexpr int MAX_BOND_ZONES = 8;
		bool m_bond_zones_enabled = false;
		std::vector<BondZone> m_bond_zones[MAX_LAYERS];
		gcore::d_array<physics_engine::bond::BondZoneEntry> m_bond_zone_dev[MAX_LAYERS];
		gcore::h_array<physics_engine::bond::BondZoneEntry> m_bond_zone_staging[MAX_LAYERS];
		physics_engine::bond::BondZonesTickInput m_bond_zone_tick{};
	};
}
