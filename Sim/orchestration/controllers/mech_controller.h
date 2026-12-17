#pragma once

#include <cuda_runtime.h>
#include <filesystem>
#include <vector>
#include "physics/mech/mech_state.h"
#include "physics/tracking/tracked_table.h"
#include "shared_structures.h"
#include "gcore/d_array.h"
#include "gcore/h_array.h"

namespace igw { class InfiniteGpuWorld; }
namespace particle_craft::domains_management::content { class DomainContentEditor; }

namespace particle_craft::orchestration
{
	// ========================================================================
	// MechController — the world registry of mechanical bodies (mech v2:
	// anchor mask x per-layer payloads x [drive] x [aperture]), M3. Owner-
	// thread mutations dispatched through the CommandInbox (MechCommand);
	// persistence = mech.json in the world cache (travels with saves exactly
	// like reactions.json).
	//
	// ONE registry, ONE id space: the v1 separate tunnel list is gone — a
	// static tunnel is a full-anchor body with an aperture and no payloads.
	// The objects are layer-AGNOSTIC — the API has no layer parameter. Since
	// v2 step 7 a ONE-LAYER world hosts them too (single-payload bodies:
	// anchors, rails, drives); only the inter-LAYER features (a second
	// payload, an aperture) are rejected there. The GPU registry is
	// preallocated in every world (zero runtime allocations invariant); an
	// empty registry launches nothing (host-gated dormancy, M10).
	// ========================================================================
	class MechController {
	public:
		// tracked_table: the WSM-owned tracking infrastructure (pair-id pool +
		// entry arrays). Mech OWNS the free-timing policy (design §3): observed
		// death → free with a one-update cooldown; tombstone → free only after
		// the orphan scrub reports the ghosts gone.
		// type_mass / type_moment: per-molecule-type mass and moment of inertia
		// (copied from the substances catalog at init) — the drive validator
		// needs the body's Sigma mass / inertia on the HOST.
		// buffers_on: energy.enabled — the spark writes e_int, so Set rejects
		// loudly in a world without buffers.
		MechController(igw::InfiniteGpuWorld* world,
		               domains_management::content::DomainContentEditor* editor,
		               physics_engine::tracking::TrackedTable* tracked_table,
		               int molecule_types_count,
		               const float* type_mass, const float* type_moment,
		               bool two_layers, bool buffers_on, cudaStream_t sim_stream);
		~MechController();

		MechController(const MechController&) = delete;
		MechController& operator=(const MechController&) = delete;

		// --- owner-thread mutations (MechCommand dispatch) -------------------
		// The ONE creation path (v2 §8): anchor mask x payload per layer
		// (-1 = none) x theta0 x aperture diameter (0 = none). Returns the
		// object id (> 0) or 0 on a loud reject (composition invariants,
		// registry full, bad type, outside the active set). Argument sanity
		// and the two-layer rule are validated at the API surface.
		int add_body(uint32_t anchor_mask, double cx, double cy, float theta0,
		             int type_front, int type_back, double aperture_d);
		// ONE id space. 1 = removed, 0 = unknown id.
		int remove_object(int object_id);
		// Drive (v2 §6): ONE regulator per body on ONE free DOF; Set replaces,
		// Clear removes. 1 = applied, 0 = loud reject (unknown/condemned id,
		// anchored DOF, non-finite args, the DOF the body cannot perform, or
		// the stability ceiling c*dt/Sigma > DRIVE_STABILITY_CAP).
		int set_drive(int object_id, uint32_t dof, float target, float gain);
		int clear_drive(int object_id);
		// Spark (docs/spark_plug_plan.md §4): a runtime property like the
		// drive. `energy` in catalog energy units (quantized to e_int quanta),
		// `updates` = simulated updates until auto-off (0 = until Clear). Set
		// replaces, Clear switches off. 1 = applied, 0 = loud reject (unknown/
		// condemned id, a body without payload, a world without buffers, a
		// non-finite / non-positive / over-bound energy, updates < 0).
		int set_spark(int object_id, float energy, int updates);
		int clear_spark(int object_id);
		// Telemetry snapshot (v2 §9): writes up to `capacity` records into the
		// caller's buffer from the host mirror cache, returns the count.
		int query_objects(core::shared::MechObjectInfo* out, int capacity) const;

		// Active-set rebuild: aperture residency re-resolves at the next
		// refresh_runtime (dirty flag, tools pattern).
		void on_rebuild_applied() { m_residency_dirty = true; }

		// mech.json restore (SimAPI_Load; absent file = empty registry). Also
		// re-persists into the cache so the next save carries it.
		bool load(const std::filesystem::path& dir);

		// M9 save hook (owner thread, SaveCommand path): refresh the host pose
		// from a small synchronous registry readback, then write mech.json into
		// BOTH the save dir and the cache. No file when the registry is empty.
		void save_to(const std::filesystem::path& save_dir);

		// --- 4A step 6: the event-updated runtime block + dumb accessors ----
		// Stable pointer for the WSM wiring (nullptr in a one-layer world).
		// The block is refreshed ONLY by refresh_runtime() — the drive calls
		// it at the end of every inbox drain (covers add/remove/load/rebuild;
		// residency-dirty makes untouched drains cheap). The WSM copies it
		// per live update and stamps its OWN draw-salt counter on the copy.
		const physics_engine::mech::MechTickInput* runtime() const { return &m_tick; }
		void refresh_runtime();

		// The mech-content latch source (§2.5 v3.1, CONSERVATIVE): payload
		// bodies in ANY state ∨ resident aperture cells ∨ pending removal
		// buffers ∨ tombstones — the last-body-died drain must keep the Settle
		// leg alive until the buffers are consumed. (A payload-less aperture
		// body outside the active set contributes NOTHING — the v1 dormancy of
		// a non-resident tunnel, kept bit-for-bit.)
		bool has_content() const {
			return payload_body_count() > 0
				|| m_tick.tunnel_entry_count > 0
				|| m_removals_pending || !m_tombstones.empty();
		}
		// Activity: the aperture (tunnel) Tail phase has work.
		bool tunnels_resident() const { return m_tick.tunnel_entry_count > 0; }
		// Activity: >= 1 live (not condemned) body with a spark on — the gate
		// of the Stage spark record. DORMANT bodies are filtered on the device
		// (the registry state), not here.
		bool spark_active() const;
		// Update-boundary hook (drive, after finish_update, next to the bond
		// zones): burn one simulated update of every spark countdown; expired
		// sparks switch off (point upload + persist). A pause burns nothing.
		void sparks_on_update();
		// Drive hook after a begin_update ran: the prep#1 hooks consumed the
		// pending removal buffers (they self-clear on the device).
		void mark_removals_consumed() { m_removals_pending = false; }

		// Update-boundary hook (drive, after finish_update): flush the
		// id-free cooldown (ids freed during the update become allocatable at
		// the NEXT boundary — never within the update they were freed in),
		// publish a completed mirror readback (state sync + scrub-flag
		// consumption), then start the next non-blocking registry D2H
		// (FIFO-ordered after the pose capture on the sim stream).
		void enqueue_readback();

		bool two_layers() const { return m_two_layers; }
		int  body_count() const;            // every occupied registry slot
		int  payload_body_count() const;    // bodies carrying matter (kernel gate)
		int  aperture_count() const;        // bodies carrying an aperture


	private:
		void persist() const;   // rewrite the cache mech.json (owner thread)
		// Every domain covered by the rect must be resident in the active set.
		bool rect_in_active(double x1, double y1, double x2, double y2) const;
		// Spawn one molecule per EXISTING payload (exact pose) and write the
		// GPU registry entry. False = host-side spawn reject (no object).
		bool spawn_payloads(int body_slot);
		// Compose the GPU entry of a live host body (creation and load share it).
		physics_engine::mech::MechBodyGpu compose_entry(const physics_engine::mech::MechBodyHost& b) const;
		void upload_body(int body_slot, const physics_engine::mech::MechBodyGpu& entry);
		// Point write of the drive field only (never touches the state word).
		void upload_drive(int body_slot, const physics_engine::mech::MechDrive& drive);
		// Point write of the spark level only (same discipline).
		void upload_spark(int body_slot, uint32_t energy_q);
		void publish_mirror();   // consume a completed readback slot

		igw::InfiniteGpuWorld* m_world;
		domains_management::content::DomainContentEditor* m_editor;
		physics_engine::tracking::TrackedTable* m_tracked;
		int          m_types_count;
		std::vector<float> m_type_mass;     // [types_count], host copy
		std::vector<float> m_type_moment;   // [types_count], host copy
		bool         m_two_layers;
		bool         m_buffers_on;   // energy.enabled (the spark's precondition)
		cudaStream_t m_sim_stream;
		bool         m_residency_dirty = true;
		// M5: object-removal buffers may hold entries while NO body is resident
		// (the last body just drained) — has_content() keeps the mech latch
		// alive so the next begin_update consumes them. Set on condemn /
		// mirror-observed death; cleared by mark_removals_consumed().
		bool         m_removals_pending = false;

		std::vector<physics_engine::mech::MechBodyHost>   m_bodies;    // [MAX_BODIES]
		int m_next_object_id = 1;

		// Device registry (two-layer worlds only; zeroed at init). Slot index =
		// host body index; consumed by the refresh/exchange/drain kernels.
		gcore::d_array<physics_engine::mech::MechBodyGpu> m_gpu_registry;
		physics_engine::mech::MechTickInput m_tick;
		// Orphan-scrub report bitmask (device) + per-mirror-slot host staging;
		// consumed for TOMBSTONED ids only (drained ids free via the mirror).
		gcore::d_array<unsigned> m_scrubbed_flags;
		gcore::h_array<unsigned> m_scrub_mirror[2];
		// Quarantined pair ids of tombstoned bodies (persisted, mech.json v2):
		// freed only after the scrub reports their disk ghosts reclaimed.
		std::vector<uint16_t> m_tombstones;
		// Ids freed this update — flushed into the pool at the NEXT update
		// boundary (enqueue_readback; design §3: an id freed in update U is
		// not re-issued before U+1).
		std::vector<uint16_t> m_free_cooldown;
		// M5: per-layer object-removal buffers + counts[2] (device, zeroed at
		// init; collect_dying fills, ApplyRemovals self-clears).
		gcore::d_array<int2> m_obj_removals[2];
		gcore::d_array<int>  m_obj_removal_counts;
		// M6/M7: aperture footprint cells (device + pinned staging, rebuilt per
		// tick) and the per-layer jump pipeline buffers (counts zeroed at init;
		// T1 fills, T2 consumes + zeroes via the WSM memset, removals
		// self-clear in the trailing preps).
		gcore::d_array<physics_engine::mech::MechApertureEntry> m_tunnel_entries;
		gcore::h_array<physics_engine::mech::MechApertureEntry> m_tunnel_staging;
		gcore::d_array<int2> m_jump_proposals[2];
		gcore::d_array<int>  m_jump_counts;
		gcore::d_array<int2> m_tunnel_removals[2];
		gcore::d_array<int>  m_tunnel_removal_counts;
		// Registry host mirror: 2-slot ping-pong, event-gated (thermo pattern).
		static constexpr int MIRROR_SLOTS = 2;
		gcore::h_array<physics_engine::mech::MechBodyGpu> m_mirror[MIRROR_SLOTS];
		cudaEvent_t m_mirror_event[MIRROR_SLOTS] = {};
		int  m_mirror_next = 0;       // next slot to enqueue into
		int  m_mirror_inflight = -1;  // slot with a pending copy (-1 = none)
	};
}
