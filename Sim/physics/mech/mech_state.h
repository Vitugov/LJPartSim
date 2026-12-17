#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/mech_config.h"
#include "physics/tracking/tracked_table.cuh"

// ============================================================================
// Mech objects (v2, docs/mech_v2_design.md §3) — plain state PODs shared
// between the host side (MechController / CommandInbox) and the mech kernels,
// following the tools_state.h pattern (raw-launch phases, nullable tick input,
// host-gated dormancy).
//
// ONE generalized body replaces the v1 kinds (axis / pin / tunnel):
//
//   body = anchor mask {X, Y, THETA}      (which DOF are pinned to the world)
//        x payload per layer (type | none) (the matter the body is made of)
//        x [drive: one regulator on one free DOF]
//        x [aperture: matter transfer zone]
//
// Legacy points of that space: axis = {X,Y} + twin payloads; pin = {} + twin
// payloads; static tunnel = {X,Y,THETA} + NO payloads + aperture. Bodies are
// still layer-AGNOSTIC (no state here carries a layer parameter), but a body
// no longer has to live in both layers.
// ============================================================================

namespace particle_craft::physics_engine::mech
{
	// Anchor mask bits: a set bit pins that world-axis degree of freedom to
	// the install point (v2 §5; the mask is along the WORLD axes by design).
	enum MechAnchorBits : uint32_t {
		MECH_ANCHOR_X      = 1u,
		MECH_ANCHOR_Y      = 2u,
		MECH_ANCHOR_THETA  = 4u,
		MECH_ANCHOR_LINEAR = MECH_ANCHOR_X | MECH_ANCHOR_Y,
		MECH_ANCHOR_ALL    = MECH_ANCHOR_X | MECH_ANCHOR_Y | MECH_ANCHOR_THETA,
	};

	// Payload sentinel: this layer carries NO molecule of the body.
	static constexpr int MECH_NO_PAYLOAD = -1;

	// Drive (v2 §6): ONE regulator per body on ONE free DOF, in generalized
	// velocity form — tau = gain * (target - omega) / F = gain * (target - v).
	// Units of `target` are molecule velocity / angular velocity units (the
	// thermostat convention: targets are speeds).
	enum MechDriveDof : uint32_t {
		MECH_DRIVE_NONE  = 0,
		MECH_DRIVE_X     = 1,
		MECH_DRIVE_Y     = 2,
		MECH_DRIVE_THETA = 3,
	};
	struct MechDrive {
		uint32_t dof    = MECH_DRIVE_NONE;
		float    target = 0.0f;
		float    gain   = 0.0f;
	};

	// Spark (docs/spark_plug_plan.md): a runtime property like the drive —
	// while ON, every update tops up the energy buffer of every pair-list
	// partner of the body's payload (the electrode) to the LEVEL energy_q
	// (e_int = max(e_int, energy_q), e_int quanta). remaining = simulated
	// updates until auto-off (0 = until Clear); the countdown is host-side.
	struct MechSpark {
		uint32_t energy_q  = 0;   // 0 = off
		int      remaining = 0;
	};

	// Body lifecycle in the registry.
	enum MechBodyState : uint32_t {
		MECH_BODY_EMPTY = 0,   // slot free
		MECH_BODY_ALIVE = 1,
		MECH_BODY_DYING = 2,   // an EXISTING payload was lost (reacted / capacity
		                       // drop / open-boundary exit / spawn fail): the owner
		                       // drains it at the update boundary and removes the
		                       // surviving payloads (owner decision: an object has
		                       // no "halves")
		MECH_BODY_DORMANT = 3, // ALL existing payloads are stale (their domains
		                       // paged out, design §3): the body waits — excluded
		                       // from coupling, not drained; the first prep after
		                       // page-in re-stamps the entries and RegistryRefresh
		                       // flips it back to ALIVE.
	};

	// Host registry entry (owner side, MechController; persisted as mech.json
	// v3). Dynamics is NOT duplicated: it lives in the payload molecules
	// (domain content); the pose comes from the GPU-registry host mirror.
	struct MechBodyHost {
		int      id = 0;                       // 0 = slot free
		uint32_t anchor_mask = 0;              // MechAnchorBits
		int      type_id[2] = { MECH_NO_PAYLOAD, MECH_NO_PAYLOAD };   // per layer
		double   world_x = 0.0, world_y = 0.0; // install point (anchor)
		uint32_t orientation_raw = 0;          // data_set::orient_t raw bits (theta0)
		// Aperture (v2 §7): a CIRCLE of diameter aperture_d centred on the
		// body's pose; 0 = no aperture. (The v1 rect died with the AddTunnel
		// export — the circle is the only shape, design §7.)
		double   aperture_d = 0.0;
		MechDrive drive;
		MechSpark spark;                       // persisted (energy + countdown)
		// Tracked PAIR id shared by all payloads (persisted); the payload
		// molecules carry it in domain content — load needs NO matching.
		// 0 = the body has no payloads (a pure aperture).
		uint16_t tracked_id = 0;
		// Transient (NOT persisted): the owner condemned the body / the mirror
		// reported DYING — excluded from mech.json, freed when the mirror
		// confirms the drain (state EMPTY under the matching object_id).
		uint32_t dying = 0;
		// Transient: last mirror-observed DORMANT (all payloads paged out) —
		// remove_object on a dormant body takes the tombstone path.
		uint32_t dormant = 0;
		// Transient TELEMETRY cache (v2 §9): the last pose the mirror carried
		// (world coordinates + orientation + omega), refreshed in
		// publish_mirror and served by the GetMechObjects query. NOT persisted
		// (the pose lives in the domain content), NOT physics.
		uint32_t pose_valid = 0;
		double   pose_x = 0.0, pose_y = 0.0;
		float    pose_theta = 0.0f;
		float    pose_omega = 0.0f;
		uint32_t last_state = 0;               // MechBodyState from the mirror

		bool has_aperture() const { return aperture_d > 0.0; }
		bool has_payload(int layer) const { return type_id[layer] != MECH_NO_PAYLOAD; }
		bool any_payload() const { return has_payload(0) || has_payload(1); }
	};

	// Per-layer payload GPU state: the payload TYPE (MECH_NO_PAYLOAD = the
	// layer is empty) + the ANCHOR pose (tracked-molecules design §7:
	// PoseCapture's identity role is gone; payload ADDRESSING goes through the
	// tracked table by the body's pair id). The anchor is the creation-time
	// pose, authoritative for the MASKED degrees of freedom (BodyResolve
	// re-pins the masked components to it every gap); free DOF ignore it —
	// their pose lives in the payload molecules, i.e. domain content.
	struct MechTwinGpu {
		float2   pose_position;      // anchor position, pose_domain local frame
		int2     pose_domain;        // domain grid coords (igw UniPos.position)
		uint32_t pose_orientation;   // anchor orientation raw bits (theta0)
		int      type_id;            // molecule type | MECH_NO_PAYLOAD
	};

	// Telemetry stamp (v2 §9): the CURRENT pose of a live body, written once
	// per update by PoseStamp in the trailing gap and carried to the host by
	// the registry mirror that already runs. Physics NEVER reads it — the
	// anchor (MechTwinGpu) stays the authority for masked DOF; this is the
	// "id -> world coordinate" direction of the client/library boundary.
	struct MechPoseStamp {
		float2   position;           // local frame of `domain`
		int2     domain;             // domain grid coords (igw UniPos.position)
		uint32_t orientation;        // raw AngleU32 bits
		float    angular_velocity;
		uint32_t valid;              // 0 = never stamped (the anchor is the answer)
		uint32_t pad;
	};

	// GPU registry entry (device array [config::mech::MAX_BODIES]; slot index =
	// host registry index). Payload addressing: tracked table entries at
	// tracked_id (front/back arrays) — maintained by the chunk-sort scatter,
	// validated by RegistryRefresh after every prep. Host mirror = async
	// readback once per update (state sync only; 1-update staleness is fine).
	struct MechBodyGpu {
		uint32_t state;              // MechBodyState
		uint32_t anchor_mask;        // MechAnchorBits
		// Generation guard for the async host mirror: the object id living in
		// this slot. A published mirror entry is trusted only when its id
		// matches the host slot's id — a readback that was in flight across an
		// add/remove would otherwise report a stale state for the reused slot.
		uint32_t object_id;
		// Tracked PAIR id shared by the payloads (design §2.2); 0 = none
		// (EMPTY slot or a payload-less aperture body).
		uint32_t tracked_id;
		float    aperture_d;         // aperture circle diameter, 0 = none
		MechDrive drive;
		// Spark level in e_int quanta, 0 = off (point-written by the host like
		// the drive; the countdown lives on the host). Took one pad word —
		// the entry size is unchanged.
		uint32_t spark_energy_q;
		uint32_t pad;
		MechTwinGpu twin[2];         // [0] = front, [1] = back
		MechPoseStamp telemetry;     // written by PoseStamp, read by the host only
	};

	__host__ __device__ __forceinline__
	bool mech_has_payload(const MechBodyGpu& body, const int layer) {
		return body.twin[layer].type_id != MECH_NO_PAYLOAD;
	}

	// One resident (aperture x covered domain) cell this tick: the aperture
	// CIRCLE translated into the domain's local frame (design §7 — the circle
	// is the only aperture shape: theta-invariant, one membership test,
	// `dx² + dy² <= r²`, no sqrt). An aperture spans <= 2x2 domains;
	// non-resident cells are simply absent (dormant there).
	// (v2 step 5 replaces the host-resolved center with the device-fresh pose
	// of a MOBILE carrier; the record then carries the cell's grid coords.)
	struct MechApertureEntry {
		int    domain_idx;   // active slot idx
		int    body_id;      // whose aperture this cell belongs to (draw salt)
		int    body_slot;    // registry slot of that body (device pose lookup)
		int2   cell_grid;    // the CELL's domain grid coords (frame conversion)
		float  r2;           // (d/2)^2
	};

	// The mech runtime block (4A step 6): event-updated by
	// MechController::refresh_runtime(); the WSM copies it per live update
	// and stamps its draw-salt counter. Dormancy = the WSM content latch
	// off — zero launches (M10). (Historic wording below:)
	// (Historic:) everything the mech launches need for one update; the
	// pointers are stable device arrays; counts are event-updated. Dormant
	// (one-layer world or empty registry) — zero launches (M10).
	struct MechTickInput {
		// Host count of bodies WITH payloads (launch gating only — kernels
		// iterate the whole registry [MAX_BODIES] and skip EMPTY / payload-less
		// slots; residency is a device concept now: RegistryRefresh classifies
		// DORMANT via pair staleness).
		int body_count = 0;
		MechBodyGpu* registry = nullptr;                // device [MAX_BODIES]
		// Tracked table (physics/tracking/): per-layer entry arrays, read by
		// every mech kernel for payload addressing. Freshness anchors travel as
		// per-launch parameters (they change per prep), NOT here.
		const tracking::TrackedEntry* entries[2] = { nullptr, nullptr };
		// Orphan-scrub report: bitmask per pair id (TRACKED_POOL_CAPACITY bits);
		// the scrub kernel atomically sets a bit when it zeroes a fresh orphan
		// (no live body carries the id). Host reads it back with the mirror and
		// releases quarantined (tombstoned) ids.
		unsigned* scrubbed_flags = nullptr;
		// M5 object-removal buffers, one per layer: collect_dying fills them at
		// the end of the update (handles are fresh from the trailing rebinds);
		// ApplyRemovals consumes them in the NEXT prep that re-sorts slots
		// (prep#1 / a visual refresh) and self-clears. (domain_idx, mol_slot).
		int2* obj_removals[2] = { nullptr, nullptr };   // device [MAX_BODIES] each
		int*  obj_removal_counts = nullptr;             // device [2]
		// (The M5 protected list is GONE — reactions read bit A, design §5.)
		// M6/M7 apertures: resident footprint cells + the per-layer jump
		// pipeline (completion TAIL, 4A step 4 / TZ §2.7c: T1 weighs the last
		// narrow iteration's accumulators, T2 commits between the executors and
		// the trailing prep; the SAME update's trailing-prep hooks consume the
		// removal buffers). update_index salts the p(|a|) draw.
		int tunnel_entry_count = 0;
		const MechApertureEntry* tunnel_entries = nullptr;   // device [MAX_APERTURE_CELLS]
		uint32_t update_index = 0;
		int2* jump_proposals[2] = { nullptr, nullptr };    // device [MAX_JUMPS_PER_UPDATE]
		int*  jump_counts = nullptr;                       // device [2]
		int2* tunnel_removals[2] = { nullptr, nullptr };   // device [MAX_JUMPS_PER_UPDATE]
		int*  tunnel_removal_counts = nullptr;             // device [2]
	};
}
