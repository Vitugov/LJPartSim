#pragma once

#include <cuda_runtime.h>
#include "physics/mech/mech_state.h"
#include "physics/tracking/tracked_table.cuh"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "core/log/gpu_log_desc.cuh"
#include "gcore/cuda_error_check.h"

namespace particle_craft::physics_engine::mech
{
	// ========================================================================
	// RegistryRefresh (tracked-molecules design §4) — replaces Rebind and the
	// identity role of PoseCapture. One micro-kernel (one thread per registry
	// body, dozens of threads), mech-gated, running after EVERY molecules
	// preparation of a layer, once the scatter has refreshed the table.
	//
	// Per body it:
	//  1. VALIDATES by pair staleness, over the EXISTING payloads only (v2:
	//     a layer without a payload never votes): an entry of layer L is fresh
	//     ⇔ its epoch equals L's last-prep anchor. All existing fresh → ALIVE
	//     (this includes the DORMANT resurrection — a page-in re-stamps the
	//     entries with the first prep, zero special code). Some existing stale
	//     while another is fresh → DYING (a real loss: nothing can take BOTH
	//     twins in one update — see §3). ALL existing stale → DORMANT (the
	//     domains paged out; the body waits).
	//     v2 NOTE (single-payload bodies): with one payload "lost" and "paged
	//     out" are the same observation, so a single-payload body always parks
	//     DORMANT instead of DYING — the conservative branch (never drains
	//     matter that may only be on disk); RemoveMechObject cures the zombie,
	//     exactly like the open-boundary PAIR loss of v1.
	//     Layer mismatch is STRUCTURALLY impossible (the tunnel excludes
	//     tracked molecules, transfer is intra-layer) — no check exists.
	//     TIMING: the DYING/DORMANT verdicts are legal only in refreshes that
	//     follow BOTH layers' preps of this update (`finalize`): after only
	//     the first layer's prep, "one stale" cannot be told apart from "the
	//     other layer simply has not prepped yet". Safe: paging happens
	//     between updates, and parity gives a zero-size exposure window.
	//     An owner-condemned DYING body is NEVER resurrected (fresh entries
	//     do not clear a DYING verdict — CollectDying drains it).
	//  2. MATERIALIZES eligibility (bit A) for THIS layer's twin (fresh entry
	//     only): blocked = not_my_turn(update_index, layer) OR body is DYING.
	//     Parity (E4 resolution): front twins react on EVEN updates, back
	//     twins on ODD ones — twins react at half rate, order-free by
	//     construction. The bit is a PURE FUNCTION of (update_index, layer,
	//     body state) — never a toggle; the 2-3 refreshes of one update write
	//     identical bits. RegistryRefresh is the bit's single writer.
	//     (Reactions consume bit A from step 7 on; until then it is dormant.)
	// ========================================================================

	__device__ __forceinline__
	bool twin_blocked(const uint32_t update_index, const int layer, const uint32_t state,
	                  const bool both_payloads)
	{
		// Front (layer 0) is eligible on even updates, back on odd ones. The
		// parity exists ONLY to stop a TWIN PAIR from reacting twice in one
		// update (E4): a single-payload body has no twin, so it reacts at the
		// ordinary rate (v2 step 7 — the half-rate on a lone payload would be
		// a phantom of the old "a body is always a pair" axiom).
		const bool not_my_turn = both_payloads
			&& (((update_index & 1u) == 0u) ? (layer != 0) : (layer != 1));
		return not_my_turn || (state == MECH_BODY_DYING);
	}

	__global__ void mech_registry_refresh_kernel(
		const MechTickInput in,
		const data_set::DomainAccessor accessor,   // THIS layer's accessor
		const int layer,
		const uint32_t anchor_front,
		const uint32_t anchor_back,
		const int finalize,
		const core::log::GpuLogBufferDesc gpu_log)
	{
		const int slot = blockIdx.x * blockDim.x + threadIdx.x;
		if (slot >= core::config::mech::MAX_BODIES) return;
		MechBodyGpu* body = &in.registry[slot];
		if (body->state == MECH_BODY_EMPTY || body->tracked_id == 0) return;

		const bool need_f = mech_has_payload(*body, 0);
		const bool need_b = mech_has_payload(*body, 1);
		if (!need_f && !need_b) return;   // pure aperture body: no matter to validate

		const tracking::TrackedEntry ef = in.entries[0][body->tracked_id];
		const tracking::TrackedEntry eb = in.entries[1][body->tracked_id];
		const bool fresh_f = need_f && (ef.epoch == anchor_front) && (anchor_front != 0);
		const bool fresh_b = need_b && (eb.epoch == anchor_back) && (anchor_back != 0);
		const bool all_fresh = (!need_f || fresh_f) && (!need_b || fresh_b);
		const bool any_fresh = fresh_f || fresh_b;

		const uint32_t was = body->state;
		if (all_fresh) {
			// Every existing payload is addressable. ALIVE — unless condemned
			// (DYING sticks until the drain; resurrection of a condemned body
			// would undo the owner's removal).
			if (was == MECH_BODY_DORMANT || was == MECH_BODY_ALIVE) {
				body->state = MECH_BODY_ALIVE;
			}
		} else if (finalize != 0) {
			if (any_fresh) {
				// An existing payload went stale while another is addressable =
				// a real loss (reaction / capacity drop / open-boundary exit —
				// the pair cannot split across paging §3).
				if (was != MECH_BODY_DYING) {
					body->state = MECH_BODY_DYING;
					gpu_log.push_fields(core::log::MECH_OBJ_DIED,
						static_cast<uint32_t>(slot),
						static_cast<uint32_t>((need_f && !fresh_f) ? 0 : 1),  // the STALE layer
						3u /* reason: table staleness */, 0u);
				}
			} else if (was == MECH_BODY_ALIVE) {
				// All existing payloads stale: the domains paged out — park,
				// do not drain.
				body->state = MECH_BODY_DORMANT;
				gpu_log.push_fields(core::log::MECH_OBJ_DORMANT,
					static_cast<uint32_t>(slot), body->tracked_id, 0u, 0u);
			}
		}

		const tracking::TrackedEntry& mine = (layer == 0) ? ef : eb;
		const bool mine_fresh = (layer == 0) ? fresh_f : fresh_b;
		if (mine_fresh) {
			data_set::Domain* domain = accessor.get_domain(mine.domain_idx);
			if (domain != nullptr) {
				// Bit A materialization (design §4 item 2): the composition of
				// ALL mech-side blocking reasons, single writer, idempotent
				// pure function of (update_index, layer, body state). The
				// reactions propose kernel reads it staged with the type word.
				domain->molecules.molecule_type_id[mine.slot].set_reaction_blocked(
					twin_blocked(in.update_index, layer, body->state, need_f && need_b));

				// ALIVE body: restore the boundary-exact zero of every MASKED
				// degree of freedom (the last narrow kick leaves an eps
				// residual; PoseCapture used to clear it). VELOCITY / OMEGA
				// ONLY — a post-sort position write could desync the layout;
				// the position is anchor-exact by the rounding argument
				// (body_resolve_operation.cuh header). Per component since
				// v2 step 2: a rail {X} keeps its free v.y.
				if (body->state == MECH_BODY_ALIVE) {
					const uint32_t mask = body->anchor_mask;
					if ((mask & MECH_ANCHOR_LINEAR) != 0) {
						float2 v = domain->molecules.velocity[mine.slot];
						if ((mask & MECH_ANCHOR_X) != 0) v.x = 0.0f;
						if ((mask & MECH_ANCHOR_Y) != 0) v.y = 0.0f;
						domain->molecules.velocity[mine.slot] = v;
					}
					if ((mask & MECH_ANCHOR_THETA) != 0) {
						domain->molecules.angular_velocity[mine.slot] =
							data_set::ang_vel_t(0.0f);
					}
				}
			}
		}
	}

	struct RegistryRefreshLaunch {
		static void execute(const MechTickInput& in,
		                    const data_set::DomainAccessor& accessor,
		                    const int layer,
		                    const uint32_t anchor_front,
		                    const uint32_t anchor_back,
		                    const bool finalize,
		                    const core::log::GpuLogBufferDesc& gpu_log,
		                    cudaStream_t stream)
		{
			if (in.body_count <= 0) return;
			mech_registry_refresh_kernel<<<1, core::config::mech::MAX_BODIES, 0, stream>>>(
				in, accessor, layer, anchor_front, anchor_back,
				finalize ? 1 : 0, gpu_log);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};

	// ========================================================================
	// Orphan scrub (design §3, tombstone rule) — right after each refresh:
	// a FRESH entry of this layer whose pair id is assigned to NO live
	// registry body is a disk ghost (a tombstoned body's domains paged back
	// in). Its molecule's tracked_id is reset to 0 through the table address
	// and the id is reported via scrubbed_flags — the host frees quarantined
	// ids once BOTH layers' ghosts are gone. One thread per pool id; the
	// registry scan is MAX_BODIES iterations (dozens).
	// ========================================================================

	__global__ void mech_orphan_scrub_kernel(
		const MechTickInput in,
		const data_set::DomainAccessor accessor,   // THIS layer's accessor
		const int layer,
		const uint32_t anchor,
		const core::log::GpuLogBufferDesc gpu_log)
	{
		const int id = blockIdx.x * blockDim.x + threadIdx.x;
		if (id == 0 || id >= tracking::TRACKED_POOL_CAPACITY) return;
		const tracking::TrackedEntry e = in.entries[layer][id];
		if (anchor == 0 || e.epoch != anchor) return;   // not addressable now

		for (int s = 0; s < core::config::mech::MAX_BODIES; ++s) {
			const MechBodyGpu* body = &in.registry[s];
			if (body->state != MECH_BODY_EMPTY &&
				body->tracked_id == static_cast<uint32_t>(id)) {
				return;   // live owner exists — not an orphan
			}
		}

		data_set::Domain* domain = accessor.get_domain(e.domain_idx);
		if (domain == nullptr) return;
		domain->molecules.tracked_id[e.slot] = 0;
		atomicOr(&in.scrubbed_flags[id >> 5], 1u << (id & 31));
		gpu_log.push_fields(core::log::MECH_ORPHAN_SCRUBBED,
			static_cast<uint32_t>(id), static_cast<uint32_t>(layer),
			static_cast<uint32_t>(e.domain_idx), static_cast<uint32_t>(e.slot));
	}

	struct OrphanScrubLaunch {
		static constexpr int BLOCK = 256;
		static void execute(const MechTickInput& in,
		                    const data_set::DomainAccessor& accessor,
		                    const int layer,
		                    const uint32_t anchor,
		                    const core::log::GpuLogBufferDesc& gpu_log,
		                    cudaStream_t stream)
		{
			if (in.scrubbed_flags == nullptr) return;
			const int blocks = (tracking::TRACKED_POOL_CAPACITY + BLOCK - 1) / BLOCK;
			mech_orphan_scrub_kernel<<<blocks, BLOCK, 0, stream>>>(
				in, accessor, layer, anchor, gpu_log);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};

	// (BuildProtected is GONE — design §5/§7: a DYING body's surviving twin
	// is blocked from reacting by bit A, written above from the first refresh
	// after the loss is visible; the reactions module is mech-blind.)

	// ========================================================================
	// PoseStamp (v2 §9, telemetry) — the trailing gap, right after the
	// finalize refresh: one thread per registry body copies the CURRENT pose
	// of the body's first live payload (position bits + domain grid coords +
	// orientation + omega) into the registry's telemetry block. The registry
	// mirror that already runs carries it to the host, so the client's
	// "id -> world coordinate" query costs zero extra GPU traffic (staleness =
	// one update, documented at the API).
	//
	// This is the RETURN of a slice of the removed PoseCapture — in the role
	// of TELEMETRY, not identity: physics never reads the stamp (payload
	// addressing goes through the tracked table, the masked DOF are held by
	// the anchor in twin[L]). A payload-less aperture body has nothing to
	// stamp: its pose IS the anchor and the host answers from it.
	// ========================================================================

	__global__ void mech_pose_stamp_kernel(
		const MechTickInput in,
		const data_set::DomainAccessor front,
		const data_set::DomainAccessor back,
		igw::DomainOffsets** offsets,
		const uint32_t anchor_front,
		const uint32_t anchor_back)
	{
		const int slot = blockIdx.x * blockDim.x + threadIdx.x;
		if (slot >= core::config::mech::MAX_BODIES) return;
		MechBodyGpu* body = &in.registry[slot];
		if (body->state == MECH_BODY_EMPTY || body->tracked_id == 0) return;

		for (int L = 0; L < 2; ++L) {
			if (!mech_has_payload(*body, L)) continue;
			const tracking::TrackedEntry e = in.entries[L][body->tracked_id];
			if (e.epoch != ((L == 0) ? anchor_front : anchor_back)) continue;
			const data_set::Domain* domain = (L == 0) ? front.get_domain(e.domain_idx)
			                                          : back.get_domain(e.domain_idx);
			if (domain == nullptr) continue;
			const igw::DomainOffsets* off = offsets[e.domain_idx];
			if (off == nullptr) continue;
			body->telemetry.position = domain->molecules.position[e.slot];
			body->telemetry.domain = off->domain_offset;
			body->telemetry.orientation = domain->molecules.orientation[e.slot].raw();
			body->telemetry.angular_velocity =
				domain->molecules.angular_velocity[e.slot].to_float();
			body->telemetry.valid = 1u;
			return;   // the payloads share the pose — the first live one answers
		}
	}

	struct PoseStampLaunch {
		static void execute(const MechTickInput& in,
		                    const data_set::DomainAccessor& front,
		                    const data_set::DomainAccessor& back,
		                    igw::DomainOffsets** offsets,
		                    const uint32_t anchor_front,
		                    const uint32_t anchor_back,
		                    cudaStream_t stream)
		{
			if (in.body_count <= 0 || offsets == nullptr) return;
			mech_pose_stamp_kernel<<<1, core::config::mech::MAX_BODIES, 0, stream>>>(
				in, front, back, offsets, anchor_front, anchor_back);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};

	// ========================================================================
	// Dying-body drain (M5) — at the END of the update, after the trailing
	// refreshes: every DYING body whose twins are still ADDRESSABLE (fresh
	// entries) appends them to the per-layer object-removal buffers and frees
	// its registry slot (state EMPTY; object_id stays for the host-mirror
	// generation guard; the host returns the pair id to the pool with a
	// one-update cooldown). A DYING body with BOTH entries stale (condemned
	// while paged out) is NOT drained here — the host tombstones it and the
	// orphan scrub reclaims its molecules on page-in.
	// ========================================================================

	__global__ void mech_collect_dying_kernel(
		const MechTickInput in,
		const uint32_t anchor_front,
		const uint32_t anchor_back)
	{
		for (int s = threadIdx.x; s < core::config::mech::MAX_BODIES; s += blockDim.x) {
			MechBodyGpu* body = &in.registry[s];
			if (body->state != MECH_BODY_DYING || body->tracked_id == 0) continue;
			const tracking::TrackedEntry ef = in.entries[0][body->tracked_id];
			const tracking::TrackedEntry eb = in.entries[1][body->tracked_id];
			// v2: only EXISTING payloads are collected (an empty layer has no
			// entry of its own and must never be read as a live handle).
			const bool fresh_f = mech_has_payload(*body, 0)
				&& (ef.epoch == anchor_front) && (anchor_front != 0);
			const bool fresh_b = mech_has_payload(*body, 1)
				&& (eb.epoch == anchor_back) && (anchor_back != 0);
			if (!fresh_f && !fresh_b) continue;   // fully paged out — tombstone path
			if (fresh_f) {
				const int slot = atomicAdd(&in.obj_removal_counts[0], 1);
				in.obj_removals[0][slot] = make_int2(ef.domain_idx, ef.slot);
			}
			if (fresh_b) {
				const int slot = atomicAdd(&in.obj_removal_counts[1], 1);
				in.obj_removals[1][slot] = make_int2(eb.domain_idx, eb.slot);
			}
			body->state = MECH_BODY_EMPTY;
		}
	}

	struct CollectDyingLaunch {
		static void execute(const MechTickInput& in,
		                    const uint32_t anchor_front,
		                    const uint32_t anchor_back,
		                    cudaStream_t stream)
		{
			if (in.body_count <= 0 || in.obj_removal_counts == nullptr) return;
			mech_collect_dying_kernel<<<1, 64, 0, stream>>>(in, anchor_front, anchor_back);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
