#pragma once

#include <cuda_runtime.h>
#include "physics/mech/mech_state.h"
#include "core/configs/mech_config.h"
#include "core/configs/domains_config.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "physics/helpers/acceleration_helpers.cuh"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/bond/bond_degree.cuh"
#include "core/log/gpu_log_desc.cuh"
#include "gcore/cuda_error_check.h"

namespace particle_craft::physics_engine::mech
{
	// ========================================================================
	// T1 WeighAndPropose (M6/M7) — the completion TAIL (4A step 4, TZ §2.7c;
	// after the executors, before the trailing prep), per layer: every
	// molecule whose center lies in a resident aperture cell (a circle, design §7) draws a jump
	// with p = 1 - exp(-K * w * dt_update). Winners land in the per-layer
	// proposal buffer; T2 commits them serially right after. The draw hashes
	// DRIFTED position bits (declared shift §5.3).
	//
	// The weight w is a REPLACEABLE device function (tunnel_weight below).
	// v1 = |a|, the magnitude of the FULL accumulated acceleration (LJ +
	// pair-Coulomb + fields + force hand) — the LAST iteration's values,
	// alive in the tail because zeroing sits at the iteration START (§6.1). Deliberate "features", owner-approved: field
	// accelerations grant a jump chance (a free-faller can jump; different
	// field pictures of the layers bias the equilibrium); attraction counts
	// as interaction (a droplet seeps through); |sum F| not sum |F| (an ideal
	// lattice at T->0 does not jump). Designed future drop-ins (approved, NOT
	// implemented): the signed virial weight (sum r·F over the BasePairList
	// partners, clamped >= 0) and a per-molecule thermal z-buffer (slab
	// buffer) — both replace tunnel_weight() without touching the pipeline.
	//
	// Exclusions: frozen-skin molecules and mech payloads never jump (a portal
	// never eats its own carrier — design §7, guarantee 1). Overlapping
	// apertures: the MINIMAL covering body id owns the draw (no double
	// proposals).
	//
	// DETERMINISM INVARIANT (v2 §7, load-bearing — read before touching this).
	// TWO halves, and BOTH are needed:
	//  (a) the host coverage list is ONLY A LAUNCH GATE — it says WHERE scans
	//      run and never enters a physical decision. Every quantity a jump
	//      depends on (the aperture CENTER from the carrier's fresh pose, the
	//      containment test, the ownership of overlaps, the weight, the draw)
	//      is read from DEVICE state;
	//  (b) the coverage is a guaranteed SUPERSET of the true footprint IN
	//      EVERY RUN. (a) alone is NOT enough: a molecule inside the true
	//      circle whose cell is missing from the coverage is never proposed,
	//      and for a MOBILE aperture the footprint is resolved from the async
	//      mirror pose — so "which cells are missing" would be wall-clock
	//      dependent, i.e. the very race this invariant exists to forbid.
	//      The superset is what the drift margin buys, and what the aperture
	//      size bounds protect (a coverage clip would break it — hence the
	//      loud tripwire in the host resolve).
	// Extra cells are free: the device test simply rejects their molecules.
	// ========================================================================

	__device__ __forceinline__
	float tunnel_weight(const float accel_x, const float accel_y)
	{
		return sqrtf(accel_x * accel_x + accel_y * accel_y);
	}

	// Deterministic 32-bit mixers (the reactions-pattern draw, kept local so
	// the mech layer does not include the reaction pipeline).
	__device__ __forceinline__
	uint32_t mech_hash_u32(uint32_t x) {
		x ^= x >> 16; x *= 0x7FEB352Du;
		x ^= x >> 15; x *= 0x846CA68Bu;
		x ^= x >> 16;
		return x;
	}
	__device__ __forceinline__
	uint32_t mech_hash_combine(uint32_t a, uint32_t b) {
		return mech_hash_u32(a ^ (b + 0x9E3779B9u + (a << 6) + (a >> 2)));
	}
	__device__ __forceinline__
	float mech_hash_unit(uint32_t h) {
		return static_cast<float>(h >> 8) * (1.0f / 16777216.0f);
	}

	// Aperture membership: the circle test of design §7 — all the algebra on
	// r^2, no sqrt, theta-invariant by construction.
	__device__ __forceinline__
	bool aperture_contains(const float2 center, const float r2, const float2 p) {
		const float dx = p.x - center.x;
		const float dy = p.y - center.y;
		return dx * dx + dy * dy <= r2;
	}

	// The aperture center of a registry body, in the LOCAL frame of the cell
	// whose grid coords are `cell_grid` — read from DEVICE state only:
	//   * a body WITH payloads follows its matter (tracked entry -> domain ->
	//     position); the carrier moves, the portal moves with it;
	//   * a payload-less body (the static tunnel) sits on its anchor;
	//   * a body that is not ALIVE has NO aperture — a portal whose carrier
	//     decayed / paged out collapses (design §7: "decay is inherited").
	// Frame conversion: local + (grid_carrier - grid_cell) * (WIDTH, HEIGHT).
	__device__ __forceinline__
	bool mech_aperture_center(const MechTickInput& in, const int body_slot,
	                          const int2 cell_grid,
	                          const data_set::DomainAccessor& front,
	                          const data_set::DomainAccessor& back,
	                          igw::DomainOffsets** offsets,
	                          const uint32_t anchor_front, const uint32_t anchor_back,
	                          float2& out_center)
	{
		if (body_slot < 0 || body_slot >= core::config::mech::MAX_BODIES) return false;
		const MechBodyGpu* body = &in.registry[body_slot];
		if (body->state != MECH_BODY_ALIVE || body->aperture_d <= 0.0f) return false;

		int2   grid;
		float2 local;
		bool   found = false;
		if (body->tracked_id != 0) {
			for (int L = 0; L < 2 && !found; ++L) {
				if (!mech_has_payload(*body, L)) continue;
				const tracking::TrackedEntry e = in.entries[L][body->tracked_id];
				if (e.epoch != ((L == 0) ? anchor_front : anchor_back)) continue;
				const data_set::Domain* d = (L == 0) ? front.get_domain(e.domain_idx)
				                                     : back.get_domain(e.domain_idx);
				if (d == nullptr) continue;
				const igw::DomainOffsets* off = offsets[e.domain_idx];
				if (off == nullptr) continue;
				local = d->molecules.position[e.slot];
				grid = off->domain_offset;
				found = true;
			}
		} else {
			local = body->twin[0].pose_position;
			grid = body->twin[0].pose_domain;
			found = true;
		}
		if (!found) return false;
		out_center = make_float2(
			local.x + static_cast<float>(grid.x - cell_grid.x) * core::config::domains::WIDTH,
			local.y + static_cast<float>(grid.y - cell_grid.y) * core::config::domains::HEIGHT);
		return true;
	}

	static constexpr int MECH_WEIGH_BLOCK = 256;

	__global__ void mech_tunnel_weigh_kernel(
		const MechTickInput in,
		const data_set::DomainAccessor accessor,
		const data_set::DomainAccessor front,
		const data_set::DomainAccessor back,
		igw::DomainOffsets** offsets,
		const igw::DomainNeighbors* neighbors,
		const int layer,
		const int open_boundary,
		const uint32_t anchor_front,
		const uint32_t anchor_back,
		const core::log::GpuLogBufferDesc gpu_log)
	{
		const int cell = blockIdx.x;
		if (cell >= in.tunnel_entry_count) return;
		const MechApertureEntry entry = in.tunnel_entries[cell];
		const data_set::Domain* domain = accessor.get_domain(entry.domain_idx);
		if (domain == nullptr) return;

		// Every APERTURE BODY resolved once per block into this cell's frame.
		// Ownership of an overlap is therefore decided over the REGISTRY (pure
		// device state), not over the host coverage list — see the determinism
		// invariant in the header: a cell missing from the coverage may cost a
		// proposal, but it can never change who owns a molecule.
		__shared__ float2 sh_center[core::config::mech::MAX_BODIES];
		__shared__ float  sh_r2[core::config::mech::MAX_BODIES];
		__shared__ int    sh_id[core::config::mech::MAX_BODIES];
		for (int b = threadIdx.x; b < core::config::mech::MAX_BODIES; b += blockDim.x) {
			float2 c;
			const bool ok = mech_aperture_center(in, b, entry.cell_grid, front, back,
				offsets, anchor_front, anchor_back, c);
			sh_center[b] = c;
			sh_id[b] = ok ? static_cast<int>(in.registry[b].object_id) : 0;
			const float d = ok ? in.registry[b].aperture_d : 0.0f;
			sh_r2[b] = 0.25f * d * d;
		}
		__syncthreads();

		const uint32_t skin = frozen_skin::build_side_mask(
			neighbors[entry.domain_idx], open_boundary);
		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];

			// Owner = the MINIMAL body id whose circle contains the molecule.
			int owner = 0;
			for (int b = 0; b < core::config::mech::MAX_BODIES; ++b) {
				if (sh_id[b] == 0) continue;
				if (owner != 0 && sh_id[b] >= owner) continue;
				if (aperture_contains(sh_center[b], sh_r2[b], pos)) owner = sh_id[b];
			}
			if (owner != entry.body_id) continue;   // not in MY aperture (or another owns it)

			if (skin != 0u && frozen_skin::is_frozen(skin,
				DomOps::Grid::pos_to_chunk_coords_raw(pos))) {
				continue;
			}

			// BONDED MATTER DOES NOT TUNNEL (bond_links_design §4d, stage 0 —
			// the О9 lift). A bonded molecule jumping layers would leave its
			// partners' halves to die by resolve-miss, and the wells' energy
			// Σ(1−liq)·|U_Bond| — which the meter DOES measure — would vanish
			// unaccounted; the physics would be wrong too (free tearing out
			// of a lattice, across layers). The legal way to move a solid
			// stays: grind it (honest rupture bookkeeping), tunnel the dust,
			// let formation re-weld it on the other side. Free in a bondless
			// world (the predicate short-circuits on the accessor's offset).
			if (bond::molecule_is_bonded(accessor, entry.domain_idx, i)) continue;

			// D2: the accumulators are int32 fixed point — decode before the
			// physical weight (a raw int read would be off by the fixed scale).
			const float2 acc = decode_accel(make_int2(
				domain->molecules.acceleration_x[i],
				domain->molecules.acceleration_y[i]));
			const float w = tunnel_weight(acc.x, acc.y);
			const float p = 1.0f - __expf(-core::config::mech::TUNNEL_K * w
				* core::config::mech::TUNNEL_DT_UPDATE);
			// Draw on the position bits + update index, salted by the body id
			// (the reactions identity pattern: slot order is not reproducible,
			// position bits are).
			const float draw = mech_hash_unit(mech_hash_combine(
				mech_hash_combine(
					static_cast<uint32_t>(entry.body_id) ^ in.update_index,
					__float_as_uint(pos.x)),
				__float_as_uint(pos.y)));
			if (draw >= p) continue;

			// Mech payloads never jump: layout-free exclusion by the tracked_id
			// column (design step 5 — the registry-handle loop died with
			// Rebind). This is also the guarantee that a mobile portal cannot
			// teleport its own carrier (design §7, hierarchy item 1), and what
			// makes the no-layer-field pair table sound: a tracked molecule can
			// never change layer.
			if (domain->molecules.tracked_id[i] != 0) continue;

			const int slot = atomicAdd(&in.jump_counts[layer], 1);
			if (slot >= core::config::mech::MAX_JUMPS_PER_UPDATE) {
				atomicSub(&in.jump_counts[layer], 1);
				gpu_log.push_fields(core::log::TUNNEL_JUMP_CAP,
					gpu_log.encode_dom(static_cast<uint32_t>(entry.domain_idx)),
					static_cast<uint32_t>(entry.body_id),
					static_cast<uint32_t>(slot),
					static_cast<uint32_t>(core::config::mech::MAX_JUMPS_PER_UPDATE));
				continue;
			}
			in.jump_proposals[layer][slot] = make_int2(entry.domain_idx, i);
		}
	}

	struct TunnelWeighLaunch {
		static void execute(const MechTickInput& in,
		                    const data_set::DomainAccessor& accessor,
		                    const data_set::DomainAccessor& front,
		                    const data_set::DomainAccessor& back,
		                    igw::DomainOffsets** offsets,
		                    const igw::DomainNeighbors* neighbors,
		                    const int layer,
		                    const int open_boundary,
		                    const uint32_t anchor_front,
		                    const uint32_t anchor_back,
		                    const core::log::GpuLogBufferDesc& gpu_log,
		                    cudaStream_t stream)
		{
			if (in.tunnel_entry_count <= 0 || offsets == nullptr) return;
			mech_tunnel_weigh_kernel<<<in.tunnel_entry_count, MECH_WEIGH_BLOCK, 0, stream>>>(
				in, accessor, front, back, offsets, neighbors, layer, open_boundary,
				anchor_front, anchor_back, gpu_log);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
