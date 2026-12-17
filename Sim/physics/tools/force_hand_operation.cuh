#pragma once

#include <cuda_runtime.h>
#include "physics/tools/tools_state.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/lookup_tables.h"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/helpers/acceleration_helpers.cuh"
#include "physics/tools/tool_anchor.cuh"
#include "gcore/cuda_error_check.h"


namespace particle_craft::physics_engine::tools
{
	// ========================================================================
	// Force hand (F5) — a finite-support radial potential at the cursor,
	// applied INSIDE the narrow loop (after LJInteraction, before the
	// integrator) N times per update — dt-consistent by construction
	// (F5-R12); the cursor is latched once per update.
	//
	// Profile (R13): soft bump b(r) = 4·(r/R)·(1 − r/R) — zero at the center
	// AND the rim. The center zero makes pull mode a stable harmonic-like
	// trap (max-pull-at-center has an undefined direction at r = 0); sign of
	// strength = push (+) / pull (−).
	//
	// The contribution rides the UNTOUCHED integrator pipeline: it adds into
	// the LJ acceleration accumulators, so clamp_acceleration + the velocity
	// caps bound it — stability (F5-R15) is inherited, the API strength bound
	// is a sanity check only. Plain += (no atomics): this launch slot has no
	// concurrent writer and the footprint domains are disjoint.
	// ========================================================================

	// R14 compile-time switch: FORCE (a = F/m — heavy matter resists the
	// hand, Solid barely moves, gas flies) vs ACCELERATION (mass-independent
	// response). Default FORCE; final call = owner feel-test.
	static constexpr bool HAND_APPLIES_FORCE = true;

	static constexpr int HAND_BLOCK_SIZE = 256;

	__global__ void force_hand_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainNeighbors* neighbors,
		data_set::LookupTables lookups,
		const int layer,
		const int open_boundary)
	{
		// 4A step 5 (§2.6): parameters from ToolsLookup, coverage = the fixed
		// 9 anchor blocks (helper in thermostat_apply.cuh).
		const data_set::ToolsHandParams hand = lookups.tools.ptr->hand[layer];
		int domain_idx; float2 center;
		if (!tool_block_domain(hand.anchor, neighbors, blockIdx.x, domain_idx, center)) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const float radius = hand.radius;
		const float r2max = radius * radius;

		const uint32_t skin = frozen_skin::build_side_mask(neighbors[domain_idx], open_boundary);
		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			const float dx = pos.x - center.x;
			const float dy = pos.y - center.y;
			const float rr2 = dx * dx + dy * dy;
			// r = 0 excluded: b(0) = 0 anyway and the direction is undefined.
			if (rr2 >= r2max || rr2 <= 1e-12f) continue;
			if (skin != 0u && frozen_skin::is_frozen(skin,
				DomOps::Grid::pos_to_chunk_coords_raw(pos))) {
				continue;
			}

			const float rr = sqrtf(rr2);
			const float bump = 4.0f * (rr / radius) * (1.0f - rr / radius);
			const float scale = hand.strength * bump / rr;   // × unit direction below
			float ax = scale * dx;
			float ay = scale * dy;
			if constexpr (HAND_APPLIES_FORCE) {
				const float inv_m = lookups.catalog.inv_mass_of(
					domain->molecules.molecule_type_id[i].index());
				ax *= inv_m;
				ay *= inv_m;
			}
			// D2: exclusive per-molecule writer — plain int add of its own
			// clamped, fixed-point-encoded contribution.
			const int2 q = encode_accel(make_float2(ax, ay));
			domain->molecules.acceleration_x[i] += q.x;
			domain->molecules.acceleration_y[i] += q.y;
		}
	}

	// Host-side launch helper (called from the narrow loop, host-gated by
	// the HandTickInput presence — a pure gate since 4A step 5).
	struct ForceHandLaunch {
		static void execute(data_set::DomainAccessor accessor,
			igw::DomainNeighbors* neighbors,
			const data_set::LookupTables& lookups,
			int layer,
			int open_boundary,
			cudaStream_t stream)
		{
			force_hand_kernel<<<igw::directions::COUNT, HAND_BLOCK_SIZE, 0, stream>>>(
				accessor, neighbors, lookups, layer, open_boundary);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
