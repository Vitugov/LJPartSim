#pragma once

#include <cuda_runtime.h>
#include <climits>
#include "physics/tools/tools_state.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/lookup_tables.h"
#include "physics/helpers/frozen_skin.cuh"
#include "core/domain_offset.h"


namespace particle_craft::physics_engine::tools
{
	// ========================================================================
	// MeasureDomains (F5) — per-domain kinetic accumulators + the finalized
	// temperature record. One block per active domain, stride over molecules,
	// SKIN MOLECULES EXCLUDED (pinned molecules carry stale velocities and
	// must not bias T). Block-reduces {Σm, Σmv, Σm|v|², ΣIω², N}; thread 0
	// writes DomainTempAccum (consumed by the zone-apply preamble) and the
	// readback record (t = √T_kin with T_kin = (Σm|v|² + ΣIω²)/Σm — the
	// counts cancel out of 2·KE_mean/m_mean).
	//
	// Lookups are read straight from global memory (no shared staging): this
	// is a cold once-per-update kernel and the per-type tables are tiny and
	// cache-resident.
	// ========================================================================

	static constexpr int MEASURE_BLOCK_SIZE = 256;

	__global__ void measure_domains_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainNeighbors* neighbors,
		igw::DomainOffsets** offsets,
		data_set::LookupTables lookups,
		DomainTempAccum* accum,
		DomainTempRecord* records,
		int domains_count,
		const int open_boundary)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;

		__shared__ float sh_m  [MEASURE_BLOCK_SIZE];
		__shared__ float sh_mvx[MEASURE_BLOCK_SIZE];
		__shared__ float sh_mvy[MEASURE_BLOCK_SIZE];
		__shared__ float sh_e2 [MEASURE_BLOCK_SIZE];
		__shared__ float sh_rot[MEASURE_BLOCK_SIZE];
		__shared__ int   sh_n  [MEASURE_BLOCK_SIZE];

		data_set::Domain* domain = accessor.get_domain(domain_idx);

		float m_sum = 0.0f, mv_x = 0.0f, mv_y = 0.0f, e2 = 0.0f, rot = 0.0f;
		int n = 0;

		if (domain != nullptr) {
			const uint32_t skin = frozen_skin::build_side_mask(neighbors[domain_idx], open_boundary);
			int count = static_cast<int>(domain->molecules_count);
			if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

			for (int i = threadIdx.x; i < count; i += blockDim.x) {
				const float2 pos = domain->molecules.position[i];
				if (skin != 0u &&
				    frozen_skin::is_frozen(skin, DomOps::Grid::pos_to_chunk_coords_raw(pos))) {
					continue;
				}
				const uint16_t type = domain->molecules.molecule_type_id[i].index();
				const float inv_m = lookups.catalog.inv_mass_of(type);
				const float m = (inv_m > 0.0f) ? (1.0f / inv_m) : 0.0f;
				const float2 v = domain->molecules.velocity[i];
				const float w = domain->molecules.angular_velocity[i].to_float();
				// MoI = 0 (no-rotation types) -> inverse is 0 -> rot term 0.
				const float inv_moi = lookups.catalog.inv_moi_of(type);
				const float moi = (inv_moi > 0.0f) ? (1.0f / inv_moi) : 0.0f;

				m_sum += m;
				mv_x  += m * v.x;
				mv_y  += m * v.y;
				e2    += m * (v.x * v.x + v.y * v.y);
				rot   += moi * w * w;
				++n;
			}
		}

		sh_m  [threadIdx.x] = m_sum;
		sh_mvx[threadIdx.x] = mv_x;
		sh_mvy[threadIdx.x] = mv_y;
		sh_e2 [threadIdx.x] = e2;
		sh_rot[threadIdx.x] = rot;
		sh_n  [threadIdx.x] = n;
		__syncthreads();

		for (int s = blockDim.x / 2; s > 0; s >>= 1) {
			if (threadIdx.x < s) {
				sh_m  [threadIdx.x] += sh_m  [threadIdx.x + s];
				sh_mvx[threadIdx.x] += sh_mvx[threadIdx.x + s];
				sh_mvy[threadIdx.x] += sh_mvy[threadIdx.x + s];
				sh_e2 [threadIdx.x] += sh_e2 [threadIdx.x + s];
				sh_rot[threadIdx.x] += sh_rot[threadIdx.x + s];
				sh_n  [threadIdx.x] += sh_n  [threadIdx.x + s];
			}
			__syncthreads();
		}

		if (threadIdx.x == 0) {
			DomainTempAccum a;
			a.m_sum   = sh_m[0];
			a.mv_x    = sh_mvx[0];
			a.mv_y    = sh_mvy[0];
			a.e2_sum  = sh_e2[0];
			a.rot_sum = sh_rot[0];
			a.count   = sh_n[0];
			accum[domain_idx] = a;

			const igw::DomainOffsets* off = offsets[domain_idx];
			DomainTempRecord rec;
			rec.coord = (off != nullptr) ? off->domain_offset : make_int2(INT_MIN, INT_MIN);
			rec.t = (domain != nullptr && a.count > 0 && a.m_sum > TEMP_MASS_EPS)
				? sqrtf((a.e2_sum + a.rot_sum) / a.m_sum)
				: -1.0f;
			records[domain_idx] = rec;
		}
	}
}
