#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/zones/zones_state.h"
#include "physics/zones/zones_candidates.cuh"
#include "physics/helpers/frozen_skin.cuh"
#include "core/domain_offset.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::zones
{
	// ========================================================================
	// Z1 Census (docs/feed_sink_zones_plan.md §3.2) — the first Tail launch of
	// an evaluation, one block per domain. The block exits at once unless a
	// due zone touches its domain (or a due feed zone lies within the
	// clearance margin of it).
	//
	// Each thread walks the domain's OWN molecules and does three things:
	//   1. census — a molecule inside a due zone's rect and of a listed
	//      species is counted (block-local integer counters, one atomicAdd per
	//      (zone, entry) at the end);
	//   2. clearance — a molecule with a site closer than R_EQ * sigma_ij to a
	//      feed candidate BLOCKS it (a constant, idempotent store);
	//   3. ownership — the block whose domain contains a candidate claims it,
	//      unless the position is frozen skin.
	// A block tests only its own molecules, against every candidate NEAR its
	// domain — so a candidate astride a seam is tested by both sides and no
	// block ever reads a neighbour. Candidates outside the active set get no
	// owner and are never born.
	//
	// Determinism: integer atomics, constant stores, exactly-one-writer owner
	// claims. Positions are the FINAL x(t) of the update (Tail), read-only.
	// ========================================================================

	static constexpr int ZONES_BLOCK = 256;
	static_assert(SCRATCH_COUNTS <= ZONES_BLOCK, "one thread zeroes/flushes one census counter");

	// A staged candidate that is not near this domain (never matches).
	static constexpr float ZONE_CAND_FAR = 1.0e9f;

	__global__ void zones_census_kernel(
		const KernelDataSet data,
		const ZonesLayerInput in,
		igw::DomainOffsets** offsets,
		const int domains_count)
	{
		namespace zc = core::config::zones;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		const data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;

		__shared__ float   sh_rect[zc::MAX_ZONES_PER_LAYER][4];
		__shared__ uint8_t sh_flag[zc::MAX_ZONES_PER_LAYER];        // 1 = census here, 2 = feed near, 4 = staged
		__shared__ int8_t  sh_ecount[zc::MAX_ZONES_PER_LAYER];
		__shared__ int16_t sh_etype[zc::MAX_ZONES_PER_LAYER][zc::MAX_ENTRIES];
		__shared__ uint8_t sh_zlist[zc::MAX_ZONES_PER_LAYER];       // zones counted here
		__shared__ int     sh_zcount;
		__shared__ int8_t  sh_fslot[zc::MAX_ZONES_PER_LAYER];       // zone -> staging row | -1
		__shared__ uint8_t sh_fzone[zc::FEED_ZONES_PER_DOMAIN];     // staging row -> zone
		__shared__ int     sh_fcount;
		__shared__ int     sh_work;
		__shared__ float2  sh_cand_pos[zc::FEED_ZONES_PER_DOMAIN][zc::FEED_CANDIDATES];
		__shared__ float   sh_cand_sigma[zc::FEED_ZONES_PER_DOMAIN][zc::FEED_CANDIDATES];
		__shared__ int     sh_count[SCRATCH_COUNTS];

		const int2 grid = offsets[domain_idx]->domain_offset;
		const ZoneGpu* zones = in.zones;

		// ---- prologue: which due zones touch this domain -------------------
		if (threadIdx.x < SCRATCH_COUNTS) sh_count[threadIdx.x] = 0;
		if (threadIdx.x < zc::MAX_ZONES_PER_LAYER) {
			const int z = threadIdx.x;
			const ZoneGpu& zone = zones[z];
			uint8_t flag = 0;
			int8_t ecount = 0;
			if (zone_due(zone, in.clock)) {
				const float l = static_cast<float>(zone_local_x(grid.x, zone.x1));
				const float b = static_cast<float>(zone_local_y(grid.y, zone.y1));
				const float r = static_cast<float>(zone_local_x(grid.x, zone.x2));
				const float t = static_cast<float>(zone_local_y(grid.y, zone.y2));
				sh_rect[z][0] = l; sh_rect[z][1] = b; sh_rect[z][2] = r; sh_rect[z][3] = t;
				if (DomOps::Bounds::intersects_rect(l, b, r, t)) flag |= 1u;
				if (zone.kind == ZONE_FEED && DomOps::Bounds::intersects_rect(
					l - zc::NEAR_MARGIN, b - zc::NEAR_MARGIN,
					r + zc::NEAR_MARGIN, t + zc::NEAR_MARGIN)) flag |= 2u;
				ecount = static_cast<int8_t>(zone.entry_count);
				for (int e = 0; e < zc::MAX_ENTRIES; ++e) {
					sh_etype[z][e] = (e < zone.entry_count)
						? static_cast<int16_t>(zone.entries[e].type_id) : static_cast<int16_t>(-1);
				}
			}
			sh_flag[z] = flag;
			sh_ecount[z] = ecount;
		}
		__syncthreads();
		// Canonical (ascending slot) lists — serial, 32 iterations.
		if (threadIdx.x == 0) {
			int zcount = 0, fcount = 0, work = 0;
			for (int z = 0; z < zc::MAX_ZONES_PER_LAYER; ++z) {
				const uint8_t flag = sh_flag[z];
				sh_fslot[z] = -1;
				if (flag == 0) continue;
				++work;
				if (flag & 1u) sh_zlist[zcount++] = static_cast<uint8_t>(z);
				if ((flag & 2u) && fcount < zc::FEED_ZONES_PER_DOMAIN) {
					sh_fslot[z] = static_cast<int8_t>(fcount);
					sh_fzone[fcount++] = static_cast<uint8_t>(z);
				}
			}
			sh_zcount = zcount;
			sh_fcount = fcount;
			sh_work = work;
		}
		__syncthreads();
		if (sh_work == 0) return;   // the common block: no due zone here

		const uint32_t skin = frozen_skin::build_side_mask(
			data.domains_neighbors[domain_idx], data.open_boundary);
		const data_set::CatalogTables& cat = data.lookup_tables.catalog;
		int* cand_owner = in.cand_owner();
		int* cand_blocked = in.cand_blocked();

		// ---- stage the feed candidates near this domain --------------------
		for (int idx = threadIdx.x;
			idx < zc::MAX_ZONES_PER_LAYER * zc::FEED_CANDIDATES; idx += blockDim.x)
		{
			const int z = idx / zc::FEED_CANDIDATES;
			const int k = idx - z * zc::FEED_CANDIDATES;
			if ((sh_flag[z] & 2u) == 0) continue;
			const ZoneGpu& zone = zones[z];
			const ZoneCandidate c = zone_candidate(zone, in.clock, k);
			const int row = sh_fslot[z];
			if (c.entry < 0) {
				if (row >= 0) {
					sh_cand_pos[row][k] = make_float2(ZONE_CAND_FAR, ZONE_CAND_FAR);
					sh_cand_sigma[row][k] = 0.0f;
				}
				continue;
			}
			const float2 local = zone_candidate_local_raw(c, grid);
			const bool is_near = local.x >= -zc::NEAR_MARGIN
				&& local.x < DomOps::Bounds::RIGHT + zc::NEAR_MARGIN
				&& local.y >= -zc::NEAR_MARGIN
				&& local.y < DomOps::Bounds::TOP + zc::NEAR_MARGIN;
			if (row < 0) {
				// More feed zones around this domain than the staging holds:
				// the extra zones' candidates near it cannot be cleared here,
				// so they are refused (ascending-slot rule — deterministic).
				if (is_near) cand_blocked[z * zc::FEED_CANDIDATES + k] = 1;
				continue;
			}
			sh_cand_pos[row][k] = is_near ? local : make_float2(ZONE_CAND_FAR, ZONE_CAND_FAR);
			sh_cand_sigma[row][k] =
				cat.potential_of(cat.site_lj_type_of(zone.entries[c.entry].type_id, 0))
					.get_sigma_half();   // feed types are single-site (v1 cap)
			// Ownership: exactly one block contains the candidate.
			if (zone_candidate_owned(c, grid)
				&& !frozen_skin::is_frozen_position(skin, zone_birth_local(c, grid))) {
				cand_owner[z * zc::FEED_CANDIDATES + k] = domain_idx + 1;
			}
		}
		__syncthreads();

		// ---- the domain's molecules: census + clearance --------------------
		int mol_count = static_cast<int>(domain->molecules_count);
		if (mol_count > DomOps::Cfg::MOLECULES_LIMIT) mol_count = DomOps::Cfg::MOLECULES_LIMIT;
		const int zcount = sh_zcount;
		const int fcount = sh_fcount;
		const float coarse2 = zc::NEAR_MARGIN * zc::NEAR_MARGIN;

		for (int i = threadIdx.x; i < mol_count; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			const int type = static_cast<int>(domain->molecules.molecule_type_id[i].index());

			for (int a = 0; a < zcount; ++a) {
				const int z = sh_zlist[a];
				if (pos.x < sh_rect[z][0] || pos.x >= sh_rect[z][2]
					|| pos.y < sh_rect[z][1] || pos.y >= sh_rect[z][3]) continue;
				const int ecount = sh_ecount[z];
				if (ecount == 0) {
					atomicAdd(&sh_count[z * zc::MAX_ENTRIES], 1);   // sink "everything"
					continue;
				}
				for (int e = 0; e < ecount; ++e) {
					if (sh_etype[z][e] == type) {
						atomicAdd(&sh_count[z * zc::MAX_ENTRIES + e], 1);
						break;
					}
				}
			}

			if (fcount == 0) continue;
			bool posed = false;
			float2 cos_sin = make_float2(1.0f, 0.0f);
			int sites = 0;
			for (int row = 0; row < fcount; ++row) {
				for (int k = 0; k < zc::FEED_CANDIDATES; ++k) {
					const float2 c = sh_cand_pos[row][k];
					const float cdx = c.x - pos.x;
					const float cdy = c.y - pos.y;
					if (cdx * cdx + cdy * cdy > coarse2) continue;
					if (!posed) {
						cos_sin = domain->molecules.orientation[i].cos_sin();
						sites = cat.site_count(type);
						posed = true;
					}
					const float cand_sigma = sh_cand_sigma[row][k];
					for (int s = 0; s < sites; ++s) {
						const float2 rel = cat.site_rel_pos_of(type, s).to_float2();
						const float sx = pos.x + rel.x * cos_sin.x - rel.y * cos_sin.y;
						const float sy = pos.y + rel.x * cos_sin.y + rel.y * cos_sin.x;
						const float lim = zc::CLEARANCE_FACTOR * (cand_sigma
							+ cat.potential_of(cat.site_lj_type_of(type, s)).get_sigma_half());
						const float dx = c.x - sx;
						const float dy = c.y - sy;
						if (dx * dx + dy * dy < lim * lim) {
							cand_blocked[sh_fzone[row] * zc::FEED_CANDIDATES + k] = 1;
							break;
						}
					}
				}
			}
		}
		__syncthreads();

		// ---- flush the census ---------------------------------------------
		if (threadIdx.x < SCRATCH_COUNTS) {
			const int v = sh_count[threadIdx.x];
			if (v != 0) atomicAdd(&in.counts()[threadIdx.x], v);
		}
	}

	struct ZonesCensusLaunch {
		static void execute(const ZonesTickInput& in, const KernelDataSet& data,
			const int layer, igw::DomainOffsets** offsets,
			const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0 || in.zones == nullptr) return;
			nvtx3::scoped_range _nvtx{ "zones.census" };
			// The evaluation scratch (counts + owners + blocked flags) starts
			// from zero — FIFO-ordered before the census on the sim stream.
			CHECK_CUDA_ERROR(cudaMemsetAsync(in.scratch[layer], 0,
				sizeof(int) * SCRATCH_INTS, stream));
			zones_census_kernel<<<domains_count, ZONES_BLOCK, 0, stream>>>(
				data, zones_layer_input(in, layer), offsets, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
