#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/zones/zones_state.h"
#include "physics/zones/zones_candidates.cuh"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/bond/bond_degree.cuh"
#include "physics/bond/bond_birth_tag.cuh"   // float_bits
#include "core/domain_offset.h"
#include "core/log/gpu_log_entry.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::zones
{
	// ========================================================================
	// Zs SinkMark (docs/feed_sink_zones_plan.md §3.3) — the Tail half of a
	// sink: one block per domain marks the molecules a due sink zone removes
	// and appends (domain, slot) to the layer's removal list. The SAME
	// update's trailing prep consumes the list through the generic
	// mech::ApplyRemovals hook (leave_flags + obituaries — the unified death
	// channel), exactly as the tunnel's T2 -> T3 pair does.
	//
	// Never removed (the T1 gates, in its order of cost):
	//   * a molecule that drifted out of its domain — the trailing transfer
	//     owns it (a flag on the stale source would be a no-op and the copy
	//     would survive); it is caught by the next evaluation;
	//   * frozen skin (storage consistency);
	//   * tracked molecules (mech payloads);
	//   * BONDED molecules (owner decision 5: a sink is for gases and
	//     liquids — a loose solid drifting through survives by rule).
	//
	// Floor > 0: the census (Z1, same evaluation) counted the species; each
	// eligible molecule is removed iff hash(position bits, zone, clock) falls
	// under excess / count. Canonical and local — no ranking, no arrival
	// order — at the price of a STATISTICAL floor (the removed number is
	// excess +- sqrt(excess)).
	//
	// List overflow (SINK_MAX_REMOVALS per layer per update): loud
	// SINK_REMOVAL_CAP, the rest is removed by the next evaluation.
	// ========================================================================

	// Removal threshold of one (zone, entry): the draw must be BELOW it.
	static constexpr uint32_t SINK_REMOVE_ALL = 0xFFFFFFFFu;

	__global__ void zones_sink_kernel(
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

		__shared__ float    sh_rect[zc::MAX_ZONES_PER_LAYER][4];
		__shared__ uint8_t  sh_hit[zc::MAX_ZONES_PER_LAYER];
		__shared__ int8_t   sh_ecount[zc::MAX_ZONES_PER_LAYER];
		__shared__ int16_t  sh_etype[zc::MAX_ZONES_PER_LAYER][zc::MAX_ENTRIES];
		__shared__ uint32_t sh_threshold[zc::MAX_ZONES_PER_LAYER][zc::MAX_ENTRIES];
		__shared__ uint32_t sh_uid[zc::MAX_ZONES_PER_LAYER];
		__shared__ uint8_t  sh_zlist[zc::MAX_ZONES_PER_LAYER];
		__shared__ int      sh_zcount;

		const int2 grid = offsets[domain_idx]->domain_offset;
		const ZoneGpu* zones = in.zones;

		if (threadIdx.x < zc::MAX_ZONES_PER_LAYER) {
			const int z = threadIdx.x;
			const ZoneGpu& zone = zones[z];
			uint8_t hit = 0;
			if (zone.kind == ZONE_SINK && zone_due(zone, in.clock)) {
				const float l = static_cast<float>(zone_local_x(grid.x, zone.x1));
				const float b = static_cast<float>(zone_local_y(grid.y, zone.y1));
				const float r = static_cast<float>(zone_local_x(grid.x, zone.x2));
				const float t = static_cast<float>(zone_local_y(grid.y, zone.y2));
				sh_rect[z][0] = l; sh_rect[z][1] = b; sh_rect[z][2] = r; sh_rect[z][3] = t;
				hit = DomOps::Bounds::intersects_rect(l, b, r, t) ? 1u : 0u;
				sh_ecount[z] = static_cast<int8_t>(zone.entry_count);
				sh_uid[z] = zone.uid;
				for (int e = 0; e < zc::MAX_ENTRIES; ++e) {
					uint32_t threshold = SINK_REMOVE_ALL;
					int16_t type = -1;
					if (e < zone.entry_count) {
						type = static_cast<int16_t>(zone.entries[e].type_id);
						if (zone.entries[e].density > 0.0f) {
							const int count = in.counts()[z * zc::MAX_ENTRIES + e];
							const int excess = count - zone_entry_target(zone, e);
							if (excess <= 0 || count <= 0) {
								threshold = 0u;   // at or under the floor: remove nothing
							} else if (excess < count) {
								threshold = static_cast<uint32_t>(
									static_cast<double>(excess) / static_cast<double>(count)
									* 4294967296.0);
							}
						}
					}
					sh_etype[z][e] = type;
					sh_threshold[z][e] = threshold;
				}
			}
			sh_hit[z] = hit;
		}
		__syncthreads();
		if (threadIdx.x == 0) {
			int zcount = 0;
			for (int z = 0; z < zc::MAX_ZONES_PER_LAYER; ++z) {
				if (sh_hit[z] != 0) sh_zlist[zcount++] = static_cast<uint8_t>(z);
			}
			sh_zcount = zcount;
		}
		__syncthreads();
		const int zcount = sh_zcount;
		if (zcount == 0) return;   // the common block: no due sink here

		const uint32_t skin = frozen_skin::build_side_mask(
			data.domains_neighbors[domain_idx], data.open_boundary);
		int mol_count = static_cast<int>(domain->molecules_count);
		if (mol_count > DomOps::Cfg::MOLECULES_LIMIT) mol_count = DomOps::Cfg::MOLECULES_LIMIT;

		for (int i = threadIdx.x; i < mol_count; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			if (DomOps::Bounds::is_outside(pos)) continue;            // the transfer owns it
			if (frozen_skin::is_frozen_position(skin, pos)) continue;
			if (domain->molecules.tracked_id[i] != 0) continue;
			const int type = static_cast<int>(domain->molecules.molecule_type_id[i].index());

			// The first (ascending slot) sink zone that wants this molecule.
			int taker = -1;
			for (int a = 0; a < zcount && taker < 0; ++a) {
				const int z = sh_zlist[a];
				if (pos.x < sh_rect[z][0] || pos.x >= sh_rect[z][2]
					|| pos.y < sh_rect[z][1] || pos.y >= sh_rect[z][3]) continue;
				const int ecount = sh_ecount[z];
				uint32_t threshold = 0u;
				if (ecount == 0) {
					threshold = SINK_REMOVE_ALL;
				} else {
					for (int e = 0; e < ecount; ++e) {
						if (sh_etype[z][e] == type) { threshold = sh_threshold[z][e]; break; }
					}
				}
				if (threshold == 0u) continue;
				if (threshold != SINK_REMOVE_ALL) {
					const uint32_t draw = zone_mix(
						zone_mix(bond::float_bits(pos.x) ^ (sh_uid[z] * 0x9e3779b9u))
						^ zone_mix(bond::float_bits(pos.y) ^ (in.clock * 0x85ebca6bu)));
					if (draw >= threshold) continue;
				}
				taker = z;
			}
			if (taker < 0) continue;
			if (bond::molecule_is_bonded(data.domain_accessor, domain_idx, i)) continue;

			const int slot = atomicAdd(in.removal_count, 1);
			if (slot >= zc::SINK_MAX_REMOVALS) {
				atomicSub(in.removal_count, 1);
				data.gpu_log.push_fields(core::log::SINK_REMOVAL_CAP,
					data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
					sh_uid[taker], static_cast<uint32_t>(slot),
					static_cast<uint32_t>(zc::SINK_MAX_REMOVALS));
				continue;
			}
			in.removals[slot] = make_int2(domain_idx, i);
			atomicAdd(&in.stats[taker].removed_total, 1ull);
		}
	}

	struct ZonesSinkLaunch {
		static void execute(const ZonesTickInput& in, const KernelDataSet& data,
			const int layer, igw::DomainOffsets** offsets,
			const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0 || in.zones == nullptr) return;
			nvtx3::scoped_range _nvtx{ "zones.sink" };
			zones_sink_kernel<<<domains_count, 256, 0, stream>>>(
				data, zones_layer_input(in, layer), offsets, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
