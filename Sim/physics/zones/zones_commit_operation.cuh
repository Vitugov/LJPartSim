#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/zones/zones_state.h"
#include "physics/zones/zones_candidates.cuh"
#include "physics/bond/bond_birth_tag.cuh"
#include "physics/bond/bond_liq_anchor.cuh"
#include "physics/helpers/energy_helpers.cuh"
#include "data_set/structures/bond_catalog.h"
#include "core/configs/physics_config.h"
#include "core/domain_offset.h"
#include "core/log/gpu_log_entry.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::zones
{
	// ========================================================================
	// Z2 Commit (docs/feed_sink_zones_plan.md §3.2) — the last Tail launch of
	// a feed evaluation: ONE block, zones in ascending slot, candidates in
	// ascending ordinal (the tunnel-T2 "sorted serial commit" shape). The
	// block is the only writer of the receiving pools at this point of the
	// Tail, so the births need no atomics and the result is bit-reproducible.
	//
	// A candidate is born iff
	//   * a domain of the active set claimed it (not frozen skin) and no
	//     molecule blocked it (Z1);
	//   * its species still has a deficit: round(density * active_area) −
	//     census count, decremented per birth;
	//   * it clears every candidate ALREADY ADMITTED in this evaluation by
	//     R_EQ * sigma_ij (earlier zones: parallel pre-check; the same zone:
	//     the serial pass);
	//   * the owner pool has room below FEED_CAPACITY_HEADROOM (else a loud
	//     FEED_DROP_CAPACITY — never a crash).
	//
	// The birth stamp mirrors spawn_molecules_kernel column by column, plus:
	//   * velocity = the zone vector + an isotropic Gaussian part (rms
	//     thermal_speed), clamped to the engine's velocity limit;
	//   * e_int = buffer_temperature * heat capacity (T_buf = E_buf / c), with
	//     the liq anchor COMPUTED at the deposit in bond worlds — the same
	//     primitive a reaction product uses, so no phantom melt credit exists;
	//   * a fresh bond tag in bond worlds (born unbonded: only the tag and the
	//     anchor are written, the trailing consolidation rebuilds the rows);
	//   * born MATURE (no intro-lambda — see the stamp), zero accelerations.
	// Energy is NOT booked: a birth is a broken balance by nature (owner
	// decision 4).
	// ========================================================================

	__global__ void zones_commit_kernel(
		const KernelDataSet data,
		const ZonesLayerInput in,
		igw::DomainOffsets** offsets,
		const int domains_count)
	{
		namespace zc = core::config::zones;

		__shared__ double  sh_adm_x[zc::FEED_MAX_BIRTHS_PER_LAYER];
		__shared__ double  sh_adm_y[zc::FEED_MAX_BIRTHS_PER_LAYER];
		__shared__ float   sh_adm_sigma[zc::FEED_MAX_BIRTHS_PER_LAYER];
		__shared__ int     sh_adm_count;
		__shared__ double  sh_cx[zc::FEED_CANDIDATES];
		__shared__ double  sh_cy[zc::FEED_CANDIDATES];
		__shared__ float   sh_csigma[zc::FEED_CANDIDATES];
		__shared__ uint32_t sh_cseed[zc::FEED_CANDIDATES];
		__shared__ int8_t  sh_centry[zc::FEED_CANDIDATES];
		__shared__ uint8_t sh_cok[zc::FEED_CANDIDATES];
		__shared__ int     sh_deficit[zc::MAX_ENTRIES];

		const ZoneGpu* zones = in.zones;
		const data_set::CatalogTables& cat = data.lookup_tables.catalog;
		const int* cand_owner = in.cand_owner();
		const int* cand_blocked = in.cand_blocked();

		if (threadIdx.x == 0) sh_adm_count = 0;
		__syncthreads();

		for (int z = 0; z < zc::MAX_ZONES_PER_LAYER; ++z) {
			// Uniform across the block: every thread reads the same entry.
			const ZoneGpu& zone = zones[z];
			if (zone.kind != ZONE_FEED || !zone_due(zone, in.clock)) continue;
			const int adm_before = sh_adm_count;

			// ---- parallel: stage the candidates + clear vs earlier zones ----
			if (threadIdx.x < zc::FEED_CANDIDATES) {
				const int k = threadIdx.x;
				const ZoneCandidate c = zone_candidate(zone, in.clock, k);
				bool ok = c.entry >= 0
					&& cand_owner[z * zc::FEED_CANDIDATES + k] != 0
					&& cand_blocked[z * zc::FEED_CANDIDATES + k] == 0;
				float sigma = 0.0f;
				if (ok) {
					sigma = cat.potential_of(
						cat.site_lj_type_of(zone.entries[c.entry].type_id, 0)).get_sigma_half();
					for (int a = 0; a < adm_before && ok; ++a) {
						const float dx = static_cast<float>(c.world_x - sh_adm_x[a]);
						const float dy = static_cast<float>(c.world_y - sh_adm_y[a]);
						const float lim = zc::CLEARANCE_FACTOR * (sigma + sh_adm_sigma[a]);
						if (dx * dx + dy * dy < lim * lim) ok = false;
					}
				}
				sh_cx[k] = c.world_x;
				sh_cy[k] = c.world_y;
				sh_csigma[k] = sigma;
				sh_cseed[k] = c.seed;
				sh_centry[k] = static_cast<int8_t>(c.entry);
				sh_cok[k] = ok ? 1u : 0u;
			}
			__syncthreads();

			// ---- serial: the canonical admission + the births ---------------
			if (threadIdx.x == 0) {
				const int* counts = in.counts() + z * zc::MAX_ENTRIES;
				for (int e = 0; e < zc::MAX_ENTRIES; ++e) {
					sh_deficit[e] = (e < zone.entry_count)
						? zone_entry_target(zone, e) - counts[e] : 0;
				}
				int adm = adm_before;
				unsigned born = 0u, dropped = 0u;
				for (int k = 0; k < zc::FEED_CANDIDATES; ++k) {
					if (sh_cok[k] == 0u) continue;
					const int e = sh_centry[k];
					if (sh_deficit[e] <= 0) continue;
					if (adm >= zc::FEED_MAX_BIRTHS_PER_LAYER) break;

					bool clear = true;
					for (int a = adm_before; a < adm && clear; ++a) {
						const float dx = static_cast<float>(sh_cx[k] - sh_adm_x[a]);
						const float dy = static_cast<float>(sh_cy[k] - sh_adm_y[a]);
						const float lim = zc::CLEARANCE_FACTOR * (sh_csigma[k] + sh_adm_sigma[a]);
						if (dx * dx + dy * dy < lim * lim) clear = false;
					}
					if (!clear) continue;

					const int owner = cand_owner[z * zc::FEED_CANDIDATES + k] - 1;
					if (owner < 0 || owner >= domains_count) continue;
					data_set::Domain* domain = data.get_domain(owner);
					if (domain == nullptr) continue;
					const int slot = static_cast<int>(domain->molecules_count);
					if (slot >= DomOps::Cfg::MOLECULES_LIMIT - zc::FEED_CAPACITY_HEADROOM) {
						data.gpu_log.push_fields(core::log::FEED_DROP_CAPACITY,
							data.gpu_log.encode_dom(static_cast<uint32_t>(owner)),
							zone.uid, static_cast<uint32_t>(slot),
							static_cast<uint32_t>(DomOps::Cfg::MOLECULES_LIMIT));
						++dropped;
						continue;
					}

					// ---- the birth stamp --------------------------------
					ZoneCandidate c;
					c.world_x = sh_cx[k];
					c.world_y = sh_cy[k];
					c.entry = e;
					c.seed = sh_cseed[k];
					const int2 grid = offsets[owner]->domain_offset;
					const float2 pos = zone_birth_local(c, grid);
					const int type = zone.entries[e].type_id;

					// Isotropic Gaussian part (Box–Muller on two hash draws):
					// per-component sigma = thermal_speed / sqrt(2), so the
					// 2D rms of the thermal part IS thermal_speed.
					float vx = zone.velocity_x;
					float vy = zone.velocity_y;
					if (zone.thermal_speed > 0.0f) {
						const float u1 = 1.0f - zone_unit(zone_mix(c.seed ^ 0x3c6ef372u));   // (0, 1]
						const float u2 = zone_unit(zone_mix(c.seed ^ 0xa54ff53au));
						const float radius = zone.thermal_speed * sqrtf(-logf(u1));
						float sn, cs;
						sincosf(6.283185307f * u2, &sn, &cs);
						vx += radius * cs;
						vy += radius * sn;
					}
					const float speed2 = vx * vx + vy * vy;
					const float limit = core::config::physics::VELOCITY_LIMIT;
					if (speed2 > limit * limit) {
						const float scale = limit * rsqrtf(speed2);
						vx *= scale;
						vy *= scale;
					}

					domain->molecules.position[slot] = pos;
					domain->molecules.velocity[slot] = make_float2(vx, vy);
					domain->molecules.orientation[slot] = data_set::orient_t(0.0f);
					domain->molecules.angular_velocity[slot] = data_set::ang_vel_t(0.0f);
					domain->molecules.molecule_type_id[slot] =
						data_set::MolType::from_index(static_cast<uint16_t>(type));
					domain->molecules.tracked_id[slot] = 0;

					bool saturated = false;
					const data_set::e_int_t e_q = energy::float_to_e_int_saturating(
						zone.buffer_temperature * cat.heat_capacity_of(type), saturated);
					domain->molecules.e_int[slot] = e_q;
					if (data.domain_accessor.m_bond_off != 0u) {
						data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(owner);
						catalog->bond_tag[slot] = bond::product_birth_tag(
							bond::float_bits(pos.x), bond::float_bits(pos.y), grid, k,
							zone_mix(zone.uid * 0x9e3779b9u ^ in.clock));
						catalog->liq[slot] = bond::liq_from_e(cat.liq_bounds_of(type), e_q);
					}

					// Born MATURE (default lambda_t == index 1.0), like a bonded
					// spawn batch: the clearance rule already put the newborn
					// at or beyond every pair's equilibrium distance, so there
					// is no overlap to soften. An intro-lambda ramp here is the
					// opposite of a shield — while the newborn is a ghost its
					// neighbours drift INTO it and end up on the repulsive wall
					// once lambda completes (measured on the stand, sticky
					// eps = 40 gas at KE 72: 292 per molecule with the ramp,
					// 68 without). The assignment also clears a stale lambda
					// left in the slot by a dead molecule.
					domain->molecules.lambda[slot] = data_set::lambda_t{};
					domain->molecules.acceleration_x[slot] = 0;
					domain->molecules.acceleration_y[slot] = 0;
					domain->molecules.angular_acceleration[slot] = 0;
					domain->molecules_count = static_cast<uint32_t>(slot + 1);

					sh_adm_x[adm] = sh_cx[k];
					sh_adm_y[adm] = sh_cy[k];
					sh_adm_sigma[adm] = sh_csigma[k];
					++adm;
					--sh_deficit[e];
					++born;
				}
				sh_adm_count = adm;

				ZoneStatsGpu& stats = in.stats[z];
				stats.uid = zone.uid;
				stats.born_total += born;
				stats.dropped_capacity += dropped;
				for (int e = 0; e < zc::MAX_ENTRIES; ++e) {
					stats.last_count[e] = (e < zone.entry_count) ? counts[e] : 0;
					stats.last_deficit[e] = (sh_deficit[e] > 0) ? sh_deficit[e] : 0;
				}
			}
			__syncthreads();
		}
	}

	struct ZonesCommitLaunch {
		static void execute(const ZonesTickInput& in, const KernelDataSet& data,
			const int layer, igw::DomainOffsets** offsets,
			const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0 || in.zones == nullptr) return;
			nvtx3::scoped_range _nvtx{ "zones.commit" };
			zones_commit_kernel<<<1, 256, 0, stream>>>(
				data, zones_layer_input(in, layer), offsets, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
