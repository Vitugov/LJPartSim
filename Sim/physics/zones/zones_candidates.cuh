#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "physics/zones/zones_state.h"
#include "core/configs/domains_config.h"

// ============================================================================
// Feed candidates — a PURE FUNCTION of (zone uid, clock, ordinal).
//
// Every kernel of an evaluation regenerates the same candidate from the same
// three integers, so nothing is uploaded per evaluation and nothing depends on
// which block computed it: the census blocks test a candidate against their
// molecules, the commit block admits it — all from this one definition.
// The clock is the zone controller's update counter (persisted), which is what
// makes a saved world continue bit-exactly.
// ============================================================================

namespace particle_craft::physics_engine::zones
{
	// Integer finalizer (the birth-tag mixing style, bond_birth_tag.cuh).
	__host__ __device__ __forceinline__
	uint32_t zone_mix(uint32_t h) {
		h = (h ^ (h >> 16)) * 0x85ebca6bu;
		h = (h ^ (h >> 13)) * 0xc2b2ae35u;
		return h ^ (h >> 16);
	}

	// [0, 1) from the top 24 bits — exact in float.
	__host__ __device__ __forceinline__
	float zone_unit(const uint32_t h) {
		return static_cast<float>(h >> 8) * (1.0f / 16777216.0f);
	}

	__host__ __device__ __forceinline__
	uint32_t zone_candidate_seed(const uint32_t uid, const uint32_t clock, const int ordinal) {
		return zone_mix(zone_mix(uid * 0x9e3779b9u + 0x7f4a7c15u)
			^ zone_mix(clock * 0x85ebca6bu + 0x165667b1u)
			^ (static_cast<uint32_t>(ordinal) * 0xc2b2ae35u));
	}

	struct ZoneCandidate {
		double world_x, world_y;
		int    entry;     // -1 = the zone feeds nothing (all targets zero)
		uint32_t seed;
	};

	// Position uniform over the rect; species drawn in proportion to the
	// target densities (a mixture keeps its ratio by construction — and each
	// species is still capped by its OWN deficit at the commit).
	__host__ __device__ __forceinline__
	ZoneCandidate zone_candidate(const ZoneGpu& zone, const uint32_t clock, const int ordinal) {
		ZoneCandidate c;
		c.seed = zone_candidate_seed(zone.uid, clock, ordinal);
		const float ux = zone_unit(zone_mix(c.seed ^ 0x68bc21ebu));
		const float uy = zone_unit(zone_mix(c.seed ^ 0x02e5be93u));
		const float us = zone_unit(zone_mix(c.seed ^ 0x967a889bu));
		c.world_x = zone.x1 + (zone.x2 - zone.x1) * static_cast<double>(ux);
		c.world_y = zone.y1 + (zone.y2 - zone.y1) * static_cast<double>(uy);
		float total = 0.0f;
		for (int e = 0; e < zone.entry_count; ++e) total += zone.entries[e].density;
		c.entry = -1;
		if (total > 0.0f) {
			const float pick = us * total;
			float acc = 0.0f;
			for (int e = 0; e < zone.entry_count; ++e) {
				if (!(zone.entries[e].density > 0.0f)) continue;
				acc += zone.entries[e].density;
				c.entry = e;               // the last positive entry catches the float tail
				if (pick < acc) break;
			}
		}
		return c;
	}

	// World -> the local frame of the domain at grid `grid` (doubles: the
	// ownership test must agree between every block that asks).
	__host__ __device__ __forceinline__
	double zone_local_x(const int grid_x, const double world_x) {
		return world_x - static_cast<double>(grid_x) * core::config::domains::WIDTH;
	}
	__host__ __device__ __forceinline__
	double zone_local_y(const int grid_y, const double world_y) {
		return world_y - static_cast<double>(grid_y) * core::config::domains::HEIGHT;
	}

	// The candidate lies inside the domain at `grid` (half-open, exact).
	__host__ __device__ __forceinline__
	bool zone_candidate_owned(const ZoneCandidate& c, const int2 grid) {
		const double lx = zone_local_x(grid.x, c.world_x);
		const double ly = zone_local_y(grid.y, c.world_y);
		return lx >= 0.0 && lx < core::config::domains::WIDTH
			&& ly >= 0.0 && ly < core::config::domains::HEIGHT;
	}

	// The candidate in the frame of ANY domain (the clearance test of a
	// neighbour block): may lie outside [0, W) x [0, H).
	__host__ __device__ __forceinline__
	float2 zone_candidate_local_raw(const ZoneCandidate& c, const int2 grid) {
		return make_float2(
			static_cast<float>(zone_local_x(grid.x, c.world_x)),
			static_cast<float>(zone_local_y(grid.y, c.world_y)));
	}

	// The float local position a birth is stamped with (OWNER frame only): the
	// double local rounded to float and held strictly inside the domain (a
	// round-up onto the far edge would make the newborn a transfer leaver on
	// its first prep).
	__host__ __device__ __forceinline__
	float2 zone_birth_local(const ZoneCandidate& c, const int2 grid) {
		const float edge = 1.0f - 1.0e-6f;
		float lx = static_cast<float>(zone_local_x(grid.x, c.world_x));
		float ly = static_cast<float>(zone_local_y(grid.y, c.world_y));
		const float max_x = core::config::domains::WIDTH_F * edge;
		const float max_y = core::config::domains::HEIGHT_F * edge;
		if (lx > max_x) lx = max_x;
		if (ly > max_y) ly = max_y;
		return make_float2(lx, ly);
	}
}
