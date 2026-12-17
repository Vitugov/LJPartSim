#pragma once

#include <cuda_runtime.h>
#include "data_set/structures/tools_lookup.h"
#include "core/configs/domains_config.h"
#include "active/domain_neighbors.h"
#include "core/directions_operations.h"

namespace particle_craft::physics_engine::tools
{
	// Anchor -> per-block covered domain (4A step 5, TZ §2.6): block b of the
	// fixed 9-block tool grid maps to the anchor's neighbor in direction b
	// (SELF included), the tool center re-based into that domain's local
	// frame by −dir·(W,H). Tool radius ≤ domain size, so the 3×3 always
	// covers the disk. False = inactive anchor / no such neighbor — the
	// block exits (declared shift §5.4: an inactive center domain means the
	// whole tool is a no-op, no fallback).
	__device__ __forceinline__
	bool tool_block_domain(const data_set::ToolAnchor& anchor,
	                       const igw::DomainNeighbors* neighbors,
	                       int block, int& domain_idx, float2& center_local)
	{
		if (anchor.active == 0) return false;
		const igw::DomainNeighbors& nb = neighbors[anchor.anchor_slot];
		if (!nb.has_neighbor[block]) return false;
		domain_idx = nb.neighbor_indices[block];
		const char2 dv = igw::directions::vec_from_idx(static_cast<uint8_t>(block));
		center_local = make_float2(
			anchor.center_local.x - dv.x * core::config::domains::WIDTH_F,
			anchor.center_local.y - dv.y * core::config::domains::HEIGHT_F);
		return true;
	}
}
