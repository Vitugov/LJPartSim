#pragma once

#include <cuda_runtime.h>
#include "physics/physics_aliases.h"
#include "core/configs/domains_config.h"
#include "active/domain_neighbors.h"


namespace particle_craft::physics_engine::frozen_skin {

	// ========================================================================
	// Frozen-skin paging boundary (docs/domain_paging_boundary_design.md §3.A):
	// a molecule in the outer FROZEN_SKIN_CHUNKS chunks of a side that has NO
	// neighbour (paging seam / container edge) is FROZEN — its stored state
	// must stay byte-identical to the frozen storage copy, so page-in overlap
	// reconciles. THE single home of the side mask, the thresholds and the
	// is_frozen predicate; consumers: the molecules integrator (skips
	// kick/drift) and the content editor (spawn/remove are forbidden inside
	// the skin — a content edit there would desync live state from storage).
	// ========================================================================

	// Open-boundary mode: build_side_mask takes the runtime flag and returns 0
	// for the whole world — every consumer (integrator pinning, content edits,
	// tools, reactions) switches off through THIS single point; with the flag
	// at 0 the mask is computed by exactly the old expression, so the default
	// closed world is unchanged by construction.

	// ── Side mask (one bit per side; set = no neighbour => that edge freezes) ──
	inline constexpr uint32_t SKIN_W = 1u;   // west  (left)
	inline constexpr uint32_t SKIN_E = 2u;   // east  (right)
	inline constexpr uint32_t SKIN_S = 4u;   // south (bottom)
	inline constexpr uint32_t SKIN_N = 8u;   // north (top)

	// The 9-direction neighbour table is ROW-MAJOR 3x3: idx = 3*sy + sx + 4
	// (SELF = 4). Named indices instead of magic hn[3/5/1/7] literals.
	inline constexpr int DIR_S = 1;   // (sx= 0, sy=-1)
	inline constexpr int DIR_W = 3;   // (sx=-1, sy= 0)
	inline constexpr int DIR_E = 5;   // (sx=+1, sy= 0)
	inline constexpr int DIR_N = 7;   // (sx= 0, sy=+1)

	// Outer-chunk thresholds: cx <= SKIN_LO freezes a low-side edge's outer
	// chunks, cx >= SKIN_HI_X a high-side edge's; likewise cy with SKIN_HI_Y.
	inline constexpr int SKIN_LO   = core::config::domains::FROZEN_SKIN_CHUNKS - 1;
	inline constexpr int SKIN_HI_X = DomOps::Cfg::COLUMNS - core::config::domains::FROZEN_SKIN_CHUNKS;
	inline constexpr int SKIN_HI_Y = DomOps::Cfg::ROWS    - core::config::domains::FROZEN_SKIN_CHUNKS;

	// Pack the domain's open sides into one word (0 for interior domains).
	__device__ __forceinline__
	uint32_t build_side_mask(const igw::DomainNeighbors& neighbors, const int open_boundary) {
		if (open_boundary != 0) return 0u;   // open world: no skin anywhere
		const auto& hn = neighbors.has_neighbor;
		return (static_cast<uint32_t>(!hn[DIR_W]) << 0)
		     | (static_cast<uint32_t>(!hn[DIR_E]) << 1)
		     | (static_cast<uint32_t>(!hn[DIR_S]) << 2)
		     | (static_cast<uint32_t>(!hn[DIR_N]) << 3);
	}

	// True if the chunk lies in the frozen band of an open side.
	__device__ __forceinline__
	bool is_frozen(const uint32_t skin, const char2 chunk_coords) {
		return ((skin & SKIN_W) && chunk_coords.x <= SKIN_LO)
		    || ((skin & SKIN_E) && chunk_coords.x >= SKIN_HI_X)
		    || ((skin & SKIN_S) && chunk_coords.y <= SKIN_LO)
		    || ((skin & SKIN_N) && chunk_coords.y >= SKIN_HI_Y);
	}

	// Position-level convenience for the content editor.
	__device__ __forceinline__
	bool is_frozen_position(const uint32_t skin, const float2 position) {
		return skin != 0u
		    && is_frozen(skin, DomOps::Grid::pos_to_chunk_coords_raw(position));
	}
}
