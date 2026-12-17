#pragma once

/*******************************************************************
*  DOMAIN CONSTANTS
*
*  Base dimensions and position of a domain.
*  All key values are specified in double for computational precision.
*  The float versions are derived via static_cast.
*******************************************************************/
namespace particle_craft::core::config::domains {

	// Position of the domain's coordinate origin (double — source of truth)
	static constexpr double LEFT   = 0.0;
	static constexpr double BOTTOM = 0.0;

	// Domain size in angstroms (double — source of truth)
	static constexpr double WIDTH  = 75.0;
	static constexpr double HEIGHT = 75.0;

	// Reciprocal values for global coordinates (double)
	static constexpr double WIDTH_INV  = 1.0 / WIDTH;
	static constexpr double HEIGHT_INV = 1.0 / HEIGHT;

	// float versions for the GPU and float-dependent configs
	static constexpr float WIDTH_F  = static_cast<float>(WIDTH);
	static constexpr float HEIGHT_F = static_cast<float>(HEIGHT);
	static constexpr float AREA_F   = WIDTH_F * HEIGHT_F;

	// ── Frozen-skin paging boundary (see docs/domain_paging_boundary_design.md §3.A) ──
	// Thickness, in domain chunks, of the pinned skin frozen around the working set
	// under paging: a boundary domain pins its outer FROZEN_SKIN_CHUNKS chunks per
	// missing neighbour, so the live interior never overlaps stale storage on page-in.
	// The minimum is driven by R_mol + cutoff, but a neighbour molecule's centre may sit
	// on the shared edge with its site protruding R_mol into our domain, so the worst-case
	// live-atom <-> neighbour-atom distance is (K-2)*CHUNK; K=3 makes it == cutoff
	// (force == 0). With R_mol = cutoff = CHUNK = 12.5 A (6x6 grid, 75 A domain) -> 3.
	static constexpr int FROZEN_SKIN_CHUNKS = 3;
	static_assert(FROZEN_SKIN_CHUNKS >= 1, "frozen skin must be at least one chunk");
}
