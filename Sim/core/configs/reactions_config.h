#pragma once

#include "core/configs/domains_config.h"
#include "core/configs/molecules_config.h"

namespace particle_craft::core::config::reactions {

	/*******************************************************************
	*  F13 REACTIONS CONSTANTS
	*******************************************************************/

	// Fission impact-channel contact radius (R5): ONE constexpr for the
	// whole simulation, not per-rule. ~1.5 molecular contact distances —
	// the dissociationEnergy threshold itself filters weak crystal-neighbor
	// contacts, so the radius only has to see genuine impacts.
	static constexpr float REACTION_CONTACT_RADIUS = 5.0f;
	static constexpr float REACTION_CONTACT_RADIUS_SQ =
		REACTION_CONTACT_RADIUS * REACTION_CONTACT_RADIUS;

	// Fission placement (P2): products sit at COM ± this offset along C's
	// orientation axis — inside any reasonable C footprint; the post-
	// placement LJ overlap is bounded by the standard clamps + intro-λ.
	static constexpr float FISSION_PLACEMENT_OFFSET = 1.6f;

	// Compile-time behavior switch (owner, review 2026-07-04): does an
	// IMMATURE (λ<1, mid-intro "ghost") neighbor count as a fission IMPACTOR?
	// Ghosts never propose/accept reactions themselves while
	// IMMATURE_MOLECULES_REACT below is false — this governs ONLY the impact
	// channel. TRUE (current behavior): a freshly kicked product can trigger
	// splits while it still interacts weakly (faster detonation pacing,
	// "ghost terminator"). FALSE: impactors must be mature — slower front.
	static constexpr bool LAMBDA_GHOST_PARTICIPATE_IN_REACTIONS = true;

	// Compile-time behavior switch (tracked-molecules design §5; owner
	// decision 2026-07-09, option (б)): may an IMMATURE (λ ticking) molecule
	// propose/accept reactions itself?
	// FALSE (default = CURRENT behavior, the R10 refractoriness gate): a
	//   mid-intro molecule neither proposes nor accepts until λ matures; the
	//   λ maturity bit is staged into the reaction window.
	// TRUE: the maturity gate compiles out (immature molecules react) and
	//   the λ maturity staging goes with it.
	static constexpr bool IMMATURE_MOLECULES_REACT = false;

	// "no rule" sentinel of the GPU rule tables.
	static constexpr unsigned char RULE_NONE = 0xFF;

	// Propose-scan halo: every molecule within one chunk of the domain area
	// is evaluated redundantly by each affected domain (6.3). The reaction
	// radius is validated <= one chunk, so a 1-chunk halo sees every pair.
	static_assert(REACTION_CONTACT_RADIUS <= domains::WIDTH_F / 6.0f,
		"contact radius must stay within the one-chunk scan guarantee");
}
