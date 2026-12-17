#pragma once

#include <string>
#include <vector>

namespace particle_craft::substances {

// One parsed reaction rule (F13 §3.1). Substance NAMES from the document are
// resolved to molecule type ids against the substances catalog during
// validation — the GPU tables consume ids only.
struct ReactionDef {
	std::string name;              // logs/UI only
	bool is_fusion = true;         // fusion A+B -> products; else fission C -> products

	int reactant_a = -1;           // fusion: A, B (A == B allowed, R2)
	int reactant_b = -1;
	int reactant_c = -1;           // fission: C
	std::vector<int> products;     // fusion: 1..2, fission: exactly 2 (R2)

	// Fusion trigger (R3): COM proximity + rel KE gate + probability draw.
	float reaction_radius = 0.0f;      // (0, chunk 12.5]
	float activation_energy = 0.0f;    // >= 0; 0 = barrierless
	float probability = 1.0f;          // (0, 1]
	// Fission triggers (R5): impact (a) + stochastic (b).
	float dissociation_energy = 0.0f;  // > 0 (impact channel)
	float rate_per_step = 0.0f;        // [0, 1]; 0 = channel off
	// Energy ledger (R6/R7): fusion ΔE any sign (endo rides the inelastic
	// sink: gate rel KE >= max(Ea, −ΔE)); fission ΔE >= 0 in v1.
	float delta_e = 0.0f;
};

}
