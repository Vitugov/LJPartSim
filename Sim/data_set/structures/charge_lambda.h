#pragma once

#include <cuda_fp16.h>
#include "data_set/structures/base_types_declaration.h"

namespace particle_craft::data_set
{
	// The Coulomb per-site pair payload — the LjTypeLambda twin: the fp16
	// charge + the owning molecule's intro-ramp λ (the SAME lambda_t primitive
	// and the SAME pair rule as LJ: min(λᵢ, λⱼ) multiplies the pair force —
	// a spawned/product molecule is introduced softly into BOTH potentials).
	// One reserved byte rounds the container to a single 32-bit word: one
	// shared/global load per site in the interaction kernel.
	struct alignas(4) ChargeLambda {
		__half   charge;     // fp16 charge (|q| <= CHARGE_LIMIT)
		lambda_t lambda;     // intro-ramp λ of the owning molecule
		uint8_t  reserved;   // padding to 4 B (explicit, free for future use)
	};
	static_assert(sizeof(ChargeLambda) == 4,
		"ChargeLambda must pack into one 32-bit word");
}
