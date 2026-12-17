#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/reactions_config.h"
#include "core/configs/molecules_config.h"

// ============================================================================
// Reaction rules — plain state PODs shared between the host side
// (ReactionsController) and the collision-pass kernels (tools_state.h
// pattern). Consumed by the post-pairlist-build decision (collision_decide.cuh) and
// the tail executor (collision_tail_execute.cuh); the tick is assembled once
// per update and shared by both layers.
// ============================================================================

namespace particle_craft::physics_engine::reactions
{
	// One GPU rule (host-compiled from the catalog, §4).
	struct ReactionRuleGpu {
		float radius_sq = 0.0f;            // fusion trigger radius²
		float activation_energy = 0.0f;    // rel-KE gate (fusion)
		float probability = 1.0f;          // per contact-step (fusion)
		float delta_e = 0.0f;              // signed for fusion; >= 0 for fission
		float dissociation_energy = 0.0f;  // impact channel (fission)
		float rate_per_step = 0.0f;        // stochastic channel (fission)
		// radius_sq quantized ONCE at catalog load with the collision-pass
		// floor scheme (collision_format.cuh) — the decision kernel compares
		// integers, bit-agreed across domains by construction (plan §4a).
		uint16_t radius_q16 = 0;
		uint8_t product_a = 0;             // product type ids
		uint8_t product_b = 0;
		uint8_t product_count = 0;         // fusion 1..2; fission 2
		// Inheritance canon (part B): the FIRST-PER-RULE reagent's side
		// inherits (mutates in place into product_a). Fusion: the rule's `a`
		// reagent type; fission: the parent (trivially the inheritor).
		// Same-type fusion pairs tie-break via first_is_placer.
		uint8_t reagent_a = 0;
	};

	// (The staged-window encodings — WINDOW_LIMIT / PROPOSAL_NONE / RWF_* —
	// died with the propose machinery, collision plan step 2. The collision
	// note/verdict formats live in collisions/collision_format.cuh.)

	// Everything one update's collision launches need (assembled owner-side).
	struct ReactionsTickInput {
		bool active = false;
		uint32_t update_index = 0;          // determinism seed component
		uint32_t world_seed = 0x9E3779B9u;  // fixed per instance (F13-R9)
		int types = 0;                            // the catalog's molecule type count (table stride)
		const uint8_t* fusion_matrix = nullptr;   // [types × types] -> rule idx / RULE_NONE
		const uint8_t* fission_table = nullptr;   // [types] -> rule idx / RULE_NONE
		const uint8_t* participates = nullptr;    // [types] 0/1 (pre-neighbor-work skip)
		const ReactionRuleGpu* rules = nullptr;   // [rule count]
		const float* mass_table = nullptr;        // [types]
		const float* moi_table = nullptr;         // [types] (0 = rotation disabled)
		// Event counters (plan step 3): [0] = committed, [1] = dropped
		// (capacity losses). CUMULATIVE since init, int atomicAdd from the
		// tail executor (order-free sums — determinism-safe); read back via
		// SimAPI_DebugGetCollisionCounters. The dropped counter is the
		// tripwire aggregate over the per-event REACTION_DROP_CAPACITY log
		// markers.
		uint32_t* event_counters = nullptr;
		// E1 energy buffers (energy design §4.1): OFF = the legacy R7 path,
		// bit-exact, e_int never read; ON = the tail executor replaces the
		// R7 kicks with the ledger deposit (pool split by the PRODUCTS'
		// per-molecule c — catalog v3, weights 1 : c_1 : c_2; the executor
		// reads the fp16 lookup directly).
		bool energy_enabled = false;
		// E4 thermal fission channel (design §8, energy ON only): p_fire =
		// prefactor · exp(−threshold_scale · E_diss / E_int), guarded by
		// E_int >= E_diss. Defaults from energy_config; the fissioncal
		// calibration overrides ride debug_flags.
		float thermal_threshold_scale = 1.0f;
		float thermal_prefactor = 1.0f;
		// (The M5 protected list is GONE — mech twins are excluded via bit A
		// of the type word; the module carries ZERO mech references, tracked
		// design §5. Per-domain scratch: collision notes/verdicts are fixed
		// LJWorkspace fields, the tail scratch time-shares the BasePairList slot.)
	};
}
