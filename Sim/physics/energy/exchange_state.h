#pragma once

// ============================================================================
// X1/X2 exchange tick input (E2, energy design §5.1) — the plain state POD
// of the ISOLATED exchange system (tools_state.h pattern). Assembled owner-
// side from the validated EnergySettings once per update, SHARED by both
// layers (global knobs, per-layer workspaces). nullptr = buffers off: the
// exchange launches nothing and e_int is never read.
//
// The exchange shares exactly ONE thing with the chemistry: the K1 note
// substrate (read-only, like the BasePairLists). It carries no reaction
// tables and no reaction code; the caps are constexpr (energy_config.h).
// ============================================================================

namespace particle_craft::physics_engine::energy
{
	struct ExchangeTickInput {
		// (catalog v3: c is per-molecule — the kernel reads the fp16 lookup;
		// the former global heat_capacity knob is gone.)
		float beta = 0.0f;            // per-event relaxation rate, (0, 1]
		int sync_frame = 1;           // production ON (debug_flags): X1
		                              // computes v_n in the synchronized
		                              // velocity frame; 0 = A/B measurement
		int narrow_placement = 0;     // PROTOTYPE (remedy 1): run X1/X2 inside
		                              // narrow iteration 0 (exact a(x_t))
		                              // instead of the update head
		// (The 1а cadence-dither and 1в soft-quantum experiment fields died
		// 2026-08-05: on the fixed EPS_WALL the β ladder is flat at zero with
		// and without them — drift_hunt_handoff_4 §0.6.)
	};
}
