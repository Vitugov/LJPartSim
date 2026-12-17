#pragma once

#include <atomic>
#include "core/configs/energy_config.h"

namespace particle_craft::physics_engine::debug_flags
{
	// DEBUG-ONLY host launch gate (F11 §5.3): the gravity-only measurement
	// mode skips the LJInteraction launch so ΔP/ΔL of the field module can be
	// measured in isolation. Default TRUE — the production path is untouched
	// (one relaxed atomic load per narrow iteration, host-side only).
	// Set via SimAPI_DebugSetLJInteraction; tests flip it while Paused.
	inline std::atomic<bool> lj_interaction_enabled{ true };

	// E4/E5 thermal-fission calibration overrides (energy design §8): the
	// fissioncal search sweeps candidates WITHOUT re-initialization. Defaults
	// = the fitted production constants (energy_config.h); the values ride
	// ReactionsTickInput each update (host-side relaxed loads only). NOT
	// persisted — channel constants, not scene state. Set via
	// SimAPI_DebugSetThermalFission.
	inline std::atomic<float> thermal_fission_threshold_scale{
		core::config::energy::THERMAL_FISSION_THRESHOLD_SCALE };
	inline std::atomic<float> thermal_fission_prefactor{
		core::config::energy::THERMAL_FISSION_PREFACTOR };

	// Synchronized frame of the X1/X2 exchange — PRODUCTION ON (owner
	// acceptance 2026-07-13; prototyped 2026-07-13 per the speed/scale
	// doctrine): kick-drift velocities live at t-1/2 while the exchange
	// reads positions at t — the mixed-time impulse correlates with the
	// contact force through the sign rule and pumps numerical heat
	// (measured x33 KE/hour at beta = 0.5; the sync frame kills it x118-129,
	// `SimTests.exe betascan`). ON = X1 computes the radial velocity in the
	// integer-time frame (analytic half-kick from the surviving D2
	// accumulators). This is an integrator-correctness fix, NOT scene
	// semantics — no EnergySettings field, no persistence; the flag exists
	// ONLY so betascan/A-B measurements can flip the pump back on. Set via
	// SimAPI_DebugSetExchangeSyncFrame; rides ExchangeTickInput per update.
	inline std::atomic<bool> exchange_sync_frame{ true };

	// Narrow-placement MEASUREMENT KNOB for X1/X2 (remedy-1 hypothesis check,
	// 2026-07-13): run the exchange INSIDE narrow iteration 0 (exact a(x_t)
	// for the sync correction) instead of the update head. MEASURED VERDICT
	// (`betascan 4000 narrow`): the residual is IDENTICAL at both placements
	// to three digits (+4.3/+8.7/+19% per hour at beta .25/.5/1) — the
	// stale-accumulator hypothesis is REFUTED; the residual is inherent to
	// the impulsive event itself (near-linear in beta — the sign-rule
	// saturation is implicated). Stays OFF in production: no benefit, and
	// the head placement keeps the K2 ordering contract intact. The knob
	// remains as a measurement instrument; single-layer completion only.
	// Set via SimAPI_DebugSetExchangeNarrowPlacement.
	inline std::atomic<bool> exchange_narrow_placement{ false };


}
