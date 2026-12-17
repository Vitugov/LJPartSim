#pragma once

namespace particle_craft::physics_engine
{
	// ========================================================================
	// UpdateActivity (4A step 6, TZ §2.5) — the "is there work" dimension of
	// every gated system, one plain POD passed BY VALUE into
	// WorldSimulationManager::stage_update (never a shared structure —
	// TZ §7.5: a torn gate across a multi-kernel system is excluded by
	// construction when the whole update consumes one copy).
	//
	// Fields are dumb disjunctions of controller host state; the DRIVE is the
	// single writer and recomputes them ONLY at event points (the end of every
	// inbox drain — all mutators arrive through the drain or the rebuild hook
	// inside the same owner iteration). Systems absent at init simply never
	// have their entries materialized — their fields stay false and unread.
	//
	// NOT here (by design):
	//  - fields/energy: presence => works every update (type-1 systems);
	//  - λ-tick: rides the existing lambda_state::ramp_possible latch;
	//  - mech "registry non-empty": a WSM-INTERNAL latch (§2.5 v3.1 — the
	//    Settle leg must run on pause, and begin_update takes no activity);
	//  - debug knobs: read from debug_flags at the launch site.
	// ========================================================================
	struct UpdateActivity {
		bool thermostat[2] = { false, false };   // measure window per layer
		bool hand[2]       = { false, false };   // hand on AND anchor alive
		bool reactions     = false;              // catalog non-empty
		bool tunnels       = false;              // resident tunnel cells > 0
		bool energymeter[2] = { false, false };  // this update measures layer L
		bool spark         = false;              // >= 1 live body with a spark on
		                                         // (one bit: the kernel exits per
		                                         // domain, not per layer)
		// Feed / sink zones (docs/feed_sink_zones_plan.md): this update
		// evaluates >= 1 feed / sink zone of layer L (enabled, covering the
		// active set, period due). Sampled per update — the clock moves.
		bool zones_feed[2] = { false, false };
		bool zones_sink[2] = { false, false };
	};
}
