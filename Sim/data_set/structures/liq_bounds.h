#pragma once

namespace particle_craft::data_set
{
	// liq(E_buf) window boundaries per molecule type (catalog v3 §2.3/§4):
	// the ABSOLUTE author melt window, E_bound = T_bound * c(type), converted
	// to the raw e_int quantum scale at build time so the bake kernel is two
	// FLOPs.
	//
	//   phase = clamp((e_int_raw - e_low_raw) * liq_scale, 0, LIQ_FULL)
	//
	// liq_scale = LIQ_FULL / (e_high_raw - e_low_raw). bondable == false types
	// carry the SATURATING encoding {-1, LIQ_FULL} (П1 2026-07-20): the same
	// arithmetic yields LIQ_FULL for every e_int >= 0 — liq ≡ 1 constant, no
	// flag check in the hot path. Degenerate spans no longer exist (the §3
	// validators reject them at load). Lives in CatalogTables (global id).
	struct LiqBounds {
		float e_low_raw;   // E_low in e_int quanta (2^-7 energy units)
		float liq_scale;   // LIQ_FULL / span_raw (or the saturating LIQ_FULL)
	};
}
