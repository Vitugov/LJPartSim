#pragma once

#include <cuda_runtime.h>
#include <cmath>
#include <vector>
#include "core/configs/fields_config.h"
#include "core/configs/domains_config.h"

// ============================================================================
// Host builders of the precomputed Green-function kernel tables (G2/G9): the
// grid tier's convolution weight per cell offset Δ = target − source, per
// unit source (mass or charge), per unit runtime scalar (G / q_target).
// Force law + softening/switching + the outer taper are baked analytically;
// table(0,0) = 0 (no self-cell interaction). Built at init for the chosen
// resolution (G3), uploaded once; the G slider never triggers a rebuild —
// the grid is source-linear and the scalar multiplies at apply time.
// ============================================================================

namespace particle_craft::physics_engine::fields
{
	// Smooth outer taper T(r): 1 below taper_start, smoothstep down to 0 at
	// cutoff. Kills the cell-entry force jump as the sliding 3x3 window
	// admits/drops far source cells (§3.4).
	inline double table_outer_taper(double r, double cutoff)
	{
		const double t0 = cutoff * core::config::fields::TAPER_START_FRACTION;
		if (r <= t0) return 1.0;
		if (r >= cutoff) return 0.0;
		const double t = (r - t0) / (cutoff - t0);
		return 1.0 - t * t * (3.0 - 2.0 * t);
	}

	// Gravity table: E(Δ) = −Δ / (|Δ|² + ε²)^((p+1)/2) · T(|Δ|).
	// Attractive: the field at the target points toward the source. Per unit
	// source mass, per unit G; the target's own mass cancels (accel field).
	// Both laws (p = 1 "true 2D", p = 2 "3D-like") live permanently (G8).
	inline std::vector<float2> build_gravity_kernel_table(
		int cells_per_domain, int law_p, float eps_soft)
	{
		const int k = cells_per_domain;
		const int span = 2 * k + 1;
		const double cell = static_cast<double>(core::config::domains::WIDTH) / k;
		const double cutoff = core::config::fields::GRID_CUT_RADIUS;
		const double eps_sq = static_cast<double>(eps_soft) * eps_soft;

		std::vector<float2> table(static_cast<size_t>(span) * span, make_float2(0.0f, 0.0f));
		for (int dy = -k; dy <= k; ++dy) {
			for (int dx = -k; dx <= k; ++dx) {
				if (dx == 0 && dy == 0) continue;   // no self-cell interaction
				const double rx = dx * cell;
				const double ry = dy * cell;
				const double r_sq = rx * rx + ry * ry;
				const double r = std::sqrt(r_sq);
				if (r >= cutoff) continue;          // ring clip at one domain
				const double soft = r_sq + eps_sq;
				// (p+1)/2 exponent: p=1 -> soft^1, p=2 -> soft^1.5
				const double denom = (law_p == 1) ? soft : soft * std::sqrt(soft);
				const double scale = table_outer_taper(r, cutoff) / denom;
				table[static_cast<size_t>(dy + k) * span + (dx + k)] =
					make_float2(static_cast<float>(-rx * scale),
					            static_cast<float>(-ry * scale));
			}
		}
		return table;
	}

	// Coulomb pair/grid complementary switch S(r): 1 below r_switch,
	// smoothstep down to 0 at r_pair (§3.4). The pair kernel multiplies by
	// S(r); the grid table bakes (1 − S(r)) — the total is continuous by
	// construction.
	inline double coulomb_pair_switch(double r, double r_pair)
	{
		const double r0 = r_pair * core::config::fields::COULOMB_SWITCH_START_FRACTION;
		if (r <= r0) return 1.0;
		if (r >= r_pair) return 0.0;
		const double t = (r - r0) / (r_pair - r0);
		return 1.0 - t * t * (3.0 - 2.0 * t);
	}

	// ========================================================================
	// v1.5 energymeter — φ (potential) twins of the force tables. The anti-
	// double-count rule holds by CONSTRUCTION: every φ builder integrates the
	// SAME split functions (table_outer_taper / coulomb_pair_switch) and the
	// same softening/cap constants the force builders bake, so U' == −F along
	// each seam. The force builders above are NOT refactored to share code —
	// their float expressions are bit-frozen (determinism goldens); the host
	// unit test (SimTests energymeter, phi section) proves the restated law
	// matches the force tables numerically instead.
	// ========================================================================

	// Composite-Simpson radial integral (host, double). Step ~5e-3 units on a
	// smooth integrand -> error far below the float cast of the table entries.
	template<typename F>
	inline double integrate_radial(F f, double a, double b)
	{
		if (b <= a) return 0.0;
		int n = static_cast<int>((b - a) / 0.005) + 1;
		if (n < 512) n = 512;
		n += n & 1;   // Simpson needs an even interval count
		const double h = (b - a) / n;
		double sum = f(a) + f(b);
		for (int i = 1; i < n; ++i) {
			sum += f(a + i * h) * ((i & 1) ? 4.0 : 2.0);
		}
		return sum * h / 3.0;
	}

	// Softened gravity force magnitude per unit G·m_src·m_tgt (no window):
	// f(r) = r / (r² + ε²)^((p+1)/2) — the exact law build_gravity_kernel_table
	// bakes (its entry magnitude is f·T).
	inline double gravity_force_soft(double r, int law_p, double eps_soft)
	{
		const double soft = r * r + static_cast<double>(eps_soft) * eps_soft;
		const double denom = (law_p == 1) ? soft : soft * std::sqrt(soft);
		return r / denom;
	}

	// Grid-tier gravity potential per unit G·m_src·m_tgt:
	// φ(r) = −∫_r^cutoff f(s)·T(s) ds  (≤ 0; φ(cutoff) = 0 — the force is zero
	// beyond the ring clip, so the primitive is continuous there).
	inline double gravity_phi_at(double r, int law_p, float eps_soft)
	{
		const double cutoff = core::config::fields::GRID_CUT_RADIUS;
		if (r >= cutoff) return 0.0;
		return -integrate_radial([&](double s) {
			return gravity_force_soft(s, law_p, eps_soft)
				* table_outer_taper(s, cutoff);
		}, r, cutoff);
	}

	// Scalar φ table indexed by cell offset Δ, (2K+1)² row-major — the twin of
	// build_gravity_kernel_table (self-cell = 0, ring clip at one domain).
	// U-contribution of a molecule: ½·G·m·bilinear(φ-grid), where the φ-grid is
	// the scalar convolution of the same ρ splats with this table.
	inline std::vector<float> build_gravity_phi_table(
		int cells_per_domain, int law_p, float eps_soft)
	{
		const int k = cells_per_domain;
		const int span = 2 * k + 1;
		const double cell = static_cast<double>(core::config::domains::WIDTH) / k;

		std::vector<float> table(static_cast<size_t>(span) * span, 0.0f);
		for (int dy = -k; dy <= k; ++dy) {
			for (int dx = -k; dx <= k; ++dx) {
				if (dx == 0 && dy == 0) continue;   // no self-cell interaction
				const double r = std::sqrt(
					static_cast<double>(dx) * dx + static_cast<double>(dy) * dy) * cell;
				table[static_cast<size_t>(dy + k) * span + (dx + k)] =
					static_cast<float>(gravity_phi_at(r, law_p, eps_soft));
			}
		}
		return table;
	}

	// Grid-share Coulomb force magnitude per unit q_i·q_j (PREF baked, like the
	// force table): f_c(r) = PREF · (1 − S(r)) · T(r) / max(r, cap)².
	inline double coulomb_grid_force(double r, float r_pair)
	{
		const double cutoff = core::config::fields::GRID_CUT_RADIUS;
		const double cap = core::config::fields::MIN_COULOMB_DISTANCE;
		const double r_eff = (r < cap) ? cap : r;
		return core::config::fields::COULOMB_PREFACTOR
			* (1.0 - coulomb_pair_switch(r, r_pair))
			* table_outer_taper(r, cutoff) / (r_eff * r_eff);
	}

	// Grid-tier Coulomb potential per unit q_i·q_j:
	// φ_c(r) = +∫_r^cutoff f_c(s) ds (≥ 0 — repulsive for like signs; the sign
	// of a contribution emerges from the signed charges). NOTE the plateau:
	// below r_switch the grid share is zero (the pair tier owns the force), but
	// φ_c stays at the CONSTANT φ_c(r_switch) — a close pair still carries the
	// full accumulated grid-share energy.
	inline double coulomb_phi_at(double r, float r_pair)
	{
		const double cutoff = core::config::fields::GRID_CUT_RADIUS;
		if (r >= cutoff) return 0.0;
		return integrate_radial([&](double s) {
			return coulomb_grid_force(s, r_pair);
		}, r, cutoff);
	}

	// Scalar φ_c table — the twin of build_coulomb_kernel_table. Unlike the
	// force table, inner cells are NOT skipped (the plateau above); only the
	// self-cell stays 0 (in-cell pairs are excluded, consistent with the force
	// path — the pair tier owns the near zone).
	inline std::vector<float> build_coulomb_phi_table(
		int cells_per_domain, float r_pair)
	{
		const int k = cells_per_domain;
		const int span = 2 * k + 1;
		const double cell = static_cast<double>(core::config::domains::WIDTH) / k;

		std::vector<float> table(static_cast<size_t>(span) * span, 0.0f);
		for (int dy = -k; dy <= k; ++dy) {
			for (int dx = -k; dx <= k; ++dx) {
				if (dx == 0 && dy == 0) continue;
				const double r = std::sqrt(
					static_cast<double>(dx) * dx + static_cast<double>(dy) * dy) * cell;
				table[static_cast<size_t>(dy + k) * span + (dx + k)] =
					static_cast<float>(coulomb_phi_at(r, r_pair));
			}
		}
		return table;
	}

	// Far-tier (quarter-COM) gravity potential per unit G·M_quarter·m:
	// φ_far(r) = −∫_r^R_ref f(s)·(1 − T(s)) ds. The window complement is zero
	// below TAPER_START·cutoff -> φ_far is a CONSTANT plateau there. R_ref is a
	// FINITE explicit reference (the active-rect diagonal): the p=1 log
	// potential diverges at infinity, and a constant offset is irrelevant to
	// the drift gate — but no real pair may exceed R_ref, so the frozen tail
	// books no force-vs-U mismatch.
	inline double gravity_phi_far_at(double r, int law_p, float eps_soft, double r_ref)
	{
		const double cutoff = core::config::fields::GRID_CUT_RADIUS;
		if (r >= r_ref) return 0.0;
		// Integrand is zero below the taper start — clip the lower bound.
		const double t0 = cutoff * core::config::fields::TAPER_START_FRACTION;
		const double lo = (r > t0) ? r : t0;
		return -integrate_radial([&](double s) {
			return gravity_force_soft(s, law_p, eps_soft)
				* (1.0 - table_outer_taper(s, cutoff));
		}, lo, r_ref);
	}

	// Uniform radial profile of φ_far over [0, r_ref] (device eval = linear
	// interp by r·inv_step). Cumulative build: sample-to-sample Simpson pieces
	// summed from the outer reference inward — one pass, no O(N·M) blowup.
	inline std::vector<float> build_gravity_phi_far_profile(
		int law_p, float eps_soft, double r_ref, int samples)
	{
		std::vector<float> profile(samples, 0.0f);
		const double step = r_ref / (samples - 1);
		double acc = 0.0;   // φ_far(r_i), built from r_ref (0) inward
		for (int i = samples - 2; i >= 0; --i) {
			const double a = i * step;
			const double b = a + step;
			acc -= integrate_radial([&](double s) {
				return gravity_force_soft(s, law_p, eps_soft)
					* (1.0 - table_outer_taper(s, core::config::fields::GRID_CUT_RADIUS));
			}, a, b);
			profile[i] = static_cast<float>(acc);
		}
		return profile;
	}

	// Coulomb table: E(Δ) = PREF · Δ / max(|Δ|, cap)³ · (1 − S(|Δ|)) · T(|Δ|).
	// Per unit source charge; the target's charge multiplies at sampling
	// (force = q_target · E, sign emerges from the signed splat). Repulsive
	// for like signs: the field points away from a positive source.
	inline std::vector<float2> build_coulomb_kernel_table(
		int cells_per_domain, float r_pair)
	{
		const int k = cells_per_domain;
		const int span = 2 * k + 1;
		const double cell = static_cast<double>(core::config::domains::WIDTH) / k;
		const double cutoff = core::config::fields::GRID_CUT_RADIUS;
		const double cap = core::config::fields::MIN_COULOMB_DISTANCE;

		std::vector<float2> table(static_cast<size_t>(span) * span, make_float2(0.0f, 0.0f));
		for (int dy = -k; dy <= k; ++dy) {
			for (int dx = -k; dx <= k; ++dx) {
				if (dx == 0 && dy == 0) continue;
				const double rx = dx * cell;
				const double ry = dy * cell;
				const double r = std::sqrt(rx * rx + ry * ry);
				if (r >= cutoff) continue;
				const double r_eff = (r < cap) ? cap : r;
				const double grid_share = 1.0 - coulomb_pair_switch(r, r_pair);
				if (grid_share <= 0.0) continue;
				const double scale = core::config::fields::COULOMB_PREFACTOR
					* grid_share * table_outer_taper(r, cutoff)
					/ (r_eff * r_eff * r_eff);
				table[static_cast<size_t>(dy + k) * span + (dx + k)] =
					make_float2(static_cast<float>(rx * scale),
					            static_cast<float>(ry * scale));
			}
		}
		return table;
	}
}
