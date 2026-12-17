#pragma once

// ============================================================================
// ICE stapler geometry (Э1.2) — host-only arithmetic for the "pin in a closed
// pocket" fitting, the ONE joint primitive of the engine
// (docs/ice_engine_worklog.md §0).
//
// The part material is a single-site bondable substance packed on a TRIANGULAR
// (hex) lattice with step a = 2^(1/6)*sigma_m — the pair equilibrium. A pocket
// is that lattice with a few nodes carved out; a PIN is a ring molecule whose
// sites sit inside the pocket. Cold bodies interact through WCA only (no
// attractive tail — owner 2026-07-28), so every number here comes from the
// WCA sum over (pin site) x (remaining lattice node) pairs:
//
//   * min_gap        — closest pair distance; below 2^(1/6)*sigma_pm the fit is
//                      an INTERFERENCE fit (the mechanism binds);
//   * rotation_barrier — max-min of U over a full turn of the pin. LARGE = a
//                      spline (torque transmits: anchor nail, crank shaft);
//                      SMALL = a bearing (free rotation: the two rod joints);
//   * radial_stiffness / breakaway_force — how hard the pin resists being
//                      pushed off centre, and the peak restoring force before
//                      the part can slip a whole lattice step.
//
// Symmetry note that drives the pin choice: the pocket wall inherits the
// lattice's 6-fold symmetry. A 6-site ring is COMMENSURATE with it (deep
// barrier = spline); a ring whose site count is coprime with 6 (5, 7, 11, 13)
// spreads its sites across the wall's corrugation and the barrier largely
// cancels = bearing. Same primitive, different tooth count.
//
// Units: distances in angstroms, energies in the catalog's epsilon units (K),
// forces in K/A. Combining rules mirror the engine exactly
// (lj_force_math.cuh:35): sigma_ij = (sigma_i + sigma_j)/2, eps_ij =
// sqrt(eps_i*eps_j).
// ============================================================================

#include <cmath>
#include <vector>

namespace engine_geom {

// 2^(1/6): the LJ pair equilibrium in units of sigma, and the WCA cutoff.
inline constexpr double R_EQ_FACTOR = 1.1224620483093730;

struct Vec2 { double x = 0.0, y = 0.0; };

// A single-site substance: what the catalog calls an atom.
struct Material {
	double sigma = 3.0;     // A
	double epsilon = 40.0;  // K
};

inline double pair_sigma(const Material& a, const Material& b) {
	return 0.5 * (a.sigma + b.sigma);
}
inline double pair_epsilon(const Material& a, const Material& b) {
	return std::sqrt(a.epsilon * b.epsilon);
}

// Lattice step for a material packed at its own pair equilibrium.
inline double lattice_step(const Material& m) { return R_EQ_FACTOR * m.sigma; }

// ---------------------------------------------------------------------------
// WCA: the LJ repulsive core shifted to zero at the equilibrium, cut there.
// ---------------------------------------------------------------------------

inline double wca_energy(double r, double sigma, double epsilon) {
	const double r_cut = R_EQ_FACTOR * sigma;
	if (r >= r_cut) return 0.0;
	const double sr6 = std::pow(sigma / r, 6.0);
	return 4.0 * epsilon * (sr6 * sr6 - sr6) + epsilon;
}

// -dU/dr, positive = repulsive.
inline double wca_force(double r, double sigma, double epsilon) {
	const double r_cut = R_EQ_FACTOR * sigma;
	if (r >= r_cut) return 0.0;
	const double sr6 = std::pow(sigma / r, 6.0);
	return 24.0 * epsilon * (2.0 * sr6 * sr6 - sr6) / r;
}

// ---------------------------------------------------------------------------
// Triangular lattice with a carved pocket.
// ---------------------------------------------------------------------------

// Nodes of a triangular lattice of step `a`, within `rings` shells of the
// origin, EXCLUDING every node closer than `carve_radius` (the pocket).
// carve_radius = 1.05*a carves 7 nodes (centre + first shell); 1.8*a carves 13
// (centre + first two shells at a and sqrt(3)a).
inline std::vector<Vec2> lattice_with_pocket(double a, int rings, double carve_radius) {
	std::vector<Vec2> out;
	for (int j = -rings; j <= rings; ++j) {
		for (int i = -rings; i <= rings; ++i) {
			const double x = a * (i + 0.5 * j);
			const double y = a * (0.86602540378443865 * j);
			const double r = std::sqrt(x * x + y * y);
			if (r < carve_radius) continue;              // carved out: the pocket
			if (r > (rings + 0.5) * a) continue;         // keep the patch round
			out.push_back({ x, y });
		}
	}
	return out;
}

// How many nodes a given carve radius removes (pocket size, for reporting).
inline int pocket_node_count(double a, int rings, double carve_radius) {
	int n = 0;
	for (int j = -rings; j <= rings; ++j) {
		for (int i = -rings; i <= rings; ++i) {
			const double x = a * (i + 0.5 * j);
			const double y = a * (0.86602540378443865 * j);
			if (std::sqrt(x * x + y * y) < carve_radius) ++n;
		}
	}
	return n;
}

// ---------------------------------------------------------------------------
// Pin: a ring of `count` sites at radius `radius`, rotated by `phase`.
// ---------------------------------------------------------------------------

inline std::vector<Vec2> ring_sites(int count, double radius, double phase = 0.0) {
	std::vector<Vec2> out;
	out.reserve(static_cast<size_t>(count));
	for (int k = 0; k < count; ++k) {
		const double t = phase + 2.0 * 3.14159265358979324 * k / count;
		out.push_back({ radius * std::cos(t), radius * std::sin(t) });
	}
	return out;
}

// Neighbour spacing along the ring — the porosity check: sites farther apart
// than ~the pair equilibrium leave gaps a gas molecule can squeeze through.
inline double ring_site_spacing(int count, double radius) {
	return 2.0 * radius * std::sin(3.14159265358979324 / count);
}

// ---------------------------------------------------------------------------
// The fit: pin sites vs lattice nodes.
// ---------------------------------------------------------------------------

struct FitReport {
	double min_gap = 0.0;           // closest pin-site <-> node distance, A
	double contact_r_eq = 0.0;      // 2^(1/6)*sigma_pm — the zero-force distance
	double energy = 0.0;            // total WCA energy at this pose, K
	double rotation_barrier = 0.0;  // max-min over a full turn, K
	double radial_stiffness = 0.0;  // d2U/dx2 at centre, K/A^2
	// Restoring force at three characteristic off-centre displacements, K/A.
	// There is no "breakaway": WCA only stiffens as the pin is pushed in, so
	// the part cannot hop a lattice step — what eventually yields is the
	// LATTICE (bond rupture), which is a GPU stand question, not geometry.
	double resist_005a = 0.0, resist_010a = 0.0, resist_020a = 0.0;
};

// How a fit sits: exact equilibrium (sites land on lattice nodes), free
// clearance, or interference (the mechanism binds).
enum class FitClass { Seated, Clearance, Interference };

inline FitClass classify_fit(double min_gap, double contact_r_eq, double tol = 1e-6) {
	if (std::fabs(min_gap - contact_r_eq) <= tol * contact_r_eq) return FitClass::Seated;
	return (min_gap > contact_r_eq) ? FitClass::Clearance : FitClass::Interference;
}

inline const char* fit_class_name(FitClass c) {
	switch (c) {
		case FitClass::Seated:      return "seated";
		case FitClass::Clearance:   return "clearance";
		default:                    return "INTERFERENCE";
	}
}

inline double fit_energy(const std::vector<Vec2>& sites, const std::vector<Vec2>& nodes,
                         double sigma_pm, double eps_pm, Vec2 shift = {}) {
	double u = 0.0;
	for (const Vec2& s : sites) {
		const double sx = s.x + shift.x, sy = s.y + shift.y;
		for (const Vec2& n : nodes) {
			const double dx = n.x - sx, dy = n.y - sy;
			u += wca_energy(std::sqrt(dx * dx + dy * dy), sigma_pm, eps_pm);
		}
	}
	return u;
}

inline double fit_min_distance(const std::vector<Vec2>& sites, const std::vector<Vec2>& nodes,
                               Vec2 shift = {}) {
	double best = 1e30;
	for (const Vec2& s : sites) {
		const double sx = s.x + shift.x, sy = s.y + shift.y;
		for (const Vec2& n : nodes) {
			const double dx = n.x - sx, dy = n.y - sy;
			const double d = std::sqrt(dx * dx + dy * dy);
			if (d < best) best = d;
		}
	}
	return best;
}

// Full report for one candidate fit. `pocket_rings` bounds the lattice patch
// considered (3 is plenty: WCA dies at 1.122*sigma).
inline FitReport evaluate_fit(const Material& part, const Material& pin_mat,
                              int site_count, double pin_radius, double carve_radius,
                              int rings = 3) {
	const double a = lattice_step(part);
	const double sigma_pm = pair_sigma(part, pin_mat);
	const double eps_pm = pair_epsilon(part, pin_mat);
	const std::vector<Vec2> nodes = lattice_with_pocket(a, rings, carve_radius);

	FitReport r;
	r.contact_r_eq = R_EQ_FACTOR * sigma_pm;

	// Rotation scan: a full turn in 720 steps (the barrier is what a bearing
	// must NOT have and a spline must).
	double u_min = 1e30, u_max = -1e30;
	for (int k = 0; k < 720; ++k) {
		const double phase = 2.0 * 3.14159265358979324 * k / 720.0;
		const double u = fit_energy(ring_sites(site_count, pin_radius, phase),
		                            nodes, sigma_pm, eps_pm);
		if (u < u_min) u_min = u;
		if (u > u_max) u_max = u;
	}
	r.rotation_barrier = u_max - u_min;

	const std::vector<Vec2> sites = ring_sites(site_count, pin_radius, 0.0);
	r.min_gap = fit_min_distance(sites, nodes);
	r.energy = fit_energy(sites, nodes, sigma_pm, eps_pm);

	// Radial response: push the pin off centre along +x and watch the energy.
	const double h = 0.02 * a;
	const double u0 = fit_energy(sites, nodes, sigma_pm, eps_pm, { 0.0, 0.0 });
	const double up = fit_energy(sites, nodes, sigma_pm, eps_pm, { h, 0.0 });
	const double um = fit_energy(sites, nodes, sigma_pm, eps_pm, { -h, 0.0 });
	r.radial_stiffness = (up - 2.0 * u0 + um) / (h * h);

	// Restoring force at three characteristic displacements (magnitude, K/A).
	const double eps_d = 0.005 * a;
	auto resist = [&](double d) {
		const double u_p = fit_energy(sites, nodes, sigma_pm, eps_pm, { d + eps_d, 0.0 });
		const double u_m = fit_energy(sites, nodes, sigma_pm, eps_pm, { d - eps_d, 0.0 });
		return std::fabs((u_p - u_m) / (2.0 * eps_d));
	};
	r.resist_005a = resist(0.05 * a);
	r.resist_010a = resist(0.10 * a);
	r.resist_020a = resist(0.20 * a);
	return r;
}

// Largest ring radius that still clears the pocket wall for this pin material:
// bisection on min_gap(R) - 2^(1/6)*sigma_pm. Returns 0 if even a point pin
// interferes (a pocket smaller than the pin material's contact distance).
inline double max_pin_radius(const Material& part, const Material& pin_mat,
                             int site_count, double carve_radius, int rings = 3) {
	const double a = lattice_step(part);
	const double sigma_pm = pair_sigma(part, pin_mat);
	const double target = R_EQ_FACTOR * sigma_pm;
	const std::vector<Vec2> nodes = lattice_with_pocket(a, rings, carve_radius);

	auto clearance_at = [&](double R) {
		// Worst case over the turn — a radius is only usable if EVERY phase clears.
		double worst = 1e30;
		for (int k = 0; k < 60; ++k) {
			const double phase = 2.0 * 3.14159265358979324 * k / (60.0 * site_count);
			const double d = fit_min_distance(ring_sites(site_count, R, phase), nodes);
			if (d < worst) worst = d;
		}
		return worst - target;
	};

	if (clearance_at(0.0) < 0.0) return 0.0;
	double lo = 0.0, hi = 3.0 * a;
	if (clearance_at(hi) >= 0.0) return hi;
	for (int it = 0; it < 60; ++it) {
		const double mid = 0.5 * (lo + hi);
		if (clearance_at(mid) >= 0.0) lo = mid; else hi = mid;
	}
	return lo;
}

// Largest pin sigma that still clears the pocket wall (no interference):
// min_gap >= 2^(1/6) * (sigma_part + sigma_pin)/2  =>  sigma_pin <= ...
inline double max_clearing_pin_sigma(double min_gap_at_sigma, double sigma_part) {
	return 2.0 * min_gap_at_sigma / R_EQ_FACTOR - sigma_part;
}

}
