#pragma once

// Gear stand — MEASURE: the census over engine dumps, the graph/shape/tooth
// telemetry helpers, the SVG writer and the shared pair-ramp runner.
// Internal to the stand: included ONLY by gears_test.cu, AFTER
// gears_wheels.cuh (needs the catalog types and type_sigma).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <map>
#include <string>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "core/configs/simulation_core_config.h"
#include "harness.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"

namespace {

// ---- shared stand helpers (Р3) ---------------------------------------------

// Timestamped artifact prefix (frames survive across runs — the engine
// stand's rule): "test_out/<name>_YYYYMMDD_HHMMSS".
std::string snap_prefix(const char* name)
{
	char stamp[64];
	const std::time_t now = std::time(nullptr);
	const std::string fmt = std::string(name) + "_%Y%m%d_%H%M%S";
	std::strftime(stamp, sizeof(stamp), fmt.c_str(), std::localtime(&now));
	return harness::out_path(stamp);
}

// ---- census ----------------------------------------------------------------

struct TagInfo { double x = 0.0, y = 0.0; int type = -1; };
struct RotorInfo { double x = 0.0, y = 0.0, omega = 0.0, theta = 0.0; };

struct Census {
	int mols[15] = {};
	long long halves = 0;
	std::map<uint32_t, TagInfo> by_tag;   // bond_tag -> world position + type
	std::vector<RotorInfo> rotors;        // every G_ROTOR payload found
	double e_buf = 0.0;     // Σ E_buf over all molecules, K (e_int quantum 2^-7)
	int e_buf_n = 0;        // molecules with a nonzero buffer
	double kin = 0.0;       // Σ ½ m v² (m = 48 per site), K
	bool ok = false;
};

Census census()
{
	const std::string mp = harness::out_path("gears.lmol");
	const std::string bp = harness::out_path("gears.lbnd");
	Census c;
	cudaDeviceSynchronize();
	LmolDump d;
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return c;
	LbndDump bd;
	if (!SimAPI_DebugDumpBonds(bp.c_str(), 0) || !load_lbnd_dump(bp.c_str(), bd)) return c;

	for (size_t di = 0; di < d.domains.size(); ++di) {
		const auto& dom = d.domains[di];
		const LbndDomain* db = (di < bd.domains.size()
			&& bd.domains[di].mol_count == dom.pos.size()) ? &bd.domains[di] : nullptr;
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			const int t = dom.type[i] & 0x7FFF;
			if (t >= 0 && t < 15) ++c.mols[t];
			const double wx = dom.offset.x * 75.0 + dom.pos[i].x;
			const double wy = dom.offset.y * 75.0 + dom.pos[i].y;
			if (dom.e_int[i] != 0) { c.e_buf += dom.e_int[i] / 128.0; ++c.e_buf_n; }
			const int sites = (t == G_ROTOR || t == G_ROTOR_D || t == G_ROTOR_W) ? 13
				: (t == G_ROTOR6) ? 7 : (t == G_ROTOR3) ? 4 : 1;
			c.kin += 0.5 * 48.0 * sites
				* (static_cast<double>(dom.vel[i].x) * dom.vel[i].x
				 + static_cast<double>(dom.vel[i].y) * dom.vel[i].y);
			if (t == G_ROTOR || t == G_ROTOR6 || t == G_ROTOR3 || t == G_ROTOR_D
				|| t == G_ROTOR_W) {
				c.rotors.push_back({ wx, wy,
					f32_bits_to_float(dom.angvel_raw[i]),
					static_cast<double>(dom.orient_raw[i])
						* (6.283185307179586 / 4294967296.0) });
			}
			if (db != nullptr) {
				const LbndPair span = db->mol_to_sites[i];
				for (int r = 0; r < span.b; ++r) c.halves += db->partner_count[span.a + r];
				if (db->bond_tag[i] != 0) c.by_tag[db->bond_tag[i]] = { wx, wy, t };
			}
		}
	}
	c.ok = true;
	return c;
}

// The census-vs-design graph gate, one line per section.
bool verify_graph(const Census& c, long long designed, const char* msg)
{
	return harness::check(c.halves == 2LL * designed, msg);
}

// Free-body shape residual (hex7/hex19): deformation between two censuses
// with BOTH the COM shift and the mean (Kabsch) rotation removed — a free-
// floating wheel picks up a slow drift+spin from the float-level birth
// impulse, and raw displacement would conflate that with real strain.
struct FreeShape {
	double residual = 0.0;    // worst node distance after the rigid fit, A
	double com_drift = 0.0;   // COM displacement, A
	double spin = 0.0;        // the removed rigid rotation, rad
};

FreeShape shape_residual_free(const Census& birth, const Census& later)
{
	FreeShape out;
	double bcx = 0.0, bcy = 0.0, lcx = 0.0, lcy = 0.0;
	int n = 0;
	for (const auto& kv : birth.by_tag) {
		auto it = later.by_tag.find(kv.first);
		if (it == later.by_tag.end()) continue;
		bcx += kv.second.x; bcy += kv.second.y;
		lcx += it->second.x; lcy += it->second.y;
		++n;
	}
	bcx /= n; bcy /= n; lcx /= n; lcy /= n;
	double sdot = 0.0, scross = 0.0;
	for (const auto& kv : birth.by_tag) {
		auto it = later.by_tag.find(kv.first);
		if (it == later.by_tag.end()) continue;
		const double bx = kv.second.x - bcx, by = kv.second.y - bcy;
		const double lx = it->second.x - lcx, ly = it->second.y - lcy;
		sdot += bx * lx + by * ly;
		scross += bx * ly - by * lx;
	}
	const double th = std::atan2(scross, sdot);
	const double c = std::cos(th), s = std::sin(th);
	double def = 0.0;
	for (const auto& kv : birth.by_tag) {
		auto it = later.by_tag.find(kv.first);
		if (it == later.by_tag.end()) continue;
		const double bx = kv.second.x - bcx, by = kv.second.y - bcy;
		const double dd = std::hypot(it->second.x - lcx - (bx * c - by * s),
		                             it->second.y - lcy - (bx * s + by * c));
		def = std::max(def, dd);
	}
	out.residual = def;
	out.com_drift = std::hypot(lcx - bcx, lcy - bcy);
	out.spin = th;
	return out;
}

// Tooth telemetry after a ramp (the sqpair judgment table / the hexpair tips
// summary): track the wheel's G_TOOTH tips (matched into `wheel_reqs`, birth
// radius >= tip_rmin), remove the vector-mean rigid rotation (wrap-safe at
// multi-rev totals), optionally print the per-tooth rows, then the radius/
// dphi summary line, the «all 12 tracked» check and the tooth-to-tooth pitch
// table (final vs design).
void tooth_telemetry(const Census& birth, const Census& fin,
                     const std::vector<SpawnMoleculeRequest>& wheel_reqs,
                     double cx, double cy, double tip_rmin, bool per_tooth,
                     const char* found_header, const char* summary_tag,
                     const char* check_msg)
{
	struct TR { double r0, p0; uint32_t tag; };
	std::vector<TR> reg;
	for (const auto& kv : birth.by_tag) {
		if (kv.second.type != G_TOOTH) continue;
		double best = 2.0;
		for (const auto& rq : wheel_reqs) {
			if (rq.moleculeTypeId != G_TOOTH) continue;
			const double d = std::hypot(kv.second.x - rq.worldX,
			                            kv.second.y - rq.worldY);
			if (d < best) best = d;
		}
		if (best >= 2.0) continue;     // the partner wheel's teeth are far away
		const double r0 = std::hypot(kv.second.x - cx, kv.second.y - cy);
		if (r0 < tip_rmin) continue;   // tips only (V molecules sit deeper)
		reg.push_back({ r0,
		                std::atan2(kv.second.y - cy, kv.second.x - cx),
		                kv.first });
	}
	std::sort(reg.begin(), reg.end(),
		[](const TR& x, const TR& y) { return x.p0 < y.p0; });
	double vx = 0.0, vy = 0.0;
	for (const auto& t : reg) {
		auto it = fin.by_tag.find(t.tag);
		if (it == fin.by_tag.end()) continue;
		const double d = std::atan2(it->second.y - cy, it->second.x - cx) - t.p0;
		vx += std::cos(d); vy += std::sin(d);
	}
	const double thm = std::atan2(vy, vx);
	if (found_header != nullptr) {
		std::printf(found_header, static_cast<int>(reg.size()), thm * 180.0 / PI);
	}
	double rmin = 1e9, rmax = 0.0, drms = 0.0, dworst = 0.0;
	int n = 0;
	std::vector<double> fin_ang, des_ang;
	for (const auto& t : reg) {
		auto it = fin.by_tag.find(t.tag);
		if (it == fin.by_tag.end()) continue;
		const double r1 = std::hypot(it->second.x - cx, it->second.y - cy);
		const double p1 = std::atan2(it->second.y - cy, it->second.x - cx);
		double dp = p1 - t.p0 - thm;
		while (dp > PI) dp -= 2.0 * PI;
		while (dp < -PI) dp += 2.0 * PI;
		if (per_tooth) {
			std::printf("   phi0 %+7.2f: r %6.3f -> %6.3f (%+6.3f A)  dphi %+6.3f deg\n",
				t.p0 * 180.0 / PI, t.r0, r1, r1 - t.r0, dp * 180.0 / PI);
		}
		rmin = std::min(rmin, r1); rmax = std::max(rmax, r1);
		drms += dp * dp; dworst = std::max(dworst, std::fabs(dp));
		fin_ang.push_back(p1); des_ang.push_back(t.p0);
		++n;
	}
	if (n > 0) {
		std::printf("  %s: radius %.3f..%.3f (%.3f A); dphi rms %.3f deg, worst %.3f deg\n",
			summary_tag, rmin, rmax, rmax - rmin,
			std::sqrt(drms / n) * 180.0 / PI, dworst * 180.0 / PI);
	}
	harness::check(n == 12, check_msg);
	// The TOOTH-TO-TOOTH pitch angles, final vs design (owner 2026-08-07).
	if (n == 12) {
		std::printf("  pitch (final / design / dev):");
		double prms = 0.0, pworst = 0.0;
		for (int i = 0; i < 12; ++i) {
			double fd = fin_ang[(i + 1) % 12] - fin_ang[i];
			double dd = des_ang[(i + 1) % 12] - des_ang[i];
			while (fd < 0.0) fd += 2.0 * PI;
			while (dd < 0.0) dd += 2.0 * PI;
			const double dev = fd - dd;
			if (i % 4 == 0) std::printf("\n   ");
			std::printf(" %6.2f/%6.2f/%+5.2f", fd * 180.0 / PI, dd * 180.0 / PI,
				dev * 180.0 / PI);
			prms += dev * dev; pworst = std::max(pworst, std::fabs(dev));
		}
		std::printf("\n  PITCH dev: rms %.3f deg, worst %.3f deg\n",
			std::sqrt(prms / 12.0) * 180.0 / PI, pworst * 180.0 / PI);
	}
}

// ---- SVG -------------------------------------------------------------------

// Draw the world as the owner's rehearsal picture: pale molecule discs, a
// solid centre dot, bond segments from the SIMULATION's own catalog (LBND
// partner tags -> positions), so the drawing shows what the engine actually
// holds, not what the generator intended.
struct OverlayCircle { double x, y, r; };   // dashed rehearsal marks (host geometry)

void write_gears_svg(const std::string& path, double view_cx, double view_cy, double half,
                     double scale = 6.0,
                     const std::vector<OverlayCircle>* overlay = nullptr)
{
	const std::string mp = harness::out_path("gears_svg.lmol");
	const std::string bp = harness::out_path("gears_svg.lbnd");
	cudaDeviceSynchronize();
	LmolDump d;
	if (!SimAPI_DebugDumpMolecules(mp.c_str(), 0) || !load_lmol_dump(mp.c_str(), d)) return;
	LbndDump bd;
	const bool have_bonds = SimAPI_DebugDumpBonds(bp.c_str(), 0) && load_lbnd_dump(bp.c_str(), bd);

	struct Node { double x, y; int type; uint32_t tag; double theta; };
	std::vector<Node> nodes;
	std::map<uint32_t, size_t> tag_to_node;
	for (size_t di = 0; di < d.domains.size(); ++di) {
		const auto& dom = d.domains[di];
		const LbndDomain* db = (have_bonds && di < bd.domains.size()
			&& bd.domains[di].mol_count == dom.pos.size()) ? &bd.domains[di] : nullptr;
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			Node n{ dom.offset.x * 75.0 + dom.pos[i].x,
			        dom.offset.y * 75.0 + dom.pos[i].y,
			        dom.type[i] & 0x7FFF,
			        db ? db->bond_tag[i] : 0u,
			        static_cast<double>(dom.orient_raw[i])
			            * (6.283185307179586 / 4294967296.0) };
			if (n.tag != 0) tag_to_node[n.tag] = nodes.size();
			nodes.push_back(n);
		}
	}

	// Expand molecules into drawable SITES (the rotor is 13 sites of the core
	// atom; everything else is single-site).
	struct Site { double x, y, sigma; int type; };
	std::vector<Site> sites;
	for (const Node& n : nodes) {
		if (n.type == G_ROTOR || n.type == G_ROTOR_D || n.type == G_ROTOR_W) {
			const double sg = type_sigma(n.type);
			const double a = R_EQ * sg;
			sites.push_back({ n.x, n.y, sg, n.type });
			for (int k = 0; k < 6; ++k) {
				const double t1 = n.theta + PI * (60.0 * k) / 180.0;
				const double t2 = n.theta + PI * (30.0 + 60.0 * k) / 180.0;
				sites.push_back({ n.x + a * std::cos(t1), n.y + a * std::sin(t1),
				                  sg, n.type });
				sites.push_back({ n.x + 1.7320508 * a * std::cos(t2),
				                  n.y + 1.7320508 * a * std::sin(t2),
				                  sg, n.type });
			}
		} else if (n.type == G_ROTOR6 || n.type == G_ROTOR3) {
			const double a = R_EQ * SIGMA_RING;
			const int petals = (n.type == G_ROTOR6) ? 6 : 3;
			sites.push_back({ n.x, n.y, SIGMA_RING, n.type });
			for (int k = 0; k < petals; ++k) {
				const double t = n.theta + 2.0 * PI * k / petals;
				sites.push_back({ n.x + a * std::cos(t), n.y + a * std::sin(t),
				                  SIGMA_RING, n.type });
			}
		} else if ((n.type >= 0 && n.type <= 5) || n.type == G_HEX_D
		           || n.type == G_PROP1 || n.type == G_PROP2 || n.type == G_PROP0
		           || n.type == G_CHAIN) {
			sites.push_back({ n.x, n.y, type_sigma(n.type), n.type });
		}
	}

	const double S = scale;
	const int W = static_cast<int>(2.0 * half * S);
	FILE* f = std::fopen(path.c_str(), "w");
	if (f == nullptr) return;
	std::fprintf(f, "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %d %d'>\n", W, W);
	std::fprintf(f, "<rect width='%d' height='%d' fill='#FFFFFF'/>\n", W, W);

	auto ux = [&](double wx) { return (wx - (view_cx - half)) * S; };
	auto uy = [&](double wy) { return ((view_cy + half) - wy) * S; };

	static const char* FILL[16] = { "#6E9BD0", "#E0963C", "#8FBF7F", "#C079C9",
	                                "#D8B24A", "#D66A6A", "#45403A", "#45403A",
	                                "#45403A", "#5FA8A0", "#45403A", "#8A6FC9",
	                                "#B65C9E", "#8C5A32", "#45403A", "#C0392B" };

	// Pale discs first (molecule bodies)...
	for (const Site& s : sites) {
		std::fprintf(f, "<circle cx='%.1f' cy='%.1f' r='%.1f' fill='%s' fill-opacity='0.30'/>\n",
			ux(s.x), uy(s.y), 0.5 * s.sigma * S, FILL[s.type]);
	}
	// ...then bond segments from the live catalog. Rows are PER SITE, so a
	// bond's endpoint is the SITE position, not the molecule centre (the
	// centre-drawn welds of a multi-site hub read as bogus long spokes —
	// owner caught it on the lat12 weld picture).
	auto site_pos = [&](const Node& n, int rank, double& sx, double& sy) {
		sx = n.x; sy = n.y;
		if (rank <= 0) return;
		if (n.type == G_ROTOR || n.type == G_ROTOR_D || n.type == G_ROTOR_W) {
			const double a = R_EQ * type_sigma(n.type);
			const int k = (rank - 1) / 2;
			const bool outer = ((rank - 1) % 2) != 0;   // catalog interleaves a / sqrt3*a
			const double t = n.theta + PI * ((outer ? 30.0 : 0.0) + 60.0 * k) / 180.0;
			const double r = outer ? 1.7320508 * a : a;
			sx = n.x + r * std::cos(t); sy = n.y + r * std::sin(t);
		} else if (n.type == G_ROTOR6 || n.type == G_ROTOR3) {
			const double a = R_EQ * SIGMA_RING;
			const double step = (n.type == G_ROTOR6) ? PI / 3.0 : 2.0 * PI / 3.0;
			const double t = n.theta + step * (rank - 1);
			sx = n.x + a * std::cos(t); sy = n.y + a * std::sin(t);
		}
	};
	if (have_bonds) {
		for (size_t di = 0; di < bd.domains.size(); ++di) {
			const LbndDomain& db = bd.domains[di];
			for (uint32_t i = 0; i < db.mol_count; ++i) {
				const uint32_t own = db.bond_tag[i];
				if (own == 0 || tag_to_node.find(own) == tag_to_node.end()) continue;
				const Node& a = nodes[tag_to_node[own]];
				const LbndPair span = db.mol_to_sites[i];
				for (int r = 0; r < span.b; ++r) {
					const int row = span.a + r;
					for (int k = 0; k < db.partner_count[row]; ++k) {
						const uint32_t pt = db.partner_tag[row * LBND_ROW_SLOTS + k];
						if (pt <= own) continue;   // draw each bond once
						auto it = tag_to_node.find(pt);
						if (it == tag_to_node.end()) continue;
						const Node& b = nodes[it->second];
						double ax_, ay_, bx_, by_;
						site_pos(a, r, ax_, ay_);
						site_pos(b, db.partner_ord[row * LBND_ROW_SLOTS + k], bx_, by_);
						std::fprintf(f,
							"<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='#8A8A8A' stroke-width='1.4'/>\n",
							ux(ax_), uy(ay_), ux(bx_), uy(by_));
					}
				}
			}
		}
	}
	// ...and solid centre dots on top.
	for (const Site& s : sites) {
		std::fprintf(f, "<circle cx='%.1f' cy='%.1f' r='%.1f' fill='%s'/>\n",
			ux(s.x), uy(s.y), 0.16 * s.sigma * S, FILL[s.type]);
	}
	// Dashed rehearsal overlay (host arithmetic, NOT simulation state).
	if (overlay != nullptr) {
		for (const OverlayCircle& o : *overlay) {
			std::fprintf(f,
				"<circle cx='%.1f' cy='%.1f' r='%.1f' fill='none' stroke='#C04040' "
				"stroke-width='1.6' stroke-dasharray='6,5'/>\n",
				ux(o.x), uy(o.y), o.r * S);
		}
	}
	std::fprintf(f, "</svg>\n");
	std::fclose(f);
	std::printf("  [snap] %s\n", path.c_str());
}

// ---- ramp measurements ------------------------------------------------------

// Mean angular displacement of a wheel's OWN rim molecules about its centre
// between two censuses (tag-matched between consecutive dumps — wrap-safe
// at the ramp rates).
double mean_rim_delta(const Census& prev, const Census& cur, double cx, double cy,
                      double r_max = 22.0)
{
	double sum = 0.0;
	int n = 0;
	for (const auto& kv : prev.by_tag) {
		if (kv.second.type != G_RIM) continue;
		// r_max: own rim only — 22 A covers wheels up to N=24; the N=48 cam
		// wheel (rim at 38.4) passes 45 while its partner stays excluded.
		if (std::hypot(kv.second.x - cx, kv.second.y - cy) > r_max) continue;
		auto it = cur.by_tag.find(kv.first);
		if (it == cur.by_tag.end()) continue;
		const double a0 = std::atan2(kv.second.y - cy, kv.second.x - cx);
		const double a1 = std::atan2(it->second.y - cy, it->second.x - cx);
		double d = a1 - a0;
		while (d > PI) d -= 2.0 * PI;
		while (d < -PI) d += 2.0 * PI;
		sum += d;
		++n;
	}
	return (n > 0) ? sum / n : 0.0;
}

// Deformation of one wheel between two censuses with the RIGID ROTATION
// removed: free-theta wheels may pick up a slow spin during relaxation, and
// raw displacement conflates that with real strain. Returns the worst
// residual; out_theta gets the mean rigid rotation.
double wheel_residual(const Census& b, const Census& l, double cx, double cy,
                      const std::map<uint32_t, int>& owner, int wheel_id,
                      double& out_theta)
{
	// Ownership must come from the SPAWN LISTS: in a seated mesh the two tip
	// shells touch (the big wheel's seated tip sits exactly at the small
	// wheel's tip radius from the small centre), so no geometric filter can
	// split them (measured the hard way, twice).
	auto mine = [&](uint32_t tag) {
		auto it = owner.find(tag);
		return it != owner.end() && it->second == wheel_id;
	};
	double sum = 0.0;
	int n = 0;
	for (const auto& kv : b.by_tag) {
		if (!mine(kv.first)) continue;
		auto it = l.by_tag.find(kv.first);
		if (it == l.by_tag.end()) continue;
		double d = std::atan2(it->second.y - cy, it->second.x - cx)
		         - std::atan2(kv.second.y - cy, kv.second.x - cx);
		while (d > PI) d -= 2.0 * PI;
		while (d < -PI) d += 2.0 * PI;
		sum += d;
		++n;
	}
	out_theta = (n > 0) ? sum / n : 0.0;
	const double c = std::cos(out_theta), s = std::sin(out_theta);
	double worst = 0.0, worst_r = 0.0;
	int worst_type = -1;
	for (const auto& kv : b.by_tag) {
		if (!mine(kv.first)) continue;
		const double br = std::hypot(kv.second.x - cx, kv.second.y - cy);
		auto it = l.by_tag.find(kv.first);
		if (it == l.by_tag.end()) continue;
		const double bx = kv.second.x - cx, by = kv.second.y - cy;
		const double rx = cx + bx * c - by * s, ry = cy + bx * s + by * c;
		const double dd = std::hypot(it->second.x - rx, it->second.y - ry);
		if (dd > worst) { worst = dd; worst_r = br; worst_type = kv.second.type; }
	}
	if (worst_type >= 0) {
		std::printf("    [residual] worst node: type %d at birth radius %.2f A\n",
			worst_type, worst_r);
	}
	return worst;
}

// The rotor payload nearest to (cx, cy) — the pair scene has two.
RotorInfo find_rotor(const Census& c, double cx, double cy)
{
	RotorInfo best{};
	double bd = 1e30;
	for (const RotorInfo& r : c.rotors) {
		const double d = std::hypot(r.x - cx, r.y - cy);
		if (d < bd) { bd = d; best = r; }
	}
	return best;
}

// ---- the shared pair-ramp runner (Р2) ---------------------------------------
//
// The staircase «omega* -> steps x hold» + the per-100-update census loop +
// the 8-column table + the bond-count gate, shared by every two-wheel ramp
// section (pair/sixspin/cam/mono/sqpair/hexpair; the single-wheel `spin`
// keeps its own loop — its table tracks rotor angle and slip instead of a
// partner wheel). Wander coefficients follow from ratio_nom — (1,1) at -1,
// (2,1) at -2, (1,2) at -1/2: always the integer form the sections printed;
// the header/row formats and column names ride the spec so every table stays
// byte-identical. Returns false if the ramp aborted (census lost or bond
// count changed). Accumulated wheel angles land in th_drv/th_brk; no updates
// run after the last census, so a fresh census() in the caller reproduces the
// final state exactly (the telemetry blocks rely on that).
struct RampSpec {
	int rotor_id = 0;                 // the driver hub
	double cx_drv = 0.0, cx_brk = 0.0, cy = 0.0;
	double drv_rmax = 22.0, brk_rmax = 22.0;
	double ratio_nom = -1.0;          // nominal om_brk/om_drv: -0.5 / -2.0 / -1.0
	double omega_max = 0.0;
	int steps = 0, hold = 0;
	double gain = 0.0;
	const char* tag = "";             // check prefix + the [tag] rupture line
	const char* who = "";             // the ramp line's actor ("", "pinion ", ...)
	const char* hdr_fmt = "  %8s %9s %9s %9s %9s %9s %10s %7s\n";
	const char* row_fmt = "  %8.3f %9.4f %9.4f %9.4f %9.4f %9.2f %10.3f %7lld\n";
	const char* col_rot = "";         // the om_rot* column name
	const char* col_drv = "";         // the driver wheel's omega column
	const char* col_brk = "";         // the driven wheel's omega column
	const char* col_rev = "";         // the rev_* column
	const char* rupture_suffix = "";  // pair's " — structure damaged"
	long long birth_halves = 0;       // the rupture gate
};

bool run_pair_ramp(const RampSpec& S, double& th_drv, double& th_brk)
{
	const double update_dt =
		static_cast<double>(particle_craft::core::config::base::TIME_STEP)
		* particle_craft::core::config::base::NARROW_PHASE_ITERATIONS;
	const double wd = (std::fabs(S.ratio_nom) >= 1.0) ? -S.ratio_nom : 1.0;
	const double wb = (std::fabs(S.ratio_nom) >= 1.0) ? 1.0 : -1.0 / S.ratio_nom;
	const std::string drive_msg = std::string(S.tag) + ": drive step accepted";

	std::printf("  ramp: %somega* 0 -> %.3f rad/t in %d steps, %d updates each, gain %.0f\n",
		S.who, S.omega_max, S.steps, S.hold, S.gain);
	std::printf(S.hdr_fmt, "omega*", S.col_rot, S.col_drv, S.col_brk,
		"ratio", "mesh_deg", S.col_rev, "bonds");

	Census prev = census();
	th_drv = 0.0;
	th_brk = 0.0;
	bool intact = prev.ok;
	for (int k = 1; k <= S.steps && intact; ++k) {
		const double target = S.omega_max * k / S.steps;
		harness::check(SimAPI_SetMechDrive(S.rotor_id, /*dof THETA*/3,
			static_cast<float>(target), static_cast<float>(S.gain)) == 1,
			drive_msg.c_str());
		double step_d = 0.0, step_b = 0.0;
		Census cur;
		for (int h = 0; h < S.hold; h += 100) {
			run_updates(100);
			cur = census();
			if (!cur.ok) break;
			const double dd = mean_rim_delta(prev, cur, S.cx_drv, S.cy, S.drv_rmax);
			const double db = mean_rim_delta(prev, cur, S.cx_brk, S.cy, S.brk_rmax);
			step_d += dd; th_drv += dd;
			step_b += db; th_brk += db;
			prev = cur;
		}
		if (!cur.ok) { intact = false; break; }
		const double om_d = step_d / (S.hold * update_dt);
		const double om_b = step_b / (S.hold * update_dt);
		std::printf(S.row_fmt,
			target, find_rotor(cur, S.cx_drv, S.cy).omega, om_d, om_b,
			(om_d != 0.0) ? om_b / om_d : 0.0,
			(wd * th_drv + wb * th_brk) * 180.0 / PI, th_drv / (2.0 * PI),
			cur.halves / 2);
		if (cur.halves != S.birth_halves) {
			intact = false;
			std::printf("  [%s] BOND COUNT CHANGED at step %d%s\n", S.tag, k,
				S.rupture_suffix);
		}
	}
	return intact;
}

}
