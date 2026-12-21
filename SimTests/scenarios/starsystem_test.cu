#include "starsystem_test.h"
#include "harness.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "core/configs/fields_config.h"

using namespace particle_craft::core::shared;
namespace fcfg = particle_craft::core::config::fields;

// ============================================================================
// Arguments (key=value, any order; defaults in brackets):
//   n        [10000]  total molecules (two clouds of n/2)
//   p        [2]      force law: 1 = 1/r ("true 2D"), 2 = 1/r^2 ("3D-like")
//   zone     [30]     constant-active zone edge, domains (75 A each)
//   pitch    [3.0]    initial spacing in Water sigma (1.1225 = condensed)
//   shape    [disk]   disk | rect (rect: aspect = length/width along x)
//   aspect   [3.0]
//   sep      [2.5]    centre-to-centre x distance, in cloud radii
//                     (rect: in half-lengths)
//   b        [1.0]    y offset between the stream axes, in cloud radii
//                     (rect: in half-widths)
//   v        [2.0]    approach speed of EACH cloud along x (+v and -v)
//   frac     [0.5]    share of the molecules in cloud 1 (1 = a single cloud)
//   vexp     [0]      > 0: shear profile vx = v*sign(y)*(|y|/ymax)^vexp
//   core     [0]      > 0: layout "core + two streams" - share of molecules
//                     in a central disk cloud; the rest in two rect streams
//   cpitch   [=pitch] spacing of the core cloud, in sigma
//   cspin    [0]      spin of the core cloud
//   d        [500]    distance of the stream axes from the centre, A
//   xoff     [0]      shift of each stream against its motion, A
//   d2, v2   [=d, =v] the same for the second stream, when it differs
//   lanes    []       comma list of stream distances (alternating sides);
//                     replaces d / d2 / v / v2
//   vf       [0.95]   lane speed as a fraction of the circular speed
//   spin     [0]      solid-body angular velocity of each cloud about its own
//                     centre (rad per time unit; the two clouds get +spin and
//                     spin2)
//   spin2    [=spin]
//   falloff  [0]      disks only: the density falls from the centre as
//                     cos(pi/2 r/R)^(2 falloff) (0 = uniform; pitch is then
//                     the MEAN spacing, the grid is laid at the spacing of the
//                     middle and thinned by the profile)
//   rotp     [1]      disks only: rotation profile v_t = spin R (r/R)^rotp
//                     (1 = solid body; < 1 = the middle turns faster)
//   fill     [1]      disks only: share of the grid sites that hold a molecule
//                     in the middle of the cloud; below 1 the grid is laid
//                     finer and thinned at random - a gas with its natural
//                     density noise instead of a lattice (the client uses 0.5)
//   thermal  [0.2]    isotropic velocity dispersion per component
//   vref     [6.0]    G is set so that the circular speed around the TOTAL
//   rref     [400]    mass at radius rref equals vref
//   eps      [12.5]   gravity softening length
//   cells    [24]     field grid cells per domain axis
//   energy   [0]      energy buffers (internal heat capacity) on/off
//   beta     [0.5]    exchangeBeta (energy=1): how fast molecules trade heat
//   c        [file]   buffer heat capacity of Water (catalog value = 10)
//   bonds    [0]      bonds with formation on freezing (needs energy=1)
//   open     [0]      generalSettings.openBoundary
//   cool     [0]      thermostat coupling over the whole zone (0 = no zone)
//   tcool    [0.5]    thermostat target temperature (worldgen units)
//   updates  [20000]  updates to run (1 update = 10 integration steps)
//   dumps    [10]     number of dumps after t0
//   out      [star]   dump file prefix (test_out/<out>_NNN.bin)
//   seed     [12345]
// ============================================================================
namespace {

constexpr double DOMAIN_EDGE = 75.0;
constexpr int    WATER_TYPE  = 3;
constexpr double WATER_MASS  = 18.0;
constexpr double WATER_SIGMA = 3.166;
constexpr int    ZONE_MIN_DOM = 20;

struct Args {
	std::map<std::string, std::string> kv;
	double num(const char* key, double def) const {
		const auto it = kv.find(key);
		return it == kv.end() ? def : std::atof(it->second.c_str());
	}
	std::string str(const char* key, const char* def) const {
		const auto it = kv.find(key);
		return it == kv.end() ? std::string(def) : it->second;
	}
};

// c_override > 0 replaces the buffer heat capacity "c" of the Water MOLECULE
// in the catalog text (the scene's single substance); <= 0 keeps the file.
static bool set_substances_from_file(double c_override) {
	std::ifstream file("substances.json", std::ios::binary);
	if (!file.is_open()) { std::fprintf(stderr, "cannot open substances.json\n"); return false; }
	std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
	if (c_override > 0.0) {
		const size_t mol = text.find("\"molecules\"");
		const size_t name = (mol == std::string::npos) ? mol : text.find("\"name\": \"Water\"", mol);
		const size_t key = (name == std::string::npos) ? name : text.find("\"c\":", name);
		if (key == std::string::npos) { std::fprintf(stderr, "substances.json: Water molecule 'c' not found\n"); return false; }
		size_t from = key + 4;
		size_t to = text.find_first_of(",}\n", from);
		char num[32];
		std::snprintf(num, sizeof(num), " %.6g", c_override);
		text.replace(from, to - from, num);
	}
	return SimAPI_SetSubstances(text.c_str()) != 0;
}

static void print_last_error(const char* where) {
	char buf[1024] = {};
	if (SimAPI_GetLastError(buf, sizeof(buf)) > 0 && buf[0])
		std::fprintf(stderr, "  [%s] engine error: %s\n", where, buf);
}

struct Totals {
	double n = 0, px = 0, py = 0, com_x = 0, com_y = 0, l_z = 0, ke = 0;
};

static Totals compute_totals(const LmolDump& dump) {
	Totals t;
	for (const auto& d : dump.domains)
		for (size_t i = 0; i < d.pos.size(); ++i) {
			t.n += 1;
			t.px += d.vel[i].x; t.py += d.vel[i].y;
			t.com_x += d.offset.x * DOMAIN_EDGE + d.pos[i].x;
			t.com_y += d.offset.y * DOMAIN_EDGE + d.pos[i].y;
		}
	if (t.n <= 0) return t;
	t.com_x /= t.n; t.com_y /= t.n;
	const double vcx = t.px / t.n, vcy = t.py / t.n;
	for (const auto& d : dump.domains)
		for (size_t i = 0; i < d.pos.size(); ++i) {
			const double rx = d.offset.x * DOMAIN_EDGE + d.pos[i].x - t.com_x;
			const double ry = d.offset.y * DOMAIN_EDGE + d.pos[i].y - t.com_y;
			const double vx = d.vel[i].x - vcx, vy = d.vel[i].y - vcy;
			t.l_z += WATER_MASS * (rx * vy - ry * vx);
			t.ke  += 0.5 * WATER_MASS * (vx * vx + vy * vy);
		}
	return t;
}

// One cloud: jittered triangular grid inside a disk or a rectangle (overlap-
// free start — see the note in gravity_test.cu), bulk velocity (vx, 0) plus a
// solid-body spin about the cloud centre plus an isotropic dispersion.
static double cloud_profile(double u, double falloff) {
	if (u >= 1.0) return 0.0;
	if (falloff <= 0.0) return 1.0;
	return std::pow(std::cos(0.5 * 3.14159265358979 * u), 2.0 * falloff);
}

static double cloud_profile_mean(double falloff) {
	if (falloff <= 0.0) return 1.0;
	double sum = 0.0;
	for (int i = 0; i < 400; ++i) {
		const double u = (i + 0.5) / 400.0;
		sum += cloud_profile(u, falloff) * 2.0 * u / 400.0;
	}
	return sum;
}

// A disk with the density profile of `falloff` and the rotation profile of
// `rotp` (the client's BuildSoftDisk): the grid at the spacing of the middle,
// every site kept with the probability of the profile, the count made exact.
static void build_soft_disk(std::vector<SpawnMoleculeRequest>& reqs, int count,
                            double cx, double cy, double spacing, double falloff, double rotp, double fill,
                            double vx, double spin, double thermal, std::mt19937& rng,
                            double& radius_out)
{
	const double radius = std::sqrt(count * spacing * spacing * 0.8660254 / 3.14159265358979);
	radius_out = radius;
	const double grid = spacing * std::sqrt(cloud_profile_mean(falloff) * fill);
	const double dy = grid * 0.8660254;
	const int rows = static_cast<int>(radius / dy) + 2;
	const int cols = static_cast<int>(radius / grid) + 2;
	const double jitter = std::min(0.3 * grid, std::max(0.0, (grid - 1.05 * WATER_SIGMA) / 1.4142));
	std::uniform_real_distribution<double> uni(-0.5, 0.5), u01(0.0, 1.0);
	std::normal_distribution<double> gauss(0.0, 1.0);
	struct Site { double x, y, w; };
	std::vector<Site> kept, spare;
	for (int j = -rows; j <= rows; ++j)
		for (int i = -cols; i <= cols; ++i) {
			const double lx = i * grid + ((j & 1) ? 0.5 * grid : 0.0) + uni(rng) * jitter;
			const double ly = j * dy + uni(rng) * jitter;
			const double u = std::sqrt(lx * lx + ly * ly) / radius;
			if (u > 1.0) continue;
			const double w = cloud_profile(u, falloff) * fill;
			if (u01(rng) < w) kept.push_back({ lx, ly, w });
			else if (w > 0.0) spare.push_back({ lx, ly, w });
		}
	while (static_cast<int>(kept.size()) > count) {
		const size_t at = static_cast<size_t>(u01(rng) * kept.size()) % kept.size();
		kept[at] = kept.back(); kept.pop_back();
	}
	for (long guard = 0; static_cast<int>(kept.size()) < count && !spare.empty() && guard < 400L * count; ++guard) {
		const size_t at = static_cast<size_t>(u01(rng) * spare.size()) % spare.size();
		if (u01(rng) >= spare[at].w) continue;
		kept.push_back(spare[at]);
		spare[at] = spare.back(); spare.pop_back();
	}
	for (const Site& s : kept) {
		const double r = std::sqrt(s.x * s.x + s.y * s.y);
		// v_t = spin * R * (r/R)^rotp along (-y, x)/r  ->  omega(r) = spin * (r/R)^(rotp-1)
		const double omega = (r > 1e-9) ? spin * std::pow(r / radius, rotp - 1.0) : 0.0;
		SpawnMoleculeRequest q{};
		q.moleculeTypeId = WATER_TYPE;
		q.worldX = cx + s.x;
		q.worldY = cy + s.y;
		q.velocityX = static_cast<float>(vx - omega * s.y + thermal * gauss(rng));
		q.velocityY = static_cast<float>(     omega * s.x + thermal * gauss(rng));
		reqs.push_back(q);
	}
}

static void build_cloud(std::vector<SpawnMoleculeRequest>& reqs, int count,
                        double cx, double cy, double spacing, bool rect, double aspect,
                        double vx, double spin, double thermal, std::mt19937& rng,
                        double& half_len_out, double& half_wid_out)
{
	const double area = count * spacing * spacing * 0.8660254;
	double half_len, half_wid;
	if (rect) {
		half_wid = 0.5 * std::sqrt(area / aspect);
		half_len = half_wid * aspect;
	} else {
		half_len = half_wid = std::sqrt(area / 3.14159265358979);
	}
	half_len_out = half_len; half_wid_out = half_wid;
	std::uniform_real_distribution<double> uni(-0.5, 0.5);
	std::normal_distribution<double> gauss(0.0, 1.0);
	const double dy = spacing * 0.8660254;
	const int rows = static_cast<int>(half_wid / dy) + 2;
	const int cols = static_cast<int>(half_len / spacing) + 2;
	int placed = 0;
	for (int j = -rows; j <= rows && placed < count; ++j)
		for (int i = -cols; i <= cols && placed < count; ++i) {
			const double lx = i * spacing + ((j & 1) ? 0.5 * spacing : 0.0) + uni(rng) * spacing * 0.3;
			const double ly = j * dy + uni(rng) * spacing * 0.3;
			const bool inside = rect
				? (std::abs(lx) <= half_len && std::abs(ly) <= half_wid)
				: (lx * lx + ly * ly <= half_len * half_len);
			if (!inside) continue;
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = WATER_TYPE;
			r.worldX = cx + lx;
			r.worldY = cy + ly;
			r.velocityX = static_cast<float>(vx - spin * ly + thermal * gauss(rng));
			r.velocityY = static_cast<float>(     spin * lx + thermal * gauss(rng));
			reqs.push_back(r);
			++placed;
		}
}

} // namespace

int RunStarSystem(int argc, char** argv)
{
	Args a;
	for (int i = 1; i < argc; ++i) {
		const char* eq = std::strchr(argv[i], '=');
		if (!eq) { std::fprintf(stderr, "starsystem: expected key=value, got '%s'\n", argv[i]); return 1; }
		a.kv[std::string(argv[i], eq - argv[i])] = std::string(eq + 1);
	}
	const int    n        = static_cast<int>(a.num("n", 10000));
	const int    law_p    = static_cast<int>(a.num("p", 2));
	const int    zone     = static_cast<int>(a.num("zone", 30));
	const double pitch    = a.num("pitch", 3.0);
	const bool   rect     = a.str("shape", "disk") == "rect";
	const double aspect   = a.num("aspect", 3.0);
	const double sep      = a.num("sep", 2.5);
	const double b        = a.num("b", 1.0);
	const double v        = a.num("v", 2.0);
	const double frac     = a.num("frac", 0.5);
	const double core     = a.num("core", 0.0);
	const double cpitch   = a.num("cpitch", pitch);
	const double cspin    = a.num("cspin", 0.0);
	const double d        = a.num("d", 500.0);
	const double xoff     = a.num("xoff", 0.0);
	const double d2       = a.num("d2", d);
	const std::string lanes = a.str("lanes", "");
	const double vf       = a.num("vf", 0.95);
	const double v2       = a.num("v2", v);
	const double vexp     = a.num("vexp", 0.0);
	const double spin     = a.num("spin", 0.0);
	const double spin2    = a.num("spin2", spin);
	const double falloff  = a.num("falloff", 0.0);
	const double rotp     = a.num("rotp", 1.0);
	const double fill     = std::min(1.0, std::max(0.05, a.num("fill", 1.0)));
	const double thermal  = a.num("thermal", 0.2);
	const double vref     = a.num("vref", 6.0);
	const double rref     = a.num("rref", 400.0);
	const double eps      = a.num("eps", fcfg::GRAVITY_EPS_SOFT_DEFAULT);
	const int    cells    = static_cast<int>(a.num("cells", fcfg::CELLS_PER_DOMAIN_DEFAULT));
	const int    energy   = static_cast<int>(a.num("energy", 0));
	const double beta     = a.num("beta", 0.5);
	const double cbuf     = a.num("c", 0.0);
	const int    bonds    = static_cast<int>(a.num("bonds", 0));
	const int    open     = static_cast<int>(a.num("open", 0));
	const double cool     = a.num("cool", 0.0);
	const double tcool    = a.num("tcool", 0.5);
	const int    updates  = static_cast<int>(a.num("updates", 20000));
	const int    dumps    = std::max(1, static_cast<int>(a.num("dumps", 10)));
	const std::string out = a.str("out", "star");
	const unsigned seed   = static_cast<unsigned>(a.num("seed", 12345));

	const double total_mass = n * WATER_MASS;
	// circular speed around the total mass at rref: v^2 = a*r, a = G*M/r^p
	const float G = static_cast<float>(vref * vref * std::pow(rref, law_p - 1.0) / total_mass);

	std::printf("\n=== starsystem: n=%d p=%d zone=%d pitch=%.2f shape=%s sep=%.2f b=%.2f v=%.2f spin=%.4f/%.4f thermal=%.2f\n",
		n, law_p, zone, pitch, rect ? "rect" : "disk", sep, b, v, spin, spin2, thermal);
	std::printf("    vref=%.2f rref=%.0f -> G=%.6g  eps=%.1f cells=%d energy=%d beta=%.2f c=%.3g bonds=%d open=%d cool=%.4g tcool=%.2f updates=%d\n",
		vref, rref, G, eps, cells, energy, beta, cbuf, bonds, open, cool, tcool, updates);

	if (!set_substances_from_file(cbuf)) { print_last_error("substances"); return 1; }
	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis      = cells;
	phys.intermolecularGravity.enabled  = 1;
	phys.intermolecularGravity.initialG = G;
	phys.intermolecularGravity.epsSoft  = static_cast<float>(eps);
	phys.intermolecularGravity.lawP     = law_p;
	phys.energy.enabled      = (energy || bonds) ? 1 : 0;
	phys.energy.exchangeBeta = static_cast<float>(beta);
	phys.bond.enabled        = bonds ? 1 : 0;
	phys.bond.formation      = bonds ? 1 : 0;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimGeneralSettings general{};
	general.invisibleHaloDomainsMargin = 0;
	general.simulateTwoLayers = 0;
	general.activeDomainsMaxCount = std::max(2048, zone * zone + 1024);
	general.openBoundary = open;
	SimSettings s{ phys, gen, general };
	if (!SimAPI_Initialize(s)) { print_last_error("init"); return 1; }

	const double centre = (ZONE_MIN_DOM + zone * 0.5) * DOMAIN_EDGE;
	SimAPI_UpdateCamera(centre, centre, 300.0, 300.0);
	const double z1 = ZONE_MIN_DOM * DOMAIN_EDGE + 0.5;
	const double z2 = (ZONE_MIN_DOM + zone) * DOMAIN_EDGE - 0.5;
	const int marked = SimAPI_SetDomainsConstantActive(z1, z1, z2, z2);
	std::printf("  zone: marked %d domains (expected %d), edge %.0f A\n", marked, zone * zone, zone * DOMAIN_EDGE);
	if (marked < 0) { print_last_error("zone"); SimAPI_Shutdown(); return 1; }
	for (int i = 0; i < 8; ++i) { SimAPI_Update(); std::this_thread::sleep_for(std::chrono::milliseconds(10)); }

	// --- the two clouds ---------------------------------------------------
	std::mt19937 rng(seed);
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(n);
	const double spacing = pitch * WATER_SIGMA;
	auto cloud_size = [&](int count, double& half_len, double& half_wid) {
		const double area = count * spacing * spacing * 0.8660254;
		if (rect) { half_wid = 0.5 * std::sqrt(area / aspect); half_len = half_wid * aspect; }
		else      { half_len = half_wid = std::sqrt(area / 3.14159265358979); }
	};
	// frac = share of the molecules in cloud 1. Positions and velocities are
	// weighted so that the centre of mass stays at the zone centre at rest
	// (frac = 0.5 gives the symmetric +/-v pair; frac = 1 is ONE cloud at the
	// centre and sep / b / v are ignored).
	double hl = 0, hw = 0, hl2 = 0, hw2 = 0, t1, t2;
	if (core > 0.0) {
		// "core + two streams": a central disk cloud (the future star; share
		// `core` of the molecules, spacing cpitch, own spin cspin) and two
		// rectangular streams of the rest (spacing pitch, length/width =
		// aspect) whose axes pass the centre at distance d on opposite sides,
		// stream 1 (y > 0) moving +x, stream 2 (y < 0) moving -x, both shifted
		// by xoff against their motion (xoff > 0: still approaching).
		const int nc = static_cast<int>(std::lround(n * core));
		const double cspacing = cpitch * WATER_SIGMA;
		build_cloud(reqs, nc, centre, centre, cspacing, false, 1.0, 0.0, cspin, thermal, rng, t1, t2);
		const double core_r = t1;
		// Lanes: "lanes=365,585,935" puts one stream at each listed distance
		// from the centre, alternating sides (+y moving +x, -y moving -x), the
		// stream molecules shared equally, each lane at vf times the circular
		// speed of the TOTAL mass at its distance. Without `lanes` there are
		// two streams at d / d2 with the speeds v / v2.
		std::vector<double> lane_d, lane_v;
		if (!lanes.empty()) {
			size_t at = 0;
			while (at < lanes.size()) {
				const size_t comma = lanes.find(',', at);
				const double dist = std::atof(lanes.substr(at, comma - at).c_str());
				lane_d.push_back(dist);
				lane_v.push_back(vf * std::sqrt(G * total_mass / std::pow(dist, law_p - 1.0)));
				if (comma == std::string::npos) break;
				at = comma + 1;
			}
		} else {
			lane_d = { d, d2 };
			lane_v = { v, v2 };
		}
		const int lane_count = static_cast<int>(lane_d.size());
		int left = n - nc;
		for (int i = 0; i < lane_count; ++i) {
			const int ns = left / (lane_count - i);
			left -= ns;
			if (ns <= 0) continue;
			const double area = ns * spacing * spacing * 0.8660254;
			hw = 0.5 * std::sqrt(area / aspect);
			hl = hw * aspect;
			double dd = lane_d[i];
			if (dd - hw < core_r + 2.0 * WATER_SIGMA) {
				dd = core_r + hw + 2.0 * WATER_SIGMA;
				std::printf("  NOTE: lane %d moved out to %.0f so that it does not overlap the core\n", i, dd);
			}
			const double side = (i % 2 == 0) ? 1.0 : -1.0;
			build_cloud(reqs, ns, centre - side * xoff, centre + side * dd, spacing, true, aspect,
				side * lane_v[i], 0.0, thermal, rng, t1, t2);
			std::printf("  lane %d: %d molecules, %.0f x %.0f A, distance %.0f (%s side), speed %.2f\n",
				i, ns, 2 * hl, 2 * hw, dd, side > 0 ? "+y" : "-y", lane_v[i]);
		}
		std::printf("  core: %d molecules, radius %.0f\n", nc, core_r);
	} else {
	const int n1 = std::min(n, std::max(1, static_cast<int>(std::lround(n * frac))));
	const int n2 = n - n1;
	cloud_size(n1, hl, hw);
	if (n2 > 0) cloud_size(n2, hl2, hw2); else { hl2 = hl; hw2 = hw; }
	const double w1 = (n2 > 0) ? 2.0 * n2 / n : 0.0;   // cloud 1 lever
	const double w2 = (n2 > 0) ? 2.0 * n1 / n : 0.0;   // cloud 2 lever
	const double dx  = 0.25 * sep * (hl + hl2);
	const double dyo = 0.25 * b * (hw + hw2);
	const bool soft_disks = !rect && (falloff > 0.0 || rotp != 1.0 || fill < 1.0);
	if (soft_disks) {
		build_soft_disk(reqs, n1, centre - dx * w1, centre + dyo * w1, spacing, falloff, rotp, fill, +v * w1, spin, thermal, rng, t1);
		if (n2 > 0)
			build_soft_disk(reqs, n2, centre + dx * w2, centre - dyo * w2, spacing, falloff, rotp, fill, -v * w2, spin2, thermal, rng, t1);
		std::printf("  soft disks: falloff %.2f (middle %.2fx denser than the mean), rotation exponent %.2f, grid fill %.2f\n",
			falloff, 1.0 / cloud_profile_mean(falloff), rotp, fill);
	} else {
	build_cloud(reqs, n1, centre - dx * w1, centre + dyo * w1, spacing, rect, aspect, +v * w1, spin, thermal, rng, t1, t2);
	if (n2 > 0)
		build_cloud(reqs, n2, centre + dx * w2, centre - dyo * w2, spacing, rect, aspect, -v * w2, spin2, thermal, rng, t1, t2);
	}
	std::printf("  clouds: n1=%d (half-length %.0f, half-width %.0f), n2=%d (%.0f, %.0f); offsets x -%.0f/+%.0f, y +%.0f/-%.0f\n",
		n1, hl, hw, n2, hl2, hw2, dx * w1, dx * w2, dyo * w1, dyo * w2);
	if (vexp > 0.0) {
		// Shear profile instead of two uniform streams: vx = v * sign(y) *
		// (|y| / ymax)^vexp about the centre line (vexp = 1: linear shear).
		double ymax = 1e-9;
		for (const auto& r : reqs) ymax = std::max(ymax, std::abs(r.worldY - centre));
		std::normal_distribution<double> gauss(0.0, 1.0);
		for (auto& r : reqs) {
			const double y = r.worldY - centre;
			const double prof = std::pow(std::abs(y) / ymax, vexp) * (y >= 0 ? 1.0 : -1.0);
			r.velocityX = static_cast<float>(v * prof + thermal * gauss(rng));
		}
		std::printf("  shear profile: exponent %.2f, ymax %.0f\n", vexp, ymax);
	}
	}

	int accepted = 0;
	{
		std::vector<SpawnResult> res;
		constexpr int BATCH = 50000;
		for (size_t at = 0; at < reqs.size(); at += BATCH) {
			const int cnt = static_cast<int>(std::min<size_t>(BATCH, reqs.size() - at));
			res.resize(cnt);
			accepted += SimAPI_SpawnMolecules(reqs.data() + at, cnt, res.data(), 0);
		}
	}
	std::printf("  spawned %d of %zu\n", accepted, reqs.size());
	if (accepted <= 0) { print_last_error("spawn"); SimAPI_Shutdown(); return 1; }
	SimAPI_Update();

	if (cool > 0.0) {
		const int cellsStamped = SimAPI_AddThermoZone(z1, z1, z2, z2,
			static_cast<float>(tcool), static_cast<float>(cool), 0);
		std::printf("  thermostat zone: %d domains, target %.3f, coupling %.5f\n", cellsStamped, tcool, cool);
	}

	// --- run ----------------------------------------------------------------
	auto dump_and_report = [&](int index, int done, double ms_per_update, const Totals* t0) -> Totals {
		char name[128];
		std::snprintf(name, sizeof(name), "%s_%03d.bin", out.c_str(), index);
		const std::string path = harness::out_path(name);
		Totals t;
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(path.c_str()) == 1 && load_lmol_dump(path.c_str(), d)) {
			t = compute_totals(d);
			std::printf("  t=%6d  N=%6.0f  KE/N=%8.2f  L/L0=%7.4f  %6.3f ms/upd\n",
				done, t.n, t.n > 0 ? t.ke / t.n : 0.0,
				(t0 && std::abs(t0->l_z) > 1e-9) ? t.l_z / t0->l_z : 1.0, ms_per_update);
		} else {
			std::printf("  t=%6d  dump failed\n", done);
		}
		std::fflush(stdout);
		return t;
	};

	const Totals t0 = dump_and_report(0, 0, 0.0, nullptr);
	const int interval = std::max(1, updates / dumps);
	int done = 0, index = 0;
	while (done < updates) {
		const int chunk = std::min(interval, updates - done);
		const auto w0 = std::chrono::high_resolution_clock::now();
		for (int i = 0; i < chunk; ++i) SimAPI_Update();
		const auto w1 = std::chrono::high_resolution_clock::now();
		done += chunk;
		dump_and_report(++index, done,
			std::chrono::duration<double, std::milli>(w1 - w0).count() / chunk, &t0);
	}

	print_last_error("run");
	cudaDeviceSynchronize();
	const bool clean = (cudaGetLastError() == cudaSuccess);
	std::printf("  RESULT: %s\n", clean ? "COMPLETED" : "CUDA ERROR");
	SimAPI_Shutdown();
	return clean ? 0 : 1;
}
