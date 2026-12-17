#include "fields_test.h"
#include "harness.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <thread>
#include <vector>
#include <map>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
// Host builder of the SAME kernel table the module uploads (single source of
// truth for the expected values).
#include "physics/fields/field_kernel_table.h"
#include "core/configs/fields_config.h"
#include "core/configs/simulation_core_config.h"
#include "core/configs/physics_config.h"

using namespace particle_craft::core::shared;
namespace fields = particle_craft::physics_engine::fields;
namespace fcfg = particle_craft::core::config::fields;

namespace {

// Test scene constants (fieldcore): a 3x3-domain const-active zone away from
// the camera, two Water molecules (type 3, single site, mass 18) 30 A apart
// in the zone's center domain, one lone molecule in a corner domain for the
// §3.5 self-force check.
constexpr int    ZONE_MIN_DOM = 20;               // domains 20..22
constexpr int    ZONE_SIZE    = 3;
constexpr double DOMAIN_EDGE  = 75.0;
constexpr int    WATER_TYPE   = 3;
constexpr double WATER_MASS   = 18.0;
constexpr float  TEST_G       = 1.0f;
constexpr int    TEST_LAW_P   = 2;

// Y kept off the 37.5 quarter boundary (quarter_of uses a >= test — an
// exactly-boundary float would make the host/GPU quarter split fragile).
constexpr double AX = 1597.5, AY = 1610.0;        // domain (21,21), quarter 0
constexpr double BX = 1627.5, BY = 1610.0;        // 30 A right of A, quarter 1
constexpr double SX = 1540.25, SY = 1540.75;      // lone molecule, domain (20,20)

static bool load_substances_file_local(const char* path) {
	std::ifstream file(path, std::ios::binary);
	if (!file.is_open()) return false;
	std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
	return SimAPI_SetSubstances(text.c_str()) != 0;
}

// Host mirror of the GPU chain: CIC splat -> table convolution -> bilinear
// sample, over the zone grid (origin ZONE_MIN_DOM², size 3x3 domains, K
// cells/domain). Double precision; sources given in world coords.
struct HostField {
	int k;
	int cells;                       // per axis (ZONE_SIZE * k)
	double cell;
	std::vector<double> rho;         // [cells * cells]
	std::vector<float2> table;

	explicit HostField(int cells_per_domain, int law_p, float eps_soft)
		: k(cells_per_domain)
		, cells(ZONE_SIZE * cells_per_domain)
		, cell(DOMAIN_EDGE / cells_per_domain)
		, rho(static_cast<size_t>(ZONE_SIZE * cells_per_domain) * (ZONE_SIZE * cells_per_domain), 0.0)
		, table(fields::build_gravity_kernel_table(cells_per_domain, law_p, eps_soft))
	{}

	// rect-relative world coords of a world position
	static double rel(double w) { return w - ZONE_MIN_DOM * DOMAIN_EDGE; }

	void splat(double wx, double wy, double mass) {
		const double gx = rel(wx) / cell - 0.5;
		const double gy = rel(wy) / cell - 0.5;
		const int cx = static_cast<int>(std::floor(gx));
		const int cy = static_cast<int>(std::floor(gy));
		const double fx = gx - cx;
		const double fy = gy - cy;
		const double w[4] = { (1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy };
		for (int corner = 0; corner < 4; ++corner) {
			const int x = cx + (corner & 1);
			const int y = cy + (corner >> 1);
			if (x < 0 || x >= cells || y < 0 || y >= cells) continue;
			rho[static_cast<size_t>(y) * cells + x] += mass * w[corner];
		}
	}

	// field at cell (tx, ty) = Σ_s table[t−s]·ρ[s], s within ±k
	void field_at(int tx, int ty, double& ex, double& ey) const {
		const int span = 2 * k + 1;
		ex = 0.0; ey = 0.0;
		for (int oy = -k; oy <= k; ++oy) {
			const int sy = ty + oy;
			if (sy < 0 || sy >= cells) continue;
			for (int ox = -k; ox <= k; ++ox) {
				const int sx = tx + ox;
				if (sx < 0 || sx >= cells) continue;
				const double r = rho[static_cast<size_t>(sy) * cells + sx];
				if (r == 0.0) continue;
				const float2 w = table[static_cast<size_t>(k - oy) * span + (k - ox)];
				ex += r * w.x;
				ey += r * w.y;
			}
		}
	}

	void sample(double wx, double wy, double& ex, double& ey) const {
		const double gx = rel(wx) / cell - 0.5;
		const double gy = rel(wy) / cell - 0.5;
		const int cx = static_cast<int>(std::floor(gx));
		const int cy = static_cast<int>(std::floor(gy));
		const double fx = gx - cx;
		const double fy = gy - cy;
		auto clampc = [this](int c) { return (c < 0) ? 0 : (c >= cells ? cells - 1 : c); };
		const int x0 = clampc(cx), x1 = clampc(cx + 1);
		const int y0 = clampc(cy), y1 = clampc(cy + 1);
		double e[4][2];
		field_at(x0, y0, e[0][0], e[0][1]);
		field_at(x1, y0, e[1][0], e[1][1]);
		field_at(x0, y1, e[2][0], e[2][1]);
		field_at(x1, y1, e[3][0], e[3][1]);
		const double w[4] = { (1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy };
		ex = e[0][0] * w[0] + e[1][0] * w[1] + e[2][0] * w[2] + e[3][0] * w[3];
		ey = e[0][1] * w[0] + e[1][1] * w[1] + e[2][1] * w[2] + e[3][1] * w[3];
	}
};

struct FoundMol {
	bool found = false;
	float2 pos{}, vel{}, e{};
};

// Locate a molecule by approximate world position in the paired dumps.
static FoundMol find_molecule(const LmolDump& mol, const LfldDump& fld,
                              double wx, double wy) {
	FoundMol out;
	for (size_t d = 0; d < mol.domains.size(); ++d) {
		const LmolDomain& dom = mol.domains[d];
		for (size_t i = 0; i < dom.pos.size(); ++i) {
			const double mwx = dom.offset.x * DOMAIN_EDGE + dom.pos[i].x;
			const double mwy = dom.offset.y * DOMAIN_EDGE + dom.pos[i].y;
			if (std::abs(mwx - wx) < 1.0 && std::abs(mwy - wy) < 1.0) {
				out.found = true;
				out.pos = dom.pos[i];
				out.vel = dom.vel[i];
				if (d < fld.domains.size() && i < fld.domains[d].e.size()) {
					out.e = fld.domains[d].e[i];
				}
				return out;
			}
		}
	}
	return out;
}

} // namespace

int RunFieldCoreTest()
{
	std::printf("\n=== Field Core directed test (fieldcore) ===\n");
	if (!load_substances_file_local("substances.json")) {
		std::fprintf(stderr, "  SetSubstances failed\n");
		return 1;
	}

	SimPhysicsSettings phys{};
	phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
	phys.intermolecularGravity.enabled  = 1;
	phys.intermolecularGravity.initialG = TEST_G;
	phys.intermolecularGravity.epsSoft  = fcfg::GRAVITY_EPS_SOFT_DEFAULT;
	phys.intermolecularGravity.lawP     = TEST_LAW_P;
	const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) {
		std::fprintf(stderr, "  Initialize failed\n");
		return 1;
	}

	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) {
		std::printf("  %-52s : %s\n", what, cond ? "OK" : "FAIL");
		if (!cond) ok = false;
	};

	// Activate a camera region away from the zone (empty world -> no content).
	SimAPI_UpdateCamera(0.0, 0.0, 450.0, 450.0);

	// G != 0 with NO const-active zone: an update on the ACTIVE set must
	// report the sticky G13 error and stay dormant. Loop a few updates —
	// the first ticks may run before the camera rebuild lands (empty set =
	// no tick at all).
	SimAPI_ClearLastError();
	{
		char buf[256] = {};
		int code = 0;
		for (int i = 0; i < 20 && code == 0; ++i) {
			SimAPI_Update();
			std::this_thread::sleep_for(std::chrono::milliseconds(20));
			code = SimAPI_GetLastError(buf, sizeof(buf));
		}
		expect("G13: missing-zone error reported", code != 0
			&& std::strstr(buf, "field module blocked") != nullptr);
		SimAPI_ClearLastError();
	}

	// Constant-active zone: domains 20..22 squared.
	const double z1 = ZONE_MIN_DOM * DOMAIN_EDGE + 0.5;
	const double z2 = (ZONE_MIN_DOM + ZONE_SIZE) * DOMAIN_EDGE - 0.5;
	const int marked = SimAPI_SetDomainsConstantActive(z1, z1, z2, z2);
	expect("zone marked 3x3 = 9 domains", marked == ZONE_SIZE * ZONE_SIZE);

	// Let the activation rebuild land.
	for (int i = 0; i < 5; ++i) SimAPI_Update();

	// Spawn the pair + the lone self-force probe, then ONE update.
	SpawnMoleculeRequest req[3] = {};
	SpawnResult res[3] = {};
	req[0] = { WATER_TYPE, AX, AY, 0.0f, 0.0f, 0.0f, 0.0f };
	req[1] = { WATER_TYPE, BX, BY, 0.0f, 0.0f, 0.0f, 0.0f };
	req[2] = { WATER_TYPE, SX, SY, 0.0f, 0.0f, 0.0f, 0.0f };
	const int accepted = SimAPI_SpawnMolecules(req, 3, res, 0);
	expect("spawn accepted 3", accepted == 3);
	SimAPI_Update();

	const std::string mol_path = harness::out_path("fieldcore_mol.bin");
	const std::string fld_path = harness::out_path("fieldcore_e.bin");
	expect("DumpMolecules", SimAPI_DebugDumpMolecules(mol_path.c_str()) == 1);
	expect("DumpFieldAccel", SimAPI_DebugDumpFieldAccel(fld_path.c_str()) == 1);

	LmolDump mol;
	LfldDump fld;
	if (!load_lmol_dump(mol_path.c_str(), mol) || !load_lfld_dump(fld_path.c_str(), fld)) {
		SimAPI_Shutdown();
		return 1;
	}
	expect("3 molecules present", mol.total_molecules() == 3);

	// NOTE: positions in the dump have drifted by one update — negligible
	// (dv ~ 1e-4/iter) vs the 1.0 locate tolerance and irrelevant for the E
	// comparison (the cache was built from the SPAWN positions).
	const FoundMol a = find_molecule(mol, fld, AX, AY);
	const FoundMol b = find_molecule(mol, fld, BX, BY);
	const FoundMol lone = find_molecule(mol, fld, SX, SY);
	expect("A found", a.found);
	expect("B found", b.found);
	expect("lone found", lone.found);
	if (!a.found || !b.found || !lone.found) {
		SimAPI_Shutdown();
		return 1;
	}

	// Host recompute of the discrete chain at the SPAWN positions: grid tier
	// (CIC -> table -> bilinear) + the quarter-block far tier. In this scene
	// every molecule sits alone in its quarter, so each quarter COM IS the
	// molecule position and the far tier reduces to weighted pairwise terms
	// with the complement weight 1 − T(d).
	HostField host(fcfg::CELLS_PER_DOMAIN_DEFAULT, TEST_LAW_P,
	               fcfg::GRAVITY_EPS_SOFT_DEFAULT);
	host.splat(AX, AY, WATER_MASS);
	host.splat(BX, BY, WATER_MASS);
	host.splat(SX, SY, WATER_MASS);
	double eax, eay, ebx, eby, esx, esy;
	host.sample(AX, AY, eax, eay);
	host.sample(BX, BY, ebx, eby);
	host.sample(SX, SY, esx, esy);
	const double lone_grid_x = esx, lone_grid_y = esy;   // pure self-splat part
	{
		const double px[3] = { AX, BX, SX };
		const double py[3] = { AY, BY, SY };
		double* ex_out[3] = { &eax, &ebx, &esx };
		double* ey_out[3] = { &eay, &eby, &esy };
		const double eps_sq = static_cast<double>(fcfg::GRAVITY_EPS_SOFT_DEFAULT)
		                    * fcfg::GRAVITY_EPS_SOFT_DEFAULT;
		auto far_weight = [](double r) {
			const double cutoff = fcfg::GRID_CUT_RADIUS;
			const double t0 = cutoff * fcfg::TAPER_START_FRACTION;
			double taper;
			if (r <= t0) taper = 1.0;
			else if (r >= cutoff) taper = 0.0;
			else {
				const double t = (r - t0) / (cutoff - t0);
				taper = 1.0 - t * t * (3.0 - 2.0 * t);
			}
			return 1.0 - taper;
		};
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				if (j == i) continue;
				const double rx = px[j] - px[i];
				const double ry = py[j] - py[i];
				const double r = std::hypot(rx, ry);
				const double w = far_weight(r);
				if (w <= 0.0) continue;
				const double soft = rx * rx + ry * ry + eps_sq;
				const double inv = 1.0 / (soft * std::sqrt(soft));
				*ex_out[i] += w * WATER_MASS * rx * inv;
				*ey_out[i] += w * WATER_MASS * ry * inv;
			}
		}
	}

	auto rel_err = [](double got, double want, double scale) {
		return std::abs(got - want) / std::max(std::abs(want), scale);
	};
	const double pair_scale = std::max(std::abs(eax), std::abs(ebx));
	std::printf("  E(A) gpu=(%.6e, %.6e) host=(%.6e, %.6e)\n", a.e.x, a.e.y, eax, eay);
	std::printf("  E(B) gpu=(%.6e, %.6e) host=(%.6e, %.6e)\n", b.e.x, b.e.y, ebx, eby);
	expect("E(A) matches host convolution (<0.2% rel)",
		rel_err(a.e.x, eax, pair_scale) < 2e-3 && rel_err(a.e.y, eay, pair_scale) < 2e-3);
	expect("E(B) matches host convolution (<0.2% rel)",
		rel_err(b.e.x, ebx, pair_scale) < 2e-3 && rel_err(b.e.y, eby, pair_scale) < 2e-3);

	// Attraction directions: A is pulled toward B (+x), B toward A (−x).
	expect("E(A) points toward B", a.e.x > 0.0f);
	expect("E(B) points toward A", b.e.x < 0.0f);

	// Apply-path check: after ONE update from rest, v = N_iter · dt · G · E.
	// D2: the apply kernel routes the kick through the int32 fixed-point
	// accumulators (encode_accel), so the expectation mirrors that
	// quantization — decode(encode(G·E)) — instead of the raw G·E. The field
	// cache is constant within the update, hence all N kicks round the same
	// way and the 0.1% tolerance stays meaningful (at E ~ 1.4e-2 the raw
	// expectation is off by a systematic half-quantum ~1.2%).
	{
		namespace pcfg = particle_craft::core::config::physics;
		auto quantize = [](float kick) {
			const float q = std::nearbyintf(kick * pcfg::ACCEL_FIXED_SCALE);
			return static_cast<double>(q * pcfg::ACCEL_FIXED_INV_SCALE);
		};
		const double n_dt = 10.0 * particle_craft::core::config::base::TIME_STEP;
		const double vxa_want = n_dt * quantize(TEST_G * a.e.x);
		const double vxb_want = n_dt * quantize(TEST_G * b.e.x);
		std::printf("  v(A).x gpu=%.6e want=%.6e\n", a.vel.x, vxa_want);
		expect("v(A) = N*dt*G*E(A) (<0.1% rel)",
			rel_err(a.vel.x, vxa_want, 1e-12) < 1e-3);
		expect("v(B) = N*dt*G*E(B) (<0.1% rel)",
			rel_err(b.vel.x, vxb_want, 1e-12) < 1e-3);
	}

	// Lone molecule: its E = quarter-far attraction toward the pair + the
	// grid-tier SELF-splat residual (§3.5). The far part is subtracted via
	// the host model, isolating the self-force.
	{
		expect("E(lone) matches host (grid self + far tier)",
			rel_err(lone.e.x, esx, pair_scale) < 2e-3
			&& rel_err(lone.e.y, esy, pair_scale) < 2e-3);
		const double self_x = lone.e.x - (esx - lone_grid_x);
		const double self_y = lone.e.y - (esy - lone_grid_y);
		const double self_mag = std::hypot(self_x, self_y);
		std::printf("  self-force |E| = %.3e (pair scale %.3e, host self = %.3e)\n",
			self_mag, pair_scale, std::hypot(lone_grid_x, lone_grid_y));
		expect("self-force well below the pair scale", self_mag < 0.2 * pair_scale);
	}

	std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
	SimAPI_Shutdown();
	return ok ? 0 : 1;
}
