// ============================================================================
// spawnskin_test.cu — why a bonded spawn batch can come back with NO bonds.
//
// Reported symptom: SimAPI_SpawnMolecules(..., autoBonds=1) for a body whose
// GEOMETRIC WIDTH exceeds ~75 A (the domain edge) returns `count` accepted and
// produces not a single bond. The width coincidence is a red herring.
//
// What actually happens: a boundary domain of the active set pins its outer
// FROZEN_SKIN_CHUNKS = 3 chunks (3 * 12.5 = 37.5 A) per missing neighbour, and
// DomainContentEditor::spawn_molecules rejects skin requests HOST-SIDE. A
// bonded batch is ATOMIC, so one rejected molecule refuses the WHOLE batch —
// no molecules, no bonds, and the only trace is a LOG_ERROR on the owner
// thread (the API already returned its optimistic SPAWN_OK statuses).
//
// With the usual 3x3 constant-active zone starting at domain (-1,-1) the
// skin-free spawn rect is [-37.5, 112.5]^2. A body centred near the ORIGIN is
// therefore capped at half-width 37.5 -> total width ~75 A: the domain edge
// appears in the number only because the body was centred on the corner of the
// zone's usable rect, not because the engine cares about domain crossings.
//
// The three cases below are exactly that statement, measured:
//   A) 78 A wide patch centred at (0.37, 0.37)   -> refused whole (0 / 0)
//   B) THE SAME patch centred at (37.5, 37.5)    -> full graph
//   C) 139 A wide patch (3 domains) at (37.5, 37.5) -> full graph
// ============================================================================

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/bond_dump.h"
#include "scenarios/spawnskin_test.h"

using namespace particle_craft::core::shared;

namespace spawnskin_test {

constexpr int    PATCH_TYPE = 3;          // Water: single-site, bondable
constexpr double TYPE_SIGMA = 3.166;      // substances.json
constexpr double PATCH_D    = 1.1224620483 * TYPE_SIGMA;   // 2^(1/6) * sigma
constexpr double ROW_H      = 0.8660254037844386;

// The centre of the skin-free rect of a 3x3 zone anchored at domain (-1,-1):
// usable x,y in [-37.5, 112.5] -> centre 37.5.
constexpr double SAFE_C = 37.5;

struct Patch {
	double cx = 0.0, cy = 0.0;
	int cols = 8, rows = 6;
};

static std::vector<SpawnMoleculeRequest> patch_requests(const Patch& p)
{
	// Same offset-row triangular lattice the blueprint layer uses: total width
	// spans (cols - 1) * d + d/2, centred on (cx, cy).
	const double w = (p.cols - 1) * PATCH_D + 0.5 * PATCH_D;
	const double h = (p.rows - 1) * PATCH_D * ROW_H;
	std::vector<SpawnMoleculeRequest> reqs;
	reqs.reserve(static_cast<size_t>(p.cols) * p.rows);
	for (int j = 0; j < p.rows; ++j) {
		for (int i = 0; i < p.cols; ++i) {
			SpawnMoleculeRequest r{};
			r.moleculeTypeId = PATCH_TYPE;
			r.worldX = p.cx - 0.5 * w + PATCH_D * (i + 0.5 * (j & 1));
			r.worldY = p.cy - 0.5 * h + PATCH_D * ROW_H * j;
			reqs.push_back(r);
		}
	}
	return reqs;
}

// Host mirror of the library's auto-bond sweep (Sim.cu, pair_ok with the
// formation window): every site pair with sigma_AB < r <= sqrt(2) * sigma_AB.
static int expected_edges(const std::vector<SpawnMoleculeRequest>& reqs)
{
	const double s2 = TYPE_SIGMA * TYPE_SIGMA;
	int edges = 0;
	for (size_t a = 0; a < reqs.size(); ++a) {
		for (size_t b = a + 1; b < reqs.size(); ++b) {
			const double dx = reqs[a].worldX - reqs[b].worldX;
			const double dy = reqs[a].worldY - reqs[b].worldY;
			const double r2 = dx * dx + dy * dy;
			if (r2 > s2 && r2 <= 2.0 * s2) ++edges;
		}
	}
	return edges;
}

static bool init_world()
{
	char err[512] = {};
	if (!load_substances_file("substances.json")) {
		SimAPI_GetLastError(err, sizeof(err));
		std::printf("  [diag] SetSubstances failed: %s\n", err);
		return false;
	}
	EmptyStrategyParameters empty{};
	const auto gen = createWorldGenSettings(empty);
	SimPhysicsSettings phys{};
	phys.gravity        = 0.0f;
	phys.bond.enabled   = 1;
	phys.bond.formation = 0;   // birth bonds only — nothing forms on its own
	phys.energy.enabled      = 1;   // variant G: bonds live on the energy buffers
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	if (SimAPI_Initialize(s) != 0) return true;
	SimAPI_GetLastError(err, sizeof(err));
	std::printf("  [diag] Initialize failed: %s\n", err);
	return false;
}

struct CaseResult {
	int      requested = 0;
	int      accepted  = 0;    // what the API reported (optimistic)
	long long landed   = 0;    // molecules actually in the world
	long long halves   = 0;    // live bond half-records
	int      expected  = 0;    // host-mirrored auto-bond edge count
	double   x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
	bool     ok = false;
};

static CaseResult run_case(const char* label, const Patch& p)
{
	CaseResult c;
	const std::vector<SpawnMoleculeRequest> reqs = patch_requests(p);
	c.requested = static_cast<int>(reqs.size());
	c.expected  = expected_edges(reqs);
	c.x0 = c.x1 = reqs[0].worldX;
	c.y0 = c.y1 = reqs[0].worldY;
	for (const auto& r : reqs) {
		c.x0 = std::fmin(c.x0, r.worldX); c.x1 = std::fmax(c.x1, r.worldX);
		c.y0 = std::fmin(c.y0, r.worldY); c.y1 = std::fmax(c.y1, r.worldY);
	}

	if (!harness::check(init_world(), (std::string(label) + ": world initialized").c_str()))
		return c;
	if (!harness::check(activate_zone_no_tick(-1, 3, 9),
		(std::string(label) + ": 3x3 constant-active zone up").c_str())) {
		SimAPI_Shutdown();
		return c;
	}

	std::vector<SpawnResult> res(reqs.size());
	c.accepted = SimAPI_SpawnMolecules(reqs.data(), c.requested, res.data(), 0,
	                                   nullptr, 0, /*autoBonds*/1);
	for (int i = 0; i < 4; ++i) SimAPI_Update();
	cudaDeviceSynchronize();

	LbndDump d;
	const std::string bp = harness::out_path("spawnskin.lbnd");
	if (SimAPI_DebugDumpBonds(bp.c_str(), 0) && load_lbnd_dump(bp.c_str(), d)) {
		for (const auto& dom : d.domains) {
			c.landed += dom.mol_count;
			for (uint8_t n : dom.partner_count) c.halves += n;
		}
		c.ok = true;
	}
	SimAPI_Shutdown();

	std::printf("  %-26s x [%7.2f, %7.2f]  y [%7.2f, %7.2f]  api %3d/%3d"
		"  landed %3lld  bonds %4lld / %4d expected\n",
		label, c.x0, c.x1, c.y0, c.y1, c.accepted, c.requested,
		c.landed, c.halves / 2, c.expected);
	return c;
}

}   // namespace spawnskin_test

int RunSpawnSkin()
{
	using namespace spawnskin_test;
	std::printf("\n=== spawn vs frozen skin (bonded batch atomicity) ===\n");
	std::printf("  zone: 3x3 domains from (-1,-1); frozen skin = 3 chunks = 37.5 A"
		" per open edge\n  => skin-free spawn rect [-37.5, 112.5]^2, centred on (%.1f, %.1f)\n\n",
		SAFE_C, SAFE_C);

	// 22 columns = 78.2 A wide: the first bisection step that fails when the
	// body is centred on the origin (its west column sits at -38.7 < -37.5).
	const Patch wide_at_origin{ 0.37, 0.37, 22, 6 };
	const Patch wide_at_safe  { SAFE_C, SAFE_C, 22, 6 };
	// 3 domains wide (139 A) — impossible if the defect were about domains.
	const Patch huge_at_safe  { SAFE_C, SAFE_C, 39, 6 };

	SECTION("A: the reported symptom — wide body centred on the origin");
	const CaseResult a = run_case("A wide @ origin", wide_at_origin);
	harness::check(a.ok && a.landed == 0,
		"A: NOTHING lands — the batch is atomic and its west column is in the frozen skin");
	harness::check(a.ok && a.halves == 0, "A: therefore no bonds at all (the reported symptom)");
	harness::check(a.accepted == a.requested,
		"A: the API still reported every molecule accepted (optimistic statuses)");

	SECTION("B: the same body, centred inside the skin-free rect");
	const CaseResult b = run_case("B wide @ safe", wide_at_safe);
	harness::check(b.ok && b.landed == b.requested, "B: the whole batch lands");
	harness::check(b.ok && b.halves == 2LL * b.expected,
		"B: the bond graph matches the host-mirrored auto-bond sweep exactly");

	SECTION("C: a body THREE domains wide, centred inside the skin-free rect");
	const CaseResult c = run_case("C 3-domain @ safe", huge_at_safe);
	harness::check(c.ok && c.landed == c.requested, "C: the whole batch lands");
	harness::check(c.ok && c.halves == 2LL * c.expected,
		"C: a batch far wider than one domain bonds normally — width is NOT the limit");

	const int rc = harness::summary();
	std::printf("  RESULT: %s\n", rc == 0 ? "PASS" : "FAIL");
	return rc;
}
