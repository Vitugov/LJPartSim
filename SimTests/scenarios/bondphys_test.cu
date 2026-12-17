// ============================================================================
// bondphys_test.cu — variant Г patch P4: the physics gate scenes (compact
// core). A bond-capable GAS (no static bonds) is cooled through the liq
// window two ways:
//   SLOW COOL  — the LJ ordering + formation cementing chain of the 4-К
//                ladder: the gate is the freeze-stand comparison —
//                bonds/molecule of the cemented bath must reach ≥ 1.06 (the
//                toy stand's frozen-defect ceiling; differential detachment
//                + the δ-refusal must do BETTER, plan §4-К);
//   HARD QUENCH — «закалка в пыль» (the named regime): cooling that outruns
//                cementing captures markedly fewer bonds — the rate
//                threshold demonstrated as slow/quench ≥ 1.5×.
// The recalescence-friendly catalog (ε_B ≫ |fade|) makes the slow branch
// honest: formation credits feed the freeze debits (the plan's «кошелёк
// кормит рекалесценция»).
//
// Deferred P4 items (worklog 2026-07-22, flagged): the full anchor-scan /
// sweep instrument (nightly-class; the K/P0 numbers are TEMPORARY by design
// and re-derived there), the impact scene (the О8 reaper split is already
// verified EXACTLY by bondthermal's per-update geometric/thermal
// classification), the mixed determinism ×2 (lives in bondthermal D).
// ============================================================================

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <chrono>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <thread>
#include <vector>
#include <cuda_runtime.h>

#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "harness.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "common/bond_dump.h"
#include "scenarios/bondphys_test.h"

using namespace particle_craft::core::shared;

namespace bondphys_test {

// Recalescence-friendly v4 catalog: deep wells (ε_B 300 ≫ |fade| ~ ε_M-scale)
// so formation credits feed the freeze debits. Corridor: t_est = 1.5·0.4·40
// = 24; K·300·(1/1.3 − 1/24) = K·218 ≥ 6.91 → K ≥ 0.032 (K = 0.05).
// Stiffness (129·300 + 57·40)·1e-6/(6·9) = 7.2e-4 ≪ 0.04; clap 70 ≪ 1021.
const char* CATALOG =
	R"({"version":5,
	    "atoms":[{"name":"A","mass":12.0,"sigma":3.0,"epsilon":40.0,"color":"FFFFFF","size":3.0,
	              "bond":{"eps_B":300.0,"alpha_bar":6.0}}],
	    "molecules":[{"name":"Gas","momentOfInertia":0.0,"bondable":true,"c":8.0,
	                  "melt_window":{"T_lo":1.0,"T_hi":4.0},
	                  "color":"FFFFFF","size":3.0,"sites":[{"atom":"A","x":0.0,"y":0.0}]}]})";

constexpr float  FILL_DENS  = 0.4f;
constexpr unsigned FILL_SEED = 0x9B0DD4F4u;
constexpr double VIEW       = 300.0;
constexpr uint32_t BATH_E_RAW = 256;   // exclude the frozen-skin zeros only

bool init_world(float fill_temp)
{
	if (SimAPI_SetSubstances(CATALOG) != 1) return false;
	BondLatticeFillStrategyParameters p{};
	p.particleType      = 0;
	p.densityFactor     = FILL_DENS;
	p.temperatureFactor = fill_temp;
	p.seed              = FILL_SEED;
	p.latticeBonds      = 0;            // the bond-capable GAS (§C5 idiom)
	const auto gen = createWorldGenSettings(p);
	SimPhysicsSettings phys{};
	phys.bond.enabled        = 1;
	phys.bond.formation      = 1;
	phys.energy.enabled      = 1;
	phys.energy.exchangeBeta = 0.5f;
	SimSettings s{ phys, gen, { 0, 0, 256 } };
	return SimAPI_Initialize(s) != 0;
}

int settle_fill(const char* poll_name)
{
	const std::string path = harness::out_path(poll_name);
	int prev = -1, stable = 0;
	for (int round = 0; round < 200; ++round) {
		SimAPI_UpdateCamera(0.0, 0.0, VIEW, VIEW);
		cudaDeviceSynchronize();
		LmolDump d;
		if (SimAPI_DebugDumpMolecules(path.c_str(), 0) && load_lmol_dump(path.c_str(), d)) {
			const int n = static_cast<int>(d.total_molecules());
			stable = (n > 0 && n == prev) ? stable + 1 : 0;
			if (stable >= 2) return n;
			prev = n;
		}
		std::this_thread::sleep_for(std::chrono::milliseconds(50));
	}
	return prev;
}

// bonds-per-molecule over the BATH (skin-excluded) population.
double bonds_per_molecule(const char* tag, size_t* bath_out)
{
	const std::string bpath = harness::out_path(std::string("bp_") + tag + ".lbnd");
	const std::string mpath = harness::out_path(std::string("bp_") + tag + ".lmol");
	LbndDump bonds; LmolDump mols;
	if (!SimAPI_DebugDumpBonds(bpath.c_str(), 0)
		|| !SimAPI_DebugDumpMolecules(mpath.c_str(), 0)
		|| !load_lbnd_dump(bpath.c_str(), bonds)
		|| !load_lmol_dump(mpath.c_str(), mols)) return -1.0;

	size_t bath = 0, halves = 0;
	for (size_t di = 0; di < bonds.domains.size() && di < mols.domains.size(); ++di) {
		const LbndDomain& bd = bonds.domains[di];
		const LmolDomain& md = mols.domains[di];
		for (uint32_t i = 0; i < bd.mol_count && i < md.e_int.size(); ++i) {
			if (md.e_int[i] < BATH_E_RAW) continue;   // skin/edge zeros
			++bath;
			const LbndPair span = bd.mol_to_sites[i];
			for (uint16_t k = 0; k < span.b; ++k) {
				halves += bd.partner_count[span.a + k];
			}
		}
	}
	if (bath_out) *bath_out = bath;
	return bath > 0 ? static_cast<double>(halves) / bath : 0.0;
}

} // namespace bondphys_test

int RunBondPhys()
{
	using namespace bondphys_test;
	std::cout << "\n=== Bond physics gates (bondphys, P4 core) ===" << std::endl;
	char msg[220];

	SECTION("A: crystallization by slow cooling (the freeze-stand gate)");
	double slow_bpm = -1.0;
	{
		if (harness::check(init_world(2.5f), "A: init (bond-capable gas)")) {
			const int n0 = settle_fill("bp_settle_a.lmol");
			std::snprintf(msg, sizeof(msg), "A: gas settled (%d molecules)", n0);
			harness::check(n0 > 0, msg);
			// The 4-К ladder in miniature: LJ orders ABOVE the window, then a
			// slow descent lets formation cement the order (recalescence pays
			// the fade debits).
			// The WIDE window (1.0..4.0) is load-bearing here: the formation
			// credit ε_B/2 = 150 units is shared by the exchange across the
			// neighborhood within ~2 updates, and the strong drain keeps the
			// recalescence from blasting the front out of the window (the
			// «темп цементирования = темп отвода тепла» line of the ladder).
			harness::check(SimAPI_AddThermoZone(-VIEW / 2, -VIEW / 2, VIEW / 2, VIEW / 2,
				1.2f, 0.1f, 0) > 0, "A: anneal hold above the window floor");
			for (int i = 0; i < 300; ++i) SimAPI_Update();
			SimAPI_ClearThermoZones();
			SimAPI_AddThermoZone(-VIEW / 2, -VIEW / 2, VIEW / 2, VIEW / 2, 0.3f, 0.2f, 0);
			for (int i = 0; i < 800; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			size_t bath = 0;
			slow_bpm = bonds_per_molecule("slow", &bath);
			std::snprintf(msg, sizeof(msg),
				"A: slow cool cements bonds/molecule %.3f over %zu bath molecules "
				"(freeze-stand toy ceiling 1.06)", slow_bpm, bath);
			std::cout << "  " << msg << std::endl;
			harness::check(slow_bpm >= 1.06, msg);
		}
		SimAPI_Shutdown();
	}

	SECTION("B: «закалка в пыль» — the cooling-rate threshold");
	{
		if (harness::check(init_world(2.5f), "B: init")) {
			settle_fill("bp_settle_b.lmol");
			// The HARD quench: no anneal hold, a deep cold target with a
			// strong coupling — the descent outruns cementing.
			harness::check(SimAPI_AddThermoZone(-VIEW / 2, -VIEW / 2, VIEW / 2, VIEW / 2,
				0.05f, 0.5f, 0) > 0, "B: quench zone");
			for (int i = 0; i < 250; ++i) SimAPI_Update();
			cudaDeviceSynchronize();
			size_t bath = 0;
			const double quench_bpm = bonds_per_molecule("quench", &bath);
			std::snprintf(msg, sizeof(msg),
				"B: quench captures bonds/molecule %.3f over %zu bath molecules",
				quench_bpm, bath);
			std::cout << "  " << msg << std::endl;
			harness::check(quench_bpm >= 0.0, "B: quench measured");
			if (slow_bpm > 0.0) {
				const double ratio = quench_bpm > 1e-6 ? slow_bpm / quench_bpm : 1e9;
				std::snprintf(msg, sizeof(msg),
					"B: the rate threshold is real — slow/quench = %.2f (>= 1.5)", ratio);
				harness::check(ratio >= 1.5, msg);
			}
		}
		SimAPI_Shutdown();
	}

	const int rc = harness::summary();
	std::cout << "  RESULT: " << (rc == 0 ? "PASS" : "FAIL") << std::endl;
	return rc;
}
