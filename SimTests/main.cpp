// ============================================================================
// SimTests dispatcher (P0.1): one Command table drives dispatch AND help —
// a command cannot exist without a help line. All argv adapters (`cmd_*`)
// live here, next to the table; scenario logic lives in scenarios/ and bench/.
// argv convention: fn receives argv shifted so argv[0] = command name,
// argv[1] = first argument.
// No-arg run prints the command list and exits 0 (the pre-P0.1 no-arg
// behavior — LJ fuse validation — is the explicit `ljfuse` command).
// ============================================================================

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <fstream>
#include <iterator>
#include <iostream>
#include <string>
#include <vector>

#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>

#include "orchestration/api/sim_api.h"
#include "common/scenario_utils.h"
#include "scenarios/stress_test.h"
#include "scenarios/saveload_test.h"
#include "scenarios/playpause_test.h"
#include "scenarios/constactive_test.h"
#include "scenarios/vrambudget_test.h"
#include "scenarios/tracked_table_test.h"
#include "scenarios/thermo_test.h"
#include "scenarios/gravity_smoke_test.h"
#include "scenarios/q16_test.h"
#include "scenarios/shmem_test.h"
#include "scenarios/memcheck_test.h"
#include "scenarios/ljfuse_test.h"
#include "scenarios/genhook_test.h"
#include "scenarios/rebuildproto_test.h"
#include "scenarios/determinism_test.h"
#include "scenarios/golden_test.h"
#include "scenarios/saveloadeq_test.h"
#include "scenarios/substances_test.h"
#include "scenarios/fields_test.h"
#include "scenarios/gravity_test.h"
#include "scenarios/coulomb_test.h"
#include "scenarios/reactions_test.h"
#include "scenarios/energyledger_test.h"
#include "scenarios/energymeter_test.h"
#include "scenarios/fissioncal_test.h"
#include "scenarios/betascan_test.h"
#include "scenarios/openworld_test.h"
#include "scenarios/twolayer_test.h"
#include "scenarios/mech_test.h"
#include "scenarios/bondstorage_test.h"
#include "scenarios/bondrupture_test.h"
#include "scenarios/bondformation_test.h"
#include "scenarios/bondlatch_test.h"
#include "scenarios/bondphys_test.h"
#include "scenarios/demo_test.h"
#include "scenarios/solidauth_test.h"
#include "scenarios/palette_test.h"
#include "scenarios/spawnskin_test.h"
#include "scenarios/bondreact_test.h"
#include "scenarios/bondinherit_test.h"
#include "scenarios/pauseinv_test.h"
#include "scenarios/spark_test.h"
#include "scenarios/zones_test.h"
#include "scenarios/layerdisplay_test.h"
#include "scenarios/bondvis_test.h"
#include "scenarios/engine_test.h"
#include "scenarios/gears_test.h"
#include "scenarios/steam_test.h"
#include "scenarios/bondheat_test.h"
#include "scenarios/bondbody_test.h"
#include "scenarios/bonddrift_test.h"
#include "scenarios/bondseam_test.h"
#include "scenarios/starsystem_test.h"
#include "bench/kernel_bench.h"
#include "bench/throughput_bench.h"

namespace {

// ---------------------------------------------------------------------------
// argv adapters. Defaults must match the pre-split dispatcher exactly.
// ---------------------------------------------------------------------------

int cmd_cmp(int argc, char** argv) {
	if (argc < 3) {
		std::fprintf(stderr, "usage: SimTests.exe cmp <a.bin> <b.bin>\n");
		return 2;
	}
	AccelDump A, B;
	if (!loadAccelDump(argv[1], A) || !loadAccelDump(argv[2], B)) { return 2; }
	const bool ok = compareAccelDumps(A, B, 1e-9, "cmp");
	std::cout << "CMP " << (ok ? "BIT-EXACT/PASS" : "DIVERGED") << std::endl;
	return ok ? 0 : 1;
}

int cmd_ljfuse(int, char**) {
	// ~1M LJ sites each, density RHO_FACTOR*max, temperature 5, gravity 0.
	RunLJFuseValidation("Water",   3, 1, 1000000, 1e-5);
	RunLJFuseValidation("Benzene", 5, 6, 1000000, 1e-5);
	return 0;
}

int cmd_ncu(int argc, char** argv) {
	const int type = (argc > 1) ? atoi(argv[1]) : 5;
	if (type == 3) RunNcuProfile("Water", 3, 1, 1000000);
	else           RunNcuProfile("Benzene", 5, 6, 1000000);
	arm_exit_watchdog(0);   // NCU exit-hang guard (covers the error paths too)
	return 0;
}

int cmd_ncufull(int argc, char** argv) {
	const int type = (argc > 1) ? atoi(argv[1]) : 5;
	if (type == 3) RunNcuFullPipeline("Water", 3, 1, 1000000);
	else           RunNcuFullPipeline("Benzene", 5, 6, 1000000);
	arm_exit_watchdog(0);   // NCU exit-hang guard (covers the error paths too)
	return 0;
}

int cmd_ncucollision(int, char**) {
	RunNcuCollisionPipeline("Benzene", 5, 6, 1000000);
	arm_exit_watchdog(0);   // NCU exit-hang guard (covers the error paths too)
	return 0;
}

int cmd_time(int argc, char** argv) {
	const int type   = (argc > 1) ? atoi(argv[1]) : 5;
	const int timed  = (argc > 2) ? atoi(argv[2]) : 0;         // 0 = default (300)
	const int sites  = (argc > 3) ? atoi(argv[3]) : 1000000;   // target LJ sites
	const int warmup = (argc > 4) ? atoi(argv[4]) : 0;         // 0 = default (50)
	if (type == 3) RunFullUpdateTiming("Water", 3, 1, sites, timed, warmup);
	else           RunFullUpdateTiming("Benzene", 5, 6, sites, timed, warmup);
	return 0;
}

int cmd_ncugather(int, char**) {
	RunNcuGatherScenario();
	arm_exit_watchdog(0);   // NCU exit-hang guard (covers the error paths too)
	return 0;
}

int cmd_ncubond(int argc, char** argv) {
	const int sites   = (argc > 1) ? atoi(argv[1]) : 500000;
	const int updates = (argc > 2) ? atoi(argv[2]) : 5;
	const int mode    = (argc > 3) ? atoi(argv[3]) : 0;   // 0 Molecules, 1 Atoms
	const int bonds   = (argc > 4) ? atoi(argv[4]) : 1;   // 0 = early-exit probe, 2 = dimer bricks
	RunNcuBondScenario(sites, updates, mode, bonds);
	arm_exit_watchdog(0);   // NCU exit-hang guard (covers the error paths too)
	return 0;
}

int cmd_bench(int argc, char** argv) {
	const std::string substance = (argc > 1) ? argv[1] : "water";
	const double density = (argc > 2) ? atof(argv[2]) : 1.0;
	const int code = RunKernelBench(substance, density);
	arm_exit_watchdog(code);   // NCU exit-hang guard (covers the error paths too)
	return code;
}

int cmd_shmem(int, char**) {
	PrintSharedMemReport();
	return 0;
}

int cmd_playpause(int, char**) { return RunPlayPauseSmoke() ? 0 : 1; }

int cmd_stress(int argc, char** argv) {
	const int type = (argc > 1) ? atoi(argv[1]) : 5;
	const int secs = (argc > 2) ? atoi(argv[2]) : 90;
	const char* nm = (type == 3) ? "Water" : (type == 5) ? "Benzene"
	               : (type == 6) ? "Hydrogen" : (type == 2) ? "Methane" : "Substance";
	RunCompressionStress(nm, type, 25.0 * 75.0, 40.0 * 75.0, secs);
	return 0;
}

int cmd_corner(int argc, char** argv) {
	const int h    = (argc > 1) ? atoi(argv[1]) : 30;
	const int secs = (argc > 2) ? atoi(argv[2]) : 120;
	const int w    = (argc > 3) ? atoi(argv[3]) : 30;
	const int type = (argc > 4) ? atoi(argv[4]) : 6;
	RunCornerCompressionStress(type, w, h, secs);
	return 0;
}

int cmd_constactive(int, char**) { return RunConstantActiveSmoke() ? 0 : 1; }
int cmd_vrambudget(int, char**) { return RunVramBudgetTest() ? 0 : 1; }

int cmd_tracked(int, char**) { return RunTrackedTableSmoke(); }

int cmd_bondstorage(int, char**) { return RunBondStorage(); }

int cmd_bondseam(int, char**) { return RunBondSeam(); }
int cmd_starsystem(int argc, char** argv) { return RunStarSystem(argc, argv); }

int cmd_bondrupture(int, char**) { return RunBondRupture(); }

int cmd_bondformation(int, char**) { return RunBondFormation(); }

int cmd_bondlatch(int, char**) { return RunBondLatch(); }


int cmd_bondphys(int, char**) { return RunBondPhys(); }
int cmd_demo(int argc, char** argv) { return RunDemo(argc, argv); }

int cmd_solidauth(int, char**) { return RunSolidAuth(); }

int cmd_palette(int argc, char** argv) {
	const char* leg = (argc > 1) ? argv[1] : "";
	const int updates = (argc > 2) ? atoi(argv[2]) : 0;
	return RunPaletteTest(leg, updates);
}

int cmd_spawnskin(int, char**) { return RunSpawnSkin(); }

int cmd_bondreact(int, char**) { return RunBondReact(); }

int cmd_bondinherit(int, char**) { return RunBondInherit(); }

int cmd_pauseinv(int, char**) { return RunPauseInv(); }
int cmd_spark(int, char**) { return RunSpark(); }
int cmd_zones(int, char**) { return RunZones(); }

int cmd_layerdisplay(int, char**) { return RunLayerDisplay(); }

int cmd_bondvis(int, char**) { return RunBondVis(); }

// ICE stapler (docs/ice_engine_worklog.md): "geom" = the pin-in-pocket fitting
// table. Later rungs add their own modes to the same command.
int cmd_engine(int argc, char** argv) { return RunEngine(argc, argv); }

// Gear stand: rim of the largest molecules + inscribed hex core.
int cmd_gears(int argc, char** argv) { return RunGears(argc, argv); }
int cmd_steam(int argc, char** argv) { return RunSteam(argc, argv); }

int cmd_bondheat(int argc, char** argv) {
	// [minSeconds=60] — the standing-lattice wall-clock floor per class
	// (the stress-duration rule).
	// "ksweep [minSeconds=60]" — the eps_B ×3 ladder on the S1 rig (pump-rate
	// vs bond stiffness; the noise-channel discriminator).
	if (argc > 1 && std::string(argv[1]) == "ksweep") {
		const int ks_seconds = (argc > 2) ? std::atoi(argv[2]) : 60;
		return RunBondHeatKSweep(ks_seconds > 0 ? ks_seconds : 60);
	}
	// "formon [minSeconds=60]" — the formation-ON passport (F1 null / F2
	// conveyor ON-OFF / F3 cementation) on the directive-normal catalog.
	if (argc > 1 && std::string(argv[1]) == "formon") {
		const int fo_seconds = (argc > 2) ? std::atoi(argv[2]) : 60;
		return RunBondHeatFormOn(fo_seconds > 0 ? fo_seconds : 60);
	}
	const int min_seconds = (argc > 1) ? std::atoi(argv[1]) : 60;
	return RunBondHeat(min_seconds > 0 ? min_seconds : 60);
}

int cmd_bondbody(int argc, char** argv) {
	// [hold1 hold2 ...] — the ordering-hold ladder (updates parked in the
	// band between t_high and the bare-LJ crystallization; the experiment's
	// only knob). Default ladder: 0 2000 8000 24000.
	// "pump [target=16] [coupling=0.2] [hold=6000] [nve=0] [cut] [g=0]" —
	// the buffer-pump discriminator rig (thermostat-OFF NVE tail, door
	// throughput, plateau-law legs). Full box and g = 0 by default.
	if (argc > 1 && std::string(argv[1]) == "pump") {
		const double target   = (argc > 2) ? std::atof(argv[2]) : 16.0;
		const double coupling = (argc > 3) ? std::atof(argv[3]) : 0.2;
		const int hold        = (argc > 4) ? std::atoi(argv[4]) : 6000;
		const int nve         = (argc > 5) ? std::atoi(argv[5]) : 0;
		const int cut         = (argc > 6 && std::string(argv[6]) == "cut");
		const float g         = (argc > 7) ? static_cast<float>(std::atof(argv[7])) : 0.0f;
		return RunBondBodyPump(target, coupling, hold > 0 ? hold : 6000,
			nve, cut, g);
	}
	// "drift [nve=6000]" — the energy/self-heating passport (three short
	// metered NVE legs; extrapolation to 360k upd/hour at 100 upd/s).
	if (argc > 1 && std::string(argv[1]) == "drift") {
		const int nve = (argc > 2) ? std::atoi(argv[2]) : 6000;
		return RunBondBodyDrift(nve > 0 ? nve : 6000);
	}
	std::vector<int> holds;
	for (int a = 1; a < argc; ++a) holds.push_back(std::atoi(argv[a]));
	if (holds.empty()) holds = { 0, 2000, 8000 };
	return RunBondBody(holds);
}

int cmd_bonddrift(int argc, char** argv) {
	// [updates=2500] — the metered NVE span per leg (owner 2026-07-29: 2500
	// and linear interpolation from there; the scale, not the hour).
	// [filter] — comma-separated tag substrings; a leg runs iff its tag
	// contains ANY of them (owner 2026-08-05: long windows on a subset).
	const int upd = (argc > 1) ? std::atoi(argv[1]) : 2500;
	const char* filter = (argc > 2) ? argv[2] : nullptr;
	return RunBondDrift(upd > 0 ? upd : 2500, filter);
}

int cmd_saveload(int, char**) { return RunSaveLoadRoundTrip() ? 0 : 1; }

int cmd_thermo(int argc, char** argv) {
	const int soak = (argc > 1) ? atoi(argv[1]) : 60;
	return RunThermoAcceptance(soak) ? 0 : 1;
}

int cmd_gravity(int, char**) { return RunGravitySmoke() ? 0 : 1; }

int cmd_q16(int, char**) { return RunQ16UnitCheck() ? 0 : 1; }

int cmd_substances(int, char**) { return RunSubstancesTest(); }

// catalog validate <file> — the library's stateless substances validator over a file
// (editor v1: the merged StreamingAssets/substances.json is checked before shipping).
int cmd_catalog(int argc, char** argv) {
	if (argc < 3 || std::string(argv[1]) != "validate") {
		std::printf("usage: catalog validate <substances.json>\n");
		return 2;
	}
	std::ifstream f(argv[2], std::ios::binary);
	if (!f) { std::printf("cannot read %s\n", argv[2]); return 2; }
	std::string json((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	const int size = SimAPI_ValidateSubstances(json.c_str(), nullptr, 0);
	if (size <= 0) { std::printf("validator produced no report\n"); return 1; }
	std::string report(static_cast<size_t>(size), '\0');
	SimAPI_ValidateSubstances(json.c_str(), report.data(), size);
	std::printf("%s\n", report.c_str());
	const bool valid = report.find("\"valid\":true") != std::string::npos
	                || report.find("\"valid\": true") != std::string::npos;
	std::printf("RESULT: %s\n", valid ? "VALID" : "INVALID");
	return valid ? 0 : 1;
}

int cmd_f10accept(int argc, char** argv) {
	const int soakSecs   = (argc > 1) ? atoi(argv[1]) : 60;
	const int updatesCap = (argc > 2) ? atoi(argv[2]) : 0;
	return RunF10Acceptance(soakSecs, updatesCap);
}

int cmd_genhook(int, char**) { return RunGenHookSmoke() ? 0 : 1; }

int cmd_rebuildproto(int, char**) { return RunRebuildProtoTest() ? 0 : 1; }

int cmd_fieldcore(int, char**) { return RunFieldCoreTest(); }

int cmd_selfgrav(int, char**) { return RunSelfGravitySmoke(); }

int cmd_collapse(int argc, char** argv) {
	const int p  = (argc > 1) ? atoi(argv[1]) : 2;
	const int nm = (argc > 2) ? atoi(argv[2]) : 300000;
	const int up = (argc > 3) ? atoi(argv[3]) : 1500;
	const int cd = (argc > 4) ? atoi(argv[4]) : 0;   // 0 = default 24 (G3 knob)
	return RunCollapsePrototype(p, nm, up, cd);
}

int cmd_gravmeasure(int argc, char** argv) {
	const int up = (argc > 1) ? atoi(argv[1]) : 10000;
	return RunGravityMeasure(up);
}

int cmd_gravrms(int argc, char** argv) {
	const int n  = (argc > 1) ? atoi(argv[1]) : 10000;
	const int cd = (argc > 2) ? atoi(argv[2]) : 0;
	return RunGravityRms(n, cd);
}

int cmd_coulomb(int, char**) { return RunCoulombDirected(); }

int cmd_ionprofile(int argc, char** argv) {
	const int nm = (argc > 1) ? std::atoi(argv[1]) : 50000;
	const int up = (argc > 2) ? std::atoi(argv[2]) : 30;
	const int con = (argc > 3) ? std::atoi(argv[3]) : 1;
	return RunIonProfile(nm, up, con);
}

int cmd_ljtwin(int argc, char** argv) {
	const int nm = (argc > 1) ? std::atoi(argv[1]) : 50000;
	const int up = (argc > 2) ? std::atoi(argv[2]) : 10;
	return RunLJTwin(nm, up);
}

int cmd_coulombbudget(int argc, char** argv) {
	const int nm = (argc > 1) ? atoi(argv[1]) : 50000;
	const int up = (argc > 2) ? atoi(argv[2]) : 300;
	return RunCoulombBudget(nm, up);
}

int cmd_reactval(int, char**) { return RunReactionValidatorMatrix(); }

int cmd_reactions(int, char**) { return RunReactionUnitScenes(); }

int cmd_energyledger(int argc, char** argv) {
	const bool smoke = (argc > 1) && std::strcmp(argv[1], "smoke") == 0;
	return RunEnergyLedger(smoke);
}

int cmd_energymeter(int argc, char** argv) {
	if (argc > 1 && std::strcmp(argv[1], "nve") == 0) {
		const int updates = (argc > 2) ? atoi(argv[2]) : 2000;
		const char* scene = (argc > 3) ? argv[3] : "plain";
		return RunEnergymeterNve(updates, scene);
	}
	if (argc > 1 && std::strcmp(argv[1], "melt") == 0) {
		return RunEnergymeterMelt((argc > 2) ? atoi(argv[2]) : 3000,
			(argc > 3) ? atoi(argv[3]) : 1);
	}
	return RunEnergymeterTest();
}

int cmd_fissioncal(int, char**) { return RunFissionCal(); }

int cmd_betascan(int argc, char** argv) {
	if (argc > 1 && std::strcmp(argv[1], "c") == 0)
		return RunCScan((argc > 2) ? atoi(argv[2]) : 1);
	const int up = (argc > 1) ? atoi(argv[1]) : 4000;
	const int narrow = (argc > 2) && std::strcmp(argv[2], "narrow") == 0;
	return RunBetaScan(up, narrow);
}

int cmd_combust(int argc, char** argv) {
	const int up = (argc > 1) ? atoi(argv[1]) : 600;
	return RunCombustionScenes(up);
}

int cmd_openworld(int argc, char** argv) {
	const int soak = (argc > 1) ? atoi(argv[1]) : 60;
	const int cap  = (argc > 2) ? atoi(argv[2]) : 0;
	return RunOpenWorldTest(soak, cap);
}

int cmd_openworldprobe(int, char**) { return RunOpenWorldProbe(); }

int cmd_twolayer(int argc, char** argv) {
	const int soak = (argc > 1) ? atoi(argv[1]) : 60;
	return RunTwoLayerTest(soak);
}

int cmd_mech(int argc, char** argv) {
	if (argc > 1 && std::strcmp(argv[1], "fixture") == 0) {
		if (argc < 3) {
			std::fprintf(stderr, "usage: SimTests.exe mech fixture <tag> [drive]\n");
			return 2;
		}
		int mode = 0;
		if (argc > 3 && std::strcmp(argv[3], "drive") == 0) mode = 1;
		if (argc > 3 && std::strcmp(argv[3], "portal") == 0) mode = 2;
		return RunMechFixture(argv[2], mode);
	}
	const int soak = (argc > 1) ? atoi(argv[1]) : 60;
	return RunMechTest(soak);
}

int cmd_mechsoak(int argc, char** argv) {
	const int soak = (argc > 1) ? atoi(argv[1]) : 60;
	return RunMechTest(soak, /*soakOnly*/ true);
}

int cmd_determinism(int argc, char** argv) {
	if (argc > 1 && std::strcmp(argv[1], "dump") == 0) {
		if (argc < 3) {
			std::fprintf(stderr, "usage: SimTests.exe determinism dump <path> [updates=200]\n");
			return 2;
		}
		const int updates = (argc > 3) ? atoi(argv[3]) : 200;
		return RunDeterminismDump(argv[2], updates);
	}
	if (argc > 1 && std::strcmp(argv[1], "cmp") == 0) {
		if (argc < 4) {
			std::fprintf(stderr, "usage: SimTests.exe determinism cmp <a.bin> <b.bin>\n");
			return 2;
		}
		return RunDeterminismCmp(argv[2], argv[3]);
	}
	const int updates = (argc > 1) ? atoi(argv[1]) : 200;
	const bool layout = (argc > 2) && std::strcmp(argv[2], "layout") == 0;
	return RunDeterminismTest(updates, layout);
}

int cmd_golden(int argc, char** argv) {
	if (argc > 2 && std::strcmp(argv[1], "record") == 0) return RunGoldenRecord(argv[2]);
	if (argc > 2 && std::strcmp(argv[1], "check") == 0)  return RunGoldenCheck(argv[2]);
	if (argc > 2 && std::strcmp(argv[1], "series") == 0)
		return RunReactEnergySeries(argv[2], (argc > 3) ? atoi(argv[3]) : 5);
	std::fprintf(stderr, "usage: SimTests.exe golden record|check <name> | series <outdir> [every]\n");
	return 2;
}

int cmd_saveloadeq(int argc, char** argv) {
	const int n1 = (argc > 1) ? atoi(argv[1]) : 100;
	const int n2 = (argc > 2) ? atoi(argv[2]) : 100;
	return RunSaveLoadEq(n1, n2);
}

int cmd_memcheck(int argc, char** argv) {
	const int type    = (argc > 1) ? atoi(argv[1]) : 6;
	const int updates = (argc > 2) ? atoi(argv[2]) : 1000;
	return RunMemcheckScenario(type, updates) ? 0 : 1;
}

// ---------------------------------------------------------------------------
// The smoke set (P0.3). ONE place: the aggregator, CLAUDE.md and the nightly
// all refer to this list. Each entry is a full argument line for a CHILD
// SimTests.exe process — a crash in one test must not kill the runner.
// ---------------------------------------------------------------------------

const char* const SMOKE_SET[] = {
	"shmem",
	"saveload",
	"playpause",
	"constactive",
	"vrambudget",
	"genhook",
	"rebuildproto",
	"memcheck 6 300",
	// Determinism gates (D3). The last three ARE the cross-process check:
	// two separate child processes dump the fixed scene, a third compares
	// bit-exactly — valid since D1/D2 (canonical layout + int accumulators).
	"determinism 0 layout",
	"determinism 50",
	"determinism dump test_out\\smoke_xp_a.bin 50",
	"determinism dump test_out\\smoke_xp_b.bin 50",
	"determinism cmp test_out\\smoke_xp_a.bin test_out\\smoke_xp_b.bin",
	// Mech objects (tunnel/axis/pin) — the cross-layer coupling surface
	// (owner decision 2026-07-08). Short soak: the full 60 s run stays the
	// manual/nightly `mech` default.
	"mech 5",
	// Tracked-table tripwire (design §10, owner-confirmed SMOKE_SET entry):
	// addressing/migration + loss staleness + dormancy resurrection.
	"tracked",
	// Bond storage lifecycle (bond_storage_plan §5, owner-confirmed): static
	// lattice bonds through drift/migration/paging/save-load + the bonds-ON
	// determinism x2 (LMOL and LBND byte-identical — the D1 scope).
	"bondstorage",
	// A bond astride a domain seam with ONE side away (owner-confirmed
	// SMOKE_SET entry 2026-12-17): the stayer's catalog rows stay
	// byte-untouched and emit nothing while the partner's domain is out of
	// the active set or evicted to disk; the exact bond set returns with it.
	// Both directions. Full run ~3 s.
	"bondseam",
	// Bond dynamics (dynamics plan §B4/§C5, owner-confirmed SMOKE_SET entries
	// 2026-07-17): the EXACT canonical-frame survivor gate + mirror +
	// determinism (rupture), and the cooling-condensation cycle with the
	// window/liq-replica checks (formation).
	"bondrupture",
	"bondformation",
	// The latch stationarity gate (schema Б′ Ф4/Ф5, owner-confirmed 2026-07-27):
	// the isolated step response freezes byte-exactly at three St scales, the
	// latch<->meter identity closes (L4), determinism x2 per leg — the
	// sharpest zero-leak gate of the bond energy path.
	"bondlatch",
	// Solid authoring (owner-confirmed SMOKE_SET entry 2026-07-28): birth
	// tags on every spawn, spawn-with-bonds (graph == request + atomicity +
	// mature birth), the unified death channel (same-update partner-half
	// drops; removal determinism), BondZone seam weld + expiry. Full run
	// ~6 s — no trimmed variant needed.
	"solidauth",
	// Type palette (docs/type_palette_plan.md step 2): per-domain palette ==
	// catalog mirror, window mapping, determinism x2.
	"palette",
	// Bonds × reactions (owner-confirmed SMOKE_SET entry 2026-07-28): the
	// former В7 init, lattice inertness under a reacting gas of the same
	// type, first-class products (tag + the exact isolated liq anchor), E3
	// catalog integrity, determinism ×2. Full run ~2.2 s.
	"bondreact",
	// Bond inheritance (owner-confirmed SMOKE_SET entry 2026-07-28): the
	// part-B caps, the reparameterization credit, debt-held vs debt-paid
	// etching, the dSigma jerk stand, same-update necrology (zero zombies)
	// and seam-crossing determinism ×2. Full run ~3.3 s.
	"bondinherit",
	// Collision pipeline (plan step 3): the directed reaction scenes carry
	// the event-counter tripwire (committed cross-checks + dropped == 0) —
	// the reactive path is now part of the smoke.
	"reactions",
	// Energy buffers (E3/E5 tail, owner 2026-07-10): the cheap permanent
	// tripwires — leg A (exact integer ledger, LJ-off drift < 1e-4) and
	// leg E (seam bit-identity of the X1 axis grouping, the package's most
	// fragile contract). The measurement legs B/C/D and fissioncal stay
	// manual/nightly.
	"energyledger smoke",
	// Energymeter v1 (meter design §10.1, plan step 5): observer invisibility
	// bit-test, the exact e_buf/de_rules integer cross-checks, byte-identical
	// files, the u_lj analytic micro-scene and the coarse balance sanity. The
	// calibrated NVE drift gate stays manual/nightly (`energymeter nve`).
	"energymeter",
	// Pause invariance (owner-confirmed SMOKE_SET entry 2026-10-22,
	// docs/snapshot_staged_plan.md §2): K paused refreshes leave the raw
	// content blocks byte-identical (plain/bond/mech/twolayer) + the
	// continuation x2 on the deterministic scenes. Full run ~10 s.
	"pauseinv",
	// Spark plug (docs/spark_plug_plan.md §6, 2026-11-06): reject matrix,
	// exact deposit inside the list reach + the integer ledger identity, the
	// seam write, the pulse countdown, ignition of a cold premix,
	// determinism x2, save/load mid-pulse, pause invariance.
	"spark",
};

// Spawn ourselves with `args`, wait, return true if the child spawned at all;
// the child's exit code lands in *exit_code (-1 if spawning failed).
bool run_child(const char* args, int* exit_code) {
	*exit_code = -1;
	char exe[MAX_PATH];
	if (GetModuleFileNameA(nullptr, exe, MAX_PATH) == 0) return false;
	std::string cmd = std::string("\"") + exe + "\" " + args;
	std::vector<char> buf(cmd.begin(), cmd.end());
	buf.push_back('\0');
	STARTUPINFOA si{}; si.cb = sizeof(si);
	PROCESS_INFORMATION pi{};
	if (!CreateProcessA(nullptr, buf.data(), nullptr, nullptr, FALSE, 0, nullptr, nullptr, &si, &pi)) {
		return false;
	}
	WaitForSingleObject(pi.hProcess, INFINITE);
	DWORD code = 0;
	GetExitCodeProcess(pi.hProcess, &code);
	CloseHandle(pi.hThread);
	CloseHandle(pi.hProcess);
	*exit_code = static_cast<int>(code);
	return true;
}

int cmd_smoke(int, char**) {
	struct Row { const char* cmd; bool pass; double secs; int exit_code; };
	std::vector<Row> rows;
	bool all_ok = true;
	for (const char* c : SMOKE_SET) {
		std::printf("\n=== smoke: %s ===\n", c);
		std::fflush(stdout);
		const auto t0 = std::chrono::steady_clock::now();
		int code = -1;
		const bool spawned = run_child(c, &code);
		const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		if (!spawned) std::fprintf(stderr, "smoke: failed to spawn child for '%s'\n", c);
		const bool pass = spawned && code == 0;
		all_ok = all_ok && pass;
		rows.push_back({ c, pass, secs, code });
	}
	std::printf("\n=== SMOKE SUMMARY ===\n");
	for (const Row& r : rows) {
		std::printf("  %-24s %-4s %8.1f s   exit=%d\n",
		            r.cmd, r.pass ? "PASS" : "FAIL", r.secs, r.exit_code);
	}
	std::printf("SMOKE RESULT: %s\n", all_ok ? "PASS" : "FAIL");
	return all_ok ? 0 : 1;
}

// ---------------------------------------------------------------------------
// Command table: dispatch AND help are generated from this one list.
// ---------------------------------------------------------------------------

struct Command {
	const char* name;        // e.g. "saveload"
	const char* args_help;   // e.g. "[soakSecs=60]"
	const char* summary;     // one line
	int (*fn)(int argc, char** argv);  // argv shifted so argv[1] = first arg
};

const Command COMMANDS[] = {
	// smokes / unit tests
	{ "smoke",         "",                                        "run the documented smoke set as child processes, aggregate",          cmd_smoke },
	{ "shmem",         "",                                        "shared-memory / limit gate report (host-only, instant)",              cmd_shmem },
	{ "saveload",      "",                                        "save/load round-trip (restored-not-regenerated hole check)",          cmd_saveload },
	{ "bondvis",       "",                                        "bond rendering: one segment per bond, endpoints, seam, pause, removal, count API, bond-free", cmd_bondvis },
	{ "layerdisplay",  "",                                        "layer display modes: draw count == visible layers (front/back/both), default, rejects, one-layer", cmd_layerdisplay },
	{ "pauseinv",      "",                                        "pause invariance: K paused refreshes leave content blocks byte-identical (+ continuation x2)", cmd_pauseinv },
	{ "spark",         "",                                        "spark plug gates (rejects; deposit + ledger; seam; pulse; ignition; determinism x2; save/load; pause)", cmd_spark },
	{ "zones",         "",                                        "feed / sink zones gates (rejects; fill + birth clearance; mixture; velocity; throughput; steady ledger; sink filters; skin/layer/capacity; bond world; pause; determinism x2; save/load; dormancy)", cmd_zones },
	{ "playpause",     "",                                        "owner-thread smoke: play/pause/make_step + pan storm + speed cap",    cmd_playpause },
	{ "constactive",   "",                                        "constant-active zones smoke (Set/Clear/GetCount + rebuilds)",         cmd_constactive },
	{ "vrambudget",    "",                                        "VRAM budget gates (capacity from the budget; init / graphics refusal; ledger vs estimate under pans)", cmd_vrambudget },
	{ "tracked",       "",                                        "tracked-table tripwire (addressing/migration, loss, dormancy)",       cmd_tracked },
	{ "bondstorage",   "",                                        "bond storage lifecycle (drift/migration/paging/save-load/determinism)", cmd_bondstorage },
	{ "starsystem",    "key=value ...",                           "star-system stand: two clouds of one substance under self-gravity; dumps for tools/starsystem_view.py", cmd_starsystem },
	{ "bondseam",      "",                                        "bond across a domain seam with ONE side away (sleep byte-untouched; exact return; camera shift + pinned/evicted-to-disk, both directions)", cmd_bondseam },
	{ "bondrupture",   "",                                        "bond rupture gate (exact canonical-frame survivor set + mirror + determinism)", cmd_bondrupture },
	{ "bondformation", "",                                        "bond formation gate (cooling condensation, window/liq checks, reheat cycle)", cmd_bondformation },
	{ "bondlatch",     "",                                        "latch stationarity (St 3/10/50 step response freezes; x2 determinism)", cmd_bondlatch },
	{ "bondphys",      "",                                        "bond physics gates (P4 core: slow-cool crystallization vs quench-to-dust)", cmd_bondphys },
	{ "demo",          "bondphys <outdir> [key=value ...: every anneal cool ramp dens half wall gravity meltT melt vrms]", "showcase frame recorder: replays a gate stand unchanged, dumps LMOL+LBND frames + timeline.csv for tools/demo_render.py", cmd_demo },
	{ "solidauth",     "",                                        "solid authoring gates (birth tags on spawns; spawn-with-bonds, death channel, BondZone)", cmd_solidauth },
	{ "palette",       "[leg=catalog|many|overflow|overlj] [updates]", "type palette gates (palette == catalog mirror, window mapping, generated 1200-substance catalog, overflow legs, determinism x2)", cmd_palette },
	{ "spawnskin",     "",                                        "spawn vs frozen skin: a bonded batch touching the skin is refused WHOLE (not a domain-width limit)", cmd_spawnskin },
	{ "bondreact",     "",                                        "bonds x reactions gates (former B7 init; rust-in-place; product tag+anchor; E3 integrity; x2)", cmd_bondreact },
	{ "bondinherit",   "",                                        "bond inheritance gates (reparam credit; debt-held vs paid etching; dSigma jerk stand; seam x2)", cmd_bondinherit },
	{ "engine",        "geom | build | box | epsw | piston | snap | joint | export <dir>", "ICE stapler: geom = fitting table; build = nailed plate; box = containment sweep; joint = two-layer pin+bearing pendulum (Э4.1)", cmd_engine },
	{ "steam",         "build [upd] | valve [upd] [A] | run [upd] [A] [deltaDeg] [kick] [slice] | export <dir>", "Steam-1 stand (docs/steam_engine_worklog.md): 2:3 materials, vertical spool valve, software eccentric", cmd_steam },
	{ "gears",         "draw | fill | spin | pair | six | sixspin | cam | mono | hexa | square | hex7 | hex19 | sqpair | hexpair | dyno | export <dir>", "gear stand: 12/6/24-tooth wheels (ring+hex cores, mech spline rotors); spin/pair/sixspin/cam/sqpair/hexpair = drive ramps; dyno = torque passports; mono/hexa/square/hex7 = one-substance wheels", cmd_gears },
	{ "bondheat",      "[minSeconds=60] | ksweep | formon",       "Б′ band passport (residency + n_b, quench-mode sweep base); ksweep = pump vs eps_B ladder; formon = formation-ON passport", cmd_bondheat },
	{ "bondbody",      "[hold...] | pump [args]",                 "clean 3-phase ideal-crystal experiment (c=10, R=3; ordering-hold ladder = the only knob); pump = buffer-pump discriminator rig", cmd_bondbody },
	{ "bonddrift",     "[updates=2500]",                          "NVE drift of a SPAWNED bond solid vs stiffness budget (eps_B ladder 480..16700 + m=1 scaling control)", cmd_bonddrift },
	{ "genhook",       "",                                        "InfiniteGpuWorld generation-hook smoke (standalone, no SimAPI)",      cmd_genhook },
	{ "rebuildproto",  "",                                        "sans-IO RebuildProtocol unit test (host-only, no CUDA)",              cmd_rebuildproto },
	{ "memcheck",      "[type=6] [updates=1000]",                 "bounded-step scenario for compute-sanitizer",                         cmd_memcheck },
	{ "q16",           "",                                        "Q16/FMA counting-policy unit check (host-only, instant)",             cmd_q16 },
	{ "determinism",   "[updates=200] [layout] | dump <path> [n] | cmp <a> <b>", "bit-exact reproducibility gate (in-process x2 + compare)",  cmd_determinism },
	{ "golden",        "record|check <name>",                     "golden scenario gate (lz4 dumps in SimTests/goldens; not in smoke)",  cmd_golden },
	{ "saveloadeq",    "[n1=100] [n2=100]",                       "save/load bit-equivalence: save at n1, both sides run n2, compare",   cmd_saveloadeq },
	{ "ljfuse",        "",                                        "LJ fuse validation: in-process self-variance (pre-P0.1 no-arg)",      cmd_ljfuse },
	{ "cmp",           "<a.bin> <b.bin>",                         "bit-exact compare of two accel dumps",                                cmd_cmp },
	// feature acceptance
	{ "thermo",        "[soakSecs=60]",                           "F5 thermostat acceptance (zones/scale/brush/hand + convection soak)", cmd_thermo },
	{ "gravity",       "",                                        "F6 runtime-gravity smoke (validation, persistence, reload)",          cmd_gravity },
	{ "substances",    "",                                        "F10 substances API matrix (validator + round-trip)",                  cmd_substances },
	{ "catalog",       "validate <substances.json>",              "run the library's substances validator over a catalog file (editor v1: the merged catalog)", cmd_catalog },
	{ "f10accept",     "[soakSecs=60] [updatesCap=0]",            "F10 acceptance: user shapes, recreate budget, soak",                  cmd_f10accept },
	{ "fieldcore",     "",                                        "F11 Core-2 directed field test (E vs host convolution)",              cmd_fieldcore },
	{ "selfgrav",      "",                                        "F11 Gravity-1 smoke: two-cluster attraction + G=0 control",           cmd_selfgrav },
	{ "collapse",      "[p=2] [nmol=300000] [updates=1500] [cd]", "F11 Gravity-2 rotating-cloud prototype (owner picks by look)",        cmd_collapse },
	{ "gravmeasure",   "[updates=10000]",                         "F11-R7/R8 ΔP/ΔL over the gravity-only collapse run",                  cmd_gravmeasure },
	{ "gravrms",       "[n=10000] [cd]",                          "F11-R9 RMS force error vs exact pairwise reference",                  cmd_gravrms },
	{ "coulomb",       "",                                        "F12 Coulomb directed tests (pair law, dipole grid, dimer)",           cmd_coulomb },
	{ "coulombbudget", "[nmol=50000] [updates=300]",              "all-ion Coulomb pipeline cost vs uncharged twin (informational)",     cmd_coulombbudget },
	{ "ljtwin",        "[nmol=50000] [updates=10]",               "LJ twin of the ion scene (sigma 2.6 -> cut 6.5; ncu comparison)",     cmd_ljtwin },
	{ "ionprofile",    "[nmol=50000] [updates=30]",               "ion scene domain/chunk occupancy profile (scatter anomaly hunt)",     cmd_ionprofile },
	{ "reactval",      "",                                        "F13 reactions validator negative matrix + round-trip",                cmd_reactval },
	{ "reactions",     "",                                        "F13 directed reaction unit scenes",                                   cmd_reactions },
	{ "energyledger",  "[smoke]",                                 "E3 energy buffers: ledger / thermometer / tau (smoke = legs A+E)",    cmd_energyledger },
	{ "energymeter",   "[nve [updates=2000] [plain|grav|coulomb]]", "energymeter smoke (invisibility/contract/cross-checks); nve = NVE CSV run", cmd_energymeter },
	{ "fissioncal",    "",                                        "E5 thermal fission auto-calibration vs the legacy impact rate",       cmd_fissioncal },
	{ "betascan",      "[updates] [narrow] | c",                  "full-ledger slope vs exchangeBeta (X1/X2 audit); 'c' = the per-species heat-capacity stand (catalog v3)", cmd_betascan },
	{ "combust",       "[updates=600]",                           "F13 combustion front + explosive crystal scenes",                     cmd_combust },
	{ "openworld",     "[soakSecs=60] [updatesCap=0]",            "open-boundary mode test (open soak + closed control)",                cmd_openworld },
	{ "openworldprobe","",                                        "3-molecule positional trace at the zone west edge (diagnostics)",     cmd_openworldprobe },
	{ "twolayer",      "[soakSecs=60]",                           "two-layer simulation test (reject matrix, per-layer physics)",        cmd_twolayer },
	{ "mech",          "[soakSecs=60] | fixture <tag>",           "mech objects test (tunnel/axis/pin: coupling, decay, persistence); fixture = one fixed scene dumped for bit compares", cmd_mech },
	{ "mechsoak",      "[soakSecs=60]",                           "mech soak scene only (the compute-sanitizer target)",                 cmd_mechsoak },
	// stress
	{ "stress",        "[type=5] [secs=90]",                      "max-density flow-down + gravity compression stress",                  cmd_stress },
	{ "corner",        "[h=30] [secs=120] [w=30] [type=6]",       "bottom-right corner compression stress (height sweep)",               cmd_corner },
	// profiling / benchmarks
	{ "ncu",           "[type=5]",                                "NCU scenario: one fused LJ pass inside profiler start/stop",          cmd_ncu },
	{ "ncufull",       "[type=5]",                                "NCU scenario: one full SimAPI_Update inside profiler start/stop",     cmd_ncufull },
	{ "ncucollision",  "",                                        "NCU scenario: ncufull + inert catalog (collision pass at full cost)", cmd_ncucollision },
	{ "ncugather",     "",                                        "NCU scenario: snapshot gather kernels, both display modes",           cmd_ncugather },
	{ "ncubond",       "[sites=500000] [updates=5] [mode=0] [bonds=1]", "NCU scenario: bonded lattice (bonds 1) | no bonds (0) | dimer bricks, double bonds (2)", cmd_ncubond },
	{ "time",          "[type=5] [timed=300] [sites=1000000] [warmup=50]", "end-to-end ms/Update wall-clock timing (timed >= 1000: ten chunks)", cmd_time },
	{ "bench",         "<water|benzene> [density=1.0]",           "isolated kernel-bench driver (see docs/kernel_bench_spec.md)",        cmd_bench },
};

void print_help() {
	std::printf("\nusage: SimTests.exe <command> [args]\n\ncommands:\n");
	for (const Command& c : COMMANDS) {
		std::printf("  %-15s %-42s %s\n", c.name, c.args_help, c.summary);
	}
	std::printf("\n");
}

}   // namespace

int main(int argc, char** argv) {
	print_device_banner();

	if (argc < 2) {
		print_help();
		return 0;
	}
	for (const Command& c : COMMANDS) {
		if (std::strcmp(argv[1], c.name) == 0) {
			return c.fn(argc - 1, argv + 1);
		}
	}
	std::fprintf(stderr, "unknown command: %s\n", argv[1]);
	print_help();
	return 2;
}
