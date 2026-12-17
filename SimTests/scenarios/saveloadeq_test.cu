#include "scenarios/saveloadeq_test.h"
#include "scenarios/determinism_test.h"
#include "harness.h"

#include <cstdio>
#include <chrono>
#include <string>
#include <thread>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"

int RunSaveLoadEq(int n1, int n2) {
	std::printf("\n=== Save/Load bit-equivalence (n1=%d, n2=%d) ===\n", n1, n2);
	const std::string save_dir = harness::out_path("saveloadeq_save");
	const std::string dump_a = harness::out_path("saveloadeq_a.bin");
	const std::string dump_b = harness::out_path("saveloadeq_b.bin");

	// --- side A: run n1, save, run n2 more, dump ---
	if (!SetupDeterminismScene()) return 2;
	for (int i = 0; i < n1; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	if (!SimAPI_Save(save_dir.c_str())) {
		std::fprintf(stderr, "saveloadeq: Save failed\n");
		SimAPI_Shutdown();
		return 2;
	}
	// The save is async — wait it out so the snapshot is exactly the n1 state
	// and the extra updates below cannot race the exporter.
	while (SimAPI_SaveInProgress()) std::this_thread::sleep_for(std::chrono::milliseconds(20));
	for (int i = 0; i < n2; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	const bool dumped_a = SimAPI_DebugDumpMolecules(dump_a.c_str()) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!dumped_a) { std::fprintf(stderr, "saveloadeq: dump A failed\n"); return 2; }

	// --- side B: fresh instance loads the save, runs the same n2, dumps ---
	if (!SimAPI_Load(save_dir.c_str())) {
		std::fprintf(stderr, "saveloadeq: Load failed\n");
		return 2;
	}
	// Load restores content + settings, NOT the active set: repeat the exact
	// activation of the fresh side (camera + zone, poll without ticking).
	if (!ActivateDeterminismScene()) {
		SimAPI_Shutdown();
		return 2;
	}
	for (int i = 0; i < n2; ++i) SimAPI_Update();
	cudaDeviceSynchronize();
	const bool dumped_b = SimAPI_DebugDumpMolecules(dump_b.c_str()) == 1;
	cudaDeviceSynchronize();
	SimAPI_Shutdown();
	if (!dumped_b) { std::fprintf(stderr, "saveloadeq: dump B failed\n"); return 2; }

	const int rc = RunDeterminismCmp(dump_a.c_str(), dump_b.c_str());
	std::printf("SAVELOADEQ %s\n", rc == 0 ? "BIT-EXACT/PASS" : "FAIL");
	return rc;
}
