#include "scenarios/tracked_table_test.h"

#include <iostream>
#include <cmath>
#include <chrono>
#include <string>
#include <thread>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/scenario_utils.h"
#include "common/dump_formats.h"
#include "harness.h"

using namespace particle_craft::core::shared;

namespace {
	// Σ e_int over the active world (LMOL dump -> host sum). The plumbing
	// tripwire invariant (energy design §2): with the energy gate off the
	// field has NO writers — the world sum is bit-exact constant through
	// transfers, paging and save/load.
	struct EIntSum {
		bool ok = false;
		unsigned long long sum = 0;
		size_t molecules = 0;
	};

	EIntSum sum_e_int(const char* tag) {
		EIntSum r;
		const std::string path = harness::out_path(tag);
		cudaDeviceSynchronize();
		if (SimAPI_DebugDumpMolecules(path.c_str(), 0) != 1) return r;
		LmolDump dump;
		if (!load_lmol_dump(path.c_str(), dump)) return r;
		for (const auto& d : dump.domains)
			for (const uint32_t v : d.e_int) r.sum += v;
		r.molecules = dump.total_molecules();
		r.ok = true;
		return r;
	}

	struct Query {
		int domain_idx = -1, slot = -1;
		unsigned epoch = 0, anchor = 0;
		double x = 0.0, y = 0.0;
		unsigned tid = 0;
		bool ok = false;
		bool fresh() const { return ok && anchor != 0 && epoch == anchor; }
	};

	Query query(unsigned id) {
		Query q;
		q.ok = SimAPI_DebugQueryTracked(0, id, &q.domain_idx, &q.slot,
			&q.epoch, &q.anchor, &q.x, &q.y, &q.tid) != 0;
		return q;
	}
}

int RunTrackedTableSmoke() {
	std::cout << "\n=== Tracked-Table Tripwire ===" << std::endl;
	if (!load_substances_file("substances.json")) { std::cerr << "  LoadSubstances failed\n"; return 1; }

	UniformFillStrategyParameters fill{ 6, 0.5f, 1.0f, 42 };  // Hydrogen, fixed seed
	SimPhysicsSettings phys{}; phys.gravity = 0.0f;
	const auto gen = createWorldGenSettings(fill);
	SimSettings s{ phys, gen, { 0, 1, 8192 } };
	if (!SimAPI_Initialize(s)) { std::cerr << "  Initialize failed\n"; return 1; }

	UnityRenderSettings render{};
	SimVisualSettings vis{ 2.0f, 8192, 1 };
	if (!SimAPI_RegisterUnityRender(render, vis)) {
		std::cerr << "  RegisterUnityRender failed\n"; SimAPI_Shutdown(); return 1;
	}

	const double vw = 450.0;
	SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
	for (int i = 0; i < 3; ++i) SimAPI_Update();

	bool ok = true;
	auto expect = [&ok](const char* what, bool cond) { ok &= CHECK(cond, what); };

	// ---- (a) addressing + migration -----------------------------------
	// Stamp id 1 just above a domain seam (y = 0), EMPTY the domain BELOW it
	// and switch gravity to a strong -y: the unsupported column free-falls
	// into the vacuum and the tracked molecule crosses the seam ballistically
	// within a few dozen updates. (Thermal diffusion and a gentle tilt of the
	// FILLED world were both measured far too slow — TIME_STEP 0.001.)
	SECTION("addressing");
	expect("stamp id 1 above the domain seam", SimAPI_DebugStampTracked(0, 40.0, 1.0, 1) != 0);
	expect("vacuum carved below the seam", SimAPI_RemoveMolecules(0.0, -75.0, 75.0, -0.5, 0) != 0);
	expect("strong -y gravity", SimAPI_SetGravity(0.0f, -10.0f) != 0);
	SimAPI_Update();   // the next prep publishes the entry

	Query q = query(1);
	expect("entry fresh after one update", q.fresh());
	expect("deref round-trips the id", q.tid == 1);
	expect("deref position near the stamp", q.fresh() &&
		std::abs(q.x - 40.0) < 10.0 && std::abs(q.y - 1.0) < 10.0);

	// ---- Σ e_int plumbing tripwire, leg 1: domain transfers ---------------
	// Seed AFTER the vacuum carve executed (the removal above is already
	// drained) — from here to the end of the fall no path removes molecules,
	// so the sum must hold bit-exact through the cross-domain traffic.
	SECTION("e_int transfer");
	const int seeded = SimAPI_DebugSeedEInt(0, 0xE1u);
	std::cout << "  seeded = " << seeded << std::endl;
	expect("e_int seeded (count > 0)", seeded > 0);
	const EIntSum s0 = sum_e_int("tracked_eint_s0.bin");
	expect("Σ e_int baseline dump", s0.ok && s0.sum != 0);

	int migrations = 0;
	double px = q.x, py = q.y;
	int start_domain = q.domain_idx;
	for (int i = 0; i < 300 && ok; ++i) {
		SimAPI_Update();
		const Query c = query(1);
		if (!c.fresh() || c.tid != 1) {
			expect("entry fresh + id round-trip on EVERY update", false);
			std::cout << "    failed at update " << i << " (epoch " << c.epoch
			          << " anchor " << c.anchor << " tid " << c.tid << ")\n";
			break;
		}
		const double step = std::hypot(c.x - px, c.y - py);
		if (step > 20.0) {
			expect("deref position continuous (same molecule)", false);
			std::cout << "    jump " << step << " at update " << i << "\n";
			break;
		}
		if (c.domain_idx != start_domain) { ++migrations; start_domain = c.domain_idx; }
		px = c.x; py = c.y;
		if ((i % 50) == 49) {
			std::cout << "    upd " << (i + 1) << ": pos (" << c.x << ", " << c.y
			          << ") domain_idx " << c.domain_idx << "\n";
		}
	}
	std::cout << "  migrations observed = " << migrations << std::endl;
	expect("at least one cross-domain migration (table follows)", migrations >= 1);
	SimAPI_SetGravity(0.0f, 0.0f);   // untilt for the remaining sections

	{
		const EIntSum s1 = sum_e_int("tracked_eint_s1.bin");
		std::cout << "  Σ e_int " << s0.sum << " -> " << s1.sum
		          << " (" << s0.molecules << " -> " << s1.molecules << " molecules)\n";
		expect("Σ e_int bit-exact through the transfer-heavy fall",
			s1.ok && s1.sum == s0.sum);
		expect("molecule count conserved through the fall",
			s1.molecules == s0.molecules);
	}

	// ---- (b) loss ------------------------------------------------------
	SECTION("loss");
	{
		const Query before = query(1);
		expect("pre-despawn entry fresh", before.fresh());
		const int removed = SimAPI_RemoveMolecules(before.x - 2.0, before.y - 2.0,
			before.x + 2.0, before.y + 2.0, 0);
		std::cout << "  removed = " << removed << std::endl;
		expect("despawn removed the tracked molecule", removed > 0);
		SimAPI_Update();
		const Query after = query(1);
		expect("entry STALE after the loss", after.ok && !after.fresh());
	}

	// ---- (c) dormancy / resurrection ------------------------------------
	SECTION("dormancy");
	expect("stamp id 2 at the origin domain", SimAPI_DebugStampTracked(0, 10.0, 10.0, 2) != 0);
	SimAPI_Update();
	expect("id 2 fresh before paging", query(2).fresh());

	// Σ e_int leg 2: paging. Re-baseline AFTER the loss section (the despawn
	// legitimately removed energy); the identical camera rect on return must
	// restore the identical active-set sum — a bit-exact PageIO round-trip of
	// a NONZERO e_int (the plain smoke only ever pages zeros).
	const EIntSum s2 = sum_e_int("tracked_eint_s2.bin");
	expect("Σ e_int pre-paging baseline", s2.ok && s2.sum != 0);

	// Teleport far: the origin domains leave the active set (and their pages
	// evict). Anchors keep advancing with the new set's preps -> stale.
	SimAPI_UpdateCamera(3000.0, 3000.0, vw, vw);
	for (int i = 0; i < 5; ++i) SimAPI_Update();
	{
		const Query away = query(2);
		expect("entry stale while paged out", away.ok && !away.fresh());
	}

	// Teleport back: the page restores with tracked_id baked into content;
	// the first prep re-stamps the table — the entry is fresh again.
	SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
	for (int i = 0; i < 5; ++i) SimAPI_Update();
	{
		const Query back = query(2);
		expect("entry fresh after page-in (resurrection)", back.fresh());
		expect("resurrected deref round-trips the id", back.tid == 2);
		expect("resurrected molecule near its home", back.fresh() &&
			std::abs(back.x - 10.0) < 40.0 && std::abs(back.y - 10.0) < 40.0);
	}
	{
		const EIntSum s3 = sum_e_int("tracked_eint_s3.bin");
		std::cout << "  Σ e_int across paging: " << s2.sum << " -> " << s3.sum << "\n";
		expect("Σ e_int bit-exact across page-out/page-in",
			s3.ok && s3.sum == s2.sum);
	}

	// ---- (d) Σ e_int leg 3: save/load with a NONZERO field ----------------
	// saveloadeq proves bit-exact resume of a world whose e_int is all zeros;
	// this leg is the only place a nonzero buffer rides the save format.
	SECTION("e_int save/load");
	{
		const EIntSum s4 = sum_e_int("tracked_eint_s4.bin");
		expect("pre-save sum", s4.ok && s4.sum != 0);
		const std::string save_dir = harness::out_path("tracked_eint_save");
		expect("Save", SimAPI_Save(save_dir.c_str()) == 1);
		while (SimAPI_SaveInProgress())
			std::this_thread::sleep_for(std::chrono::milliseconds(20));
		SimAPI_Shutdown();
		expect("Load", SimAPI_Load(save_dir.c_str()) == 1);
		// Load restores content + settings, NOT the active set (saveloadeq
		// pattern): repeat the camera activation, then settle a few updates.
		SimAPI_UpdateCamera(0.0, 0.0, vw, vw);
		for (int i = 0; i < 5; ++i) SimAPI_Update();
		const EIntSum s5 = sum_e_int("tracked_eint_s5.bin");
		std::cout << "  Σ e_int across save/load: " << s4.sum << " -> " << s5.sum << "\n";
		expect("Σ e_int bit-exact across save/load", s5.ok && s5.sum == s4.sum);
	}

	cudaDeviceSynchronize();
	expect("no CUDA error at the end", cudaGetLastError() == cudaSuccess);

	harness::summary();
	std::cout << "  RESULT: " << (ok ? "PASS" : "FAIL") << std::endl;
	SimAPI_Shutdown();
	return ok ? 0 : 1;
}
