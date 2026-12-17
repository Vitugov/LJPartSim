#include "twolayer_test.h"
#include "harness.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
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

namespace {

constexpr double DOMAIN_EDGE = 75.0;
constexpr int TYPE_A = 0, TYPE_B = 1, TYPE_C = 2;

// Single-site inert cores with distinct masses: A(10), B(20), C(30). C is the
// A+B fusion product. Sigma small so a dense fill does not blow up when LJ is on.
static const char* TL_SUBSTANCES = R"json({
  "version": 5,
  "atoms": [
    { "name": "CoreA", "mass": 10.0, "sigma": 3.0, "epsilon": 40.0, "color": "FF0000", "size": 3.0 },
    { "name": "CoreB", "mass": 20.0, "sigma": 3.0, "epsilon": 40.0, "color": "00FF00", "size": 3.0 },
    { "name": "CoreC", "mass": 30.0, "sigma": 3.4, "epsilon": 40.0, "color": "0000FF", "size": 3.4 }
  ],
  "molecules": [
    { "name": "A", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "FF0000", "size": 3.0,
      "sites": [ { "atom": "CoreA", "x": 0.0, "y": 0.0 } ] },
    { "name": "B", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "00FF00", "size": 3.0,
      "sites": [ { "atom": "CoreB", "x": 0.0, "y": 0.0 } ] },
    { "name": "C", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "0000FF", "size": 3.4,
      "sites": [ { "atom": "CoreC", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

static const char* TL_FUSION = R"json({
  "version": 1,
  "reactions": [
    { "name": "make-c",
      "fusion": { "a": "A", "b": "B", "products": ["C"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0, "deltaE": 0.0 }
  ]
})json";

// ------------------------------------------------------------------------
// Init helpers
// ------------------------------------------------------------------------

static bool set_subs(bool with_fusion) {
    if (SimAPI_SetSubstances(TL_SUBSTANCES) == 0) {
        char buf[512] = {};
        SimAPI_GetLastError(buf, sizeof(buf));
        std::fprintf(stderr, "  SetSubstances failed: %s\n", buf);
        return false;
    }
    if (SimAPI_SetReactions(with_fusion ? TL_FUSION : nullptr) == 0) {
        char buf[512] = {};
        SimAPI_GetLastError(buf, sizeof(buf));
        std::fprintf(stderr, "  SetReactions failed: %s\n", buf);
        return false;
    }
    return true;
}

// two_layers: simulateTwoLayers flag. phys: caller-configured physics.
static bool init_world(bool two_layers, const SimPhysicsSettings& phys, double viewport = 300.0) {
    const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
    SimSettings s{ phys, gen, { 0, two_layers ? 1 : 0, 8192 } };
    if (!SimAPI_Initialize(s)) { std::fprintf(stderr, "  Initialize failed\n"); return false; }
    SimAPI_UpdateCamera(0.0, 0.0, viewport, viewport);
    return true;
}

// Wait (without ticking) for the camera/zone rebuild to land — the paused owner
// applies it asynchronously. DebugDumpMolecules does NOT advance physics.
static bool settle_active(int min_domains) {
    for (int i = 0; i < 300; ++i) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
        if (SimAPI_DebugDumpMolecules(harness::out_path("tl_poll.bin").c_str(), 0) == 1) {
            LmolDump d;
            if (load_lmol_dump(harness::out_path("tl_poll.bin").c_str(), d) &&
                static_cast<int>(d.domains.size()) >= min_domains) {
                return true;
            }
        }
    }
    std::fprintf(stderr, "  settle_active: active set did not reach %d domains\n", min_domains);
    return false;
}

static bool make_zone(int min_dom, int size) {
    const double z1 = min_dom * DOMAIN_EDGE + 0.5;
    const double z2 = (min_dom + size) * DOMAIN_EDGE - 0.5;
    if (SimAPI_SetDomainsConstantActive(z1, z1, z2, z2) != size * size) return false;
    for (int i = 0; i < 8; ++i) {
        SimAPI_Update();
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    return true;
}

// ------------------------------------------------------------------------
// Observation helpers (per layer)
// ------------------------------------------------------------------------

static int layer_mol_count(int layer, const char* path) {
    if (SimAPI_DebugDumpMolecules(path, layer) != 1) return -1;
    LmolDump d;
    if (!load_lmol_dump(path, d)) return -1;
    return static_cast<int>(d.total_molecules());
}

// Count molecules of a given type in a layer.
static int layer_type_count(int layer, int type, const char* path) {
    if (SimAPI_DebugDumpMolecules(path, layer) != 1) return -1;
    LmolDump d;
    if (!load_lmol_dump(path, d)) return -1;
    int n = 0;
    for (const auto& dom : d.domains)
        for (uint16_t t : dom.type) if (static_cast<int>(t) == type) ++n;
    return n;
}

// Mean measured temperature over a world rect on `layer` (-1 if unmeasured).
static float layer_mean_temp(int layer, double x1, double y1, double x2, double y2) {
    float buf[256];
    const int r = SimAPI_GetDomainTemperatures(x1, y1, x2, y2, buf, 256, layer);
    if (r <= 0) return -1.0f;
    double sum = 0.0; int n = 0;
    for (int i = 0; i < r; ++i) if (buf[i] >= 0.0f) { sum += buf[i]; ++n; }
    return n > 0 ? static_cast<float>(sum / n) : -1.0f;
}

// RMS distance of a layer's molecules from their COM (radius of gyration).
static double layer_spread(int layer, const char* path) {
    if (SimAPI_DebugDumpMolecules(path, layer) != 1) return -1.0;
    LmolDump d;
    if (!load_lmol_dump(path, d)) return -1.0;
    double cx = 0, cy = 0; int n = 0;
    for (const auto& dom : d.domains)
        for (size_t i = 0; i < dom.pos.size(); ++i) {
            cx += dom.offset.x * DOMAIN_EDGE + dom.pos[i].x;
            cy += dom.offset.y * DOMAIN_EDGE + dom.pos[i].y;
            ++n;
        }
    if (n == 0) return -1.0;
    cx /= n; cy /= n;
    double s = 0.0;
    for (const auto& dom : d.domains)
        for (size_t i = 0; i < dom.pos.size(); ++i) {
            const double wx = dom.offset.x * DOMAIN_EDGE + dom.pos[i].x;
            const double wy = dom.offset.y * DOMAIN_EDGE + dom.pos[i].y;
            s += (wx - cx) * (wx - cx) + (wy - cy) * (wy - cy);
        }
    return std::sqrt(s / n);
}

// Spawn a compact grid of `type` molecules into `layer` centered in domain
// (0,0), each with a random-ish thermal velocity of magnitude `speed`.
static int spawn_block(int layer, int type, int cols, int rows, double x0, double y0,
                       double step, float speed) {
    std::vector<SpawnMoleculeRequest> reqs;
    reqs.reserve(cols * rows);
    for (int r = 0; r < rows; ++r)
        for (int c = 0; c < cols; ++c) {
            // Deterministic pseudo-angle from the grid index (no Math.random reliance).
            const float ang = static_cast<float>(((r * 7 + c * 13) % 360) * 3.14159265 / 180.0);
            reqs.push_back(SpawnMoleculeRequest{
                type, x0 + c * step, y0 + r * step,
                speed * std::cos(ang), speed * std::sin(ang), 0.0f, 0.0f });
        }
    std::vector<SpawnResult> res(reqs.size());
    return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), res.data(), layer);
}

} // namespace

// ============================================================================
int RunTwoLayerTest(int soakSecs)
{
    std::printf("\n=== Two-layer simulation test (twolayer) ===\n");
    bool ok = true;
    auto expect = [&ok](const char* what, bool cond) {
        std::printf("  %-56s : %s\n", what, cond ? "OK" : "FAIL");
        if (!cond) ok = false;
    };

    // ---- Scene A: layer reject matrix -------------------------------------
    {
        std::printf("  -- Scene A: reject matrix --\n");
        SimPhysicsSettings phys{};
        // A1: one-layer world — layer 1 and 2 must be rejected everywhere.
        if (!set_subs(false) || !init_world(/*two_layers*/ false, phys)) return 1;
        if (!settle_active(9)) { SimAPI_Shutdown(); return 1; }

        SpawnMoleculeRequest req{ TYPE_A, 37.0, 37.0, 0.0f, 0.0f, 0.0f, 0.0f };
        SpawnResult res{};

        // layer 0 accepted (baseline).
        expect("A1 one-layer: spawn layer 0 accepted", SimAPI_SpawnMolecules(&req, 1, &res, 0) == 1);
        // layer 1 rejected (no back plane): return 0 + SPAWN_INVALID_LAYER.
        res.status = -99;
        expect("A1 one-layer: spawn layer 1 rejected", SimAPI_SpawnMolecules(&req, 1, &res, 1) == 0);
        expect("A1 one-layer: spawn layer 1 -> SPAWN_INVALID_LAYER", res.status == SPAWN_INVALID_LAYER);
        // layer 2 always invalid.
        res.status = -99;
        expect("A1 one-layer: spawn layer 2 rejected", SimAPI_SpawnMolecules(&req, 1, &res, 2) == 0);
        expect("A1 one-layer: spawn layer 2 -> SPAWN_INVALID_LAYER", res.status == SPAWN_INVALID_LAYER);

        // The other six methods: layer 1 rejected, layer 0 accepted.
        expect("A1 remove layer 1 rejected", SimAPI_RemoveMolecules(0, 0, 75, 75, 1) == 0);
        expect("A1 remove layer 0 accepted", SimAPI_RemoveMolecules(0, 0, 75, 75, 0) == 1);
        expect("A1 addzone layer 1 rejected", SimAPI_AddThermoZone(0, 0, 75, 75, 3.0f, 0.3f, 1) == -1);
        expect("A1 addzone layer 0 accepted", SimAPI_AddThermoZone(0, 0, 75, 75, 3.0f, 0.3f, 0) >= 0);
        expect("A1 clearrect layer 1 rejected", SimAPI_ClearThermoZonesInRect(0, 0, 75, 75, 1) == -1);
        expect("A1 clearrect layer 0 accepted", SimAPI_ClearThermoZonesInRect(0, 0, 75, 75, 0) >= 0);
        expect("A1 brush layer 1 rejected", SimAPI_SetThermoBrush(1, 37, 37, 30, 3.0f, 0.3f, 1) == 0);
        expect("A1 brush layer 0 accepted", SimAPI_SetThermoBrush(1, 37, 37, 30, 3.0f, 0.3f, 0) == 1);
        expect("A1 hand layer 1 rejected", SimAPI_SetForceHand(1, 37, 37, 30, 100.0f, 1) == 0);
        expect("A1 hand layer 0 accepted", SimAPI_SetForceHand(1, 37, 37, 30, 100.0f, 0) == 1);
        // GetDomainTemperatures: -1 is the invalid-args/bad-layer code; a valid
        // rect on layer 0 returns >=0 or -3 (nothing measured), never -1.
        expect("A1 temps layer 1 rejected", SimAPI_GetDomainTemperatures(0, 0, 75, 75, nullptr, 0, 1) == -1);
        {
            float t;
            expect("A1 temps layer 0 not bad-layer", SimAPI_GetDomainTemperatures(0, 0, 75, 75, &t, 1, 0) != -1);
        }
        expect("A1 dumpmol layer 1 rejected", SimAPI_DebugDumpMolecules(harness::out_path("tl_a.bin").c_str(), 1) == 0);
        expect("A1 dumpmol layer 0 accepted", SimAPI_DebugDumpMolecules(harness::out_path("tl_a.bin").c_str(), 0) == 1);
        SimAPI_Shutdown();

        // A2: two-layer world — layer 2 rejected; layers 0 and 1 accepted.
        if (!set_subs(false) || !init_world(/*two_layers*/ true, phys)) return 1;
        if (!settle_active(9)) { SimAPI_Shutdown(); return 1; }
        expect("A2 two-layer: spawn layer 1 accepted", SimAPI_SpawnMolecules(&req, 1, &res, 1) == 1);
        res.status = -99;
        expect("A2 two-layer: spawn layer 2 rejected", SimAPI_SpawnMolecules(&req, 1, &res, 2) == 0);
        expect("A2 two-layer: spawn layer 2 -> SPAWN_INVALID_LAYER", res.status == SPAWN_INVALID_LAYER);
        expect("A2 two-layer: addzone layer 1 accepted", SimAPI_AddThermoZone(0, 0, 75, 75, 3.0f, 0.3f, 1) >= 0);
        expect("A2 two-layer: addzone layer 2 rejected", SimAPI_AddThermoZone(0, 0, 75, 75, 3.0f, 0.3f, 2) == -1);
        expect("A2 two-layer: dumpmol layer 1 accepted", SimAPI_DebugDumpMolecules(harness::out_path("tl_a.bin").c_str(), 1) == 1);
        SimAPI_Shutdown();
    }

    // ---- Scene B: temperature independence (thermostat per layer) ---------
    // LJ off so ONLY the thermostat moves energy; identical warm blocks in both
    // layers, a hot zone on one layer must not warm the other.
    auto run_temp_scene = [&](const char* tag, int hot_layer, int cold_layer) {
        SimPhysicsSettings phys{};
        if (!set_subs(false) || !init_world(true, phys)) { ok = false; return; }
        if (!settle_active(9)) { SimAPI_Shutdown(); ok = false; return; }
        SimAPI_DebugSetLJInteraction(0);
        SimAPI_SetTemperatureMonitoring(1);
        // Warm blocks (speed 1 -> T ~ 1) in BOTH layers, inside domain (0,0).
        spawn_block(0, TYPE_A, 12, 12, 8.0, 8.0, 5.0, 1.0f);
        spawn_block(1, TYPE_A, 12, 12, 8.0, 8.0, 5.0, 1.0f);
        // Hot thermostat (target 6) on hot_layer's domain (0,0) only.
        SimAPI_AddThermoZone(1.0, 1.0, 74.0, 74.0, 6.0f, 0.5f, hot_layer);
        for (int i = 0; i < 60; ++i) SimAPI_Update();
        const float t_hot  = layer_mean_temp(hot_layer,  1.0, 1.0, 74.0, 74.0);
        const float t_cold = layer_mean_temp(cold_layer, 1.0, 1.0, 74.0, 74.0);
        std::printf("    %s: T(hot L%d)=%.3f  T(cold L%d)=%.3f\n", tag, hot_layer, t_hot, cold_layer, t_cold);
        expect((std::string(tag) + ": heated layer got hot (>3)").c_str(), t_hot > 3.0f);
        expect((std::string(tag) + ": other layer stayed cold (<2)").c_str(), t_cold >= 0.0f && t_cold < 2.0f);
        SimAPI_DebugSetLJInteraction(1);
        SimAPI_SetTemperatureMonitoring(0);
        SimAPI_Shutdown();
    };
    std::printf("  -- Scene B: temperature independence --\n");
    run_temp_scene("B-front-hot", /*hot*/ 0, /*cold*/ 1);
    run_temp_scene("B-back-hot",  /*hot*/ 1, /*cold*/ 0);

    // ---- Scene C: reaction fires once in the BACK layer -------------------
    {
        std::printf("  -- Scene C: back-layer reaction --\n");
        SimPhysicsSettings phys{};
        if (!set_subs(true) || !init_world(true, phys)) return 1;
        if (!settle_active(9)) { SimAPI_Shutdown(); return 1; }
        SimAPI_DebugSetLJInteraction(0);
        // A+B pair within the 4.0 reaction radius, in the BACK layer only.
        SpawnMoleculeRequest pair[2] = {
            { TYPE_A, 37.0, 37.0,  0.1f, 0.0f, 0.0f, 0.0f },
            { TYPE_B, 39.5, 37.0, -0.1f, 0.0f, 0.0f, 0.0f } };
        SpawnResult pres[2] = {};
        expect("C back spawn A+B", SimAPI_SpawnMolecules(pair, 2, pres, 1) == 2);
        // Spawns carry intro-λ; the pair is refractory until the ramp (~33 upd).
        int back_total = 2;
        for (int i = 0; i < 80 && back_total != 1; ++i) {
            SimAPI_Update();
            back_total = layer_mol_count(1, harness::out_path("tl_c_back.bin").c_str());
        }
        const int back_c = layer_type_count(1, TYPE_C, harness::out_path("tl_c_back.bin").c_str());
        const int front_total = layer_mol_count(0, harness::out_path("tl_c_front.bin").c_str());
        std::printf("    back total=%d (C=%d), front total=%d\n", back_total, back_c, front_total);
        expect("C back fused to exactly one molecule", back_total == 1);
        expect("C back product is C", back_c == 1);
        expect("C front layer stayed empty (parallel universes)", front_total == 0);
        SimAPI_DebugSetLJInteraction(1);
        SimAPI_Shutdown();
    }

    // ---- Scene D: self-gravity acts on both layers ------------------------
    {
        std::printf("  -- Scene D: gravity on both layers --\n");
        SimPhysicsSettings phys{};
        phys.fields.cellsPerDomainAxis = fcfg::CELLS_PER_DOMAIN_DEFAULT;
        phys.intermolecularGravity.enabled  = 1;
        phys.intermolecularGravity.initialG = 8.0f;
        phys.intermolecularGravity.epsSoft  = fcfg::GRAVITY_EPS_SOFT_DEFAULT;
        phys.intermolecularGravity.lawP     = 2;
        if (!set_subs(false) || !init_world(true, phys, 900.0)) return 1;
        // Gravity needs a constant-active zone (G13). Zone at domains [4..8)².
        if (!make_zone(4, 4)) { std::fprintf(stderr, "  D: zone failed\n"); SimAPI_Shutdown(); return 1; }
        // LJ ON: gravity pulls the cloud in, LJ repulsion halts it at a stable
        // dense blob (a clearly and durably smaller spread), avoiding the
        // fall-through/re-expand oscillation of a pressureless collapse.
        // A loose cloud in each layer, centered in the zone.
        const double c0 = 4 * DOMAIN_EDGE + 2 * DOMAIN_EDGE;   // ~450 center-ish
        spawn_block(0, TYPE_A, 16, 16, c0 - 90.0, c0 - 90.0, 12.0, 0.0f);
        spawn_block(1, TYPE_A, 16, 16, c0 - 90.0, c0 - 90.0, 12.0, 0.0f);
        for (int i = 0; i < 3; ++i) SimAPI_Update();
        const double s0_front = layer_spread(0, harness::out_path("tl_d_front.bin").c_str());
        const double s0_back  = layer_spread(1, harness::out_path("tl_d_back.bin").c_str());
        for (int i = 0; i < 600; ++i) SimAPI_Update();
        const double s1_front = layer_spread(0, harness::out_path("tl_d_front.bin").c_str());
        const double s1_back  = layer_spread(1, harness::out_path("tl_d_back.bin").c_str());
        std::printf("    front spread %.2f -> %.2f   back spread %.2f -> %.2f\n",
            s0_front, s1_front, s0_back, s1_back);
        // Each layer feels only its own gravity (front's mass can't reach back),
        // so both clouds contract; identical setups contract comparably.
        expect("D front cloud contracted under gravity", s1_front > 0 && s1_front < 0.75 * s0_front);
        expect("D back cloud contracted under gravity", s1_back > 0 && s1_back < 0.75 * s0_back);

        // Back-layer debug harness (Option A: layer-aware DebugDumpFieldAccel +
        // DebugPrepareLJ/RunLJAndDump). The field dump re-runs the fields prep on
        // the BACK plane and must produce a non-trivial gravity acceleration; the
        // LJ pair freezes the back prep and runs one pass on the back layer.
        expect("D back field-accel dump succeeds", SimAPI_DebugDumpFieldAccel(harness::out_path("tl_d_fld1.bin").c_str(), 1) == 1);
        double mean_e = 0.0; int ne = 0;
        {
            LfldDump fld;
            if (load_lfld_dump(harness::out_path("tl_d_fld1.bin").c_str(), fld))
                for (const auto& dom : fld.domains)
                    for (const auto& e : dom.e) { mean_e += std::sqrt(e.x * e.x + e.y * e.y); ++ne; }
            if (ne) mean_e /= ne;
        }
        std::printf("    back mean |gravity accel/G| = %.4f over %d molecules\n", mean_e, ne);
        expect("D back gravity field is non-trivial (>0)", ne > 0 && mean_e > 0.0);
        SimAPI_DebugPrepareLJ(1);
        expect("D back LJ prepare+run+dump succeeds", SimAPI_DebugRunLJAndDump(harness::out_path("tl_d_lj.bin").c_str()) == 1);
        SimAPI_Shutdown();
    }

    // ---- Scene E: save/load round-trip of a two-layer world ---------------
    {
        std::printf("  -- Scene E: two-layer save/load --\n");
        SimPhysicsSettings phys{};
        if (!set_subs(false) || !init_world(true, phys)) return 1;
        if (!settle_active(9)) { SimAPI_Shutdown(); return 1; }
        // Distinct counts per layer so we can tell them apart after Load.
        const int nf = spawn_block(0, TYPE_A, 10, 8, 8.0, 8.0, 6.0, 0.0f);   // 80
        const int nb = spawn_block(1, TYPE_B, 7, 6, 8.0, 8.0, 6.0, 0.0f);    // 42
        for (int i = 0; i < 5; ++i) SimAPI_Update();
        const int f_before = layer_mol_count(0, harness::out_path("tl_e0.bin").c_str());
        const int b_before = layer_mol_count(1, harness::out_path("tl_e1.bin").c_str());
        std::printf("    spawned front=%d back=%d (measured f=%d b=%d)\n", nf, nb, f_before, b_before);
        expect("E save", SimAPI_Save(harness::out_path("tl_save").c_str()) == 1);
        for (int i = 0; i < 200 && SimAPI_SaveInProgress(); ++i)
            std::this_thread::sleep_for(std::chrono::milliseconds(25));
        SimAPI_Shutdown();
        expect("E load", SimAPI_Load(harness::out_path("tl_save").c_str()) == 1);
        SimAPI_UpdateCamera(0.0, 0.0, 300.0, 300.0);
        if (!settle_active(9)) { SimAPI_Shutdown(); ok = false; }
        const int f_after = layer_mol_count(0, harness::out_path("tl_e0.bin").c_str());
        const int b_after = layer_mol_count(1, harness::out_path("tl_e1.bin").c_str());
        std::printf("    after load front=%d back=%d\n", f_after, b_after);
        expect("E front content restored", f_after == f_before && f_before > 0);
        expect("E back content restored", b_after == b_before && b_before > 0);
        // Back keeps simulating after Load: step and stay crash-free with a
        // conserved (closed-world) count.
        for (int i = 0; i < 30; ++i) SimAPI_Update();
        const int b_run = layer_mol_count(1, harness::out_path("tl_e1.bin").c_str());
        expect("E back simulates after load (count conserved)", b_run == b_before);
        SimAPI_Shutdown();
    }

    // ---- Scene G: soak >= soakSecs on a populated two-layer world ---------
    {
        std::printf("  -- Scene G: %ds two-layer soak --\n", soakSecs);
        SimPhysicsSettings phys{};
        if (!set_subs(false) || !init_world(true, phys)) return 1;
        if (!settle_active(9)) { SimAPI_Shutdown(); return 1; }
        spawn_block(0, TYPE_A, 20, 20, 6.0, 6.0, 3.2, 1.5f);
        spawn_block(1, TYPE_B, 20, 20, 6.0, 6.0, 3.2, 1.5f);
        const auto t0 = std::chrono::steady_clock::now();
        long updates = 0;
        while (std::chrono::duration_cast<std::chrono::seconds>(
                   std::chrono::steady_clock::now() - t0).count() < soakSecs) {
            for (int i = 0; i < 50; ++i) SimAPI_Update();
            updates += 50;
        }
        cudaDeviceSynchronize();
        const cudaError_t e = cudaGetLastError();
        std::printf("    soak updates=%ld, cuda=%s\n", updates, cudaGetErrorString(e));
        expect("G soak ran clean (no CUDA error)", e == cudaSuccess);
        expect("G soak advanced", updates > 0);
        SimAPI_Shutdown();
    }

    // ---- Scene H: perf, two-layer vs one-layer (reported, not gated) ------
    {
        std::printf("  -- Scene H: perf two-layer vs one-layer --\n");
        auto time_updates = [&](bool two_layers) -> double {
            SimPhysicsSettings phys{};
            if (!set_subs(false) || !init_world(two_layers, phys)) return -1.0;
            if (!settle_active(9)) { SimAPI_Shutdown(); return -1.0; }
            spawn_block(0, TYPE_A, 24, 24, 6.0, 6.0, 2.8, 1.0f);   // identical front
            if (two_layers) spawn_block(1, TYPE_A, 24, 24, 6.0, 6.0, 2.8, 1.0f);
            for (int i = 0; i < 30; ++i) SimAPI_Update();          // warmup
            cudaDeviceSynchronize();
            const auto t0 = std::chrono::steady_clock::now();
            const int N = 200;
            for (int i = 0; i < N; ++i) SimAPI_Update();
            cudaDeviceSynchronize();
            const double ms = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count() / N;
            SimAPI_Shutdown();
            return ms;
        };
        const double one = time_updates(false);
        const double two = time_updates(true);
        std::printf("    one-layer %.3f ms/upd, two-layer %.3f ms/upd, ratio %.2fx\n",
            one, two, (one > 0 ? two / one : 0.0));
        // Not a gate — just a sanity band so a wild regression is visible.
        expect("H both timings measured", one > 0 && two > 0);
    }

    std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
