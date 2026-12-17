#include "mech_test.h"
#include "harness.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>
#include <cuda_runtime.h>
#include "orchestration/api/sim_api.h"
#include "shared_structures.h"
#include "common/worldgen_json.h"
#include "common/dump_formats.h"
#include "common/meter_file.h"
#include "common/bond_dump.h"
#include "common/scenario_utils.h"
#include "core/configs/mech_config.h"

using namespace particle_craft::core::shared;
namespace mech_cfg = particle_craft::core::config::mech;

namespace {

constexpr double DOMAIN_EDGE = 75.0;
constexpr int TYPE_A = 0;
constexpr int TYPE_B = 1;
constexpr int TYPE_R = 2;   // two-site rotor (torque receiver for axis scenes)
constexpr int TYPE_C = 3;   // A+B fusion product (decay scenes)
// Scene S (bonds x mech) runs on the SHIPPED substances.json instead of
// the local catalog — the bond lattice filler needs a bondable type.
constexpr int BOND_FILL_TYPE = 3;   // water (single-site), the bond-scene default

// mech v2: ONE creation export. The v1 kinds are presets of it — the tests
// keep the old vocabulary through these local wrappers.
//   axis   = anchor {X,Y} + a payload of one type in BOTH layers
//   pin    = no anchor    + the same twin payloads
//   portal = full anchor  + NO payloads + an aperture circle
static constexpr int MECH_MASK_XY  = 1 | 2;
static constexpr int MECH_MASK_ALL = 1 | 2 | 4;
static constexpr int MECH_NO_PAYLOAD_ID = -1;

// mech.json schema tag — keep in sync with mech_persistence.cpp (the file is
// rejected loudly across versions, so the test asserts the CURRENT one and
// downgrades to the previous one to exercise the reject).
static const char* MECH_JSON_VERSION_TAG = "\"version\": 4";
static const char* MECH_JSON_OLD_TAG     = "\"version\": 3";

static int add_axis(double cx, double cy, int type, float theta0 = 0.0f) {
    return SimAPI_AddMechBody(cx, cy, theta0, MECH_MASK_XY, type, type, 0.0f);
}
static int add_pin(double cx, double cy, int type, float theta0 = 0.0f) {
    return SimAPI_AddMechBody(cx, cy, theta0, 0, type, type, 0.0f);
}
// A static tunnel of the v1 tests: the circle inscribed in the old rect.
static int add_portal(double cx, double cy, double d) {
    return SimAPI_AddMechBody(cx, cy, 0.0f, MECH_MASK_ALL,
                              MECH_NO_PAYLOAD_ID, MECH_NO_PAYLOAD_ID,
                              static_cast<float>(d));
}

// Single-site inert cores + a two-site rotor (mech bodies are ordinary
// catalog molecules; the rotor's off-center sites receive LJ torque) + the
// C fusion product for the decay scenes.
static const char* MECH_SUBSTANCES = R"json({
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
    { "name": "R", "momentOfInertia": 160.0, "bondable": false, "c": 1, "color": "FFFF00", "size": 8.0,
      "sites": [ { "atom": "CoreB", "x": -2.0, "y": 0.0 },
                 { "atom": "CoreB", "x":  2.0, "y": 0.0 } ] },
    { "name": "C", "momentOfInertia": 0.0, "bondable": false, "c": 1, "color": "0000FF", "size": 3.4,
      "sites": [ { "atom": "CoreC", "x": 0.0, "y": 0.0 } ] }
  ]
})json";

// Fusion rule on the PIN's type: A + B -> C (radius 4, always fires).
static const char* MECH_FUSION = R"json({
  "version": 1,
  "reactions": [
    { "name": "make-c",
      "fusion": { "a": "A", "b": "B", "products": ["C"] },
      "reactionRadius": 4.0, "activationEnergy": 0.0, "probability": 1.0, "deltaE": 0.0 }
  ]
})json";

static bool set_subs(bool with_fusion = false) {
    if (SimAPI_SetSubstances(MECH_SUBSTANCES) == 0) {
        char buf[512] = {};
        SimAPI_GetLastError(buf, sizeof(buf));
        std::fprintf(stderr, "  SetSubstances failed: %s\n", buf);
        return false;
    }
    if (SimAPI_SetReactions(with_fusion ? MECH_FUSION : nullptr) == 0) {
        char buf[512] = {};
        SimAPI_GetLastError(buf, sizeof(buf));
        std::fprintf(stderr, "  SetReactions failed: %s\n", buf);
        return false;
    }
    return true;
}

static bool init_world(bool two_layers, double viewport = 300.0,
                       bool open_boundary = false, double cx = 0.0, double cy = 0.0) {
    SimPhysicsSettings phys{};
    const auto gen = createWorldGenSettings(EmptyStrategyParameters{});
    SimSettings s{ phys, gen, { 0, two_layers ? 1 : 0, 8192, open_boundary ? 1 : 0 } };
    if (!SimAPI_Initialize(s)) { std::fprintf(stderr, "  Initialize failed\n"); return false; }
    SimAPI_UpdateCamera(cx, cy, viewport, viewport);
    // Let the paused owner apply the camera rebuild (mech adds validate
    // residency against the applied active set).
    for (int i = 0; i < 100; ++i) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
        if (!two_layers) return true;   // no residency probe needed (all rejects)
        const int probe = add_portal(cx + 32.5, cy + 32.5, 55.0);
        if (probe > 0) {
            // Probe succeeded -> the active set is live; drop the probe object.
            SimAPI_RemoveMechObject(probe);
            return true;
        }
    }
    std::fprintf(stderr, "  init_world: active set never became resident for mech adds\n");
    return false;
}

// Sticky error must be non-empty after a reject.
static bool sticky_error_set() {
    char buf[256] = {};
    SimAPI_GetLastError(buf, sizeof(buf));
    return buf[0] != '\0';
}

// Total molecules in a layer (via the LMOL dump; does not advance physics).
// All dump helpers route their artifact names through harness::out_path
// (P0.4) — callsites keep passing bare names.
static int layer_mol_count(int layer, const char* path) {
    const std::string p = harness::out_path(path);
    if (SimAPI_DebugDumpMolecules(p.c_str(), layer) != 1) return -1;
    LmolDump d;
    if (!load_lmol_dump(p.c_str(), d)) return -1;
    return static_cast<int>(d.total_molecules());
}

// The LMOL type field is the RAW MolType word: bit 15 = REACTION_BLOCKED
// ("bit A"), written per update parity for mech twins (tracked design §4).
// Type comparisons mask it; the cross-layer bit-identity compare does too
// (the two layers' twins deliberately DIFFER in bit A every update).
static constexpr uint16_t TYPE_INDEX_MASK = 0x7FFF;

// Count molecules of a given type in a layer.
static int layer_type_count(int layer, int type, const char* path) {
    const std::string p = harness::out_path(path);
    if (SimAPI_DebugDumpMolecules(p.c_str(), layer) != 1) return -1;
    LmolDump d;
    if (!load_lmol_dump(p.c_str(), d)) return -1;
    int n = 0;
    for (const auto& dom : d.domains)
        for (uint16_t t : dom.type) if (static_cast<int>(t & TYPE_INDEX_MASK) == type) ++n;
    return n;
}

// Bit-compare the {position, type} multisets of both layers (order-free).
static bool layers_bit_identical(const char* pa, const char* pb) {
    const std::string a_path = harness::out_path(pa);
    const std::string b_path = harness::out_path(pb);
    if (SimAPI_DebugDumpMolecules(a_path.c_str(), 0) != 1) return false;
    if (SimAPI_DebugDumpMolecules(b_path.c_str(), 1) != 1) return false;
    LmolDump a, b;
    if (!load_lmol_dump(a_path.c_str(), a) || !load_lmol_dump(b_path.c_str(), b)) return false;
    std::vector<std::tuple<int, int, uint32_t, uint32_t, uint16_t>> sa, sb;
    auto collect = [](const LmolDump& d, auto& out) {
        for (const auto& dom : d.domains)
            for (size_t i = 0; i < dom.pos.size(); ++i)
                out.emplace_back(dom.offset.x, dom.offset.y,
                    reinterpret_cast<const uint32_t&>(dom.pos[i].x),
                    reinterpret_cast<const uint32_t&>(dom.pos[i].y),
                    static_cast<uint16_t>(dom.type[i] & TYPE_INDEX_MASK));
    };
    collect(a, sa); collect(b, sb);
    std::sort(sa.begin(), sa.end());
    std::sort(sb.begin(), sb.end());
    return sa == sb;
}

static void run_updates(int n) {
    for (int i = 0; i < n; ++i) SimAPI_Update();
}

// State of the (unique) molecule of `type` in `layer`: world position,
// velocity, angular velocity (decoded) + raw bits for cross-layer compares.
struct BodyProbe {
    bool   found = false;
    double wx = 0.0, wy = 0.0;
    float2 vel{ 0.0f, 0.0f };
    uint32_t angvel_raw = 0;   // f32 bits (LMOL v3)
    uint32_t pos_bits_x = 0, pos_bits_y = 0;
    float  angvel = 0.0f;
};
static BodyProbe probe_body(int layer, int type, const char* path) {
    BodyProbe out;
    const std::string p = harness::out_path(path);
    if (SimAPI_DebugDumpMolecules(p.c_str(), layer) != 1) return out;
    LmolDump d;
    if (!load_lmol_dump(p.c_str(), d)) return out;
    for (const auto& dom : d.domains)
        for (size_t i = 0; i < dom.pos.size(); ++i)
            if (static_cast<int>(dom.type[i] & TYPE_INDEX_MASK) == type) {
                out.found = true;
                out.wx = dom.offset.x * DOMAIN_EDGE + dom.pos[i].x;
                out.wy = dom.offset.y * DOMAIN_EDGE + dom.pos[i].y;
                out.vel = dom.vel[i];
                out.angvel_raw = dom.angvel_raw[i];
                out.pos_bits_x = reinterpret_cast<const uint32_t&>(dom.pos[i].x);
                out.pos_bits_y = reinterpret_cast<const uint32_t&>(dom.pos[i].y);
                out.angvel = f32_bits_to_float(dom.angvel_raw[i]);
                return out;
            }
    return out;
}

// Grid of TYPE_A molecules with deterministic pseudo-thermal velocities.
static int spawn_gas(int layer, int cols, int rows, double x0, double y0,
                     double step, float speed) {
    std::vector<SpawnMoleculeRequest> reqs;
    reqs.reserve(cols * rows);
    for (int r = 0; r < rows; ++r)
        for (int c = 0; c < cols; ++c) {
            const float ang = static_cast<float>(((r * 7 + c * 13) % 360) * 3.14159265 / 180.0);
            reqs.push_back(SpawnMoleculeRequest{ TYPE_A,
                x0 + c * step, y0 + r * step,
                speed * std::cos(ang), speed * std::sin(ang), 0.0f, 0.0f });
        }
    std::vector<SpawnResult> res(reqs.size());
    return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), res.data(), layer);
}

// Horizontal bombardment stream: single-file row of TYPE_A molecules moving
// with velocity (vx, 0), placed at (x0 - k*step, y).
static int spawn_stream(int layer, int count, double x0, double y, double step,
                        float vx) {
    std::vector<SpawnMoleculeRequest> reqs;
    reqs.reserve(count);
    for (int k = 0; k < count; ++k)
        reqs.push_back(SpawnMoleculeRequest{ TYPE_A, x0 - k * step, y, vx, 0.0f, 0.0f, 0.0f });
    std::vector<SpawnResult> res(reqs.size());
    return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()), res.data(), layer);
}

// Wait for the paused owner to apply a camera rebuild: poll until the layer-0
// dump reflects at least `min_domains` domains.
static bool settle_active(int min_domains) {
    const std::string poll = harness::out_path("mech_poll.bin");
    for (int i = 0; i < 300; ++i) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
        if (SimAPI_DebugDumpMolecules(poll.c_str(), 0) == 1) {
            LmolDump d;
            if (load_lmol_dump(poll.c_str(), d) &&
                static_cast<int>(d.domains.size()) >= min_domains) return true;
        }
    }
    return false;
}

// FNV-1a digest of a file (the fixture's human-readable identity).
static uint64_t file_digest(const std::string& path, size_t& bytes_out) {
    std::FILE* f = std::fopen(path.c_str(), "rb");
    bytes_out = 0;
    if (f == nullptr) return 0;
    uint64_t h = 1469598103934665603ull;
    unsigned char buf[8192];
    size_t n = 0;
    while ((n = std::fread(buf, 1, sizeof(buf), f)) > 0) {
        for (size_t i = 0; i < n; ++i) { h ^= buf[i]; h *= 1099511628211ull; }
        bytes_out += n;
    }
    std::fclose(f);
    return h;
}

} // namespace

// ============================================================================
// Bit fixture (`mech fixture <tag>`) — see mech_test.h. ONE fixed scene, a
// fixed update count, dumps + digests. Compare two tags byte-for-byte.
// ============================================================================
int RunMechFixture(const char* tag, int mode)
{
    const bool with_drive = (mode >= 1);
    const bool mobile_portal = (mode == 2);
    std::printf("\n=== Mech bit fixture (tag %s%s%s) ===\n", tag,
                with_drive ? ", drive" : "", mobile_portal ? ", mobile portal" : "");
    if (!set_subs()) return 1;
    if (!init_world(true)) return 1;

    const int aid = add_axis(30.0, 30.0, TYPE_R);
    const int pid = add_pin(45.0, 45.0, TYPE_B);
    // The aperture is either the static one (full anchor, no matter) or a
    // MOBILE portal: a single-payload carrier on a rail, driven along X.
    const int tid = mobile_portal
        ? SimAPI_AddMechBody(20.0, 55.0, 0.0f, 2 | 4, TYPE_B, MECH_NO_PAYLOAD_ID, 24.0f)
        : add_portal(37.5, 37.5, 59.0);
    if (aid <= 0 || pid <= 0 || tid <= 0) {
        std::fprintf(stderr, "  fixture: object creation failed (%d %d %d)\n", aid, pid, tid);
        SimAPI_Shutdown();
        return 1;
    }
    if (spawn_gas(0, 10, 10, 12.0, 12.0, 3.6, 2.5f) != 100 ||
        spawn_gas(1, 6, 6, 20.0, 20.0, 4.0, 1.5f) != 36) {
        std::fprintf(stderr, "  fixture: gas spawn failed\n");
        SimAPI_Shutdown();
        return 1;
    }
    // The drive variant exercises the regulator inside the same scene (its
    // torque fights the gas impacts) — two runs must still match byte for byte.
    if (with_drive && SimAPI_SetMechDrive(aid, 3, 2.0f, 320.0f) != 1) {
        std::fprintf(stderr, "  fixture: SetMechDrive failed\n");
        SimAPI_Shutdown();
        return 1;
    }
    run_updates(200);

    int rc = 0;
    for (int layer = 0; layer < 2; ++layer) {
        const std::string path = harness::out_path(
            std::string(tag) + "_" + std::to_string(layer) + ".bin");
        if (SimAPI_DebugDumpMolecules(path.c_str(), layer) != 1) {
            std::fprintf(stderr, "  fixture: dump of layer %d failed\n", layer);
            rc = 1;
            continue;
        }
        size_t bytes = 0;
        const uint64_t h = file_digest(path, bytes);
        std::printf("  layer %d: %zu bytes, digest %016llx  (%s)\n",
                    layer, bytes, static_cast<unsigned long long>(h), path.c_str());
    }
    SimAPI_Shutdown();
    std::printf("  RESULT: %s\n", rc == 0 ? "PASS" : "FAIL");
    return rc;
}

// ============================================================================
int RunMechTest(int soakSecs, bool soakOnly)
{
    std::printf("\n=== Mech objects test (mech) ===\n");
    bool ok = true;
    auto expect = [&ok](const char* what, bool cond) {
        std::printf("  %-58s : %s\n", what, cond ? "OK" : "FAIL");
        harness::check(cond, what);   // recorded for harness::summary()
        if (!cond) ok = false;
    };

    if (!set_subs()) return 1;

    // ---- Scene A: reject matrix -------------------------------------------
    if (!soakOnly) {
        std::printf("  -- Scene A: reject matrix --\n");

        // A1: one-layer world — v2 step 7: only the INTER-LAYER parts are
        // rejected (a back payload, an aperture); single-payload bodies live.
        if (!init_world(false)) return 1;
        SimAPI_ClearLastError();
        expect("one-layer: aperture rejected", add_portal(32.5, 32.5, 55.0) == 0);
        expect("one-layer: sticky error set", sticky_error_set());
        SimAPI_ClearLastError();
        expect("one-layer: twin (two-payload) axis rejected", add_axis(30, 30, TYPE_A) == 0);
        expect("one-layer: twin pin rejected", add_pin(30, 30, TYPE_A) == 0);
        expect("one-layer: unknown id remove is still 0", SimAPI_RemoveMechObject(1) == 0);
        SimAPI_Shutdown();

        // A2: two-layer world — parameter validation + happy path + caps.
        if (!init_world(true)) return 1;
        expect("tunnel rect > domain per side rejected",
               add_portal(30.0, 30.0, DOMAIN_EDGE + 10.0) == 0);
        expect("tunnel far outside the active set rejected",
               add_portal(10025.0, 10025.0, 50.0) == 0);
        const int t1 = add_portal(32.5, 32.5, 55.0);
        expect("valid tunnel accepted (id > 0)", t1 > 0);
        expect("axis with invalid type rejected", add_axis(30, 30, 99) == 0);
        expect("axis outside the active set rejected",
               add_axis(10000, 10000, TYPE_A) == 0);
        const int a1 = add_axis(30.0, 30.0, TYPE_A);
        const int p1 = add_pin(40.0, 40.0, TYPE_A);
        expect("valid axis + pin accepted, ids monotonic", a1 > t1 && p1 > a1);
        expect("remove unknown id -> 0", SimAPI_RemoveMechObject(999999) == 0);
        expect("remove axis -> 1", SimAPI_RemoveMechObject(a1) == 1);
        expect("remove axis again -> 0", SimAPI_RemoveMechObject(a1) == 0);
        run_updates(3);   // M5: drain the condemned axis before the fill loop

        // Registry caps: fill the body registry, then overflow loudly.
        int added = 0;
        std::vector<int> ids;
        for (int i = 0; i < mech_cfg::MAX_BODIES + 4; ++i) {
            const int id = add_pin(10.0 + (i % 8) * 5.0, 10.0 + (i / 8) * 5.0, TYPE_A);
            if (id > 0) { ++added; ids.push_back(id); } else break;
        }
        // mech v2: ONE registry, ONE id space — the tunnel t1 (a payload-less
        // aperture body) and the pin p1 already occupy two slots.
        expect("body registry fills to MAX_BODIES exactly",
               added == mech_cfg::MAX_BODIES - 2);
        SimAPI_ClearLastError();
        expect("body overflow -> 0", add_pin(15, 15, TYPE_A) == 0);
        expect("body overflow sets sticky error", sticky_error_set());
        // M5: body removal is asynchronous (the condemned body drains at the
        // next update boundary; the mirror publish frees the slot) — step the
        // sim before reusing the registry slot.
        expect("remove accepted", SimAPI_RemoveMechObject(ids[0]) == 1);
        run_updates(3);
        expect("freed slot is reusable after the drain", add_pin(20, 20, TYPE_A) > 0);
        SimAPI_Shutdown();
    }

    // ---- Scene B: persistence round-trip -----------------------------------
    if (!soakOnly) {
        std::printf("  -- Scene B: mech.json save/load round-trip --\n");
        if (!init_world(true)) return 1;
        const int t1 = add_portal(32.5, 32.5, 55.0);
        const int a1 = add_axis(30.0, 30.0, TYPE_A);
        const int p1 = add_pin(40.0, 40.0, TYPE_A);
        expect("objects created for the round-trip", t1 > 0 && a1 > 0 && p1 > 0);

        const std::string save_dir = harness::out_path("mech_save_test");
        expect("save succeeded", SimAPI_Save(save_dir.c_str()) == 1);
        for (int i = 0; i < 300 && SimAPI_SaveInProgress() == 1; ++i)
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        expect("mech.json travels with the save",
               std::filesystem::exists(std::filesystem::path(save_dir) / "mech.json"));

        // mech v2: ONE body list, schema v3 — the tunnel became a payload-less
        // aperture body, so the separate "tunnels" array must be gone.
        {
            std::ifstream f(std::filesystem::path(save_dir) / "mech.json");
            std::stringstream ss; ss << f.rdbuf();
            const std::string text = ss.str();
            expect("mech.json is the current schema",
                   text.find(MECH_JSON_VERSION_TAG) != std::string::npos);
            expect("mech.json has ONE body list (no separate tunnels array)",
                   text.find("\"tunnels\"") == std::string::npos);
            expect("mech.json carries the aperture diameter",
                   text.find("\"aperture_d\"") != std::string::npos);
            expect("mech.json carries a type per layer",
                   text.find("\"type_front\"") != std::string::npos &&
                   text.find("\"type_back\"") != std::string::npos);
        }

        expect("load succeeded", SimAPI_Load(save_dir.c_str()) == 1);
        SimAPI_UpdateCamera(0.0, 0.0, 300.0, 300.0);
        std::this_thread::sleep_for(std::chrono::milliseconds(300));
        expect("loaded: axis exists (remove -> 1)", SimAPI_RemoveMechObject(a1) == 1);
        expect("loaded: removed axis is gone (remove -> 0)", SimAPI_RemoveMechObject(a1) == 0);
        expect("loaded: tunnel exists (remove -> 1)", SimAPI_RemoveMechObject(t1) == 1);
        expect("loaded: unknown id still 0", SimAPI_RemoveMechObject(999999) == 0);
        // The id counter continues past the loaded maximum (ids never reused).
        int fresh = 0;
        for (int i = 0; i < 100; ++i) {
            fresh = add_axis(35.0, 35.0, TYPE_A);
            if (fresh != 0) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        expect("loaded: new id continues past the saved maximum", fresh > p1);
        SimAPI_Shutdown();

        // An OLDER mech.json is rejected LOUDLY, without migration:
        // the world still loads (matter is intact), the registry stays empty.
        {
            const std::filesystem::path mech_json =
                std::filesystem::path(save_dir) / "mech.json";
            std::string text;
            { std::ifstream f(mech_json); std::stringstream ss; ss << f.rdbuf(); text = ss.str(); }
            const size_t at = text.find(MECH_JSON_VERSION_TAG);
            expect("saved mech.json found for the downgrade", at != std::string::npos);
            if (at != std::string::npos) {
                text.replace(at, std::strlen(MECH_JSON_VERSION_TAG), MECH_JSON_OLD_TAG);
            }
            { std::ofstream f(mech_json); f << text; }
            expect("world with an outdated mech.json still loads",
                   SimAPI_Load(save_dir.c_str()) == 1);
            SimAPI_UpdateCamera(0.0, 0.0, 300.0, 300.0);
            std::this_thread::sleep_for(std::chrono::milliseconds(300));
            expect("outdated mech.json rejected: registry is empty",
                   SimAPI_RemoveMechObject(p1) == 0);
            SimAPI_Shutdown();
        }
    }

    // ---- Scene C: twins + rebind survive updates / camera pan / save-load ---
    if (!soakOnly) {
        std::printf("  -- Scene C: twins + rebind (updates, pan, save/load) --\n");
        if (!init_world(true)) return 1;
        const int a1 = add_axis(30.0, 30.0, TYPE_A);
        const int p1 = add_pin(45.0, 45.0, TYPE_A);
        expect("axis + pin created", a1 > 0 && p1 > 0);
        expect("twins spawned into both layers (2 + 2)",
               layer_mol_count(0, "mech_c0.bin") == 2 &&
               layer_mol_count(1, "mech_c1.bin") == 2);

        run_updates(20);
        expect("after 20 updates: twins still present in both layers",
               layer_mol_count(0, "mech_c0.bin") == 2 &&
               layer_mol_count(1, "mech_c1.bin") == 2);
        expect("twin pairs bit-identical across layers",
               layers_bit_identical("mech_c0.bin", "mech_c1.bin"));

        // Camera pan away (home domain pages out -> bodies dormant), updates
        // while away, then back (page-in -> rebind re-finds from storage).
        SimAPI_UpdateCamera(5000.0, 5000.0, 300.0, 300.0);
        settle_active(1);
        run_updates(5);
        SimAPI_UpdateCamera(0.0, 0.0, 300.0, 300.0);
        expect("camera returned (active set settled)", settle_active(1));
        run_updates(10);
        expect("after pan away + back: twins alive in both layers",
               layer_mol_count(0, "mech_c0.bin") == 2 &&
               layer_mol_count(1, "mech_c1.bin") == 2);
        expect("after pan: pairs still bit-identical",
               layers_bit_identical("mech_c0.bin", "mech_c1.bin"));

        // Save / load round-trip: twins in the content, registry from mech.json,
        // rebind re-finds them; the world keeps stepping.
        const std::string save_dir = harness::out_path("mech_save_step3");
        expect("save succeeded", SimAPI_Save(save_dir.c_str()) == 1);
        for (int i = 0; i < 300 && SimAPI_SaveInProgress() == 1; ++i)
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        expect("load succeeded", SimAPI_Load(save_dir.c_str()) == 1);
        SimAPI_UpdateCamera(0.0, 0.0, 300.0, 300.0);
        expect("loaded: active set settled", settle_active(1));
        run_updates(10);
        expect("loaded: twins alive in both layers",
               layer_mol_count(0, "mech_c0.bin") == 2 &&
               layer_mol_count(1, "mech_c1.bin") == 2);
        expect("loaded: pairs bit-identical",
               layers_bit_identical("mech_c0.bin", "mech_c1.bin"));
        expect("loaded: axis still known to the registry",
               SimAPI_RemoveMechObject(a1) == 1);
        SimAPI_Shutdown();
    }

    // ---- Scene C2: E4 parity tripwire (bit A alternation) -------------------
    // The half-rate mechanism ITSELF, no reaction stochastics: bit A
    // (REACTION_BLOCKED) of a healthy twin is a pure function of
    // (update_index, layer) — front eligible on even updates, back on odd.
    // Asserts: the front bit FLIPS between consecutive updates, and front
    // vs back always differ (exactly one eligible twin per update).
    // Added at 4A step 8 (owner verdict): a begin-context of update_index 0
    // pinned the parity to "front always" from step 6 and NO gate saw it —
    // the parity-agnostic scene F (step 3) is insensitive to a constant
    // parity by construction; this leg covers that hole pointwise.
    if (!soakOnly) {
        std::printf("  -- Scene C2: E4 parity tripwire (bit A alternates) --\n");
        if (!init_world(true)) return 1;
        const int pid = add_pin(30.0, 30.0, TYPE_B);
        expect("pin created", pid > 0);
        run_updates(4);   // settle: registry refreshed, twins classified ALIVE

        // Raw bit 15 of the unique TYPE_B molecule of `layer` (-1 = absent).
        auto twin_bit_a = [](int layer, const char* tag) -> int {
            const std::string p = harness::out_path(tag);
            if (SimAPI_DebugDumpMolecules(p.c_str(), layer) != 1) return -1;
            LmolDump d;
            if (!load_lmol_dump(p.c_str(), d)) return -1;
            for (const auto& dom : d.domains)
                for (uint16_t t : dom.type)
                    if (static_cast<int>(t & TYPE_INDEX_MASK) == TYPE_B)
                        return (t & 0x8000u) != 0 ? 1 : 0;
            return -1;
        };

        const int f0 = twin_bit_a(0, "mech_c2_f.bin");
        const int b0 = twin_bit_a(1, "mech_c2_b.bin");
        run_updates(1);
        const int f1 = twin_bit_a(0, "mech_c2_f.bin");
        const int b1 = twin_bit_a(1, "mech_c2_b.bin");
        run_updates(1);
        const int f2 = twin_bit_a(0, "mech_c2_f.bin");
        std::printf("    bit A: front %d -> %d -> %d, back %d -> %d\n", f0, f1, f2, b0, b1);
        expect("twins present for the parity probe",
               f0 >= 0 && b0 >= 0 && f1 >= 0 && b1 >= 0 && f2 >= 0);
        expect("bit A of the front twin FLIPS between consecutive updates",
               f0 != f1 && f1 != f2);
        expect("exactly one eligible twin per update (front != back)",
               f0 != b0 && f1 != b1);
        expect("cleanup: pin removed", SimAPI_RemoveMechObject(pid) == 1);
        SimAPI_Shutdown();
    }

    // ---- Scene D: axis — coupled rotation, pinned center -------------------
    if (!soakOnly) {
        std::printf("  -- Scene D: axis (coupled rotation, pinned center) --\n");
        if (!init_world(true)) return 1;
        const int aid = add_axis(30.0, 30.0, TYPE_R);
        expect("axis (rotor) created", aid > 0);
        run_updates(2);
        const BodyProbe before = probe_body(0, TYPE_R, "mech_d.bin");
        expect("axis found before bombardment", before.found);

        // Tangential bombardment in the FRONT layer only: the stream passes
        // ABOVE the center, so the impacts torque the rotor. First molecule
        // starts ~0.5 units from contact (site at x=28, contact ~3).
        spawn_stream(0, 8, 24.5, 31.6, 4.0, 3.0f);
        run_updates(100);

        const BodyProbe f = probe_body(0, TYPE_R, "mech_d0.bin");
        const BodyProbe b = probe_body(1, TYPE_R, "mech_d1.bin");
        expect("axis alive in both layers", f.found && b.found);
        expect("asymmetric bombardment spins the axis",
               std::fabs(f.angvel) > 1e-3f);
        expect("center did not drift (exact spawn bits)",
               f.pos_bits_x == before.pos_bits_x && f.pos_bits_y == before.pos_bits_y);
        expect("center velocity stays exactly zero",
               f.vel.x == 0.0f && f.vel.y == 0.0f);
        expect("twins bit-identical (pose + spin)",
               f.pos_bits_x == b.pos_bits_x && f.pos_bits_y == b.pos_bits_y &&
               f.angvel_raw == b.angvel_raw);
        SimAPI_Shutdown();

        // Coupling proof: bombard ONLY the BACK layer — the FRONT twin spins.
        if (!init_world(true)) return 1;
        expect("axis re-created (back bombardment)", add_axis(30.0, 30.0, TYPE_R) > 0);
        run_updates(2);
        spawn_stream(1, 8, 24.5, 31.6, 4.0, 3.0f);
        run_updates(100);
        const BodyProbe f2 = probe_body(0, TYPE_R, "mech_d0.bin");
        const BodyProbe b2 = probe_body(1, TYPE_R, "mech_d1.bin");
        expect("back-only bombardment spins the FRONT twin (coupling)",
               f2.found && std::fabs(f2.angvel) > 1e-3f);
        expect("twins spin bit-identically", f2.angvel_raw == b2.angvel_raw);
        SimAPI_Shutdown();
    }

    // ---- Scene E: pin — coupled translation + domain crossing ---------------
    if (!soakOnly) {
        std::printf("  -- Scene E: pin (coupled translation, domain crossing) --\n");
        if (!init_world(true)) return 1;
        const int pid = add_pin(72.0, 37.0, TYPE_B);
        expect("pin created near the domain edge", pid > 0);
        run_updates(2);
        const BodyProbe before = probe_body(0, TYPE_B, "mech_e.bin");
        expect("pin found before the push", before.found);

        // Front-layer stream pushes the pin to the right, across x = 75.
        spawn_stream(0, 12, 66.0, 37.0, 3.6, 5.0f);
        run_updates(300);

        const BodyProbe f = probe_body(0, TYPE_B, "mech_e0.bin");
        const BodyProbe b = probe_body(1, TYPE_B, "mech_e1.bin");
        expect("pin alive in both layers after the push", f.found && b.found);
        expect("front stream moved the pin", f.wx > before.wx + 1.0);
        expect("pin crossed the domain border (handle survived)",
               f.wx >= DOMAIN_EDGE);
        expect("back twin moved synchronously (bit-identical)",
               f.pos_bits_x == b.pos_bits_x && f.pos_bits_y == b.pos_bits_y);
        expect("pin registry entry still alive", SimAPI_RemoveMechObject(pid) == 1);
        SimAPI_Shutdown();
    }

    // ---- Scene E2: pin dies past an open boundary ---------------------------
    if (!soakOnly) {
        std::printf("  -- Scene E2: pin flies past an open boundary and dies --\n");
        // Camera at (410, 40), viewport 150 -> active domains x in [4..6]; the
        // left side of domain 4 (x = 300) has NO neighbor, and the open world
        // has no frozen skin — a molecule crossing it simply vanishes.
        if (!init_world(true, 150.0, /*open*/ true, 410.0, 40.0)) return 1;
        const int pid = add_pin(302.0, 40.0, TYPE_B);
        expect("pin created 2 units from the open edge", pid > 0);
        run_updates(2);
        // Push it LEFT across x = 300 (the pushers vanish there too).
        std::vector<SpawnMoleculeRequest> reqs;
        for (int k = 0; k < 12; ++k)
            reqs.push_back(SpawnMoleculeRequest{ TYPE_A, 308.0 + k * 3.6, 40.0,
                -5.0f, 0.0f, 0.0f, 0.0f });
        std::vector<SpawnResult> res(reqs.size());
        expect("pusher stream spawned",
               SimAPI_SpawnMolecules(reqs.data(), 12, res.data(), 0) == 12);
        run_updates(400);
        expect("pin vanished from BOTH layers (coupled twins cross together)",
               layer_type_count(0, TYPE_B, "mech_e2_0.bin") == 0 &&
               layer_type_count(1, TYPE_B, "mech_e2_1.bin") == 0);
        // Coupled twins cross the open boundary TOGETHER -> both entries go
        // stale in ONE update -> the pair parks as a DORMANT zombie (the
        // documented benign misclassification: tracked design §3 item 3 /
        // constitution §1a; declared shift TZ §5.5 at 4A step 8). The
        // pre-ring staggered trailing anchors read a "exactly one stale"
        // transient and misclassified the PAIR loss as a single loss
        // (DYING -> auto-drain) — an order artifact, not the contract.
        // RemoveMechObject CURES the zombie (returns 1). The pair id stays
        // quarantined as a tombstone — the ACCEPTED bounded leak (one id per
        // pathological event, 4k pool); id reuse is deliberately NOT asserted.
        expect("open-boundary pair loss parks as a zombie; remove cures it",
               SimAPI_RemoveMechObject(pid) == 1);
        expect("cured zombie is gone (second remove -> 0)",
               SimAPI_RemoveMechObject(pid) == 0);
        SimAPI_Shutdown();
    }

    // ---- Scene F: reaction decay + double-reaction guard (M5) ---------------
    if (!soakOnly) {
        std::printf("  -- Scene F: reaction decay (parity guard: exactly one twin reacts) --\n");
        if (!set_subs(true)) return 1;
        if (!init_world(true)) return 1;
        const int pid = add_pin(30.0, 30.0, TYPE_B);
        expect("pin (type B) created", pid > 0);
        run_updates(60);   // λ-maturity: intro-λ spawns must ripen to react
        // One A within reaction radius of EACH twin: without the parity guard
        // BOTH twins would fuse in the SAME update (2 products).
        std::vector<SpawnMoleculeRequest> req{ { TYPE_A, 30.0, 33.2, 0.0f, 0.0f, 0.0f, 0.0f } };
        std::vector<SpawnResult> res(1);
        expect("front A spawned", SimAPI_SpawnMolecules(req.data(), 1, res.data(), 0) == 1);
        expect("back A spawned", SimAPI_SpawnMolecules(req.data(), 1, res.data(), 1) == 1);
        run_updates(60);   // λ-maturity for the A's + the reaction + the drain

        // E4 parity makes WHICH twin reacts a phase accident (bit A alternates
        // per update, so any timing shift of the first reaction-possible
        // update flips the layer — 4A step 3's λ-tick move did exactly that).
        // The mechanism's parity-agnostic INVARIANT is what gets asserted:
        // exactly ONE product across both layers, the event layer consumed
        // its reactants, the other layer's A survived (its twin protected),
        // the body drained from BOTH layers, the registry slot is clean.
        const int c0 = layer_type_count(0, TYPE_C, "mech_f0.bin");
        const int c1 = layer_type_count(1, TYPE_C, "mech_f1.bin");
        expect("exactly one product C across both layers", c0 + c1 == 1);
        const int hit = (c1 == 1) ? 1 : 0;   // the layer where the fusion fired
        const int other = 1 - hit;
        auto f_path = [](int layer) { return layer == 1 ? "mech_f1.bin" : "mech_f0.bin"; };
        expect("event layer: reactants consumed (no A, no B)",
               layer_type_count(hit, TYPE_A, f_path(hit)) == 0 &&
               layer_type_count(hit, TYPE_B, f_path(hit)) == 0);
        expect("other layer: A survived (protected twin never reacted)",
               layer_type_count(other, TYPE_A, f_path(other)) == 1);
        expect("other layer: twin removed by the drain (no B)",
               layer_type_count(other, TYPE_B, f_path(other)) == 0);
        expect("other layer: no product (reaction fired EXACTLY once)",
               layer_type_count(other, TYPE_C, f_path(other)) == 0);
        expect("registry slot cleaned (remove -> 0)",
               SimAPI_RemoveMechObject(pid) == 0);
        SimAPI_Shutdown();
        if (!set_subs(false)) return 1;   // back to the reaction-free catalog
    }

    // ---- Scene G: owner removal of a live body drains both twins ------------
    // MANDATORY mech-content-latch tripwire (TZ v3.1 §2.5, 4A step 6): this
    // is the LAST body of the registry — its removal must not orphan the
    // removal buffers. The conservative latch (bodies in ANY state ∨ pending
    // removals ∨ tombstones) keeps the Settle leg alive until the next
    // begin_update consumes the buffers; an "ACTIVE bodies only" latch would
    // go false the moment the registry empties and leave both twins alive.
    if (!soakOnly) {
        std::printf("  -- Scene G: RemoveMechObject removes both twins --\n");
        if (!init_world(true)) return 1;
        const int aid = add_axis(30.0, 30.0, TYPE_R);
        expect("axis created", aid > 0);
        run_updates(2);
        expect("twins present before removal",
               layer_type_count(0, TYPE_R, "mech_g0.bin") == 1 &&
               layer_type_count(1, TYPE_R, "mech_g1.bin") == 1);
        expect("remove accepted", SimAPI_RemoveMechObject(aid) == 1);
        run_updates(3);
        expect("both twins removed from the world",
               layer_type_count(0, TYPE_R, "mech_g0.bin") == 0 &&
               layer_type_count(1, TYPE_R, "mech_g1.bin") == 0);
        expect("registry slot cleaned (remove -> 0)",
               SimAPI_RemoveMechObject(aid) == 0);
        SimAPI_Shutdown();
    }

    // ---- Scene K: Sigma convention (a twin body carries Sigma mass) ---------
    // mech v2 §4: a body IS the sum of its payloads, so a two-payload body of
    // type T has mass 2m and must accelerate at HALF the rate of a LONE
    // molecule of the same type at the same point under the same force.
    // (v1 summed the accelerations — the ratio was 1.0; the x2 response change
    // is the owner-accepted core of the convention.) The scene is isolated:
    // no neighbours, no gravity — the force hand is the ONLY acceleration, so
    // the comparison is analytic, not statistical.
    if (!soakOnly) {
        std::printf("  -- Scene K: Sigma convention (twin body = doubled mass) --\n");
        auto hand_probe = [&](bool as_body) -> float {
            if (!init_world(true)) return -2.0f;
            if (as_body) {
                if (add_pin(37.0, 30.0, TYPE_B) <= 0) { SimAPI_Shutdown(); return -2.0f; }
            } else {
                SpawnMoleculeRequest req{ TYPE_B, 37.0, 30.0, 0.0f, 0.0f, 0.0f, 0.0f };
                SpawnResult res{};
                if (SimAPI_SpawnMolecules(&req, 1, &res, 0) != 1) { SimAPI_Shutdown(); return -2.0f; }
            }
            run_updates(4);   // the registry classifies the body ALIVE
            // Front layer only: the back payload receives nothing, so the mix
            // is exactly a_front / 2 for the body and a_front for the molecule.
            SimAPI_SetForceHand(1, 30.0f, 30.0f, 20.0f, 500.0f, 0);
            run_updates(10);
            const BodyProbe p = probe_body(0, TYPE_B, "mech_k.bin");
            SimAPI_SetForceHand(0, 30.0f, 30.0f, 20.0f, 0.0f, 0);
            SimAPI_Shutdown();
            return p.found ? p.vel.x : -2.0f;
        };
        const float v_body = hand_probe(true);
        const float v_free = hand_probe(false);
        const float ratio = (v_free > 1e-5f) ? (v_body / v_free) : -1.0f;
        std::printf("    hand response: twin body vx=%.6f, lone molecule vx=%.6f, ratio %.4f\n",
                    v_body, v_free, ratio);
        expect("both probes moved under the hand", v_body > 1e-5f && v_free > 1e-5f);
        expect("Sigma: the twin body responds at HALF the lone-molecule rate",
               ratio > 0.45f && ratio < 0.55f);
    }

    // ---- Scene L: drive (spin-up, brake, release, reject matrix) -----------
    // v2 §6: tau = c*(omega* - omega) on the free THETA of an axis. The rotor
    // twin body has Sigma_I = 2*160 = 320, so gain c = 320 gives the
    // relaxation time Sigma_I/c = 1.0 in sim time = 100 updates (10 sub-steps
    // of TIME_STEP = 0.001 each): omega(t) = omega* (1 - exp(-t/tau)).
    if (!soakOnly) {
        std::printf("  -- Scene L: drive (regulator on the free THETA) --\n");
        if (!init_world(true)) return 1;
        const int aid = add_axis(30.0, 30.0, TYPE_R);
        expect("axis (rotor) created", aid > 0);
        run_updates(2);

        // Reject matrix first (nothing is applied by a rejected call).
        SimAPI_ClearLastError();
        expect("drive on an unknown id rejected", SimAPI_SetMechDrive(999999, 3, 1.0f, 320.0f) == 0);
        expect("drive reject sets the sticky error", sticky_error_set());
        expect("drive on an ANCHORED dof rejected (axis pins X)",
               SimAPI_SetMechDrive(aid, 1, 1.0f, 320.0f) == 0);
        expect("drive with a bad dof rejected", SimAPI_SetMechDrive(aid, 4, 1.0f, 320.0f) == 0);
        expect("drive with gain <= 0 rejected", SimAPI_SetMechDrive(aid, 3, 1.0f, 0.0f) == 0);
        expect("drive above the stability ceiling rejected",
               SimAPI_SetMechDrive(aid, 3, 1.0f, 1.0e9f) == 0);

        const float target = 2.0f;
        expect("drive accepted (THETA, target 2.0, gain 320)",
               SimAPI_SetMechDrive(aid, 3, target, 320.0f) == 1);
        run_updates(100);   // t = tau -> 63.2% of target
        const BodyProbe at_tau = probe_body(0, TYPE_R, "mech_l.bin");
        run_updates(200);   // t = 3 tau -> 95.0%
        const BodyProbe at_3tau = probe_body(0, TYPE_R, "mech_l.bin");
        const BodyProbe back_3tau = probe_body(1, TYPE_R, "mech_l1.bin");
        std::printf("    spin-up: omega(tau)=%.4f (theory %.4f), omega(3tau)=%.4f (theory %.4f)\n",
                    at_tau.angvel, target * 0.6321, at_3tau.angvel, target * 0.9502);
        expect("spin-up follows the I/c relaxation at t = tau (+-15%)",
               std::fabs(at_tau.angvel) > 0.85f * target * 0.6321f &&
               std::fabs(at_tau.angvel) < 1.15f * target * 0.6321f);
        expect("spin-up reaches ~95% of the target at t = 3 tau",
               std::fabs(at_3tau.angvel) > 0.90f * target &&
               std::fabs(at_3tau.angvel) < 1.02f * target);
        expect("both payloads spin bit-identically under the drive",
               at_3tau.angvel_raw == back_3tau.angvel_raw);
        expect("the pinned center never moved", at_3tau.vel.x == 0.0f && at_3tau.vel.y == 0.0f);

        // Brake / dynamometer: the same regulator with target 0 is a viscous
        // load, tau_load = c*omega.
        expect("brake accepted (target 0)", SimAPI_SetMechDrive(aid, 3, 0.0f, 320.0f) == 1);
        run_updates(300);
        const BodyProbe braked = probe_body(0, TYPE_R, "mech_l.bin");
        std::printf("    brake: omega=%.5f after 3 tau (theory %.5f)\n",
                    braked.angvel, at_3tau.angvel * 0.0498);
        expect("the brake drains the rotor to ~5% in 3 tau",
               std::fabs(braked.angvel) < 0.10f * std::fabs(at_3tau.angvel));

        // Release: with no drive and no matter around, omega is EXACTLY frozen.
        expect("drive cleared", SimAPI_ClearMechDrive(aid) == 1);
        const BodyProbe released = probe_body(0, TYPE_R, "mech_l.bin");
        run_updates(100);
        const BodyProbe coasting = probe_body(0, TYPE_R, "mech_l.bin");
        expect("a released body coasts with a bit-frozen omega",
               coasting.angvel_raw == released.angvel_raw);
        expect("clear on an unknown id rejected", SimAPI_ClearMechDrive(999999) == 0);
        SimAPI_Shutdown();
    }

    // ---- Scene L2: drive survives save/load (persisted, keeps spinning) -----
    if (!soakOnly) {
        std::printf("  -- Scene L2: the drive is persisted (a loaded world keeps spinning) --\n");
        if (!init_world(true)) return 1;
        const int aid = add_axis(30.0, 30.0, TYPE_R);
        expect("axis created", aid > 0);
        run_updates(2);
        expect("drive set before the save", SimAPI_SetMechDrive(aid, 3, 2.0f, 320.0f) == 1);
        run_updates(50);

        const std::string save_dir = harness::out_path("mech_drive_save");
        expect("save succeeded", SimAPI_Save(save_dir.c_str()) == 1);
        for (int i = 0; i < 300 && SimAPI_SaveInProgress() == 1; ++i)
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        {
            std::ifstream f(std::filesystem::path(save_dir) / "mech.json");
            std::stringstream ss; ss << f.rdbuf();
            expect("mech.json carries the drive", ss.str().find("\"drive\"") != std::string::npos);
        }
        expect("load succeeded", SimAPI_Load(save_dir.c_str()) == 1);
        SimAPI_UpdateCamera(0.0, 0.0, 300.0, 300.0);
        expect("loaded: active set settled", settle_active(1));
        const BodyProbe after_load = probe_body(0, TYPE_R, "mech_l2.bin");
        run_updates(200);
        const BodyProbe spun = probe_body(0, TYPE_R, "mech_l2.bin");
        std::printf("    after load: omega %.4f -> %.4f\n", after_load.angvel, spun.angvel);
        expect("the restored drive keeps spinning the rotor up",
               std::fabs(spun.angvel) > std::fabs(after_load.angvel) + 0.2f);
        SimAPI_Shutdown();
    }

    // ---- Scene M: w_mech ledger closure (meter) -----------------------------
    // The ONLY energy source in the scene is the drive: an isolated twin rotor,
    // no gas, no thermostat, no fields. The meter must therefore close
    // d(E_total) == d(w_mech) summed over both layers.
    if (!soakOnly) {
        std::printf("  -- Scene M: w_mech ledger closure (driven rotor, NVE otherwise) --\n");
        if (!init_world(true)) return 1;
        const int aid = add_axis(30.0, 30.0, TYPE_R);
        expect("axis created", aid > 0);
        run_updates(2);
        const std::string meter = harness::out_path("mech_w_meter.txt");
        expect("meter on (both layers, stride 10)",
               SimAPI_SetEnergyMeter(10, 2, meter.c_str()) == 1);
        expect("drive on", SimAPI_SetMechDrive(aid, 3, 2.0f, 320.0f) == 1);
        run_updates(400);
        expect("meter closed", SimAPI_SetEnergyMeter(0, 2, nullptr) == 1);
        SimAPI_Shutdown();

        MeterFileData mf;
        if (!CHECK(load_meter_file(meter, mf) && mf.records.size() >= 4,
                   "meter file parsed")) {
            ok = false;
        } else {
            const std::vector<MeterRecord> f = mf.layer(0);
            const std::vector<MeterRecord> b = mf.layer(1);
            if (!CHECK(f.size() == b.size() && f.size() >= 2, "both layers recorded")) {
                ok = false;
            } else {
                const double e0 = f.front().e_total() + b.front().e_total();
                const double e1 = f.back().e_total() + b.back().e_total();
                const double w0 = f.front().meter(MeterRecord::W_MECH)
                                + b.front().meter(MeterRecord::W_MECH);
                const double w1 = f.back().meter(MeterRecord::W_MECH)
                                + b.back().meter(MeterRecord::W_MECH);
                const double de = e1 - e0;
                const double dw = w1 - w0;
                const double resid = de - dw;
                std::printf("    ledger: dE_total %.4f vs w_mech %.4f (residual %.4f, %.3f%%)\n",
                            de, dw, resid, 100.0 * resid / (std::fabs(dw) + 1e-9));
                expect("the drive did measurable work", dw > 1.0);
                expect("w_mech closes the energy balance within 1%",
                       std::fabs(resid) <= 0.01 * std::fabs(dw));
            }
        }
    }

    // ---- Scene N: telemetry snapshot + theta0 ------------------------------
    // v2 §9: the library is the truth about existence and pose; a body that
    // disappears from the snapshot is dead (the reconcile signal).
    if (!soakOnly) {
        std::printf("  -- Scene N: GetMechObjects (telemetry) + theta0 --\n");
        if (!init_world(true)) return 1;
        const float theta0 = 1.0f;
        const int aid = add_axis(30.0, 30.0, TYPE_R, theta0);
        const int pid = add_pin(50.0, 30.0, TYPE_B);
        const int tid = add_portal(37.5, 37.5, 20.0);
        expect("axis + pin + portal created", aid > 0 && pid > 0 && tid > 0);
        run_updates(4);

        std::vector<MechObjectInfo> snap(16);
        int n = SimAPI_GetMechObjects(snap.data(), static_cast<int>(snap.size()));
        expect("snapshot lists all three bodies", n == 3);
        auto find = [&](int id) -> const MechObjectInfo* {
            for (int i = 0; i < n; ++i) if (snap[i].id == id) return &snap[i];
            return nullptr;
        };
        const MechObjectInfo* a = find(aid);
        const MechObjectInfo* p = find(pid);
        const MechObjectInfo* t = find(tid);
        expect("every created id is in the snapshot", a && p && t);
        if (a && p && t) {
            std::printf("    axis: mask=%u types=(%d,%d) pose=(%.3f, %.3f) theta=%.4f\n",
                        a->anchorMask, a->typeFront, a->typeBack, a->worldX, a->worldY,
                        a->orientation);
            expect("axis: mask {X,Y}, twin payloads, no aperture",
                   a->anchorMask == 3u && a->typeFront == TYPE_R &&
                   a->typeBack == TYPE_R && a->apertureD == 0.0f);
            expect("axis: the pinned pose is reported exactly",
                   std::fabs(a->worldX - 30.0) < 0.05 && std::fabs(a->worldY - 30.0) < 0.05);
            expect("theta0 reached the payload and comes back in telemetry",
                   std::fabs(a->orientation - theta0) < 0.01f);
            expect("portal: full mask, NO payloads, aperture diameter",
                   t->anchorMask == 7u && t->typeFront == -1 && t->typeBack == -1 &&
                   std::fabs(t->apertureD - 20.0f) < 0.001f);
            expect("pin: free mask", p->anchorMask == 0u);
        }
        // The pose FOLLOWS the payload: push the pin and compare the snapshot
        // against the dumped molecule (staleness is one update).
        spawn_stream(0, 8, 44.0, 30.0, 3.6, 5.0f);
        run_updates(120);
        const BodyProbe moved = probe_body(0, TYPE_B, "mech_n.bin");
        n = SimAPI_GetMechObjects(snap.data(), static_cast<int>(snap.size()));
        const MechObjectInfo* p2 = find(pid);
        expect("pushed pin is still listed", p2 != nullptr && moved.found);
        if (p2 && moved.found) {
            std::printf("    pin: dump (%.3f, %.3f) vs telemetry (%.3f, %.3f)\n",
                        moved.wx, moved.wy, p2->worldX, p2->worldY);
            expect("telemetry tracks the moving payload (<= 1 update stale)",
                   std::fabs(p2->worldX - moved.wx) < 1.0 &&
                   std::fabs(p2->worldY - moved.wy) < 1.0);
            expect("the pin actually moved (the probe is meaningful)",
                   p2->worldX > 50.5);
        }
        // A drive shows up in the snapshot; a removed body drops out of it.
        expect("drive set on the axis", SimAPI_SetMechDrive(aid, 3, 1.5f, 320.0f) == 1);
        run_updates(2);
        n = SimAPI_GetMechObjects(snap.data(), static_cast<int>(snap.size()));
        const MechObjectInfo* a2 = find(aid);
        expect("snapshot reports the drive",
               a2 != nullptr && a2->driveDof == 3u &&
               std::fabs(a2->driveTarget - 1.5f) < 1e-6f);
        expect("axis spins under the drive (telemetry omega)",
               a2 != nullptr && std::fabs(a2->angularVelocity) > 1e-4f);
        expect("pin removed", SimAPI_RemoveMechObject(pid) == 1);
        run_updates(3);
        n = SimAPI_GetMechObjects(snap.data(), static_cast<int>(snap.size()));
        expect("a removed body disappears from the snapshot (reconcile signal)",
               n == 2 && find(pid) == nullptr);
        // Capacity clamp: the client's buffer bounds the answer.
        expect("capacity is respected",
               SimAPI_GetMechObjects(snap.data(), 1) == 1);
        expect("a null/zero request is a loud reject",
               SimAPI_GetMechObjects(nullptr, 4) == 0 &&
               SimAPI_GetMechObjects(snap.data(), 0) == 0);
        SimAPI_Shutdown();
    }

    // ---- Scene N2: AddMechBody composition reject matrix --------------------
    if (!soakOnly) {
        std::printf("  -- Scene N2: AddMechBody composition rejects --\n");
        if (!init_world(true)) return 1;
        SimAPI_ClearLastError();
        expect("no payload and no aperture rejected",
               SimAPI_AddMechBody(30, 30, 0.0f, MECH_MASK_ALL, -1, -1, 0.0f) == 0);
        expect("reject sets the sticky error", sticky_error_set());
        expect("aperture without a full anchor rejected",
               SimAPI_AddMechBody(30, 30, 0.0f, MECH_MASK_XY, -1, -1, 20.0f) == 0);
        expect("aperture larger than a domain rejected",
               SimAPI_AddMechBody(30, 30, 0.0f, MECH_MASK_ALL, -1, -1, 80.0f) == 0);
        // The coverage bound (acceptance finding, v2 step 5 fix): a MOBILE
        // aperture is covered with a drift margin, so d + 2*MARGIN — not d —
        // must fit one domain, else its footprint can need 3x3 cells and the
        // scanned-cell set stops being a superset of the true circle.
        expect("a near-domain-size aperture on a CARRIER is rejected",
               SimAPI_AddMechBody(30, 30, 0.0f, MECH_MASK_ALL, TYPE_B, -1,
                                  static_cast<float>(DOMAIN_EDGE)) == 0);
        expect("the same diameter is fine on an ANCHORED aperture (no margin)",
               SimAPI_AddMechBody(37.5, 37.5, 0.0f, MECH_MASK_ALL, -1, -1,
                                  static_cast<float>(DOMAIN_EDGE)) > 0);
        expect("a carrier aperture just under the bound is accepted",
               SimAPI_AddMechBody(37.5, 37.5, 0.0f, 2 | 4, TYPE_B, -1,
                                  static_cast<float>(DOMAIN_EDGE) - 4.0f) > 0);
        expect("bad anchor mask rejected",
               SimAPI_AddMechBody(30, 30, 0.0f, 8, TYPE_A, TYPE_A, 0.0f) == 0);
        expect("non-finite pose rejected",
               SimAPI_AddMechBody(std::nan(""), 30, 0.0f, 0, TYPE_A, TYPE_A, 0.0f) == 0);
        expect("bad payload type rejected",
               SimAPI_AddMechBody(30, 30, 0.0f, 0, 99, -1, 0.0f) == 0);
        // The legal compositions of §3.
        const int single = SimAPI_AddMechBody(20, 20, 0.0f, 0, TYPE_B, -1, 0.0f);
        expect("SINGLE-payload body accepted (the crank case)", single > 0);
        const int rail = SimAPI_AddMechBody(25, 40, 0.0f, 1 | 4, TYPE_B, -1, 0.0f);
        expect("rail {X,THETA} with one payload accepted", rail > 0);
        const int mixed = SimAPI_AddMechBody(40, 50, 0.0f, 0, TYPE_A, TYPE_B, 0.0f);
        expect("MIXED-type two-payload body accepted", mixed > 0);
        run_updates(5);
        std::vector<MechObjectInfo> snap(8);
        const int n = SimAPI_GetMechObjects(snap.data(), 8);
        // 3 payload bodies here + the 2 apertures accepted by the coverage-bound
        // checks above.
        expect("every legal composition is live", n == 5);
        SimAPI_Shutdown();
    }

    // ---- Scene R: ONE-LAYER world hosts mech bodies (v2 step 7) ------------
    // The v1 rule "mech is two-layer-only" was an axiom of the twin model.
    // With payload-per-layer it becomes a per-FEATURE rule: a single-payload
    // body (anchor / rail / drive) is ordinary matter under a constraint and
    // needs no second layer; only the coupling and the aperture do.
    if (!soakOnly) {
        std::printf("  -- Scene R: mech in a ONE-LAYER world --\n");
        if (!init_world(false)) return 1;
        // Residency: the one-layer init_world skips the probe, so settle here.
        expect("one-layer active set settled", settle_active(1));
        SimAPI_ClearLastError();
        expect("back payload rejected (no such layer)",
               SimAPI_AddMechBody(30, 30, 0.0f, 0, TYPE_A, TYPE_B, 0.0f) == 0);
        expect("reject sets the sticky error", sticky_error_set());
        expect("aperture rejected (nowhere to jump)",
               SimAPI_AddMechBody(30, 30, 0.0f, MECH_MASK_ALL, -1, -1, 20.0f) == 0);
        expect("a body on the BACK layer only is rejected too",
               SimAPI_AddMechBody(30, 30, 0.0f, 0, -1, TYPE_B, 0.0f) == 0);

        const int anchor = SimAPI_AddMechBody(30.0, 30.0, 0.0f, MECH_MASK_XY,
                                              TYPE_R, MECH_NO_PAYLOAD_ID, 0.0f);
        const int rail = SimAPI_AddMechBody(50.0, 30.0, 0.0f, 2 | 4,
                                            TYPE_B, MECH_NO_PAYLOAD_ID, 0.0f);
        expect("single-payload anchor + rail accepted in a one-layer world",
               anchor > 0 && rail > 0);
        run_updates(4);
        expect("their matter exists", layer_type_count(0, TYPE_R, "mech_r0.bin") == 1 &&
               layer_type_count(0, TYPE_B, "mech_r0.bin") == 1);

        // The anchor holds: a tangential stream spins the rotor but its centre
        // does not move.
        const BodyProbe pinned0 = probe_body(0, TYPE_R, "mech_r0.bin");
        spawn_stream(0, 8, 24.5, 31.6, 4.0, 3.0f);
        run_updates(100);
        const BodyProbe pinned1 = probe_body(0, TYPE_R, "mech_r0.bin");
        expect("the anchored centre never moved (exact bits)",
               pinned1.found && pinned1.pos_bits_x == pinned0.pos_bits_x &&
               pinned1.pos_bits_y == pinned0.pos_bits_y);
        expect("the anchored body still takes torque", std::fabs(pinned1.angvel) > 1e-3f);

        // The drive works here as well: push the rail body along its free X.
        const BodyProbe rail0 = probe_body(0, TYPE_B, "mech_r0.bin");
        expect("drive accepted in a one-layer world",
               SimAPI_SetMechDrive(rail, 1, 5.0f, 100.0f) == 1);
        run_updates(200);
        const BodyProbe rail1 = probe_body(0, TYPE_B, "mech_r0.bin");
        std::printf("    rail body: x %.3f -> %.3f, y %.3f -> %.3f\n",
                    rail0.wx, rail1.wx, rail0.wy, rail1.wy);
        expect("the driven rail body moved along its FREE axis", rail1.wx > rail0.wx + 2.0);
        expect("its MASKED axis stayed pinned", std::fabs(rail1.wy - rail0.wy) < 1e-4);

        // Telemetry answers in a one-layer world too.
        std::vector<MechObjectInfo> snap(8);
        const int n = SimAPI_GetMechObjects(snap.data(), 8);
        expect("snapshot lists both one-layer bodies", n == 2);
        expect("removal works", SimAPI_RemoveMechObject(rail) == 1);
        run_updates(3);
        expect("the removed body is gone from matter and snapshot",
               layer_type_count(0, TYPE_B, "mech_r0.bin") == 0 &&
               SimAPI_GetMechObjects(snap.data(), 8) == 1);
        SimAPI_Shutdown();
    }

    // ---- Scene P: mixed-type body (the Sigma mix is a HONEST mass sum) -----
    // v2 §4: the body is the sum of its payloads, so a body made of A (mass
    // 10) and B (mass 20) must respond like ONE object of mass 30 — a third
    // of a lone A. The same weighting on the angular side means a payload
    // that CANNOT rotate (a single-site molecule: infinite inertia by the
    // catalog's convention) locks the whole body's rotation.
    if (!soakOnly) {
        std::printf("  -- Scene P: mixed-type body (weighted resolve) --\n");
        // vx after the same hand pulse, for three isolated configurations.
        auto hand_vx = [&](int type_front, int type_back, int probe_type) -> float {
            if (!init_world(true)) return -2.0f;
            if (type_back == MECH_NO_PAYLOAD_ID && type_front == MECH_NO_PAYLOAD_ID) {
                SpawnMoleculeRequest req{ probe_type, 37.0, 30.0, 0.0f, 0.0f, 0.0f, 0.0f };
                SpawnResult res{};
                if (SimAPI_SpawnMolecules(&req, 1, &res, 0) != 1) { SimAPI_Shutdown(); return -2.0f; }
            } else if (SimAPI_AddMechBody(37.0, 30.0, 0.0f, 0,
                                          type_front, type_back, 0.0f) <= 0) {
                SimAPI_Shutdown();
                return -2.0f;
            }
            run_updates(4);
            SimAPI_SetForceHand(1, 30.0f, 30.0f, 20.0f, 500.0f, 0);
            run_updates(10);
            const BodyProbe p = probe_body(0, probe_type, "mech_p.bin");
            SimAPI_SetForceHand(0, 30.0f, 30.0f, 20.0f, 0.0f, 0);
            SimAPI_Shutdown();
            return p.found ? p.vel.x : -2.0f;
        };
        const float v_lone_a = hand_vx(MECH_NO_PAYLOAD_ID, MECH_NO_PAYLOAD_ID, TYPE_A);
        const float v_mixed  = hand_vx(TYPE_A, TYPE_B, TYPE_A);
        const float ratio = (v_lone_a > 1e-5f) ? (v_mixed / v_lone_a) : -1.0f;
        // m_A / (m_A + m_B) = 10 / 30
        std::printf("    mixed A+B: vx=%.6f vs lone A vx=%.6f, ratio %.4f (theory %.4f)\n",
                    v_mixed, v_lone_a, ratio, 10.0 / 30.0);
        expect("both mixed-type probes moved", v_mixed > 1e-5f && v_lone_a > 1e-5f);
        expect("mixed body responds as ONE object of the SUMMED mass",
               ratio > 0.31f && ratio < 0.36f);

        // Angular side: R (inertia 160) glued to B (a single site — no
        // rotation at all) gives a body that cannot spin.
        if (!init_world(true)) return 1;
        const int mixed_rotor = SimAPI_AddMechBody(30.0, 30.0, 0.0f, MECH_MASK_XY,
                                                   TYPE_R, TYPE_B, 0.0f);
        expect("mixed rotor+core body created", mixed_rotor > 0);
        run_updates(2);
        spawn_stream(0, 8, 24.5, 31.6, 4.0, 3.0f);   // the scene-D tangential stream
        run_updates(100);
        const BodyProbe mr = probe_body(0, TYPE_R, "mech_p2.bin");
        std::printf("    mixed rotor omega = %.6f (a non-rotating payload locks it)\n",
                    mr.angvel);
        expect("a payload that cannot rotate locks the body's rotation",
               mr.found && std::fabs(mr.angvel) < 1e-6f);
        SimAPI_Shutdown();
    }

    // ---- Scene Q: single-payload body in a TWO-layer world (the crank) -----
    // The defect that started v2 (design §1): a v1 axis existed in BOTH
    // layers, so the crank's ring blocked the piston layer. A single-payload
    // body leaves the other layer EMPTY — matter there passes freely.
    if (!soakOnly) {
        std::printf("  -- Scene Q: single-payload body (the crank fix) --\n");
        if (!init_world(true)) return 1;
        const int crank = SimAPI_AddMechBody(30.0, 30.0, 0.0f, MECH_MASK_XY,
                                             TYPE_R, MECH_NO_PAYLOAD_ID, 0.0f);
        expect("single-payload axis created (front only)", crank > 0);
        run_updates(4);
        expect("matter exists in the front layer only",
               layer_type_count(0, TYPE_R, "mech_q0.bin") == 1 &&
               layer_type_count(1, TYPE_R, "mech_q1.bin") == 0);
        // The other layer is free: a molecule may sit exactly where the body
        // is, and a stream through that point is undisturbed.
        SpawnMoleculeRequest here{ TYPE_B, 30.0, 30.0, 0.0f, 0.0f, 0.0f, 0.0f };
        SpawnResult res{};
        expect("the empty layer accepts matter at the body's own point",
               SimAPI_SpawnMolecules(&here, 1, &res, 1) == 1);
        run_updates(50);
        expect("that molecule lives (nothing collides with it)",
               layer_type_count(1, TYPE_B, "mech_q1.bin") == 1);
        // A push in the EMPTY layer cannot move the body (no payload there).
        const BodyProbe before = probe_body(0, TYPE_R, "mech_q0.bin");
        spawn_stream(1, 8, 24.5, 31.6, 4.0, 3.0f);
        run_updates(100);
        const BodyProbe after = probe_body(0, TYPE_R, "mech_q0.bin");
        std::printf("    omega after a BACK-layer bombardment: %.6f (no payload there)\n",
                    after.angvel);
        expect("a bombardment of the EMPTY layer does not drive the body",
               after.found && after.angvel_raw == before.angvel_raw);
        // ... while the SAME bombardment in its own layer does.
        spawn_stream(0, 8, 24.5, 31.6, 4.0, 3.0f);
        run_updates(100);
        const BodyProbe own = probe_body(0, TYPE_R, "mech_q0.bin");
        expect("its own layer still drives it", own.found && std::fabs(own.angvel) > 1e-3f);
        SimAPI_Shutdown();
    }

    // ---- Scene O: MOBILE portal (the aperture rides its carrier) -----------
    // v2 §7: an aperture is a circle centred on the BODY's pose. A carrier
    // with matter therefore carries the portal with it — and the exact
    // membership test runs on the device against the carrier's FRESH pose,
    // while the host coverage is only a conservative launch gate.
    if (!soakOnly) {
        std::printf("  -- Scene O: mobile portal (zone follows the carrier) --\n");
        if (!init_world(true)) return 1;
        // Carrier: ONE payload (front), a rail {Y,THETA} so it can only move
        // along X, an aperture of diameter 20 (radius 10).
        const int portal = SimAPI_AddMechBody(30.0, 30.0, 0.0f, 2 | 4,
                                              TYPE_B, MECH_NO_PAYLOAD_ID, 20.0f);
        expect("mobile portal created (single payload + aperture)", portal > 0);
        // Gas cluster NEAR the portal's start (thermal, scene-H density so the
        // p(|a|) draw has a measurable rate — an isolated non-colliding
        // molecule never jumps by construction).
        auto spawn_cluster = [&](int type, double x0, double y0, int seed,
                                 float speed = 2.5f) -> int {
            std::vector<SpawnMoleculeRequest> reqs;
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < 6; ++c) {
                    const float ang = static_cast<float>(
                        ((r * 7 + c * 13 + seed) % 360) * 3.14159265 / 180.0);
                    reqs.push_back(SpawnMoleculeRequest{ type,
                        x0 + c * 3.3, y0 + r * 3.3,
                        speed * std::cos(ang), speed * std::sin(ang), 0.0f, 0.0f });
                }
            std::vector<SpawnResult> res(reqs.size());
            return SimAPI_SpawnMolecules(reqs.data(), static_cast<int>(reqs.size()),
                                         res.data(), 0);
        };
        expect("near cluster spawned", spawn_cluster(TYPE_A, 22.0, 22.0, 0) == 36);
        // 300 -> 900 updates (2026-08-05, loop rotation (ж)): the jump count
        // here is a tiny-expectation Poisson draw (E ~ 1-3 per 300 upd; the
        // ring rotation rerolled the trajectory bits and a legal 0 landed).
        // Scene softening at a FIXED bar (>0): a 3x window puts E >= 5 and
        // P(0) under ~1% for any future bit reroll. Mechanism cross-checks
        // stay: scenes H/I and phase 2 below gate the same machinery.
        run_updates(900);
        const int near_back_1 = layer_type_count(1, TYPE_A, "mech_o1.bin");
        std::printf("    phase 1 (portal parked at x=30): near leaked %d\n", near_back_1);
        expect("gas INSIDE the aperture jumps", near_back_1 > 0);
        expect("the carrier itself never jumps",
               layer_type_count(0, TYPE_B, "mech_o0.bin") == 1 &&
               layer_type_count(1, TYPE_B, "mech_o1.bin") == 0);

        // A FRESH cluster far from the portal: nothing may leak while the
        // aperture is 36 units away (its radius is 10).
        // Placed so the PARKED portal covers it whole (its radius is 10) and
        // hot enough to keep colliding — an expanded, collision-free gas has
        // |a| = 0 and never jumps by construction (the p(|a|) contract).
        expect("far cluster spawned", spawn_cluster(TYPE_C, 50.0, 22.0, 91, 4.0f) == 36);
        run_updates(60);
        const int far_back_1 = layer_type_count(1, TYPE_C, "mech_o1.bin");
        std::printf("    far cluster with the portal still at x=30: leaked %d\n", far_back_1);
        expect("gas outside the aperture does NOT jump", far_back_1 == 0);

        // Drive the carrier along the rail onto the far cluster and park it:
        // the aperture rides the body, so the OPEN ZONE moves with it.
        expect("linear drive accepted (X is free on this rail)",
               SimAPI_SetMechDrive(portal, 1, 60.0f, 300.0f) == 1);
        run_updates(60);                                    // ~36 units of travel
        expect("brake accepted", SimAPI_SetMechDrive(portal, 1, 0.0f, 300.0f) == 1);
        run_updates(1200);                                  // parked over the far cluster
        std::vector<MechObjectInfo> snap(4);
        const int n = SimAPI_GetMechObjects(snap.data(), 4);
        expect("portal still alive after the trip", n == 1);
        if (n == 1) std::printf("    portal travelled to x = %.2f\n", snap[0].worldX);
        // It started at x = 30 and must end parked within aperture reach of
        // the cluster (50..66.5, radius 10); the gas it ploughed into pushes
        // the carrier back a little, so the band is generous on both sides.
        expect("portal actually travelled to the far cluster",
               n == 1 && snap[0].worldX > 45.0 && snap[0].worldX < 80.0);
        const int far_back_2 = layer_type_count(1, TYPE_C, "mech_o1.bin");
        std::printf("    phase 2 (portal moved): far leaked %d\n", far_back_2);
        expect("the moved aperture opens over the far cluster", far_back_2 > 0);
        expect("the carrier survived the trip in its own layer",
               layer_type_count(0, TYPE_B, "mech_o0.bin") == 1);

        // decay is inherited: remove the carrier and the portal collapses.
        expect("carrier removed", SimAPI_RemoveMechObject(portal) == 1);
        run_updates(5);
        const int far_frozen = layer_type_count(1, TYPE_C, "mech_o1.bin");
        const int near_frozen = layer_type_count(1, TYPE_A, "mech_o1.bin");
        run_updates(150);
        expect("a dead carrier takes its portal with it (no more jumps)",
               layer_type_count(1, TYPE_C, "mech_o1.bin") == far_frozen &&
               layer_type_count(1, TYPE_A, "mech_o1.bin") == near_frozen);
        SimAPI_Shutdown();
    }

    // ---- Scene S: BONDS x MECH (the О9 lift) --------------------------------
    // Two halves, both mandatory (bond_links_design §4d):
    //   S1  bonded matter does NOT tunnel — otherwise its partners' wells
    //       would vanish from the ledger and a lattice could be torn apart
    //       across layers for free;
    //   S2  an UNBONDED jumper still crosses, and its bond payload (the birth
    //       TAG and the persistent liq anchor) crosses with it — a jump is a
    //       transfer, not a birth.
    if (!soakOnly) {
        std::printf("  -- Scene S: bonds x mech (O9 lifted) --\n");
        auto init_bond_world = [](int lattice_bonds, float temp) -> bool {
            if (!load_substances_file("substances.json")) {
                std::fprintf(stderr, "  SetSubstances (file) failed\n");
                return false;
            }
            if (SimAPI_SetReactions(nullptr) == 0) return false;   // В7: no reactions in bond worlds
            BondLatticeFillStrategyParameters p{};
            p.particleType = BOND_FILL_TYPE;
            p.densityFactor = 0.4f;
            p.temperatureFactor = temp;
            p.seed = 0xB07D1234u;
            p.latticeBonds = lattice_bonds;
            const auto gen = createWorldGenSettings(p);
            SimPhysicsSettings phys{};
            phys.bond.enabled = 1;
            phys.energy.enabled = 1;      // О10: bonds live on the buffers
            phys.energy.exchangeBeta = 0.5f;
            // Capacity-sane (as every other bond scenario): a bond world costs
            // ~0.65 MB of preallocated workspace per slot and layer, so 8192 x 2
            // asked for 10.6 GB to host a 2 x 2-domain scene - the VRAM gate
            // (vram_budget.h) refuses that on a 12 GB card.
            SimSettings s{ phys, gen, { 0, 1, 256 } };   // TWO layers
            if (!SimAPI_Initialize(s)) return false;
            SimAPI_UpdateCamera(0.0, 0.0, 150.0, 150.0);
            return true;
        };
        auto layer_count_all = [](int layer, const char* tag) -> int {
            const std::string p = harness::out_path(tag);
            if (SimAPI_DebugDumpMolecules(p.c_str(), layer) != 1) return -1;
            LmolDump d;
            if (!load_lmol_dump(p.c_str(), d)) return -1;
            return static_cast<int>(d.total_molecules());
        };
        // {records, min tag, min liq} of a layer's bond catalog.
        struct BondStat { size_t records = 0; uint32_t min_tag = 0xFFFFFFFFu; uint32_t min_liq = 0xFFFFFFFFu; int mols = 0; };
        auto bond_stat = [](int layer, const char* tag) -> BondStat {
            BondStat st;
            const std::string p = harness::out_path(tag);
            if (SimAPI_DebugDumpBonds(p.c_str(), layer) != 1) return st;
            LbndDump d;
            if (!load_lbnd_dump(p.c_str(), d)) return st;
            st.records = d.total_records();
            for (const auto& dom : d.domains) {
                st.mols += static_cast<int>(dom.mol_count);
                for (uint32_t t : dom.bond_tag) st.min_tag = std::min(st.min_tag, t);
                for (uint16_t l : dom.liq) st.min_liq = std::min(st.min_liq, static_cast<uint32_t>(l));
            }
            return st;
        };

        // ---- S1: a BONDED lattice under an aperture must not leak ----------
        if (!init_bond_world(/*latticeBonds*/ 1, /*temp*/ 2.0f)) return 1;
        if (!settle_active(1)) { SimAPI_Shutdown(); return 1; }
        run_updates(5);
        {
            const int portal = SimAPI_AddMechBody(37.5, 37.5, 0.0f, MECH_MASK_ALL,
                                                  MECH_NO_PAYLOAD_ID, MECH_NO_PAYLOAD_ID, 50.0f);
            expect("O9 LIFTED: a mech aperture is accepted in a BOND world", portal > 0);
            const BondStat s0 = bond_stat(0, "mech_s_b0.bin");
            std::printf("    bonded lattice: %d molecules, %zu records\n",
                        s0.mols, s0.records);
            expect("the lattice really is bonded (records exist)", s0.records > 0);
            const int f0 = layer_count_all(0, "mech_s_l0.bin");
            const int b0 = layer_count_all(1, "mech_s_l1.bin");
            run_updates(200);
            const int f1 = layer_count_all(0, "mech_s_l0.bin");
            const int b1 = layer_count_all(1, "mech_s_l1.bin");
            std::printf("    counts under the aperture: front %d -> %d, back %d -> %d\n",
                        f0, f1, b0, b1);
            expect("BONDED matter does not tunnel (layer counts frozen)",
                   f0 > 0 && f1 == f0 && b1 == b0);

            // A mech BODY also lives here now (О9 lifted): create + remove.
            const int body = SimAPI_AddMechBody(20.0, 20.0, 0.0f, MECH_MASK_XY,
                                                BOND_FILL_TYPE, MECH_NO_PAYLOAD_ID, 0.0f);
            expect("a mech body is accepted in a bond world", body > 0);
            run_updates(5);
            const int with_body = layer_count_all(0, "mech_s_l0.bin");
            expect("its payload materialized", with_body == f1 + 1);
            expect("removal accepted", SimAPI_RemoveMechObject(body) == 1);
            run_updates(5);
            expect("the payload left and the lattice is untouched",
                   layer_count_all(0, "mech_s_l0.bin") == f1);
            SimAPI_Shutdown();
        }

        // ---- S2: tagged but UNBONDED gas crosses, payload included ---------
        if (!init_bond_world(/*latticeBonds*/ 0, /*temp*/ 9.0f)) return 1;
        if (!settle_active(1)) { SimAPI_Shutdown(); return 1; }
        run_updates(5);
        {
            const int portal = SimAPI_AddMechBody(37.5, 37.5, 0.0f, MECH_MASK_ALL,
                                                  MECH_NO_PAYLOAD_ID, MECH_NO_PAYLOAD_ID, 50.0f);
            expect("aperture created over the tagged gas", portal > 0);
            const int f0 = layer_count_all(0, "mech_s2_l0.bin");
            const int b0 = layer_count_all(1, "mech_s2_l1.bin");
            run_updates(400);
            const int f1 = layer_count_all(0, "mech_s2_l0.bin");
            const int b1 = layer_count_all(1, "mech_s2_l1.bin");
            std::printf("    tagged gas: front %d -> %d, back %d -> %d (sum %d -> %d)\n",
                        f0, f1, b0, b1, f0 + b0, f1 + b1);
            expect("UNBONDED matter still tunnels (the gate is not a blanket ban)",
                   f1 != f0 || b1 != b0);
            expect("the sum is invariant (transfer, not creation)", f1 + b1 == f0 + b0);

            const BondStat sf = bond_stat(0, "mech_s2_b0.bin");
            const BondStat sb = bond_stat(1, "mech_s2_b1.bin");
            std::printf("    after the crossings: min tag front %u / back %u, "
                        "min liq front %u / back %u\n",
                        sf.min_tag, sb.min_tag, sf.min_liq, sb.min_liq);
            // The BACK layer is the clean room: the lattice filler populated
            // the front only (b0 == 0 above), so every molecule there is an
            // ARRIVAL. Without the payload carry an arrival would read the
            // receiver's zero-filled tail — tag 0 (never bondable again) and
            // liq 0 (a zero anchor against a hot buffer: the phantom melt
            // credit the lift had to remove). Both are therefore direct.
            // The FRONT min is deliberately NOT asserted: liq == 0 is a
            // legitimate value for a native molecule still at the bottom of
            // its melt window, and this scene makes no claim about those.
            expect("every arrival kept its birth TAG", sb.mols > 0 && sb.min_tag != 0u);
            expect("every arrival kept its liq ANCHOR", sb.mols > 0 && sb.min_liq > 0u);
            SimAPI_Shutdown();
        }
        if (!set_subs()) return 1;   // back to the mech catalog for later scenes
    }

    // ---- Scene H: tunnel — pressure equalization, sum invariant --------------
    if (!soakOnly) {
        std::printf("  -- Scene H: tunnel (dense front -> empty back, sum invariant) --\n");
        if (!init_world(true)) return 1;
        const int tid = add_portal(37.5, 37.5, 59.0);
        expect("tunnel created", tid > 0);
        const int spawned = spawn_gas(0, 14, 14, 12.0, 12.0, 3.3, 2.5f);
        expect("dense front gas spawned", spawned == 196);
        run_updates(2);
        const int total0 = layer_type_count(0, TYPE_A, "mech_h0.bin")
                         + layer_type_count(1, TYPE_A, "mech_h1.bin");
        expect("initial total accounted", total0 == spawned);

        run_updates(200);
        const int f_mid = layer_type_count(0, TYPE_A, "mech_h0.bin");
        const int b_mid = layer_type_count(1, TYPE_A, "mech_h1.bin");
        run_updates(400);
        const int f_end = layer_type_count(0, TYPE_A, "mech_h0.bin");
        const int b_end = layer_type_count(1, TYPE_A, "mech_h1.bin");
        std::printf("    flow: mid f=%d b=%d, end f=%d b=%d (total %d)\n",
                    f_mid, b_mid, f_end, b_end, total0);
        expect("molecules jumped to the back layer", b_mid > 0);
        expect("sum front+back invariant (transfer, not creation)",
               f_end + b_end == total0);
        // Net flux points toward equilibrium; near it both directions flow, so
        // allow a small fluctuation band.
        expect("flux continues toward equilibrium", b_end + 10 >= b_mid);
        // Full equality needs thousands of updates at the default TUNNEL_K
        // (owner feel-test calibrates it); the gate asserts steady progress.
        expect("equalization progresses (back >= 10% of total, growing)",
               b_end * 10 >= total0 && b_end > b_mid);
        expect("tunnel removable", SimAPI_RemoveMechObject(tid) == 1);
        // With the tunnel gone the counts freeze (dormancy of the jump path).
        const int f_frozen = layer_type_count(0, TYPE_A, "mech_h0.bin");
        run_updates(50);
        expect("no jumps after tunnel removal",
               layer_type_count(0, TYPE_A, "mech_h0.bin") == f_frozen);
        SimAPI_Shutdown();
    }

    // ---- Scene I: tunnel — the hot side leaks faster --------------------------
    if (!soakOnly) {
        std::printf("  -- Scene I: tunnel (hot side leaks faster than cold) --\n");
        // Cold side = molecules ISOLATED beyond the LJ cut (2.5σ = 7.5 for
        // σ=3; spacing 8): |a| is EXACTLY zero -> p = 0, zero jumps by
        // construction (a lattice-at-rest attempt fails here: square LJ
        // packing is unstable and its cohesive collapse jumps — the p(|a|)
        // droplet feature). Hot side = the same dilute layout at a thermal
        // speed: collisions produce the |a| spikes that leak.
        auto run_leak = [&](float speed) -> int {
            if (!init_world(true)) return -1;
            if (add_portal(37.5, 37.5, 59.0) <= 0) return -1;
            if (spawn_gas(0, 8, 8, 10.0, 10.0, 8.0, speed) != 64) return -1;
            run_updates(600);
            const int b = layer_type_count(1, TYPE_A, "mech_i1.bin");
            SimAPI_Shutdown();
            return b;
        };
        const int cold = run_leak(0.05f);
        const int hot = run_leak(4.0f);
        std::printf("    leaked after 600 updates: cold=%d hot=%d\n", cold, hot);
        expect("both measurements valid", cold >= 0 && hot >= 0);
        expect("hot side leaks faster", hot > cold);
    }

    // ---- Scene J: soak + perf (a dozen objects + tunnels, wall-clock) -------
    if (soakSecs > 0) {
        std::printf("  -- Scene J: %ds soak (4 axes + 4 pins + 2 apertures + "
                    "2 motors + a mobile portal + gas) --\n", soakSecs);
        if (!init_world(true)) return 1;
        int bodies_ok = 0;
        int motors_ok = 0;
        for (int k = 0; k < 4; ++k) {
            const int a = add_axis(15.0 + 14.0 * k, 22.0, TYPE_R);
            if (a > 0) ++bodies_ok;
            // Two axes run as motors (v2 §6): the drive path and its ledger
            // booking stay under the soak / sanitizer with everything else.
            if (a > 0 && k < 2 && SimAPI_SetMechDrive(a, 3, 1.5f, 200.0f) == 1) ++motors_ok;
            if (add_pin(15.0 + 14.0 * k, 52.0, TYPE_B) > 0) ++bodies_ok;
        }
        const int t1 = add_portal(37.5, 37.5, 59.0);
        // A MOBILE portal on a driven rail carrier (v2 §7) next to the static
        // one; its footprint straddles two domains as it travels.
        const int t2 = SimAPI_AddMechBody(85.0, 40.0, 0.0f, 2 | 4,
                                          TYPE_C, MECH_NO_PAYLOAD_ID, 40.0f);
        if (t2 > 0) SimAPI_SetMechDrive(t2, 1, 6.0f, 150.0f);
        expect("population created (8 bodies + 2 apertures + 2 motors)",
               bodies_ok == 8 && t1 > 0 && t2 > 0 && motors_ok == 2);
        expect("front gas spawned", spawn_gas(0, 12, 8, 12.0, 27.0, 3.6, 2.0f) == 96);
        expect("back gas spawned", spawn_gas(1, 8, 8, 16.0, 30.0, 3.6, 2.0f) == 64);

        const int total_a0 = layer_type_count(0, TYPE_A, "mech_j0.bin")
                           + layer_type_count(1, TYPE_A, "mech_j1.bin");
        const auto t_start = std::chrono::steady_clock::now();
        long long updates = 0;
        while (std::chrono::duration_cast<std::chrono::seconds>(
                   std::chrono::steady_clock::now() - t_start).count() < soakSecs) {
            for (int i = 0; i < 50; ++i) SimAPI_Update();
            updates += 50;
        }
        const double soak_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::steady_clock::now() - t_start).count();
        std::printf("    soak: %lld updates in %.1f s (%.3f ms/upd)\n",
                    updates, soak_ms / 1000.0, soak_ms / updates);
        expect("soak ran without CUDA errors", cudaGetLastError() == cudaSuccess);
        expect("all rotors alive after the soak",
               layer_type_count(0, TYPE_R, "mech_j0.bin") == 4 &&
               layer_type_count(1, TYPE_R, "mech_j1.bin") == 4);
        expect("all pins alive after the soak",
               layer_type_count(0, TYPE_B, "mech_j0.bin") == 4 &&
               layer_type_count(1, TYPE_B, "mech_j1.bin") == 4);
        expect("the mobile portal carrier survived (front only, never jumped)",
               layer_type_count(0, TYPE_C, "mech_j0.bin") == 1 &&
               layer_type_count(1, TYPE_C, "mech_j1.bin") == 0);
        expect("gas sum invariant through jumps",
               layer_type_count(0, TYPE_A, "mech_j0.bin")
               + layer_type_count(1, TYPE_A, "mech_j1.bin") == total_a0);

        // Perf: the same populated world, with vs without mech objects
        // (reported, not gated — see the report note about the shared GPU).
        const auto p0 = std::chrono::steady_clock::now();
        run_updates(300);
        const double with_ms = std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::steady_clock::now() - p0).count() / 1000.0 / 300.0;
        // Baseline: a fresh identical world WITHOUT mech objects.
        SimAPI_Shutdown();
        if (!init_world(true)) return 1;
        expect("baseline gas spawned", spawn_gas(0, 12, 8, 12.0, 27.0, 3.6, 2.0f) == 96
               && spawn_gas(1, 8, 8, 16.0, 30.0, 3.6, 2.0f) == 64);
        run_updates(50);   // settle
        const auto p1 = std::chrono::steady_clock::now();
        run_updates(300);
        const double without_ms = std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::steady_clock::now() - p1).count() / 1000.0 / 300.0;
        std::printf("    perf: with mech %.3f ms/upd, without %.3f ms/upd (x%.2f)\n",
                    with_ms, without_ms, with_ms / without_ms);
        SimAPI_Shutdown();
    }

    std::printf("  RESULT: %s\n", ok ? "PASS" : "FAIL");
    const int code = harness::summary();
    return (ok && code == 0) ? 0 : 1;
}
