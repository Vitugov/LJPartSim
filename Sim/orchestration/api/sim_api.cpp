#include "orchestration/api/sim_api.h"
#include "orchestration/api/Sim.h"
#include "gcore/log_macro.h"
#include "core/igw_config.h"
#include "orchestration/init/vram_budget.h"
#include "gcore/device_memory_ledger.h"
#include "core/configs/simulation_core_config.h"
#include "core/configs/domains_config.h"
#include "core/configs/spatial_config.h"
#include "core/configs/physics_config.h"
#include "core/configs/mech_config.h"
#include "core/configs/zones_config.h"
#include <cmath>
#include <cuda_runtime.h>
#include "gcore/cuda_error_check.h"
#include "orchestration/api/api_error_state.h"
#include "core/common/nvtx_profiling.h"
#include "core/substances/substance_catalog.h"
#include "core/substances/substance_validator.h"
#include "core/substances/reaction_catalog.h"
#include "core/substances/reaction_validator.h"
#include "orchestration/init/settings_catalog.h"
#include "physics/debug_flags.h"
#include <mutex>
#include <cstring>
#include <string>
#include <filesystem>

using Sim = particle_craft::orchestration::Sim;

// DIAG: control synchronization at the boundary of API calls (UpdateCamera <-> Update).
// Keep in sync with the value in world_simulation_manager.cu. For production = 0.
#define DEBUG_PER_PHASE_SYNC 0



// Global simulation instance
static Sim* g_sim = nullptr;
static particle_craft::substances::SubstanceCatalog g_catalog;
static particle_craft::substances::ReactionCatalog g_reactions;
static particle_craft::settings::SettingsCatalog g_settings_catalog;
// F5: the temperature-monitoring flag is a client preference, not world
// state — it survives re-init (Initialize/Load re-post it into the fresh
// instance; tool states themselves start cleared by design).
static bool g_temp_monitoring = false;

// ============================================================================
// Thread safety of the public API (D1b).
// The simulation runs on its OWN owner thread (MainController), OUTSIDE this
// guard: API entry points only post commands into the inbox / read the published
// snapshot; domain state is written exclusively by the owner (single-writer).
// Unity calls SimAPI_* from DIFFERENT threads (main + the URP render thread);
// this process-wide mutex serializes the API entries against each other and
// against Shutdown (render vs teardown). It does NOT serialize sim vs render —
// that decoupling is the point; the snapshot channel (triple buffer + events)
// carries the data across.
// INVARIANT: no SimAPI_* function may call another SimAPI_* (otherwise
// self-deadlock on the non-recursive mutex). Blocking calls (Update = make_step,
// Save) wait on owner futures WHILE HOLDING the mutex — safe: the owner never
// takes this mutex, and a concurrent Shutdown just waits its turn.
static std::mutex g_api_mutex;

// ============================================================================
// API guard: every export body runs under the mutex inside a try/catch. An
// escaping exception through extern "C" is UB in the client - instead it is
// logged, recorded in the sticky ApiErrorState (readable via
// SimAPI_GetLastError) and converted to the export's failure return value.
// ============================================================================
using particle_craft::core::ApiErrorState;

#define SIM_API_GUARD_BEGIN \
    std::lock_guard<std::mutex> lock(g_api_mutex); \
    try {

#define SIM_API_GUARD_END(name, fail_value) \
    } \
    catch (const gcore::CudaError& e) { \
        LOG_ERROR(std::string(name) + " failed: " + e.what()); \
        ApiErrorState::instance().set(static_cast<int>(e.code()), e.what()); \
        return fail_value; \
    } \
    catch (const std::exception& e) { \
        LOG_ERROR(std::string(name) + " failed: " + e.what()); \
        ApiErrorState::instance().set(-1, e.what()); \
        return fail_value; \
    } \
    catch (...) { \
        LOG_ERROR(std::string(name) + " failed: unknown exception"); \
        ApiErrorState::instance().set(-1, "unknown exception"); \
        return fail_value; \
    }

#define SIM_API_GUARD_END_VOID(name) \
    } \
    catch (const gcore::CudaError& e) { \
        LOG_ERROR(std::string(name) + " failed: " + e.what()); \
        ApiErrorState::instance().set(static_cast<int>(e.code()), e.what()); \
    } \
    catch (const std::exception& e) { \
        LOG_ERROR(std::string(name) + " failed: " + e.what()); \
        ApiErrorState::instance().set(-1, e.what()); \
    } \
    catch (...) { \
        LOG_ERROR(std::string(name) + " failed: unknown exception"); \
        ApiErrorState::instance().set(-1, "unknown exception"); \
    }

API_EXPORT int SimAPI_GetLastError(char* buf, int bufSize) {
    // No mutex: ApiErrorState has its own lock, and this must stay callable
    // even while another API call is blocked on the owner thread.
    return ApiErrorState::instance().get(buf, bufSize);
}

API_EXPORT void SimAPI_ClearLastError() {
    ApiErrorState::instance().clear();
}

API_EXPORT LibraryConstants SimAPI_GetLibraryConstants() {
    using namespace particle_craft::core::config;

    LibraryConstants settings;
    settings.sigma = base::SIGMA_MIN;
    settings.domainWidth = domains::WIDTH;
    settings.domainHeight = domains::HEIGHT;
    settings.chunksInDomainX = spatial::DomGridConfig::COLUMNS;
    settings.chunksInDomainY = spatial::DomGridConfig::ROWS;
    settings.maxActiveDomains = igw::config::ACTIVE_DOMAINS_MAX_COUNT;
    settings.maxViewedDomains = igw::config::VIEWED_DOMAINS_MAX_COUNT;
    return settings;
}

// Helper function to check initialization. Tests the FULLY-initialized flag,
// not just the pointer: a failed Initialize must not leave a half-alive
// instance answering API calls.
static bool check_initialization() {
    if (g_sim == nullptr || !g_sim->is_initialized()) {
        LOG_ERROR("SimAPI: simulation not initialized");
        return false;
    }
    return true;
}

// D3 layer validation (call only after check_initialization). Valid layer is in
// [0, layer_count): layer 1 in a one-layer world and any layer outside {0,1}
// are LOUD rejects — the sticky error is set and the caller returns its failure
// value. Keeps the (domain accessor, workspace accessor) selection honest.
static bool reject_layer(int layer) {
    if (layer >= 0 && layer < g_sim->layer_count()) return false;
    LOG_ERROR("SimAPI: rejected (layer " + std::to_string(layer)
              + " out of range; valid: 0=front" +
              (g_sim->layer_count() > 1 ? ", 1=back" : " only — one-layer world") + ")");
    ApiErrorState::instance().set(-1, "layer out of range for this world");
    return true;
}

// Destroy g_sim (used on shutdown and on failed init - no zombie instance).
static void destroy_sim() {
    if (g_sim != nullptr) {
        g_sim->shutdown();
        delete g_sim;
        g_sim = nullptr;
    }
}

// Simulation initialization
API_EXPORT bool SimAPI_Initialize(SimSettings settings) {
    SIM_API_GUARD_BEGIN

    if (!g_catalog.is_loaded()) {
        LOG_ERROR("SimAPI_Initialize: substances not set. Call SimAPI_SetSubstances first.");
        return false;
    }

    // Debug gates are WORLD state, not client preference (contrast
    // g_temp_monitoring): a test that disabled LJ and died must not poison
    // the next instance with silently-wrong physics.
    particle_craft::physics_engine::debug_flags::lj_interaction_enabled
        .store(true, std::memory_order_relaxed);

    // Release the previous instance if it exists
    destroy_sim();

    g_sim = new Sim();
    try {
        if (!g_sim->initialize(settings, g_catalog, g_reactions)) {
            LOG_ERROR("SimAPI_Initialize: initialize failed");
            destroy_sim();
            return false;
        }
    }
    catch (...) {
        destroy_sim();   // no half-initialized zombie; the guard records the error
        throw;
    }
    // F5: the monitoring flag is a client preference — re-post it into the
    // fresh instance (tool states themselves start cleared by design).
    if (g_temp_monitoring) g_sim->set_temperature_monitoring(true);
    return true;

    SIM_API_GUARD_END("SimAPI_Initialize", false)
}

// Release simulation resources
API_EXPORT void SimAPI_Shutdown() {
    SIM_API_GUARD_BEGIN
    if (g_sim != nullptr) {
        destroy_sim();

        // Forced CUDA synchronization + full context teardown
        cudaDeviceSynchronize();
        cudaDeviceReset();
    }
    SIM_API_GUARD_END_VOID("SimAPI_Shutdown")
}

// Graphics init (G1, step 2 of 2): visual stack + interop registration
API_EXPORT bool SimAPI_RegisterUnityRender(UnityRenderSettings render, SimVisualSettings visual) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return false;
    return g_sim->register_graphics_buffer(render, visual);
    SIM_API_GUARD_END("SimAPI_RegisterUnityRender", false)
}

// ---- VRAM budget (vram_budget.h). Pure / lock-free: no instance, no API mutex
// (the usage getter is HUD-rate and must not queue behind a blocking tick). ----
API_EXPORT void SimAPI_SetVramBudget(unsigned long long bytes) {
    particle_craft::orchestration::vram::set_budget(bytes);
    LOG_MESSAGE("[vram-budget] budget set to {:.2f} GB",
        static_cast<double>(bytes) / (1024.0 * 1024.0 * 1024.0));
}

API_EXPORT unsigned long long SimAPI_GetVramBudget() {
    return particle_craft::orchestration::vram::budget();
}

API_EXPORT unsigned long long SimAPI_EstimateVram(SimSettings settings, SimVisualSettings visual,
    int bondBufferSize, int includeVisual) {
    try {
        return particle_craft::orchestration::vram::estimate(
            settings, includeVisual != 0 ? &visual : nullptr, bondBufferSize).total();
    }
    catch (...) {
        return 0;
    }
}

API_EXPORT int SimAPI_GetMaxActiveDomains(SimSettings settings, SimVisualSettings visual,
    int bondBufferSize, int includeVisual, unsigned long long budgetBytes) {
    try {
        return particle_craft::orchestration::vram::max_active_domains(
            settings, includeVisual != 0 ? &visual : nullptr, bondBufferSize, budgetBytes);
    }
    catch (...) {
        return 0;
    }
}

API_EXPORT void SimAPI_GetVramUsage(unsigned long long* currentBytes, unsigned long long* peakBytes) {
    const auto totals = gcore::device_ledger::totals();
    if (currentBytes != nullptr) *currentBytes = totals.current;
    if (peakBytes != nullptr) *peakBytes = totals.peak;
}

// make_step: one tick on the owner thread, blocking (Paused only; no-op while Running)
API_EXPORT void SimAPI_Update() {
    PC_NVTX_SCOPE("SimAPI_Update");
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return;
    g_sim->update();
    SIM_API_GUARD_END_VOID("SimAPI_Update")
}

// Self-driven stepping on (the owner loop ticks continuously)
API_EXPORT void SimAPI_Play() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return;
    g_sim->play();
    SIM_API_GUARD_END_VOID("SimAPI_Play")
}

// Freeze the physics; camera/paging/spawn/remove/render stay alive
API_EXPORT void SimAPI_Pause() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return;
    g_sim->pause();
    SIM_API_GUARD_END_VOID("SimAPI_Pause")
}

// Speed limit for the self-driven loop (integrations/s; default unlimited)
API_EXPORT void SimAPI_SetSimulationSpeedLimit(int integrations_per_second) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return;
    g_sim->set_simulation_speed_limit(integrations_per_second);
    SIM_API_GUARD_END_VOID("SimAPI_SetSimulationSpeedLimit")
}

// Measured rate: integrations over the last second (same unit as the limit)
API_EXPORT int SimAPI_GetSimulationSpeed() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    return g_sim->get_simulation_speed();
    SIM_API_GUARD_END("SimAPI_GetSimulationSpeed", 0)
}

// Update camera information
API_EXPORT int SimAPI_UpdateCamera(double worldX, double worldY, double viewportWidth, double viewportHeight) {
    PC_NVTX_SCOPE("SimAPI_UpdateCamera");
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
#if DEBUG_PER_PHASE_SYNC
    // DIAG: ensure the previous Update has fully completed on the GPU before recomputing
    // active domains. A control test of the UpdateCamera <-> Update race hypothesis.
    CHECK_CUDA_ERROR(cudaDeviceSynchronize());
#endif
    return g_sim->update_camera(worldX, worldY, viewportWidth, viewportHeight);
    SIM_API_GUARD_END("SimAPI_UpdateCamera", -1)
}

API_EXPORT void SimAPI_UpdateUnityBuffer() {
    PC_NVTX_SCOPE("SimAPI_UpdateUnityBuffer");
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return;
    g_sim->update_unity_buffer();
    SIM_API_GUARD_END_VOID("SimAPI_UpdateUnityBuffer")
}

API_EXPORT bool SimAPI_IsInitialized() {
    std::lock_guard<std::mutex> lock(g_api_mutex);
    return g_sim != nullptr && g_sim->is_initialized();
}

API_EXPORT void SimAPI_SetDisplayMode(int mode) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return;
    g_sim->set_display_mode(mode);
    SIM_API_GUARD_END_VOID("SimAPI_SetDisplayMode")
}

API_EXPORT int SimAPI_SetLayerDisplay(int mode) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (mode < 0 || mode > 2) {
        LOG_ERROR("SimAPI_SetLayerDisplay: rejected (mode " + std::to_string(mode)
                  + "; valid: 0=front only, 1=back only, 2=front over back)");
        ApiErrorState::instance().set(-1, "layer display mode out of range");
        return 0;
    }
    g_sim->set_layer_display(mode);
    return 1;
    SIM_API_GUARD_END("SimAPI_SetLayerDisplay", 0)
}

API_EXPORT int SimAPI_SetGravity(float gx, float gy) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    constexpr float limit = particle_craft::core::config::physics::GRAVITY_LIMIT;
    if (!std::isfinite(gx) || !std::isfinite(gy) ||
        std::fabs(gx) > limit || std::fabs(gy) > limit) {
        LOG_ERROR("SimAPI_SetGravity: rejected (components must be finite, |g| <= "
                  + std::to_string(limit) + ")");
        return 0;
    }
    g_sim->set_gravity(gx, gy);
    return 1;
    SIM_API_GUARD_END("SimAPI_SetGravity", 0)
}

API_EXPORT int SimAPI_SetGravityG(float g) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (!std::isfinite(g) || g < 0.0f) {
        LOG_ERROR("SimAPI_SetGravityG: rejected (must be finite and >= 0)");
        return 0;
    }
    if (!g_sim->set_gravity_g(g)) {
        LOG_ERROR("SimAPI_SetGravityG: rejected (gravity disabled for this world)");
        ApiErrorState::instance().set(-1,
            "SimAPI_SetGravityG: intermolecular gravity is disabled for this world");
        return 0;
    }
    return 1;
    SIM_API_GUARD_END("SimAPI_SetGravityG", 0)
}

API_EXPORT int SimAPI_SpawnMolecules(const SpawnMoleculeRequest* requests, int count, SpawnResult* results, int layer,
                                     const SpawnBondRequest* bonds, int bondCount, int autoBonds) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) {
        // Loud reject: stamp every result SPAWN_INVALID_LAYER (D3) so the client
        // sees the per-request status, not just the 0 return.
        if (results != nullptr && count > 0) {
            for (int i = 0; i < count; ++i)
                results[i].status = particle_craft::core::shared::SPAWN_INVALID_LAYER;
        }
        return 0;
    }
    return g_sim->spawn_molecules(layer, requests, count, results, bonds, bondCount, autoBonds);
    SIM_API_GUARD_END("SimAPI_SpawnMolecules", 0)
}

API_EXPORT int SimAPI_AddBondZone(double x1, double y1, double x2, double y2, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    const int covered = g_sim->add_bond_zone(layer, x1, y1, x2, y2);
    if (covered <= 0) {
        ApiErrorState::instance().set(-1,
            "SimAPI_AddBondZone: rejected (not a bond world, zone budget full, "
            "or the rect covers no active domain)");
        return 0;
    }
    return covered;
    SIM_API_GUARD_END("SimAPI_AddBondZone", 0)
}

API_EXPORT int SimAPI_SetDomainsConstantActive(double x1, double y1, double x2, double y2) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
    return g_sim->set_domains_constant_active(x1, y1, x2, y2);
    SIM_API_GUARD_END("SimAPI_SetDomainsConstantActive", -1)
}

API_EXPORT int SimAPI_ClearDomainsConstantActive(double x1, double y1, double x2, double y2) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
    return g_sim->clear_domains_constant_active(x1, y1, x2, y2);
    SIM_API_GUARD_END("SimAPI_ClearDomainsConstantActive", -1)
}

API_EXPORT int SimAPI_ClearAllConstantActive() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
    return g_sim->clear_all_constant_active();
    SIM_API_GUARD_END("SimAPI_ClearAllConstantActive", -1)
}

API_EXPORT int SimAPI_GetConstantActiveCount() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    return g_sim->get_constant_active_count();
    SIM_API_GUARD_END("SimAPI_GetConstantActiveCount", 0)
}

API_EXPORT int SimAPI_RemoveMolecules(double x1, double y1, double x2, double y2, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->remove_molecules(layer, x1, y1, x2, y2);
    SIM_API_GUARD_END("SimAPI_RemoveMolecules", 0)
}

// ---------------------------------------------------------------------------
// F5 runtime region tools. API-surface validation + the temperature-unit
// conversion (temperatureFactor t -> engine kin units t²) live HERE; the
// engine below deals in kin units only.
// ---------------------------------------------------------------------------

static bool valid_world_rect(double x1, double y1, double x2, double y2) {
    return std::isfinite(x1) && std::isfinite(y1) && std::isfinite(x2) && std::isfinite(y2);
}

static bool valid_tool_disk(float cx, float cy, float radius) {
    namespace dom = particle_craft::core::config::domains;
    return std::isfinite(cx) && std::isfinite(cy) && std::isfinite(radius)
        && radius > 0.0f && radius <= dom::WIDTH_F;
}

// ---------------------------------------------------------------------------
// Mech objects (tunnel / axis / pin, M8). Layer-agnostic and two-layer-only:
// a one-layer world is a LOUD reject at this surface (sticky error), like a
// bad layer elsewhere. Pure-math validation (finite, rect size) lives here;
// residency / capacity / type validation is owner-side (MechController), and
// its 0-result gets a generic sticky error stamped here.
// ---------------------------------------------------------------------------

// v2 step 7: the GLOBAL one-layer reject is gone — a one-layer world hosts
// single-payload bodies (anchors, rails, drives). What still needs two layers
// is the INTER-LAYER part of a body: a second payload (the coupling) and an
// aperture (there is nowhere to jump to).
static bool reject_missing_layer(const char* name, int type_back, float aperture_d) {
    if (g_sim->layer_count() > 1) return false;
    if (type_back == -1 && aperture_d <= 0.0f) return false;
    LOG_ERROR(std::string(name) + ": rejected (a back payload / an aperture requires "
        "a two-layer world)");
    ApiErrorState::instance().set(-1,
        "mech: a back payload or an aperture requires a two-layer world");
    return true;
}

// (О9 — the bonds × mech reject that used to live here — was LIFTED
// 2026-07-28. Its reason was the tunnel: a jumping molecule left its bond
// payload behind, so a bonded jumper tore its partners' wells away
// unaccounted and the receiver got a liq anchor that did not match its
// buffer. Both halves are closed now: T1 REFUSES bonded molecules
// (bond_links_design §4d stage 0) and T2 carries the tag + liq anchor of an
// unbonded jumper. The remaining, ACCEPTED and MARKED, hole is a welded mech
// payload deleted by RemoveMechObject / decay — see MECH_BONDED_REMOVAL.)

API_EXPORT int SimAPI_SetEnergyMeter(int stride, int layers, const char* path) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (stride < 0) {
        LOG_ERROR("SimAPI_SetEnergyMeter: rejected (stride must be >= 0)");
        ApiErrorState::instance().set(-1, "SetEnergyMeter: stride must be >= 0");
        return 0;
    }
    if (stride > 0) {
        if (layers < 0 || layers > 2) {
            LOG_ERROR("SimAPI_SetEnergyMeter: rejected (layers must be 0=front, 1=back, 2=both)");
            ApiErrorState::instance().set(-1, "SetEnergyMeter: layers must be 0, 1 or 2");
            return 0;
        }
        if (layers != 0 && g_sim->layer_count() < 2) {
            LOG_ERROR("SimAPI_SetEnergyMeter: rejected (layers=" + std::to_string(layers)
                      + " requires a two-layer world)");
            ApiErrorState::instance().set(-1,
                "SetEnergyMeter: back-layer measurement requires a two-layer world");
            return 0;
        }
        if (path == nullptr || path[0] == '\0') {
            LOG_ERROR("SimAPI_SetEnergyMeter: rejected (path must be a full file path)");
            ApiErrorState::instance().set(-1, "SetEnergyMeter: path must be a full file path");
            return 0;
        }
    }
    const int result = g_sim->set_energymeter(stride, layers, path);
    if (result == 0) {
        ApiErrorState::instance().set(-1,
            "SetEnergyMeter rejected (file open failure or meter channel unavailable)");
    }
    return result;
    SIM_API_GUARD_END("SimAPI_SetEnergyMeter", 0)
}

API_EXPORT int SimAPI_AddMechBody(double cx, double cy, float theta0,
                                  int anchorMask, int typeFront, int typeBack,
                                  float apertureD) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_missing_layer("SimAPI_AddMechBody", typeBack, apertureD)) return 0;
    namespace dom = particle_craft::core::config::domains;
    // Pure-math validation here; composition invariants, types, residency and
    // capacity are owner-side (MechController::add_body).
    if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(theta0)
        || !std::isfinite(apertureD)) {
        LOG_ERROR("SimAPI_AddMechBody: rejected (non-finite pose or aperture)");
        ApiErrorState::instance().set(-1, "mech body pose/aperture must be finite");
        return 0;
    }
    if (anchorMask < 0 || anchorMask > 7) {
        LOG_ERROR("SimAPI_AddMechBody: rejected (anchorMask bits are 1=X, 2=Y, 4=THETA)");
        ApiErrorState::instance().set(-1, "mech anchorMask out of range (0..7)");
        return 0;
    }
    if (apertureD < 0.0f || apertureD > dom::WIDTH_F || apertureD > dom::HEIGHT_F) {
        LOG_ERROR("SimAPI_AddMechBody: rejected (aperture diameter must fit a domain, <= 75)");
        ApiErrorState::instance().set(-1, "mech aperture diameter out of range (0 < d <= 75)");
        return 0;
    }
    // A MOBILE aperture (a body with matter, hence one that drifts) is covered
    // conservatively, and d + 2*MARGIN — not d — is what must fit a domain:
    // a longer footprint can straddle THREE grid lines per axis, overflow the
    // per-body cell budget and make the scanned-cell set depend on the async
    // mirror. An anchored aperture carries no margin and keeps the full 75.
    if (apertureD > 0.0f && (typeFront != -1 || typeBack != -1)
        && apertureD > particle_craft::core::config::mech::MAX_MOBILE_APERTURE_D) {
        LOG_ERROR("SimAPI_AddMechBody: rejected (a MOBILE aperture is limited to d <= "
            + std::to_string(particle_craft::core::config::mech::MAX_MOBILE_APERTURE_D)
            + "; its conservative footprint must fit one domain)");
        ApiErrorState::instance().set(-1,
            "mech: a mobile aperture must satisfy d + 2*coverage margin <= domain size");
        return 0;
    }
    const int id = g_sim->add_mech_body(cx, cy, theta0, anchorMask,
                                        typeFront, typeBack, apertureD);
    if (id <= 0) {
        ApiErrorState::instance().set(-1,
            "AddMechBody rejected (no payload and no anchored aperture, bad type, "
            "outside the active set, or registry full)");
        return 0;
    }
    return id;
    SIM_API_GUARD_END("SimAPI_AddMechBody", 0)
}

API_EXPORT int SimAPI_GetMechObjects(MechObjectInfo* buffer, int capacity) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (buffer == nullptr || capacity <= 0) {
        LOG_ERROR("SimAPI_GetMechObjects: rejected (null buffer or capacity <= 0)");
        ApiErrorState::instance().set(-1, "GetMechObjects: buffer/capacity invalid");
        return 0;
    }
    return g_sim->get_mech_objects(buffer, capacity);
    SIM_API_GUARD_END("SimAPI_GetMechObjects", 0)
}

API_EXPORT int SimAPI_RemoveMechObject(int objectId) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    return g_sim->remove_mech_object(objectId);
    SIM_API_GUARD_END("SimAPI_RemoveMechObject", 0)
}

API_EXPORT int SimAPI_SetMechDrive(int objectId, int dof, float target, float gain) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    // Pure-math validation here (the mech surface convention); identity,
    // anchor-conflict and stability validation live owner-side.
    if (dof < 1 || dof > 3 || !std::isfinite(target) || !std::isfinite(gain) || gain <= 0.0f) {
        LOG_ERROR("SimAPI_SetMechDrive: rejected (dof 1=X/2=Y/3=THETA, finite target, gain > 0)");
        ApiErrorState::instance().set(-1, "mech drive args invalid (dof 1..3, finite target, gain > 0)");
        return 0;
    }
    const int ok = g_sim->set_mech_drive(objectId, dof, target, gain);
    if (ok == 0) {
        ApiErrorState::instance().set(-1,
            "SetMechDrive rejected (unknown/condemned id, anchored or impossible dof, "
            "or gain above the stability ceiling)");
    }
    return ok;
    SIM_API_GUARD_END("SimAPI_SetMechDrive", 0)
}

API_EXPORT int SimAPI_ClearMechDrive(int objectId) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    const int ok = g_sim->clear_mech_drive(objectId);
    if (ok == 0) {
        ApiErrorState::instance().set(-1, "ClearMechDrive rejected (unknown or condemned id)");
    }
    return ok;
    SIM_API_GUARD_END("SimAPI_ClearMechDrive", 0)
}

API_EXPORT int SimAPI_SetMechSpark(int objectId, float energy, int updates) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    // Pure-math validation here (the mech surface convention); identity,
    // payload and the buffers precondition live owner-side.
    if (!std::isfinite(energy) || energy <= 0.0f
        || energy > particle_craft::core::config::mech::SPARK_ENERGY_LIMIT || updates < 0) {
        LOG_ERROR("SimAPI_SetMechSpark: rejected (energy in (0, 1e6], updates >= 0)");
        ApiErrorState::instance().set(-1, "mech spark args invalid (energy in (0, 1e6], updates >= 0)");
        return 0;
    }
    const int ok = g_sim->set_mech_spark(objectId, energy, updates);
    if (ok == 0) {
        ApiErrorState::instance().set(-1,
            "SetMechSpark rejected (unknown/condemned id, a body without payload, "
            "a world without energy buffers, or a level below one quantum)");
    }
    return ok;
    SIM_API_GUARD_END("SimAPI_SetMechSpark", 0)
}

API_EXPORT int SimAPI_ClearMechSpark(int objectId) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    const int ok = g_sim->clear_mech_spark(objectId);
    if (ok == 0) {
        ApiErrorState::instance().set(-1, "ClearMechSpark rejected (unknown or condemned id)");
    }
    return ok;
    SIM_API_GUARD_END("SimAPI_ClearMechSpark", 0)
}

// ---------------------------------------------------------------------------
// Feed / sink zones (docs/feed_sink_zones_plan.md). Pure-math validation here
// (the mech surface convention); identity, types, capacity and the density
// caps are owner-side (ZonesController), and its 0-result gets a generic
// sticky error stamped here (the precise reason is in the log).
// ---------------------------------------------------------------------------

static bool reject_zone_args(const char* name, double x1, double y1, double x2, double y2,
                             const ZoneEntry* entries, int entryCount, int minEntries,
                             int period) {
    namespace zc = particle_craft::core::config::zones;
    const char* why = nullptr;
    if (!valid_world_rect(x1, y1, x2, y2)) why = "the rect must be finite";
    else if (!(x1 < x2) || !(y1 < y2)) why = "the rect must satisfy x1 < x2 and y1 < y2";
    else if (x2 - x1 > zc::MAX_EXTENT || y2 - y1 > zc::MAX_EXTENT) why = "a rect side exceeds 16 domains";
    else if (period < 1 || period > zc::MAX_PERIOD) why = "period out of range [1, 1e6]";
    else if (entryCount < minEntries || entryCount > zc::MAX_ENTRIES) why = "entry count out of range";
    else if (entryCount > 0 && entries == nullptr) why = "entries is null";
    else {
        for (int i = 0; i < entryCount; ++i) {
            if (!std::isfinite(entries[i].density) || entries[i].density < 0.0f) {
                why = "a density must be finite and >= 0";
                break;
            }
        }
    }
    if (why == nullptr) return false;
    LOG_ERROR(std::string(name) + ": rejected (" + why + ")");
    ApiErrorState::instance().set(-1, std::string(name) + ": " + why);
    return true;
}

API_EXPORT int SimAPI_AddFeedZone(double x1, double y1, double x2, double y2, int layer,
                                  const ZoneEntry* entries, int entryCount,
                                  float velocityX, float velocityY,
                                  float thermalSpeed, float bufferTemperature,
                                  int period) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    if (reject_zone_args("SimAPI_AddFeedZone", x1, y1, x2, y2, entries, entryCount, 1, period)) return 0;
    constexpr float v_limit = particle_craft::core::config::physics::VELOCITY_LIMIT;
    if (!std::isfinite(velocityX) || !std::isfinite(velocityY)
        || velocityX * velocityX + velocityY * velocityY > v_limit * v_limit
        || !std::isfinite(thermalSpeed) || thermalSpeed < 0.0f || thermalSpeed > v_limit
        || !std::isfinite(bufferTemperature) || bufferTemperature < 0.0f) {
        LOG_ERROR("SimAPI_AddFeedZone: rejected (finite velocity within the engine's velocity limit "
                  + std::to_string(v_limit) + ", thermalSpeed in [0, limit], bufferTemperature >= 0)");
        ApiErrorState::instance().set(-1, "AddFeedZone: velocity / thermalSpeed / bufferTemperature invalid");
        return 0;
    }
    const int id = g_sim->add_zone(1, layer, x1, y1, x2, y2, entries, entryCount,
                                   velocityX, velocityY, thermalSpeed, bufferTemperature, period);
    if (id <= 0) {
        ApiErrorState::instance().set(-1,
            "AddFeedZone rejected (unknown / duplicated / multi-site type, summed density above "
            "the per-area limit, bufferTemperature without energy buffers, or registry full)");
        return 0;
    }
    return id;
    SIM_API_GUARD_END("SimAPI_AddFeedZone", 0)
}

API_EXPORT int SimAPI_AddSinkZone(double x1, double y1, double x2, double y2, int layer,
                                  const ZoneEntry* entries, int entryCount, int period) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    if (reject_zone_args("SimAPI_AddSinkZone", x1, y1, x2, y2, entries, entryCount, 0, period)) return 0;
    const int id = g_sim->add_zone(2, layer, x1, y1, x2, y2, entries, entryCount,
                                   0.0f, 0.0f, 0.0f, 0.0f, period);
    if (id <= 0) {
        ApiErrorState::instance().set(-1,
            "AddSinkZone rejected (unknown or duplicated type, or registry full)");
        return 0;
    }
    return id;
    SIM_API_GUARD_END("SimAPI_AddSinkZone", 0)
}

API_EXPORT int SimAPI_SetZoneEntries(int zoneId, const ZoneEntry* entries, int entryCount) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    namespace zc = particle_craft::core::config::zones;
    bool bad = entryCount < 0 || entryCount > zc::MAX_ENTRIES || (entryCount > 0 && entries == nullptr);
    for (int i = 0; !bad && i < entryCount; ++i) {
        bad = !std::isfinite(entries[i].density) || entries[i].density < 0.0f;
    }
    if (bad) {
        LOG_ERROR("SimAPI_SetZoneEntries: rejected (entry count in range, non-null, finite densities >= 0)");
        ApiErrorState::instance().set(-1, "SetZoneEntries: entries invalid");
        return 0;
    }
    const int ok = g_sim->set_zone_entries(zoneId, entries, entryCount);
    if (ok == 0) {
        ApiErrorState::instance().set(-1,
            "SetZoneEntries rejected (unknown zone id, bad entry list for the zone's kind, "
            "or summed density above the per-area limit)");
    }
    return ok;
    SIM_API_GUARD_END("SimAPI_SetZoneEntries", 0)
}

API_EXPORT int SimAPI_SetZoneEnabled(int zoneId, int enabled) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    const int ok = g_sim->set_zone_enabled(zoneId, enabled);
    if (ok == 0) ApiErrorState::instance().set(-1, "SetZoneEnabled rejected (unknown zone id)");
    return ok;
    SIM_API_GUARD_END("SimAPI_SetZoneEnabled", 0)
}

API_EXPORT int SimAPI_RemoveZone(int zoneId) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    const int ok = g_sim->remove_zone(zoneId);
    if (ok == 0) ApiErrorState::instance().set(-1, "RemoveZone rejected (unknown zone id)");
    return ok;
    SIM_API_GUARD_END("SimAPI_RemoveZone", 0)
}

API_EXPORT int SimAPI_ClearZones() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    return g_sim->clear_zones();
    SIM_API_GUARD_END("SimAPI_ClearZones", 0)
}

API_EXPORT int SimAPI_GetZones(ZoneInfo* buffer, int capacity) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (buffer == nullptr || capacity <= 0) {
        LOG_ERROR("SimAPI_GetZones: rejected (null buffer or capacity <= 0)");
        ApiErrorState::instance().set(-1, "GetZones: buffer/capacity invalid");
        return 0;
    }
    return g_sim->get_zones(buffer, capacity);
    SIM_API_GUARD_END("SimAPI_GetZones", 0)
}

API_EXPORT int SimAPI_GetZoneEntries(int zoneId, ZoneEntryInfo* buffer, int capacity) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (buffer == nullptr || capacity <= 0) {
        LOG_ERROR("SimAPI_GetZoneEntries: rejected (null buffer or capacity <= 0)");
        ApiErrorState::instance().set(-1, "GetZoneEntries: buffer/capacity invalid");
        return 0;
    }
    return g_sim->get_zone_entries(zoneId, buffer, capacity);
    SIM_API_GUARD_END("SimAPI_GetZoneEntries", 0)
}

API_EXPORT int SimAPI_AddThermoZone(double x1, double y1, double x2, double y2,
                                    float targetTemperature, float coupling, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
    if (reject_layer(layer)) return -1;
    if (!valid_world_rect(x1, y1, x2, y2) ||
        !std::isfinite(targetTemperature) || targetTemperature < 0.0f ||
        !(coupling > 0.0f) || coupling > 1.0f) {
        LOG_ERROR("SimAPI_AddThermoZone: rejected (finite rect, target >= 0, coupling in (0,1])");
        return -1;
    }
    return g_sim->add_thermo_zone(layer, x1, y1, x2, y2,
        targetTemperature * targetTemperature, coupling);
    SIM_API_GUARD_END("SimAPI_AddThermoZone", -1)
}

API_EXPORT int SimAPI_ClearThermoZones() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
    return g_sim->clear_thermo_zones();
    SIM_API_GUARD_END("SimAPI_ClearThermoZones", -1)
}

API_EXPORT int SimAPI_ClearThermoZonesInRect(double x1, double y1, double x2, double y2, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
    if (reject_layer(layer)) return -1;
    if (!valid_world_rect(x1, y1, x2, y2)) return -1;
    return g_sim->clear_thermo_zones_in_rect(layer, x1, y1, x2, y2);
    SIM_API_GUARD_END("SimAPI_ClearThermoZonesInRect", -1)
}

API_EXPORT int SimAPI_SetThermoBrush(int active, float cx, float cy, float radius,
                                     float targetTemperature, float coupling, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    if (active != 0 && (!valid_tool_disk(cx, cy, radius) ||
        !std::isfinite(targetTemperature) || targetTemperature < 0.0f ||
        !(coupling > 0.0f) || coupling > 1.0f)) {
        LOG_ERROR("SimAPI_SetThermoBrush: rejected (finite disk, radius in (0,75], "
                  "target >= 0, coupling in (0,1])");
        return 0;
    }
    g_sim->set_thermo_brush(layer, active, cx, cy, radius,
        targetTemperature * targetTemperature, coupling);
    return 1;
    SIM_API_GUARD_END("SimAPI_SetThermoBrush", 0)
}

API_EXPORT int SimAPI_SetForceHand(int active, float cx, float cy, float radius,
                                   float strength, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    constexpr float strength_limit = particle_craft::core::config::physics::ABSOLUTE_FORCE_LIMIT;
    if (active != 0 && (!valid_tool_disk(cx, cy, radius) ||
        !std::isfinite(strength) || std::fabs(strength) > strength_limit)) {
        LOG_ERROR("SimAPI_SetForceHand: rejected (finite disk, radius in (0,75], "
                  "|strength| <= ABSOLUTE_FORCE_LIMIT)");
        return 0;
    }
    g_sim->set_force_hand(layer, active, cx, cy, radius, strength);
    return 1;
    SIM_API_GUARD_END("SimAPI_SetForceHand", 0)
}

API_EXPORT int SimAPI_SetTemperatureMonitoring(int enabled) {
    SIM_API_GUARD_BEGIN
    g_temp_monitoring = (enabled != 0);
    if (g_sim != nullptr && g_sim->is_initialized()) {
        g_sim->set_temperature_monitoring(g_temp_monitoring);
    }
    return 1;
    SIM_API_GUARD_END("SimAPI_SetTemperatureMonitoring", 0)
}

API_EXPORT int SimAPI_GetDomainTemperatures(double x1, double y1, double x2, double y2,
                                            float* out, int capacity, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1;
    if (reject_layer(layer)) return -1;
    if (out == nullptr || capacity <= 0 || !valid_world_rect(x1, y1, x2, y2)) return -1;
    return g_sim->get_domain_temperatures(layer, x1, y1, x2, y2, out, capacity);
    SIM_API_GUARD_END("SimAPI_GetDomainTemperatures", -1)
}

API_EXPORT float SimAPI_GetMoleculeSpacing(int moleculeTypeId) {
    // Guarded (audit F-2): the unguarded g_sim deref raced a concurrent Shutdown.
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1.0f;
    return g_sim->get_molecule_spacing(moleculeTypeId);
    SIM_API_GUARD_END("SimAPI_GetMoleculeSpacing", -1.0f)
}

API_EXPORT float SimAPI_GetMaxFillDensity(int moleculeTypeId) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return -1.0f;
    return g_sim->get_max_fill_density(moleculeTypeId);
    SIM_API_GUARD_END("SimAPI_GetMaxFillDensity", -1.0f)
}

API_EXPORT void SimAPI_TestLogging(const char* message) {
    LOG_MESSAGE(std::string("Test logging: ") + message);
}

API_EXPORT int SimAPI_SetSubstances(const char* json) {
    SIM_API_GUARD_BEGIN
    if (json == nullptr) {
        LOG_ERROR("SimAPI_SetSubstances: null json");
        return 0;
    }
    // A live sim holds SubstancesData raw pointers INTO the catalog's storage
    // (lookup builders, spawn validation) — reloading underneath it would leave
    // them dangling. Contract: substances are fixed for the instance lifetime;
    // Shutdown first to set a different catalog.
    if (g_sim != nullptr) {
        LOG_ERROR("SimAPI_SetSubstances: rejected — simulation is initialized "
                  "(substances are fixed for the instance lifetime; call SimAPI_Shutdown first)");
        return 0;
    }
    // Atomic accept/reject (F10-R8): a rejected catalog throws WITHOUT touching
    // the current one; the guard records the violation summary for GetLastError.
    g_catalog.load_from_string(json);
    // A reactions catalog binds substance NAMES to type indices AT SET TIME —
    // it is only valid against the document it resolved with. A successful
    // substances swap therefore CLEARS it (stale bindings would silently pair
    // wrong reactants / spawn nonexistent product types); the client re-sets
    // reactions after. A rejected swap (throw above) keeps both catalogs.
    g_reactions.clear();
    return 1;
    SIM_API_GUARD_END("SimAPI_SetSubstances", 0)
}

API_EXPORT int SimAPI_ValidateSubstances(const char* json, char* buf, int bufSize) {
    // Deliberately NO mutex and NO globals (same exemption class as
    // SimAPI_GetLastError): validate_catalog is a pure function of the input,
    // so this stays callable at any time — including while a simulation runs
    // (live molecule-editor feedback) or while another API call blocks on the
    // owner thread. Both the size probe and the fill call re-validate from
    // scratch; being pure, they agree by construction.
    try {
        if (json == nullptr) return 0;
        const std::string report = particle_craft::substances::serialize_validation_report(
            particle_craft::substances::validate_catalog(json));
        const int required = static_cast<int>(report.size()) + 1;
        if (buf == nullptr || bufSize <= 0) {
            return required;
        }
        const int to_copy = (required < bufSize) ? required : bufSize;
        std::memcpy(buf, report.c_str(), to_copy - 1);
        buf[to_copy - 1] = '\0';
        return to_copy;
    }
    catch (...) {
        // Pure by contract — no sticky error state either. 0 = report unavailable.
        return 0;
    }
}

API_EXPORT int SimAPI_SetReactions(const char* json) {
    SIM_API_GUARD_BEGIN
    // Same lifetime contract as substances: fixed for the instance lifetime.
    if (g_sim != nullptr) {
        LOG_ERROR("SimAPI_SetReactions: rejected — simulation is initialized "
                  "(reactions are fixed for the instance lifetime; call SimAPI_Shutdown first)");
        return 0;
    }
    if (json == nullptr || json[0] == '\0') {
        g_reactions.clear();
        return 1;
    }
    if (!g_catalog.is_loaded()) {
        LOG_ERROR("SimAPI_SetReactions: substances not set — call SimAPI_SetSubstances first "
                  "(rule names resolve against the substances document)");
        return 0;
    }
    // Atomic accept/reject: a rejected catalog throws without touching the
    // current one; the guard records the summary for GetLastError.
    g_reactions.load_from_string(g_catalog.get_json_string(), json);
    return 1;
    SIM_API_GUARD_END("SimAPI_SetReactions", 0)
}

API_EXPORT int SimAPI_ValidateReactions(const char* substancesJson,
                                        const char* reactionsJson,
                                        char* buf, int bufSize) {
    // Deliberately NO mutex and NO globals (the SimAPI_ValidateSubstances
    // exemption class): a pure function of the two inputs.
    try {
        if (substancesJson == nullptr || reactionsJson == nullptr) return 0;
        const std::string report = particle_craft::substances::serialize_reaction_report(
            particle_craft::substances::validate_reactions(substancesJson, reactionsJson));
        const int required = static_cast<int>(report.size()) + 1;
        if (buf == nullptr || bufSize <= 0) {
            return required;
        }
        const int to_copy = (required < bufSize) ? required : bufSize;
        std::memcpy(buf, report.c_str(), to_copy - 1);
        buf[to_copy - 1] = '\0';
        return to_copy;
    }
    catch (...) {
        return 0;
    }
}

API_EXPORT int SimAPI_GetReactionsJson(char* buf, int bufSize) {
    SIM_API_GUARD_BEGIN
    const auto& json_str = g_reactions.get_json_string();
    const int required = static_cast<int>(json_str.size()) + 1;
    if (buf == nullptr || bufSize <= 0) {
        return required;
    }
    const int to_copy = (required < bufSize) ? required : bufSize;
    std::memcpy(buf, json_str.c_str(), to_copy - 1);
    buf[to_copy - 1] = '\0';
    return to_copy;
    SIM_API_GUARD_END("SimAPI_GetReactionsJson", 0)
}

API_EXPORT int SimAPI_Save(const char* directoryPath) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (directoryPath == nullptr) return 0;
    return g_sim->save(directoryPath) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_Save", 0)
}

API_EXPORT int SimAPI_SaveInProgress() {
    SIM_API_GUARD_BEGIN
    if (g_sim == nullptr || !g_sim->is_initialized()) return 0;
    return g_sim->save_in_progress() ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_SaveInProgress", 0)
}

API_EXPORT int SimAPI_Load(const char* directoryPath) {
    SIM_API_GUARD_BEGIN
    if (directoryPath == nullptr) return 0;

    // Self-contained: read substances + settings (+ optional reactions) from
    // the save folder, then init.
    const std::filesystem::path dir(directoryPath);
    g_catalog.load_from_file((dir / "substances.json").string());
    g_settings_catalog.load_from_file((dir / "settings.json").string());
    if (std::filesystem::exists(dir / "reactions.json")) {
        g_reactions.load_from_file(g_catalog.get_json_string(),
            (dir / "reactions.json").string());
    } else {
        g_reactions.clear();   // absent = dormant (F13-R14)
    }

    // Debug gates reset like on Initialize (world state, not preference).
    particle_craft::physics_engine::debug_flags::lj_interaction_enabled
        .store(true, std::memory_order_relaxed);

    // Release the previous instance if it exists
    destroy_sim();

    g_sim = new Sim();
    try {
        if (!g_sim->initialize(g_settings_catalog.get_sim_settings(), g_catalog, g_reactions)) {
            LOG_ERROR("SimAPI_Load: initialize failed");
            destroy_sim();
            return 0;
        }

        // Seed domains from the save folder (before any camera update).
        if (!g_sim->load_worlds(directoryPath)) {
            LOG_ERROR("SimAPI_Load: load_worlds failed");
            destroy_sim();
            return 0;
        }

        // MechObjects section (M9): optional mech.json — the registry is
        // restored, the twin molecules are already in the loaded content
        // (rebind re-finds them by position bits). A failed section does not
        // fail the load (matter is intact) — the error is logged.
        if (!g_sim->load_mech_objects(directoryPath)) {
            LOG_ERROR("SimAPI_Load: mech.json restore failed (objects dropped)");
        }
        // Feed / sink zones: optional zones.json (registry + the zone clock).
        // Same policy: a failed section does not fail the load.
        if (!g_sim->load_zones(directoryPath)) {
            LOG_ERROR("SimAPI_Load: zones.json restore failed (zones dropped)");
        }
    }
    catch (...) {
        destroy_sim();   // no half-initialized zombie; the guard records the error
        throw;
    }
    // F5: the monitoring flag survives re-init (client preference); zones/
    // brush/hand start cleared — the scenario re-applies them (F5-R11).
    if (g_temp_monitoring) g_sim->set_temperature_monitoring(true);
    return 1;
    SIM_API_GUARD_END("SimAPI_Load", 0)
}

API_EXPORT void SimAPI_DebugPrepareLJ(int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return;
    if (reject_layer(layer)) return;
    g_sim->debug_prepare_lj(layer);
    SIM_API_GUARD_END_VOID("SimAPI_DebugPrepareLJ")
}

API_EXPORT int SimAPI_DebugRunLJAndDump(const char* path) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    return g_sim->debug_run_lj_and_dump(path) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugRunLJAndDump", 0)
}

API_EXPORT int SimAPI_DebugStampTracked(int layer, double x, double y, unsigned id) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_stamp_tracked(layer, x, y, id) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugStampTracked", 0)
}

API_EXPORT int SimAPI_DebugQueryTracked(int layer, unsigned id,
    int* domainIdx, int* slot, unsigned* epoch, unsigned* anchor,
    double* molX, double* molY, unsigned* molTrackedId) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_query_tracked(layer, id, domainIdx, slot, epoch, anchor,
        molX, molY, molTrackedId) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugQueryTracked", 0)
}

API_EXPORT int SimAPI_DebugDumpMolecules(const char* path, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_dump_molecules(path, layer) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugDumpMolecules", 0)
}

API_EXPORT int SimAPI_DebugDumpBonds(const char* path, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_dump_bonds(path, layer) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugDumpBonds", 0)
}

API_EXPORT int SimAPI_DebugDumpBondPrep(const char* path, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_dump_bond_prep(path, layer) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugDumpBondPrep", 0)
}

API_EXPORT int SimAPI_DebugDumpContent(const char* path, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_dump_content(path, layer) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugDumpContent", 0)
}

API_EXPORT int SimAPI_DebugDumpPalette(const char* path, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_dump_palette(path, layer) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugDumpPalette", 0)
}

API_EXPORT int SimAPI_DebugDumpBondSegments(const char* path, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_dump_bond_segments(path, layer) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugDumpBondSegments", 0)
}

API_EXPORT int SimAPI_GetBondCount() {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    return g_sim->bond_count();
    SIM_API_GUARD_END("SimAPI_GetBondCount", 0)
}

API_EXPORT int SimAPI_DebugRefresh(int count) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (count < 0) return 0;
    return g_sim->debug_refresh(count) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugRefresh", 0)
}

API_EXPORT int SimAPI_DebugDumpFieldAccel(const char* path, int layer) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (path == nullptr) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_dump_field_accel(path, layer) ? 1 : 0;
    SIM_API_GUARD_END("SimAPI_DebugDumpFieldAccel", 0)
}

API_EXPORT int SimAPI_DebugGetCollisionCounters(int* committed, int* dropped) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    unsigned c = 0, d = 0;
    if (!g_sim->debug_collision_counters(&c, &d)) return 0;
    if (committed != nullptr) *committed = static_cast<int>(c);
    if (dropped != nullptr) *dropped = static_cast<int>(d);
    return 1;
    SIM_API_GUARD_END("SimAPI_DebugGetCollisionCounters", 0)
}

API_EXPORT int SimAPI_DebugSeedEInt(int layer, unsigned salt) {
    SIM_API_GUARD_BEGIN
    if (!check_initialization()) return 0;
    if (reject_layer(layer)) return 0;
    return g_sim->debug_seed_e_int(layer, salt);
    SIM_API_GUARD_END("SimAPI_DebugSeedEInt", 0)
}

API_EXPORT int SimAPI_DebugSetLJInteraction(int enabled) {
    // Atomic host flag; no mutex needed (tests flip it while Paused).
    particle_craft::physics_engine::debug_flags::lj_interaction_enabled
        .store(enabled != 0, std::memory_order_relaxed);
    return 1;
}

API_EXPORT int SimAPI_DebugSetThermalFission(float thresholdScale, float prefactor) {
    // Atomic host values (LJInteraction pattern); read at the launch site (4A).
    // The sufficiency guard is FIXED at E_diss (deduction always covered) —
    // thresholdScale only shapes the Arrhenius factor, any positive value.
    if (!(std::isfinite(thresholdScale) && thresholdScale > 0.0f
        && std::isfinite(prefactor) && prefactor > 0.0f)) {
        return 0;
    }
    particle_craft::physics_engine::debug_flags::thermal_fission_threshold_scale
        .store(thresholdScale, std::memory_order_relaxed);
    particle_craft::physics_engine::debug_flags::thermal_fission_prefactor
        .store(prefactor, std::memory_order_relaxed);
    return 1;
}

API_EXPORT int SimAPI_DebugSetExchangeSyncFrame(int enabled) {
    // Atomic host flag (LJInteraction pattern); consumed when the exchange
    // tick is assembled each update.
    particle_craft::physics_engine::debug_flags::exchange_sync_frame
        .store(enabled != 0, std::memory_order_relaxed);
    return 1;
}

API_EXPORT int SimAPI_DebugSetExchangeNarrowPlacement(int enabled) {
    // PROTOTYPE (remedy 1): move X1/X2 into narrow iteration 0 — exact
    // a(x_t) for the sync correction. Atomic host flag; single-layer
    // completion only, K2-ordering contract unresolved (see debug_flags.h).
    particle_craft::physics_engine::debug_flags::exchange_narrow_placement
        .store(enabled != 0, std::memory_order_relaxed);
    return 1;
}

API_EXPORT int SimAPI_GetSubstancesJson(char* buf, int size) {
    // Guarded (audit F-2): g_catalog is mutated by SetSubstances/Load under the mutex.
    SIM_API_GUARD_BEGIN
    const auto& json_str = g_catalog.get_json_string();
    const int required = static_cast<int>(json_str.size()) + 1;

    if (buf == nullptr || size <= 0) {
        return required;
    }

    const int to_copy = (required < size) ? required : size;
    std::memcpy(buf, json_str.c_str(), to_copy - 1);
    buf[to_copy - 1] = '\0';
    return to_copy;
    SIM_API_GUARD_END("SimAPI_GetSubstancesJson", 0)
}