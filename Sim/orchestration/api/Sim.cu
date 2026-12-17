#include "orchestration/api/Sim.h"
#include "orchestration/init/simulation_initializer.h"
#include "core/substances/substance_catalog.h"
#include "core/substances/reaction_catalog.h"
#include "visual/unity/unity_buffer_filler.h"
#include "core/common/display_mode.h"
#include "data_set/primitives/molecule_packing.h"
#include "data_set/structures/spawn_buffer.h"          // data_set::SpawnBuffer::CAPACITY
#include "orchestration/init/settings_catalog.h"       // F6: save-path gravity patch
#include "physics/molecules/lambda_state.h"            // λ-tick latch (F13 §5)
#include "core/configs/bond_wca_config.h"              // S2: bond spawn caps
#include "gcore/log_macro.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <utility>
#include <vector>

namespace particle_craft::orchestration {
    Sim::Sim() : simulation_initializer(nullptr) {
    }

    Sim::~Sim() {
        shutdown();
    }

    MainController* Sim::main_controller() const {
        return simulation_initializer ? simulation_initializer->get_main_controller() : nullptr;
    }

    SimulationController* Sim::simulation_controller() const {
        return simulation_initializer ? simulation_initializer->get_simulation_controller() : nullptr;
    }

    visual::UnityBufferFiller* Sim::buffer_filler() const {
        return simulation_initializer ? simulation_initializer->get_unity_buffer_filler() : nullptr;
    }

    ToolsController* Sim::tools_controller() const {
        return simulation_initializer ? simulation_initializer->get_tools_controller() : nullptr;
    }

    bool Sim::initialize(SimSettings settings, const substances::SubstanceCatalog& catalog,
                         const substances::ReactionCatalog& reactions) {
        // λ-lifecycle: fresh instance — worldgen molecules are mature; the
        // latch re-arms on content spawn / load / reactions (products get
        // intro-λ, so an enabled catalog keeps the tick running).
        physics_engine::lambda_state::ramp_possible.store(
            !reactions.empty(), std::memory_order_relaxed);
        // Substances view for the API-side helpers (spacing/density, spawn
        // type-validation). Pointers into the catalog — the API global outlives Sim.
        m_substances_data = catalog.get_substances_data(
            settings.physicsSettings.gravityX, settings.physicsSettings.gravity);
        m_gravity_x = settings.physicsSettings.gravityX;
        m_gravity_y = settings.physicsSettings.gravity;
        m_gravity_g = settings.physicsSettings.intermolecularGravity.initialG;
        m_gravity_enabled = settings.physicsSettings.intermolecularGravity.enabled != 0;

    	simulation_initializer = std::make_unique<SimulationInitializer>();
        simulation_initializer->initialize(settings, catalog, reactions);

        m_initialized = simulation_initializer->get_domain_set_controller() != nullptr
                     && simulation_initializer->get_main_controller() != nullptr;
        return m_initialized;
    }

    void Sim::shutdown() {
        m_initialized = false;
        if (simulation_initializer) {
            simulation_initializer->shutdown();
            simulation_initializer.reset();
        }
    }

    bool Sim::save(const char* path) {
        if (!simulation_initializer) return false;
        auto* world = simulation_initializer->get_world();
        if (world == nullptr) return false;

        const std::filesystem::path save_dir(path);
        std::error_code ec;
        std::filesystem::create_directories(save_dir, ec);
        if (ec) {
            LOG_ERROR(std::string("Sim::save: cannot create save dir: ") + ec.message());
            return false;
        }

        // Scenario files (written into the cache at Initialize) travel with the save.
        const std::filesystem::path cache = world->cache_dir();
        const auto copy_opt = std::filesystem::copy_options::overwrite_existing;
        std::filesystem::copy_file(cache / "substances.json", save_dir / "substances.json", copy_opt, ec);
        if (ec) LOG_ERROR(std::string("Sim::save: substances.json copy failed: ") + ec.message());
        // reactions.json (F13-R13): optional — absent = dormant catalog.
        if (std::filesystem::exists(cache / "reactions.json")) {
            std::filesystem::copy_file(cache / "reactions.json", save_dir / "reactions.json", copy_opt, ec);
            if (ec) LOG_ERROR(std::string("Sim::save: reactions.json copy failed: ") + ec.message());
        }
        // mech.json (M9 MechObjects section) is written by the OWNER inside the
        // SaveCommand barrier (MechController::save_to) — the pose must come
        // from a fresh registry readback, not the mutation-time cache copy.
        std::filesystem::copy_file(cache / "settings.json", save_dir / "settings.json", copy_opt, ec);
        if (ec) LOG_ERROR(std::string("Sim::save: settings.json copy failed: ") + ec.message());
        else {
            // F6: the copied file carries the INIT-time gravity — stamp the
            // current runtime vector over it so the tilted world reloads tilted.
            try {
                settings::SettingsCatalog::patch_gravity(
                    (save_dir / "settings.json").string(), m_gravity_x, m_gravity_y);
                // F11: same treatment for the runtime self-gravity G (R12).
                settings::SettingsCatalog::patch_field_gravity_g(
                    (save_dir / "settings.json").string(), m_gravity_g);
            } catch (const std::exception& e) {
                LOG_ERROR(std::string("Sim::save: gravity patch failed: ") + e.what());
            }
        }

        // Page flush runs on the owner thread as a barrier command (single
        // writer of domain state); the session-file copies above touch none.
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->save(save_dir);
    }

    bool Sim::save_in_progress() const {
        if (!simulation_initializer) return false;
        auto* world = simulation_initializer->get_world();
        return world != nullptr && world->save_in_progress();
    }

    bool Sim::load_worlds(const char* path) {
        if (!simulation_initializer) return false;
        auto* world = simulation_initializer->get_world();
        if (world == nullptr) return false;
        if (!world->load_worlds(std::filesystem::path(path))) {
            // Old/incompatible save format — rejected loudly (see log).
            return false;
        }
        // λ-lifecycle: a loaded save may carry mid-ramp λ — keep the per-
        // update λ-tick running (conservative latch).
        physics_engine::lambda_state::ramp_possible.store(true, std::memory_order_relaxed);
        return true;
    }

    void Sim::update() {
        // make_step: one tick executed by the owner thread (single writer),
        // blocking until its host-side work completes. No-op while Running.
        if (auto* controller = main_controller()) controller->make_step();
    }

    void Sim::play() {
        if (auto* controller = main_controller()) controller->play();
    }

    void Sim::pause() {
        if (auto* controller = main_controller()) controller->pause();
    }

    void Sim::set_simulation_speed_limit(int integrations_per_second) {
        if (auto* controller = main_controller()) controller->post_speed_limit(integrations_per_second);
    }

    int Sim::get_simulation_speed() const {
        // Thread-safe atomic readout maintained by the owner (TempoController).
        auto* controller = simulation_controller();
        return (controller != nullptr) ? controller->integrations_per_second() : 0;
    }

    bool Sim::register_graphics_buffer(UnityRenderSettings render_settings,
                                       SimVisualSettings visual_settings) {
        auto* controller = main_controller();
        if (!simulation_initializer || controller == nullptr) return false;

        // G1: create the visual stack on this (API) thread; the publisher is
        // wired into the tick ON THE OWNER thread (inbox command, blocking) —
        // the tick reads the pointer every iteration.
        visual::SnapshotPublisher* publisher =
            simulation_initializer->create_visuals(render_settings, visual_settings);
        if (publisher == nullptr) return false;   // not initialized
        // The filler is born with the default; hand it the cached layer mode.
        if (auto* filler = buffer_filler()) filler->set_layer_mode(m_layer_display);

        controller->attach_visuals(publisher);
        return true;
    }

    int Sim::update_camera(double worldX, double worldY, double viewportWidth, double viewportHeight) {
        auto* controller = main_controller();
        if (controller == nullptr) return -1;
        // Post the absolute target (latest-wins); the owner applies the rebuild
        // between ticks. A capacity overflow is logged owner-side (no -1 here).
        controller->post_camera(worldX, worldY, viewportWidth, viewportHeight);
        // D4 camera hybrid: the render fill transforms by the freshest view camera
        // (fresh / clamp-to-coverage / hold vs the snapshot's set_camera stamp).
        auto* filler = buffer_filler();
        if (filler != nullptr) {
            filler->set_view_camera(worldX, worldY);
        }
        // Count = latest LANDED snapshot total (>= 1 publish late: the buffer
        // trusts a publish's totals only after its count_event fired).
        return (filler != nullptr) ? filler->latest_count() : 0;
    }

    void Sim::update_unity_buffer() {
        if (auto* filler = buffer_filler()) filler->render();
    }

    void Sim::set_gravity(float gravity_x, float gravity_y) {
        m_gravity_x = gravity_x;
        m_gravity_y = gravity_y;
        if (auto* controller = main_controller()) {
            controller->post_gravity(gravity_x, gravity_y);
        }
    }

    int Sim::layer_count() const {
        return simulation_initializer ? simulation_initializer->get_layer_count() : 1;
    }

    bool Sim::bond_world() const {
        return simulation_initializer && simulation_initializer->bond_enabled();
    }

    int Sim::add_mech_body(double cx, double cy, float theta0, int anchor_mask,
                           int type_front, int type_back, double aperture_d) {
        auto* controller = main_controller();
        return (controller != nullptr)
            ? controller->add_mech_body(cx, cy, theta0, anchor_mask,
                                        type_front, type_back, aperture_d) : 0;
    }

    int Sim::get_mech_objects(void* buffer, int capacity) {
        auto* controller = main_controller();
        return (controller != nullptr) ? controller->get_mech_objects(buffer, capacity) : 0;
    }

    int Sim::remove_mech_object(int object_id) {
        auto* controller = main_controller();
        return (controller != nullptr) ? controller->remove_mech_object(object_id) : 0;
    }

    int Sim::set_mech_drive(int object_id, int dof, float target, float gain) {
        auto* controller = main_controller();
        return (controller != nullptr)
            ? controller->set_mech_drive(object_id, dof, target, gain) : 0;
    }

    int Sim::clear_mech_drive(int object_id) {
        auto* controller = main_controller();
        return (controller != nullptr) ? controller->clear_mech_drive(object_id) : 0;
    }

    int Sim::set_mech_spark(int object_id, float energy, int updates) {
        auto* controller = main_controller();
        return (controller != nullptr)
            ? controller->set_mech_spark(object_id, energy, updates) : 0;
    }

    int Sim::clear_mech_spark(int object_id) {
        auto* controller = main_controller();
        return (controller != nullptr) ? controller->clear_mech_spark(object_id) : 0;
    }

    int Sim::set_energymeter(int stride, int layers, const char* path) {
        auto* controller = main_controller();
        return (controller != nullptr)
            ? controller->set_energymeter(stride, layers, path) : 0;
    }

    bool Sim::load_mech_objects(const char* path) {
        // Owner thread is idle-paused during SimAPI_Load (no tick can race the
        // registry restore — same contract as load_worlds).
        auto* mech = simulation_initializer ? simulation_initializer->get_mech_controller() : nullptr;
        if (mech == nullptr) return false;
        // (О9 — «mech objects cannot live in a bond world» — was LIFTED
        // 2026-07-28: the aperture refuses BONDED molecules (T1 gate) and a
        // jump carries the molecule's bond tag and liq anchor (T2), so the
        // load path needs no gate of its own any more.)
        return mech->load(std::filesystem::path(path));
    }

    // ------------------------------------------------------------------------
    // Feed / sink zones — thin command builders (the registry lives owner-side).
    // ------------------------------------------------------------------------

    int Sim::add_zone(int kind, int layer, double x1, double y1, double x2, double y2,
                      const core::shared::ZoneEntry* entries, int entry_count,
                      float velocity_x, float velocity_y, float thermal_speed,
                      float buffer_temperature, int period) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        ZoneCommand cmd;
        cmd.op = ZoneCommand::Op::Add;
        cmd.kind = static_cast<unsigned>(kind);
        cmd.layer = layer;
        cmd.x1 = x1; cmd.y1 = y1; cmd.x2 = x2; cmd.y2 = y2;
        if (entries != nullptr && entry_count > 0) cmd.entries.assign(entries, entries + entry_count);
        cmd.velocity_x = velocity_x;
        cmd.velocity_y = velocity_y;
        cmd.thermal_speed = thermal_speed;
        cmd.buffer_temperature = buffer_temperature;
        cmd.period = period;
        return controller->post_zone(std::move(cmd));
    }

    int Sim::set_zone_entries(int zone_id, const core::shared::ZoneEntry* entries, int entry_count) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        ZoneCommand cmd;
        cmd.op = ZoneCommand::Op::SetEntries;
        cmd.zone_id = zone_id;
        if (entries != nullptr && entry_count > 0) cmd.entries.assign(entries, entries + entry_count);
        return controller->post_zone(std::move(cmd));
    }

    int Sim::set_zone_enabled(int zone_id, int enabled) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        ZoneCommand cmd;
        cmd.op = ZoneCommand::Op::SetEnabled;
        cmd.zone_id = zone_id;
        cmd.enabled = enabled;
        return controller->post_zone(std::move(cmd));
    }

    int Sim::remove_zone(int zone_id) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        ZoneCommand cmd;
        cmd.op = ZoneCommand::Op::Remove;
        cmd.zone_id = zone_id;
        return controller->post_zone(std::move(cmd));
    }

    int Sim::clear_zones() {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        ZoneCommand cmd;
        cmd.op = ZoneCommand::Op::ClearAll;
        return controller->post_zone(std::move(cmd));
    }

    int Sim::get_zones(core::shared::ZoneInfo* buffer, int capacity) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        ZoneCommand cmd;
        cmd.op = ZoneCommand::Op::Query;
        cmd.out = buffer;
        cmd.capacity = capacity;
        return controller->post_zone(std::move(cmd));
    }

    int Sim::get_zone_entries(int zone_id, core::shared::ZoneEntryInfo* buffer, int capacity) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        ZoneCommand cmd;
        cmd.op = ZoneCommand::Op::QueryEntries;
        cmd.zone_id = zone_id;
        cmd.out = buffer;
        cmd.capacity = capacity;
        return controller->post_zone(std::move(cmd));
    }

    bool Sim::load_zones(const char* path) {
        // Owner thread is idle-paused during SimAPI_Load (the load_mech_objects
        // contract): no tick can race the registry restore.
        auto* zones = simulation_initializer ? simulation_initializer->get_zones_controller() : nullptr;
        if (zones == nullptr) return false;
        return zones->load(std::filesystem::path(path));
    }

    int Sim::add_thermo_zone(int layer, double x1, double y1, double x2, double y2,
                             float target_kin, float coupling) {
        auto* controller = main_controller();
        return (controller != nullptr)
            ? controller->add_thermo_zone(layer, x1, y1, x2, y2, target_kin, coupling) : -1;
    }

    int Sim::clear_thermo_zones() {
        auto* controller = main_controller();
        return (controller != nullptr) ? controller->clear_thermo_zones() : -1;
    }

    int Sim::clear_thermo_zones_in_rect(int layer, double x1, double y1, double x2, double y2) {
        auto* controller = main_controller();
        return (controller != nullptr)
            ? controller->clear_thermo_zones_in_rect(layer, x1, y1, x2, y2) : -1;
    }

    void Sim::set_thermo_brush(int layer, int active, float cx, float cy, float radius,
                               float target_kin, float coupling) {
        if (auto* controller = main_controller()) {
            physics_engine::tools::BrushState state;
            state.active = active;
            state.cx = cx; state.cy = cy;
            state.radius = radius;
            state.target_kin = target_kin;
            state.coupling = coupling;
            controller->post_brush(layer, state);
        }
    }

    void Sim::set_force_hand(int layer, int active, float cx, float cy, float radius, float strength) {
        if (auto* controller = main_controller()) {
            physics_engine::tools::HandState state;
            state.active = active;
            state.cx = cx; state.cy = cy;
            state.radius = radius;
            state.strength = strength;
            controller->post_hand(layer, state);
        }
    }

    void Sim::set_temperature_monitoring(bool enabled) {
        if (auto* controller = main_controller()) {
            controller->post_monitoring(enabled);
        }
    }

    int Sim::get_domain_temperatures(int layer, double x1, double y1, double x2, double y2,
                                     float* out, int capacity) {
        auto* tools = tools_controller();
        return (tools != nullptr)
            ? tools->get_domain_temperatures(layer, x1, y1, x2, y2, out, capacity) : -1;
    }

    void Sim::set_display_mode(int mode) {
        const auto display_mode = static_cast<visual::DisplayModeId>(mode);
        // Display mode is snapshot-authoritative: a latest-wins register in the
        // inbox; the owner forwards it to the publisher (which mode to gather).
        // UnityBufferFiller reads the mode from the snapshot.
        if (auto* controller = main_controller()) {
            controller->post_display_mode(display_mode);
        }
    }

    void Sim::set_layer_display(int mode) {
        // Render-side only (variant 2 of the layer plan): the snapshot keeps
        // both layers; the filler decides what reaches the Unity buffer.
        m_layer_display = mode;
        if (auto* filler = buffer_filler()) filler->set_layer_mode(mode);
    }

    int Sim::spawn_molecules(int layer, const SpawnMoleculeRequest* requests, int count, SpawnResult* results,
                             const SpawnBondRequest* bonds, int bondCount, int autoBonds) {
        auto* controller = main_controller();
        if (controller == nullptr || requests == nullptr || results == nullptr) return 0;
        if (count <= 0 || count > data_set::SpawnBuffer::CAPACITY) return 0;

        // ---- S2: bond-list validation (SYNCHRONOUS — the site positions are
        // pure functions of the requests; any error rejects the WHOLE call:
        // a half-spawned body with dangling half-records is inadmissible).
        const bool bonded = (bonds != nullptr && bondCount > 0) || autoBonds != 0;
        std::vector<SpawnBondRequest> bond_list;
        if (bonded) {
            const auto reject_all = [&](const char* why) {
                for (int i = 0; i < count; ++i)
                    results[i].status = core::shared::SPAWN_INVALID_BOND;
                LOG_ERROR("SpawnMolecules: bond list rejected ({}) — whole call refused", why);
                return 0;
            };
            if (bonds != nullptr && bondCount > 0 && autoBonds != 0)
                return reject_all("explicit list and autoBonds are mutually exclusive");
            if (bondCount < 0) return reject_all("negative bondCount");

            // A bonded batch is ATOMIC — every molecule must be individually
            // valid up front (type range here; OOB/skin/capacity owner-side
            // with the same all-or-nothing rule).
            for (int i = 0; i < count; ++i) {
                if (requests[i].moleculeTypeId < 0 ||
                    requests[i].moleculeTypeId >= m_substances_data.molecule_types_count)
                    return reject_all("invalid molecule type in a bonded batch");
            }

            // Site world positions: request pose + the type's site layout.
            const auto site_world = [&](const SpawnMoleculeRequest& r, int site,
                                        float& sigma_out) {
                const auto& mt = m_substances_data.molecule_types[r.moleculeTypeId];
                const auto& lj = mt.ljPotentials.moleculeLj[site];
                sigma_out = m_substances_data.lj_types[lj.ljType].sigma;
                const float c = std::cos(r.orientation), s = std::sin(r.orientation);
                return make_double2(
                    r.worldX + c * lj.relativePosX - s * lj.relativePosY,
                    r.worldY + s * lj.relativePosX + c * lj.relativePosY);
            };
            const auto pair_ok = [&](int a, int sa, int b, int sb,
                                     bool formation_window, const char*& why) {
                if (a < 0 || a >= count || b < 0 || b >= count) { why = "index out of range"; return false; }
                if (a == b) { why = "self-bond"; return false; }
                const auto& ta = m_substances_data.molecule_types[requests[a].moleculeTypeId];
                const auto& tb = m_substances_data.molecule_types[requests[b].moleculeTypeId];
                if (!ta.bondable || !tb.bondable) { why = "type is not bondable"; return false; }
                if (sa < 0 || sa >= ta.ljPotentials.count ||
                    sb < 0 || sb >= tb.ljPotentials.count) { why = "site ordinal out of range"; return false; }
                float sig_a = 0.0f, sig_b = 0.0f;
                const double2 pa = site_world(requests[a], sa, sig_a);
                const double2 pb = site_world(requests[b], sb, sig_b);
                const double dx = pa.x - pb.x, dy = pa.y - pb.y;
                const double r2 = dx * dx + dy * dy;
                const double sig_ab = 0.5 * (static_cast<double>(sig_a) + sig_b);
                const double s2 = sig_ab * sig_ab;
                const double top = formation_window ? 2.0 * s2 : 4.0 * s2;
                if (r2 <= s2) { why = "pair closer than sigma_AB (birth kick)"; return false; }
                if (r2 > top) { why = "pair outside the window"; return false; }
                why = nullptr;
                return true;
            };

            if (autoBonds != 0) {
                if (count > core::config::bondwca::SPAWN_AUTO_BOND_BATCH_LIMIT)
                    return reject_all("auto-bond batch above SPAWN_AUTO_BOND_BATCH_LIMIT");
                // The formation window [sigma_AB^2, 2*sigma_AB^2] over every
                // site pair of the batch (the designed-part sweep).
                for (int a = 0; a < count; ++a) {
                    const auto& ta = m_substances_data.molecule_types[requests[a].moleculeTypeId];
                    if (!ta.bondable) continue;
                    for (int b = a + 1; b < count; ++b) {
                        const auto& tb = m_substances_data.molecule_types[requests[b].moleculeTypeId];
                        if (!tb.bondable) continue;
                        for (int sa = 0; sa < ta.ljPotentials.count; ++sa)
                            for (int sb = 0; sb < tb.ljPotentials.count; ++sb) {
                                const char* why = nullptr;
                                if (pair_ok(a, sa, b, sb, /*formation*/true, why))
                                    bond_list.push_back(SpawnBondRequest{ a, sa, b, sb });
                            }
                    }
                }
            } else {
                bond_list.reserve(bondCount);
                for (int k = 0; k < bondCount; ++k) {
                    const auto& br = bonds[k];
                    const char* why = nullptr;
                    if (!pair_ok(br.moleculeIndexA, br.siteOrdinalA,
                                 br.moleculeIndexB, br.siteOrdinalB,
                                 /*formation*/false, why))
                        return reject_all(why);
                    // Canonical order (A < B, then sites) for the dedup below.
                    SpawnBondRequest n = br;
                    if (n.moleculeIndexB < n.moleculeIndexA ||
                        (n.moleculeIndexB == n.moleculeIndexA && n.siteOrdinalB < n.siteOrdinalA)) {
                        std::swap(n.moleculeIndexA, n.moleculeIndexB);
                        std::swap(n.siteOrdinalA, n.siteOrdinalB);
                    }
                    bond_list.push_back(n);
                }
                std::sort(bond_list.begin(), bond_list.end(),
                    [](const SpawnBondRequest& x, const SpawnBondRequest& y) {
                        if (x.moleculeIndexA != y.moleculeIndexA) return x.moleculeIndexA < y.moleculeIndexA;
                        if (x.siteOrdinalA != y.siteOrdinalA) return x.siteOrdinalA < y.siteOrdinalA;
                        if (x.moleculeIndexB != y.moleculeIndexB) return x.moleculeIndexB < y.moleculeIndexB;
                        return x.siteOrdinalB < y.siteOrdinalB;
                    });
                for (size_t k = 1; k < bond_list.size(); ++k) {
                    const auto& p = bond_list[k - 1];
                    const auto& q = bond_list[k];
                    if (p.moleculeIndexA == q.moleculeIndexA && p.siteOrdinalA == q.siteOrdinalA &&
                        p.moleculeIndexB == q.moleculeIndexB && p.siteOrdinalB == q.siteOrdinalB)
                        return reject_all("duplicate bond");
                }
            }
            // Per-site capacity (<= BOND_PER_SITE_LIMIT records per site).
            {
                std::map<std::pair<int, int>, int> per_site;
                for (const auto& b : bond_list) {
                    if (++per_site[{ b.moleculeIndexA, b.siteOrdinalA }]
                            > core::config::bondwca::BOND_PER_SITE_LIMIT ||
                        ++per_site[{ b.moleculeIndexB, b.siteOrdinalB }]
                            > core::config::bondwca::BOND_PER_SITE_LIMIT)
                        return reject_all("per-site capacity exceeded");
                }
            }
        }

        // CPU validation on the API side: the type range needs no domain state.
        // Valid requests are enqueued and applied by the owner between ticks; the
        // world->domain resolve happens there and may silently no-op out of the
        // active bounds (enqueue + return contract, decoupling iter1) — so the OK
        // statuses here are optimistic. (Layer validity is checked by the caller
        // SimAPI_SpawnMolecules before this runs.) A bonded batch reaches here
        // fully type-validated (atomicity above) — nothing is filtered.
        std::vector<SpawnMoleculeRequest> valid;
        valid.reserve(count);
        for (int i = 0; i < count; ++i) {
            if (requests[i].moleculeTypeId < 0 ||
                requests[i].moleculeTypeId >= m_substances_data.molecule_types_count) {
                results[i].status = core::shared::SPAWN_INVALID_TYPE;
                continue;
            }
            results[i].status = core::shared::SPAWN_OK;   // accepted (optimistic)
            valid.push_back(requests[i]);
        }
        if (valid.empty()) return 0;

        const int accepted = static_cast<int>(valid.size());
        controller->spawn(layer, std::move(valid), std::move(bond_list));
        return accepted;
    }

    int Sim::remove_molecules(int layer, double x1, double y1, double x2, double y2) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        controller->remove(layer, x1, y1, x2, y2);
        return 1;
    }

    int Sim::add_bond_zone(int layer, double x1, double y1, double x2, double y2) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        return controller->add_bond_zone(layer, x1, y1, x2, y2);
    }

    float Sim::get_molecule_spacing(int moleculeTypeId) {
        if (moleculeTypeId < 0 || moleculeTypeId >= m_substances_data.molecule_types_count)
            return -1.0f;
        return packing::molecule_spacing(m_substances_data, moleculeTypeId);
    }

    float Sim::get_max_fill_density(int moleculeTypeId) {
        if (moleculeTypeId < 0 || moleculeTypeId >= m_substances_data.molecule_types_count)
            return -1.0f;
        return packing::fill_max_density(m_substances_data, moleculeTypeId);
    }

    int Sim::set_domains_constant_active(double x1, double y1, double x2, double y2) {
        auto* controller = main_controller();
        if (controller == nullptr) return -1;
        return controller->set_constant_active(x1, y1, x2, y2);
    }

    int Sim::clear_domains_constant_active(double x1, double y1, double x2, double y2) {
        auto* controller = main_controller();
        if (controller == nullptr) return -1;
        return controller->clear_constant_active(x1, y1, x2, y2);
    }

    int Sim::clear_all_constant_active() {
        auto* controller = main_controller();
        if (controller == nullptr) return -1;
        return controller->clear_all_constant_active();
    }

    int Sim::get_constant_active_count() {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        return controller->constant_active_count();
    }

    // Debug APIs (LJ fuse harness) are owner-executed inbox commands (L12):
    // the gate tests the APPLIED run state on the owner thread — must be
    // Paused — so no in-flight tick can race the prep freeze. The calls
    // block until the owner processes them (like the constant-active pair).
    void Sim::debug_prepare_lj(int layer) {
        if (auto* controller = main_controller()) controller->debug_prepare_lj(layer);
    }

    bool Sim::debug_run_lj_and_dump(const char* path) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_run_lj_and_dump(path) == 1;
    }

    bool Sim::debug_dump_molecules(const char* path, int layer) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_dump_molecules(path, layer) == 1;
    }

    bool Sim::debug_dump_bonds(const char* path, int layer) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_dump_bonds(path, layer) == 1;
    }

    bool Sim::debug_dump_bond_prep(const char* path, int layer) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_dump_bond_prep(path, layer) == 1;
    }

    bool Sim::debug_dump_content(const char* path, int layer) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_dump_content(path, layer) == 1;
    }

    bool Sim::debug_dump_palette(const char* path, int layer) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_dump_palette(path, layer) == 1;
    }

    bool Sim::debug_dump_bond_segments(const char* path, int layer) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_dump_bond_segments(path, layer) == 1;
    }

    int Sim::bond_count() const {
        auto* filler = buffer_filler();
        return (filler != nullptr) ? filler->latest_bond_count() : 0;
    }

    bool Sim::debug_refresh(int count) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_refresh(count) == 1;
    }

    bool Sim::debug_dump_field_accel(const char* path, int layer) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_dump_field_accel(path, layer) == 1;
    }

    bool Sim::debug_stamp_tracked(int layer, double x, double y, unsigned id) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_stamp_tracked(layer, x, y, id) == 1;
    }

    bool Sim::debug_query_tracked(int layer, unsigned id,
        int* domain_idx, int* slot, unsigned* epoch, unsigned* anchor,
        double* mol_x, double* mol_y, unsigned* mol_tracked_id) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        orchestration::TrackedDebugQuery q;
        if (controller->debug_query_tracked(layer, id, q) != 1) return false;
        if (domain_idx)     *domain_idx = q.domain_idx;
        if (slot)           *slot = q.slot;
        if (epoch)          *epoch = q.epoch;
        if (anchor)         *anchor = q.anchor;
        if (mol_x)          *mol_x = q.mol_x;
        if (mol_y)          *mol_y = q.mol_y;
        if (mol_tracked_id) *mol_tracked_id = q.mol_tracked_id;
        return true;
    }

    bool Sim::debug_collision_counters(unsigned* committed, unsigned* dropped) {
        auto* controller = main_controller();
        if (controller == nullptr) return false;
        return controller->debug_collision_counters(committed, dropped) == 1;
    }

    int Sim::debug_seed_e_int(int layer, unsigned salt) {
        auto* controller = main_controller();
        if (controller == nullptr) return 0;
        return controller->debug_seed_e_int(layer, salt);
    }

    bool Sim::set_gravity_g(float g) {
        // D8: a world with gravity disabled has no gravity section — reject the
        // runtime slider rather than silently no-op'ing it.
        if (!m_gravity_enabled) {
            return false;
        }
        m_gravity_g = g;
        if (auto* controller = main_controller()) {
            controller->post_gravity_g(g);
        }
        return true;
    }
}
