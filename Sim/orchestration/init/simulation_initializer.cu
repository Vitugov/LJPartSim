#include "orchestration/init/simulation_initializer.h"
#include "domains/active_domains_bridge.h"
#include "typed_world.h"
#include "domains/domain_topology.h"
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/workspace_layout.h"
#include "visual/snapshot/snapshot_buffer.h"
#include "visual/snapshot/snapshot_publisher.h"
#include "visual/unity/unity_buffer_filler.h"
#include "domains/content/domain_content_editor.h"
#include "core/error_sink.h"
#include "orchestration/api/api_error_state.h"
#include "gcore/cuda_error_check.h"
#include "domains/worldgen/strategy_factory.h"
#include "core/igw_config.h"
#include "gcore/log_macro.h"
#include "orchestration/init/physics_constants_builder.h"
#include "orchestration/init/tools_lookup_builder.h"
#include "orchestration/init/catalog_builders.h"
#include "core/substances/substance_catalog.h"
#include "core/substances/reaction_catalog.h"
#include "core/configs/save_config.h"
#include "orchestration/init/settings_catalog.h"
#include "orchestration/init/vram_budget.h"
#include "gcore/device_memory_ledger.h"
#include <filesystem>
#include <fstream>


namespace particle_craft::orchestration
{
    SimulationInitializer::SimulationInitializer()
        : initialized(false)
    {
        initialize_log_manager();
		initialize_gpu_log_manager();
    }

    SimulationInitializer::~SimulationInitializer() {
        shutdown();
    }

    void SimulationInitializer::initialize(const core::shared::SimSettings& settings,
        const substances::SubstanceCatalog& catalog,
        const substances::ReactionCatalog& reactions) {
        // (The В7 bonds × reactions init reject is GONE — bonds × reactions
        // minimal patch 2026-07-28: the tail compaction is bond-aware, the K2
        // gate keeps bonded molecules ineligible, products get a tag + a
        // computed liq anchor. bond_reactions_plan.md part B lifts the gate.)
        // (The bond.rupture and bond.thermalRupture init gates died with schema
        // Б′: the 2.5σ cut is the only reaper and is always on — it has no
        // settings field to guard, and the thermal channel no longer exists.)
        if (settings.physicsSettings.bond.formation != 0 && settings.physicsSettings.bond.enabled == 0) {
            throw std::runtime_error(
                "SimAPI_Initialize: bond.formation=1 requires bond.enabled=1");
        }
        // bond ⇒ energy: LOUD init reject (variant Г О10, owner 2026-07-22 —
        // an honest В7-class check: both settings are init-time). In Г bonds
        // LIVE on the buffers (formation credits e_int, the thermal channel
        // reads T_pair, the fade booking debits, liq = f(e_int)) — a bond
        // world without energy is degenerate, and writing a formation credit
        // into e_int under energy-off would break the legacy doctrine
        // «energy off ⇒ no kernel touches e_int (bit-exact legacy)».
        if (settings.physicsSettings.bond.enabled != 0
            && settings.physicsSettings.energy.enabled == 0) {
            throw std::runtime_error(
                "SimAPI_Initialize: bond.enabled=1 requires energy.enabled=1 "
                "(variant G: bonds live on the energy buffers — formation "
                "credits, thermal-rupture T_pair, fade booking, liq = f(e_int))");
        }
        // VRAM gate (vram_budget.h): refuse BEFORE anything is allocated when the
        // world cannot fit the policy budget or the device's free memory (throws
        // with the numbers and the largest capacity that fits).
        vram::require_init_fits(settings);
        m_settings = settings;
        m_settings.generationSettings.json = nullptr;

        // Dedicated sim stream (D1a): BLOCKING, so it stays synchronized with the still-
        // synchronous sync_to_gpu on the null stream (async-on-sim-stream is D2). All step
        // phases + spawn/remove + gather run on it; created here, injected below.
        // LOW priority (D1b): the high-priority render fill preempts queued sim kernels.
        {
            int least = 0, greatest = 0;
            CHECK_CUDA_ERROR(cudaDeviceGetStreamPriorityRange(&least, &greatest));
            CHECK_CUDA_ERROR(cudaStreamCreateWithPriority(&m_sim_stream, cudaStreamDefault, least));
        }
        // L11: the gpu-log flush orders its reads after this stream via an event
        // (explicit dependency — no reliance on the stream being blocking).
        gpu_log_session->set_ordering_stream(m_sim_stream);
        LOG_MESSAGE("sim stream created");

        // Single source of truth for the per-slot layer count, threaded by value
        // to storage (slot layout), active-set (back workspace alloc) and render.
        const domains_management::DomainTopology topology{ settings.generalSettings.simulateTwoLayers != 0 };
        const int active_max    = settings.generalSettings.activeDomainsMaxCount;
        const int halo_margin   = settings.generalSettings.invisibleHaloDomainsMargin;
        const bool open_boundary = settings.generalSettings.openBoundary != 0;
        m_layer_count = topology.layer_count();   // kept for the graphics step (G1)

        const auto substances_data = catalog.get_substances_data(
            settings.physicsSettings.gravityX, settings.physicsSettings.gravity);
        initialize_lookup_tables(substances_data);
        // F6: host->device writer for the physics constants (runtime gravity).
        // Created against the just-uploaded lookup slot; consumed by the
        // SimulationController (owner thread) below.
        m_physics_constants_channel = std::make_unique<data_set::PhysicsConstantsChannel>(
            lookup_tables->physics_constants,
            make_float2(substances_data.gravity_x, substances_data.gravity_y));
		LOG_MESSAGE("initialize_lookup_tables finished");
        initialize_world(settings.generationSettings, substances_data, topology.two_layers, active_max,
            settings.physicsSettings.intermolecularGravity.enabled != 0,
            settings.physicsSettings.coulomb.enabled != 0,
            settings.physicsSettings.bond.enabled != 0);
        LOG_MESSAGE("initialize_world finished");
        // Open-boundary mode contract: with a non-empty worldgen, paged-out seam
        // domains regenerate content, so free-camera paging brings the seam
        // artifact back (docs/domain_paging_boundary_design.md §1.2 — accepted).
        if (open_boundary && !domains_management::storage::StrategyFactory::is_empty_strategy(
                settings.generationSettings.json)) {
            LOG_MESSAGE("open-boundary mode with a non-empty worldgen: paging seams regenerate "
                "content under a free camera (accepted mode contract, "
                "docs/domain_paging_boundary_design.md 1.2)");
        }
        initialize_simulation_manager(open_boundary);
        LOG_MESSAGE("initialize_simulation_manager finished");

        // Molecule content editor (spawn/remove): owns the spawn staging buffer, resolves
        // world->domain via the world facade, launches the content kernels. Injected into
        // the DomainSetController, which is its single client.
        // S2: per-type LJ site counts for the bonded-batch row spans.
        std::vector<uint8_t> type_site_counts(substances_data.molecule_types_count);
        for (int t = 0; t < substances_data.molecule_types_count; ++t) {
            type_site_counts[t] = static_cast<uint8_t>(
                substances_data.molecule_types[t].ljPotentials.count);
        }
        domain_content_editor = std::make_unique<domains_management::content::DomainContentEditor>(
            m_world.get(), substances_data.molecule_types_count, m_sim_stream, open_boundary,
            gpu_log_session, m_content_layout.bond_off, std::move(type_site_counts));
        LOG_MESSAGE("DomainContentEditor created");

        initialize_domain_set_controller(
            domain_content_editor.get(),
            halo_margin
        );
        LOG_MESSAGE("initialize_domain_set_controller finished");

        // G1: NO visual stack here — graphics is an optional second init step
        // (SimAPI_RegisterUnityRender -> create_visuals). Headless runs allocate no
        // snapshot VRAM and pay no per-tick gather.

        // F5: runtime region tools (zones/brush/hand + temperature monitoring).
        // Sized to the active capacity; the ToolsLookup channel writes the
        // tool parameters into the lookup block (4A step 5, §2.6).
        tools_controller = std::make_unique<ToolsController>(
            m_world.get(), active_max, topology.two_layers, m_sim_stream,
            lookup_tables->tools);
        // S4: BondZones live only in bond worlds (the owner-side reject leg).
        if (settings.physicsSettings.bond.enabled != 0) {
            tools_controller->enable_bond_zones();
        }
        LOG_MESSAGE("ToolsController created");

        // F11/F12: field module (tables at init, grid buffers bound lazily to
        // the constant-active rect; each feature gated by its `enabled` flag).
        fields_controller = std::make_unique<FieldsController>(
            m_world.get(),
            settings.physicsSettings.fields,
            settings.physicsSettings.intermolecularGravity,
            settings.physicsSettings.coulomb,
            substances_data, catalog,
            active_max, topology.two_layers, m_sim_stream);
        LOG_MESSAGE("FieldsController created");

        // F13: reaction rule tables (dormant when the catalog is empty).
        // E1: the energy-buffer settings ride in (validated there when enabled).
        reactions_controller = std::make_unique<ReactionsController>(
            reactions, substances_data, settings.physicsSettings.energy,
            settings.physicsSettings.bond, m_sim_stream);
        LOG_MESSAGE("ReactionsController created (enabled={}, energy={})",
            reactions_controller->enabled(), settings.physicsSettings.energy.enabled);

        // Mech objects (M3): world registry (+ GPU registry for two-layer
        // worlds only). One-layer worlds reject the API; the controller then
        // only owns an empty host registry. The tracked table (WSM-owned
        // tracking infrastructure) provides pair-id addressing + the id pool.
        // The drive validator needs per-type mass / inertia on the HOST
        // (Sigma mass of a body, mech v2 §6) — copied from the catalog here.
        std::vector<float> mech_type_mass(substances_data.molecule_types_count);
        std::vector<float> mech_type_moment(substances_data.molecule_types_count);
        for (int t = 0; t < substances_data.molecule_types_count; ++t) {
            mech_type_mass[t] = substances_data.molecule_types[t].mass;
            mech_type_moment[t] = substances_data.molecule_types[t].momentOfInertia;
        }
        mech_controller = std::make_unique<MechController>(
            m_world.get(), domain_content_editor.get(),
            &simulation_mgr->tracked_table(),
            substances_data.molecule_types_count,
            mech_type_mass.data(), mech_type_moment.data(),
            topology.two_layers,
            settings.physicsSettings.energy.enabled != 0,   // the spark's precondition
            m_sim_stream);
        LOG_MESSAGE("MechController created (two_layers={})", topology.two_layers);

        // Feed / sink zones (docs/feed_sink_zones_plan.md): registry + device
        // buffers, dormant until the first Add. A feed species must be
        // single-site (v1 cap) — the per-type site counts ride in.
        {
            std::vector<uint8_t> zone_site_counts(substances_data.molecule_types_count);
            for (int t = 0; t < substances_data.molecule_types_count; ++t) {
                zone_site_counts[t] = static_cast<uint8_t>(
                    substances_data.molecule_types[t].ljPotentials.count);
            }
            zones_controller = std::make_unique<ZonesController>(
                m_world.get(), std::move(zone_site_counts), topology.two_layers,
                settings.physicsSettings.energy.enabled != 0, open_boundary, m_sim_stream);
        }
        LOG_MESSAGE("ZonesController created (dormant)");

        // 4A step 6 (TZ §2.5): the second init phase — wire the stable
        // references into the WSM ONCE. The igw view pointers are
        // fixed-capacity allocations (stable across rebuilds; an overflowing
        // rebuild is rejected); per-system runtime blocks are the
        // controllers' event-updated PODs — a block passed = the system
        // exists = its entries are materialized.
        {
            const igw::RawActiveView view = m_world->view();
            const data_set::CurrentDomainsData data = data_set::make_current_domains_data(
                view,
                fields_controller->gravity_section_offset(),
                fields_controller->coulomb_section_offset(),
                m_workspace_layout.bond_off,
                m_content_layout.bond_off);
            physics_engine::SystemsWiring wiring{};
            wiring.accessor[0] = data.front_accessor;
            wiring.workspace[0] = data.front_workspace;
            wiring.accessor[1] = data.back_accessor;
            wiring.workspace[1] = data.back_workspace;
            wiring.neighbors = data.neighbors;
            wiring.offsets = view.offsets;
            wiring.layer_count = m_layer_count;
            wiring.tools[0] = tools_controller->runtime(0);
            wiring.tools[1] = tools_controller->runtime(1);
            wiring.fields[0] = fields_controller->runtime(0);
            wiring.fields[1] = fields_controller->runtime(1);
            wiring.reactions = reactions_controller->runtime();
            // v2 step 7: mech is wired in EVERY world (one-layer worlds host
            // single-payload bodies); dormancy is the content latch, as always.
            wiring.mech = mech_controller->runtime();
            // S3: the content-removals runtime (the unified death channel's
            // pending-rect leg); pending == 0 => zero launches.
            wiring.content_removals = domain_content_editor->removals_runtime();
            // S4: the forced-formation zone lists (count 0 = nothing forced).
            wiring.bond_zones = tools_controller->bond_zone_runtime();
            // Feed / sink zones: the runtime block (no due zone = zero launches).
            wiring.zone_runtime = zones_controller->runtime();
            wiring.exchange_present = settings.physicsSettings.energy.enabled != 0;
            wiring.exchange_beta = settings.physicsSettings.energy.exchangeBeta;
            wiring.bond_formation = settings.physicsSettings.bond.formation;

            // Energymeter: needs the layer workspace accessors (the meter
            // accumulators are DomainWorkspace fields) — constructed here,
            // where the wiring views exist. Dormant until SetEnergyMeter.
            energymeter_controller = std::make_unique<EnergymeterController>(
                m_world.get(), m_sim_stream, m_layer_count,
                data.front_workspace, data.back_workspace,
                data.front_accessor, data.back_accessor, active_max);
            wiring.energymeter = energymeter_controller->runtime();
            LOG_MESSAGE("EnergymeterController created (dormant)");

            simulation_mgr->wire(wiring);
            LOG_MESSAGE("WorldSimulationManager wired (layers={})", m_layer_count);
        }

        initialize_simulation_controller(
            simulation_mgr.get(),
            domain_set_controller.get()
        );
        LOG_MESSAGE("initialize_simulation_controller finished");

        persist_session_files(settings, catalog, reactions);
        LOG_MESSAGE("persist_session_files finished");

        // Owner thread (D1b): the single writer of domain state after this point.
        // Starts Paused and idle — SimAPI_Load's load_worlds (storage-only, API
        // thread) runs against it safely; the world starts stepping on SimAPI_Play
        // or per-step via SimAPI_Update (make_step).
        main_controller = std::make_unique<MainController>(
            domain_set_controller.get(), simulation_controller.get(),
            tools_controller.get(), fields_controller.get(),
            mech_controller.get(), energymeter_controller.get(),
            zones_controller.get());
        main_controller->start();
        LOG_MESSAGE("MainController started (owner thread, Paused)");

        // Exact post-init accounting (the library's own device allocations; content
        // pages are allocated on demand and join the figure as the world loads).
        {
            const vram::Estimate est = vram::estimate(settings, nullptr, 0);
            const auto held = gcore::device_ledger::totals();
            LOG_MESSAGE("[vram-budget] after init the library holds {:.3f} GB "
                "(estimate of the preallocated part: {:.3f} GB)",
                static_cast<double>(held.current) / (1024.0 * 1024.0 * 1024.0),
                static_cast<double>(est.preallocated()) / (1024.0 * 1024.0 * 1024.0));
        }

        initialized = true;
    }

    visual::SnapshotPublisher* SimulationInitializer::create_visuals(
        const core::shared::UnityRenderSettings& render_settings,
        const core::shared::SimVisualSettings& visual_settings)
    {
        if (!initialized) {
            LOG_ERROR("create_visuals: simulation not initialized");
            return nullptr;
        }
        if (snapshot_buffer != nullptr) {
            // The stack itself is per-instance, but the graphics buffer may be
            // re-registered (Unity device reset / new buffer): the filler
            // unregisters its old resources first. viewedDomainsMaxCount /
            // renderMargin changes still require a full re-init.
            unity_buffer_filler->register_graphics_buffer(render_settings);
            LOG_MESSAGE("create_visuals: existing stack kept, graphics buffer re-registered");
            return snapshot_publisher.get();
        }

        // VRAM gate for the graphics step: the snapshot stack is sized by the viewed
        // capacity and must fit on top of the world (throws with the numbers).
        vram::require_visual_fits(m_settings, visual_settings, render_settings.bondBufferSize);

        // Snapshot channel (owner->render) + the render-side consumer. Created on the
        // API thread (allocations only); the caller attaches the publisher to the tick
        // on the OWNER thread (inbox command) — see G1_graphics_split.md.
        // Bond segments (docs/bond_render_plan.md §3.1): a snapshot of the bond
        // buffer's capacity, only in a bond world with a bond buffer declared
        // (bondBufferSize > 0; a null bondBuffer is legal — snapshot-only tests).
        const int bond_capacity = bond_enabled() ? render_settings.bondBufferSize : 0;
        snapshot_buffer = std::make_unique<visual::SnapshotBuffer>(
            visual_settings.viewedDomainsMaxCount, m_layer_count, bond_capacity);
        snapshot_publisher = std::make_unique<visual::SnapshotPublisher>(
            snapshot_buffer.get(), visual_settings.renderMargin, /*stream*/ m_sim_stream, *lookup_tables);
        unity_buffer_filler = std::make_unique<visual::UnityBufferFiller>(snapshot_buffer.get());

        // Interop registration. Null buffers are legal: snapshot-only mode (tests) —
        // the fill no-ops on the missing resource, counts/snapshots stay live.
        unity_buffer_filler->register_graphics_buffer(render_settings);
        LOG_MESSAGE("visual stack created (graphics step)");

        return snapshot_publisher.get();
    }

    void SimulationInitializer::initialize_log_manager()
    {
        const auto config = gcore::log::LoggerConfig::create_default();
        log_session = std::make_unique<gcore::log::LogSession>(config);
        LOG_MESSAGE("LogManager initialized successfully");
    }

    void SimulationInitializer::initialize_gpu_log_manager()
    {
		const auto config = core::log::GpuLogConfig::create_default();
        gpu_log_session = std::make_shared<core::log::GpuLogSession>(config);
        LOG_MESSAGE("GpuLogManager initialized successfully");
	}

    void SimulationInitializer::initialize_lookup_tables(const substances::SubstancesData& substances_data) {
        lookup_tables = std::make_shared<data_set::LookupTables>();
        lookup_manager = std::make_unique<lookup::LookupManager>(256);

        // Register the builders
        lookup_manager->register_builder<lookup::PhysicsConstantsBuilder>(
            lookup_tables->physics_constants, substances_data);

        // 4A step 5 (§2.6): the runtime tool-parameter slot — built empty,
        // channel-written by the ToolsController on events.
        lookup_manager->register_builder<lookup::ToolsLookupBuilder>(
            lookup_tables->tools, substances_data);

        // The runtime-sized catalog (docs/type_palette_plan.md §3.1, step 1):
        // the same quantities as the fixed-size lookups above, as vectors
        // indexed by the GLOBAL type id — no TYPES_LIMIT reservation.
        {
            const auto args = std::make_shared<const substances::SubstancesData>(substances_data);
            data_set::CatalogTables& cat = lookup_tables->catalog;
            lookup_manager->register_array_builder<lookup::CatalogSiteBaseBuilder>(cat.site_base, args);
            lookup_manager->register_array_builder<lookup::CatalogSiteRelPosBuilder>(cat.site_rel_pos, args);
            lookup_manager->register_array_builder<lookup::CatalogSiteLjTypeBuilder>(cat.site_lj_type, args);
            lookup_manager->register_array_builder<lookup::CatalogInvMassBuilder>(cat.inv_mass, args);
            lookup_manager->register_array_builder<lookup::CatalogInvMoiBuilder>(cat.inv_moi, args);
            lookup_manager->register_array_builder<lookup::CatalogMaxLjRadiusBuilder>(cat.max_lj_radius, args);
            lookup_manager->register_array_builder<lookup::CatalogChemicalEnergyBuilder>(cat.chemical_energy, args);
            lookup_manager->register_array_builder<lookup::CatalogHeatCapacityBuilder>(cat.heat_capacity, args);
            lookup_manager->register_array_builder<lookup::CatalogLiqBoundsBuilder>(cat.liq_bounds, args);
            lookup_manager->register_array_builder<lookup::CatalogPotentialBuilder>(cat.potential, args);
            lookup_manager->register_array_builder<lookup::CatalogBondScalarsBuilder>(cat.bond_scalars, args);
            cat.mol_types = substances_data.molecule_types_count;
            cat.lj_types = substances_data.lj_types_count;
        }

        // Build all tables in a single block
        lookup_manager->build();
    }

    void SimulationInitializer::initialize_world(const core::shared::WorldGenerationSettings worldGenerationSettings,
        const substances::SubstancesData& substances_data, bool two_layers, int active_max,
        bool gravity_enabled, bool coulomb_enabled, bool bond_enabled) {
        LOG_MESSAGE("Creating InfiniteGpuWorld...");

        // Library configuration (Block 4). The error sink reports background-
        // thread failures into the DLL's sticky last-error; the sim stream
        // carries the active-table uploads (D2); the prefetch ring is the
        // library's internal paging policy (the ACTIVE set stays exactly the
        // requested rect — halo/render margins are Sim-side concerns).
        igw::Config config;
        config.error_sink = [](int code, const char* message) {
            core::ApiErrorState::instance().set(code, message);
        };
        config.compute_stream = m_sim_stream;
        config.prefetch_margin = vram::PAGE_PREFETCH_MARGIN;
        m_world = std::make_unique<igw::InfiniteGpuWorld>(std::move(config));

        // The slot-block layouts come FIRST: bond-stamping strategies need the
        // BondCatalog offset (and reject a bond-free world loudly).
        // D4b + bond: the aux slot-block is [DomainWorkspace | GravityWorkspace? |
        // CoulombWorkspace? | BondWorkspace?] and the content slot-block is
        // [Domain | BondCatalog?]; both strides depend on the enabled feature
        // sections. The layouts are kept as members — the wiring and
        // SimulationController hand the bond offsets to the accessors.
        m_workspace_layout =
            data_set::compute_workspace_layout(gravity_enabled, coulomb_enabled, bond_enabled);
        m_content_layout = data_set::compute_content_layout(bond_enabled);

        LOG_MESSAGE("Creating strategy...");
        auto strategy = domains_management::storage::StrategyFactory::create(
            worldGenerationSettings.json, substances_data, m_content_layout.bond_off);

        LOG_MESSAGE("Adding world...");
        // The typed facade derives the content/aux block sizes from the physics
        // types (opaque to the library); override them with the layout strides.
        igw::WorldDesc desc = igw::TypedWorld<data_set::Domain, data_set::DomainWorkspace>::make_desc(
            std::move(strategy), two_layers, active_max);
        desc.aux_block_size = m_workspace_layout.stride;
        desc.content_block_size = m_content_layout.block_size;
        // Content schema version: stamped into saved pages, validated on Load
        // (old saves are rejected loudly — save_config.h is the ONE bump place).
        desc.content_version = core::config::save::DOMAIN_CONTENT_VERSION;

        // VRAM (the WDDM-demotion lesson, 2026-07-16): the estimate, the policy
        // budget and the refusal live in vram_budget.h and ran at the top of
        // initialize() — before anything was allocated. add_world preallocates
        // the per-slot workspace for the WHOLE capacity; the content blocks are
        // NOT allocated here (spatial pages, on demand), so a device reading
        // taken at this point says nothing about the content.
        LOG_MESSAGE("[vram-budget] per slot and layer: workspace {} KB (preallocated), content {} KB (paged)",
            desc.aux_block_size / 1024, desc.content_block_size / 1024);

        m_world->add_world(std::move(desc));

        LOG_MESSAGE("InfiniteGpuWorld initialized successfully");
    }

    void SimulationInitializer::initialize_simulation_manager(bool open_boundary) {

        simulation_mgr = std::make_unique<physics_engine::WorldSimulationManager>(
            lookup_tables,
            gpu_log_session,
            m_sim_stream,
            open_boundary
        );
    }

    void SimulationInitializer::initialize_domain_set_controller(
        domains_management::content::DomainContentEditor* content_editor,
        int invisible_halo_margin
    ) {
        domain_set_controller = std::make_unique<DomainSetController>(
            m_world.get(),
            content_editor,
            invisible_halo_margin,
            0             // Initial world
        );
    }

    void SimulationInitializer::initialize_simulation_controller(
        physics_engine::WorldSimulationManager* simulation_manager,
        DomainSetController* camera
    ) {
        // The publisher does not exist yet (G1: graphics is a later optional step) —
        // it is attached on the owner thread via MainController::attach_visuals.
        // m_layer_count is set from DomainTopology before any controller exists;
        // > 1 switches the drive to the two-layer pass order (D1).
        // (4A step 6: the energy knobs ride the WSM wiring now, not the drive.)
        simulation_controller = std::make_unique<SimulationController>(
            m_world.get(), simulation_manager, m_sim_stream, camera,
            m_physics_constants_channel.get(), tools_controller.get(),
            fields_controller.get(), reactions_controller.get(),
            mech_controller.get(), energymeter_controller.get(),
            zones_controller.get(),
            m_layer_count > 1,
            m_workspace_layout.bond_off, m_content_layout.bond_off);
    }

    void SimulationInitializer::persist_session_files(const core::shared::SimSettings& settings,
        const substances::SubstanceCatalog& catalog,
        const substances::ReactionCatalog& reactions)
    {
        const std::filesystem::path cache_dir = m_world->cache_dir();

        // substances.json — the exact loaded text, so physics is reproducible on load.
        {
            std::ofstream out(cache_dir / "substances.json");
            if (out) {
                out << catalog.get_json_string();
            } else {
                LOG_ERROR("persist_session_files: cannot write substances.json to cache");
            }
        }

        // reactions.json (F13-R13): travels with the save exactly like the
        // substances document. An empty catalog writes no file — its absence
        // IS the dormant state on load.
        if (!reactions.empty()) {
            std::ofstream out(cache_dir / "reactions.json");
            if (out) {
                out << reactions.get_json_string();
            } else {
                LOG_ERROR("persist_session_files: cannot write reactions.json to cache");
            }
        }

        // settings.json — gravity, general, world generation (the worldGeneration
        // subtree is the client's JSON, validated + nested verbatim).
        try {
            settings::SettingsCatalog sc;
            sc.write((cache_dir / "settings.json").string(), settings);
        } catch (const std::exception& e) {
            LOG_ERROR(std::string("persist_session_files: settings.json write failed: ") + e.what());
        }
    }

    void SimulationInitializer::shutdown() {
        // D1b shutdown order: stop the owner thread FIRST (no more domain-state
        // writes / ticks), then a device-wide drain BEFORE any free — a CPU guard
        // cannot cover GPU work that outlives the host call (a fill/step kernel
        // may still be reading the snapshot / domain arrays).
        if (main_controller) {
            main_controller->stop();
            cudaDeviceSynchronize();
        }
        main_controller.reset();
        simulation_controller.reset();     // stops driving the snapshot publisher
        unity_buffer_filler.reset();       // dtor drains the GPU + unregisters interop
        snapshot_publisher.reset();
        snapshot_buffer.reset();           // dtor drains the GPU before freeing slots/events
        domain_set_controller.reset();     // stops delegating to the content editor
        domain_content_editor.reset();     // uses the world facade -> free before it
        simulation_mgr.reset();            // last user of the sim stream
        m_physics_constants_channel.reset();   // after its consumer (SimulationController)
        tools_controller.reset();          // after its consumers (Simulation/MainController)
        fields_controller.reset();         // after its consumer (SimulationController)
        reactions_controller.reset();      // after its consumer (SimulationController)
        mech_controller.reset();           // after its consumers (Simulation/MainController)
        zones_controller.reset();          // after its consumers (Simulation/MainController)
        energymeter_controller.reset();    // final channel flush — sim stream must be alive
        if (gpu_log_session) {
            // Final ordered flush while the sim stream is alive, then detach it:
            // the dtor's best-effort flush must not touch a destroyed stream.
            gpu_log_session->flush();
            gpu_log_session->set_ordering_stream(nullptr);
        }
        if (m_sim_stream != nullptr) {     // device already drained by the buffer/filler dtors
            cudaStreamDestroy(m_sim_stream);
            m_sim_stream = nullptr;
        }
        m_world.reset();                   // drains storage threads, frees the domain system
        initialized = false;
    }
}