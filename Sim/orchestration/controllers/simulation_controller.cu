#include "orchestration/controllers/simulation_controller.h"
#include "core/domain_offset.h"
#include "orchestration/controllers/tools_controller.h"
#include "orchestration/controllers/fields_controller.h"
#include "orchestration/controllers/reactions_controller.h"
#include "orchestration/controllers/mech_controller.h"
#include "orchestration/controllers/energymeter_controller.h"
#include "orchestration/controllers/zones_controller.h"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <vector>
#include <cmath>
#include <limits>
#include "data_set/structures/current_domains_data.h"
#include "data_set/structures/gravity_workspace.h"
#include "data_set/structures/coulomb_workspace.h"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "data_set/structures/content_layout.h"
#include "domains/active_domains_bridge.h"
#include "gcore/log_macro.h"
#include "visual/snapshot/snapshot_publisher.h"
#include "domains/domain_set_controller.h"
#include "gcore/cuda_error_check.h"
#include "physics/debug_flags.h"

namespace particle_craft::orchestration {
    SimulationController::SimulationController(
        igw::InfiniteGpuWorld* world,
        physics_engine::WorldSimulationManager* simulation_manager,
        cudaStream_t sim_stream,
        DomainSetController* domain_set_controller_,
        data_set::PhysicsConstantsChannel* physics_constants_channel,
        ToolsController* tools_controller,
        FieldsController* fields_controller,
        ReactionsController* reactions_controller,
        MechController* mech_controller,
        EnergymeterController* energymeter_controller,
        ZonesController* zones_controller,
        bool two_layers,
        uint32_t bond_ws_off,
        uint32_t bond_catalog_off
    )
        : m_world(world)
        , world_simulation_manager(simulation_manager)
        , domain_set_controller(domain_set_controller_)
        , m_sim_stream(sim_stream)
        , m_physics_constants_channel(physics_constants_channel)
        , m_tools(tools_controller)
        , m_fields(fields_controller)
        , m_reactions(reactions_controller)
        , m_mech(mech_controller)
        , m_energymeter(energymeter_controller)
        , m_zones(zones_controller)
        , m_two_layers(two_layers)
        , m_bond_ws_off(bond_ws_off)
        , m_bond_catalog_off(bond_catalog_off)
    {
        for (int i = 0; i < INFLIGHT_LIMIT; ++i) {
            CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&m_inflight_events[i], cudaEventDisableTiming));
        }
        // (No ctor-time refresh_activity: the tick-boundary refresh covers
        // the first tick, and an init-time fields refresh would fire the
        // blocked-once report BEFORE the client could observe it.)
    }

    SimulationController::~SimulationController()
    {
        for (int i = 0; i < INFLIGHT_LIMIT; ++i) {
            if (m_inflight_events[i] != nullptr) {
                cudaEventDestroy(m_inflight_events[i]);
                m_inflight_events[i] = nullptr;
            }
        }
    }

    data_set::CurrentDomainsData SimulationController::current_domains_data(
        const igw::RawActiveView& view) const
    {
        const uint32_t gravity_off = (m_fields != nullptr) ? m_fields->gravity_section_offset() : 0;
        const uint32_t coulomb_off = (m_fields != nullptr) ? m_fields->coulomb_section_offset() : 0;
        return data_set::make_current_domains_data(view, gravity_off, coulomb_off,
            m_bond_ws_off, m_bond_catalog_off);
    }

    void SimulationController::inflight_wait()
    {
        // Wait for tick (i - INFLIGHT_LIMIT) before enqueuing tick i: at most
        // INFLIGHT_LIMIT ticks in flight. A fresh event is already complete, so
        // the first INFLIGHT_LIMIT ticks never wait.
        const int slot = static_cast<int>(m_tick_index % INFLIGHT_LIMIT);
        CHECK_CUDA_ERROR(cudaEventSynchronize(m_inflight_events[slot]));
    }

    void SimulationController::inflight_record()
    {
        const int slot = static_cast<int>(m_tick_index % INFLIGHT_LIMIT);
        CHECK_CUDA_ERROR(cudaEventRecord(m_inflight_events[slot], m_sim_stream));
        ++m_tick_index;
    }

    void SimulationController::refresh_activity()
    {
        // 4A step 6 (TZ §2.5): the drive is the SINGLE writer of the activity
        // POD and the WSM mech latch — recomputed ONLY here, at event points
        // (the end of every inbox drain / the rebuild hook, both inside the
        // owner iteration). Controllers first settle their event-updated
        // runtime PODs, then the dumb disjunctions are sampled.
        if (m_fields != nullptr) m_fields->refresh_runtime();
        if (m_mech != nullptr) m_mech->refresh_runtime();
        // Energymeter context (const-active rect for the W records); the
        // activity BITS are set in update() only — a paused refresh must not
        // consume a stride tick.
        if (m_energymeter != nullptr) m_energymeter->refresh_runtime();
        // Zones: coverage / active areas + the device registry (dirty-gated).
        // The due BITS are set in update() only — they depend on the clock.
        if (m_zones != nullptr) m_zones->refresh_runtime();

        m_activity = physics_engine::UpdateActivity{};
        if (m_tools != nullptr) {
            for (int L = 0; L < m_tools->layer_count(); ++L) {
                m_activity.thermostat[L] = m_tools->thermostat_active(L);
                m_activity.hand[L] = m_tools->hand_active(L);
            }
        }
        m_activity.reactions = m_reactions != nullptr && m_reactions->enabled();
        m_activity.tunnels = m_mech != nullptr && m_mech->tunnels_resident();
        m_activity.spark = m_mech != nullptr && m_mech->spark_active();

        if (world_simulation_manager != nullptr) {
            world_simulation_manager->set_mech_content(
                m_mech != nullptr && m_mech->has_content());
        }
    }

    void SimulationController::update()
	{
        // Check the validity of the passed objects
        if (m_world == nullptr || world_simulation_manager == nullptr) {
            return;
        }

        // The view is still consulted per update for the COUNT (box 2а) and
        // the snapshot gather composition — the wiring pointers themselves
        // are stable and latched inside the WSM (4A step 6).
        const igw::RawActiveView view = m_world->view();
        const data_set::CurrentDomainsData data = current_domains_data(view);
        if (!data.is_valid()) {
            return;
        }

        inflight_wait();

        // The tick-boundary activity refresh: idempotent (a pure function of
        // host state whose only mutators are drained events / the rebuild
        // hook), evaluated once per tick so a step interleaved with commands
        // in one drain snapshot never runs on a stale gate. The POD is fixed
        // for the whole update below.
        refresh_activity();

        // Energymeter stride tick: advances ONCE per real update (paused
        // refreshes never come here) — the per-layer bits gate the measurement
        // group of the Stage transition.
        if (m_energymeter != nullptr) {
            const int mask = m_energymeter->consume_update_mask();
            m_activity.energymeter[0] = (mask & 0x1) != 0;
            m_activity.energymeter[1] = (mask & 0x2) != 0 && m_two_layers;
        }
        // Feed / sink zones: which layers evaluate a zone THIS update (a pure
        // function of the event-updated registry and the zone clock).
        if (m_zones != nullptr) {
            for (int L = 0; L < (m_two_layers ? 2 : 1); ++L) {
                m_activity.zones_feed[L] = m_zones->feed_due(L);
                m_activity.zones_sink[L] = m_zones->sink_due(L);
            }
        }

        // Settle + Prepare (the begin part of the bracket): no writer of
        // authoritative state.
        world_simulation_manager->begin_update(data.domains_count,
            physics_engine::WorldSimulationManager::BeginKind::Update);
        // The begin consumed any pending mech removal buffers (prep#1 hooks).
        if (m_mech != nullptr) m_mech->mark_removals_consumed();

        // Stage — gated by the drive-owned activity copy (single writer,
        // TZ §2.5). Everything a visual reads is built after it: fresh bond
        // packs, the baked liq, field grids, K2 verdicts.
        world_simulation_manager->stage_update(m_activity);

        // Gather + publish the snapshot on STAGED (docs/snapshot_staged_plan.md
        // step 2) — right before the narrow loop. Positions are those of the
        // Prepared state (the Stage moves nothing; the loop does not rewrite
        // window positions); velocities are post-thermostat/post-exchange.
        // Headless (G1: no graphics step -> no publisher) this is a plain
        // begin -> stage -> finish step.
        if (snapshot_publisher != nullptr && domain_set_controller != nullptr) {
            assert(world_simulation_manager->world_state()
                == physics_engine::WorldSimulationManager::WorldState::Staged);
            snapshot_publisher->build_and_publish(
                domain_set_controller->get_set_camera_info(), data, view.offsets);
        }

        // Loop + Tail + TrailingSettle + the end-of-update tail.
        world_simulation_manager->finish_update();

        // Readbacks (the drive side of the bracket): non-blocking D2H,
        // FIFO-ordered after the producing kernels on the sim stream.
        if (m_tools != nullptr) {
            m_tools->enqueue_readback(0);
            if (m_two_layers) m_tools->enqueue_readback(1);
            // S4: burn one update of every bond zone's lifetime (expiry is
            // counted in SIMULATED updates — a paused world burns nothing).
            m_tools->bond_zones_on_update();
        }
        if (m_mech != nullptr && m_two_layers) {
            m_mech->enqueue_readback();
        }
        if (m_mech != nullptr) {
            // Spark countdowns burn one SIMULATED update (the bond-zone
            // precedent above); an expiry re-arms the activity at the next
            // refresh_activity.
            m_mech->sparks_on_update();
        }
        // Energymeter: account the records this update pushed; drains the
        // channel only when the buffer nears capacity (amortized sync).
        if (m_energymeter != nullptr) {
            m_energymeter->after_update();
        }
        // Zones: the clock burns one SIMULATED update (the bond-zone / spark
        // precedent) + the non-blocking statistics readback.
        if (m_zones != nullptr) {
            m_zones->on_update();
        }

        inflight_record();

        // Tempo bookkeeping (D5): advance the speed-limit schedule + the
        // measured-rate window. Counts every sim tick (Running and make_step);
        // refresh() does not count — it advances no physics.
        m_tempo.tick_done();
    }

    void SimulationController::refresh()
    {
        if (m_world == nullptr || world_simulation_manager == nullptr) {
            return;
        }
        if (snapshot_publisher == nullptr || domain_set_controller == nullptr) {
            return;   // headless: nothing to publish
        }

        const igw::RawActiveView view = m_world->view();
        const data_set::CurrentDomainsData data = current_domains_data(view);
        if (!data.is_valid()) {
            return;
        }

        inflight_wait();

        // Tick-boundary refresh (the mech latch must be fresh for the
        // Settle leg; the activity POD itself is unread by begin_update).
        refresh_activity();

        // The pause invariant made literal (4A step 6, TZ §2.5; the Viewable
        // table — docs/snapshot_staged_plan.md step 3): a paused refresh IS
        // view_update (+gather) = Settle + Prepare + StageView, the Stage
        // with every writer of persistent state struck out. The signature
        // takes no activity, so a pause physically cannot enable a system.
        // The mech Settle leg (removal-buffer consumption + twin rebind after
        // the re-sort) rides the WSM latch, exactly as in a real update, but
        // re-stamps the LAST completed mech index (pauseinv).
        world_simulation_manager->view_update(data.domains_count);
        if (m_mech != nullptr) m_mech->mark_removals_consumed();

        // The paused snapshot gathers on Viewable — the same content a live
        // update gathers on Staged (fresh packs, liq plane, field grids).
        assert(world_simulation_manager->world_state()
            == physics_engine::WorldSimulationManager::WorldState::Viewable);
        snapshot_publisher->build_and_publish(
            domain_set_controller->get_set_camera_info(), data, view.offsets);

        inflight_record();
    }

    bool SimulationController::debug_refresh(int count)
    {
        // refresh() returns silently when headless — a test that counts
        // refreshes must learn that none ran.
        if (snapshot_publisher == nullptr || domain_set_controller == nullptr) return false;
        for (int i = 0; i < count; ++i) refresh();
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));
        return true;
    }

    void SimulationController::set_display_mode(visual::DisplayModeId mode)
    {
        m_display_mode = mode;   // cached: survives until the graphics step attaches
        if (snapshot_publisher != nullptr) {
            snapshot_publisher->set_display_mode(mode);
        }
    }

    void SimulationController::attach_publisher(visual::SnapshotPublisher* publisher)
    {
        snapshot_publisher = publisher;
        if (snapshot_publisher != nullptr) {
            snapshot_publisher->set_display_mode(m_display_mode);
        }
    }

    void SimulationController::debug_prepare_lj(int layer)
    {
        if (m_world == nullptr || world_simulation_manager == nullptr) return;
        const data_set::CurrentDomainsData data = current_domains_data(m_world->view());
        if (!data.is_valid() || !data.layer_present(layer)) return;
        // Latch the layer so debug_run_lj_and_dump reuses the SAME frozen prep —
        // running a different layer would reindex a stale one (garbage dump).
        m_debug_lj_layer = layer;
        world_simulation_manager->debug_prepare_lj(
            data.layer_accessor(layer), data.layer_workspace(layer),
            data.neighbors, data.domains_count);
    }

    bool SimulationController::debug_run_lj_and_dump(const char* path)
    {
        if (m_world == nullptr || world_simulation_manager == nullptr) {
            return false;
        }
        const data_set::CurrentDomainsData data = current_domains_data(m_world->view());
        // Reuse the layer frozen by the paired debug_prepare_lj (never a fresh arg).
        const int layer = m_debug_lj_layer;
        if (!data.is_valid() || !data.layer_present(layer)) {
            return false;
        }
        return world_simulation_manager->debug_run_lj_and_dump(
            data.layer_accessor(layer),
            data.layer_workspace(layer),
            data.neighbors,
            data.domains_count,
            path
        );
    }

    // ------------------------------------------------------------------------
    // DEBUG dumps (field/reaction numeric harnesses). Owner thread, Paused
    // only (gated in MainController). Blocking D2H reads — debug path.
    //
    // "LMOL" v3: i32 magic 0x4C4F4D4C, i32 version, i32 domains_count; per
    // domain: i32 dom_x, i32 dom_y, u32 count; then arrays position f32x2,
    // velocity f32x2, type u16 (raw MolType word), orientation raw u32
    // (AngleU32 steps), angular_velocity f32, lambda raw u8, tracked_id u16,
    // e_int u32 (each [count]). v2 (tracked-molecules step 3 amendment): the
    // two new SoA columns ride the determinism dump. v3 (2026-07-16): the
    // rotational-state precision migration — orientation u16 -> u32 steps,
    // angular velocity half -> f32.
    //
    // "LFLD" v2: i32 magic 0x444C464C, i32 version, i32 domains_count; per
    // domain: i32 dom_x, i32 dom_y, u32 count (0 = outside the field rect /
    // no cache); then per-unit-G gravity accel f32x2 [count], Coulomb linear
    // accel f32x2 [count], Coulomb angular accel f32 [count] (zero-filled
    // when the respective consumer is dormant).
    // ------------------------------------------------------------------------
    namespace {
        struct DumpDomainInfo {
            data_set::Domain* ptr;
            int2 offset;
            uint32_t count;
        };

        // Host copies of the active slot tables (domain pointers + offsets +
        // counts). `slots` is the layer's slot table (front or back) — offsets
        // are per-slot and shared across layers.
        static bool collect_dump_domains(const igw::RawActiveView& view,
                                         void** slots,
                                         std::vector<DumpDomainInfo>& out)
        {
            const int n = view.count;
            std::vector<void*> domains(n);
            std::vector<igw::DomainOffsets*> offset_ptrs(n);
            CHECK_CUDA_ERROR(cudaMemcpy(domains.data(), slots,
                sizeof(void*) * n, cudaMemcpyDeviceToHost));
            CHECK_CUDA_ERROR(cudaMemcpy(offset_ptrs.data(), view.offsets,
                sizeof(void*) * n, cudaMemcpyDeviceToHost));
            out.resize(n);
            for (int d = 0; d < n; ++d) {
                out[d].ptr = static_cast<data_set::Domain*>(domains[d]);
                out[d].offset = make_int2(0, 0);
                out[d].count = 0;
                if (out[d].ptr == nullptr) continue;
                igw::DomainOffsets ofs{};
                CHECK_CUDA_ERROR(cudaMemcpy(&ofs, offset_ptrs[d],
                    sizeof(igw::DomainOffsets), cudaMemcpyDeviceToHost));
                out[d].offset = ofs.domain_offset;
                uint32_t count = 0;
                CHECK_CUDA_ERROR(cudaMemcpy(&count, &out[d].ptr->molecules_count,
                    sizeof(uint32_t), cudaMemcpyDeviceToHost));
                const uint32_t cap = static_cast<uint32_t>(
                    core::config::molecules::PER_DOMAIN_LIMIT);
                out[d].count = (count > cap) ? cap : count;
            }
            return true;
        }

        template<typename T>
        static void dump_array(std::ofstream& f, const T* device_ptr, uint32_t count)
        {
            static std::vector<char> staging;
            staging.resize(sizeof(T) * count);
            CHECK_CUDA_ERROR(cudaMemcpy(staging.data(), device_ptr,
                sizeof(T) * count, cudaMemcpyDeviceToHost));
            f.write(staging.data(), staging.size());
        }
    }

    bool SimulationController::debug_dump_molecules(const char* path, int layer)
    {
        if (m_world == nullptr || path == nullptr) return false;
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return false;
        // Layer-aware (D9 exception): pick the layer's slot table. Back is absent
        // in a one-layer world — the API validates layer before we get here, but
        // guard against a null table anyway.
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        if (slots == nullptr) return false;
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        collect_dump_domains(view, slots, domains);

        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        const int32_t magic = 0x4C4F4D4C, version = 3, dc = view.count;
        f.write(reinterpret_cast<const char*>(&magic), 4);
        f.write(reinterpret_cast<const char*>(&version), 4);
        f.write(reinterpret_cast<const char*>(&dc), 4);
        for (const DumpDomainInfo& d : domains) {
            f.write(reinterpret_cast<const char*>(&d.offset.x), 4);
            f.write(reinterpret_cast<const char*>(&d.offset.y), 4);
            f.write(reinterpret_cast<const char*>(&d.count), 4);
            if (d.count == 0) continue;
            dump_array(f, d.ptr->molecules.position, d.count);
            dump_array(f, d.ptr->molecules.velocity, d.count);
            dump_array(f, d.ptr->molecules.molecule_type_id, d.count);
            dump_array(f, d.ptr->molecules.orientation, d.count);
            dump_array(f, d.ptr->molecules.angular_velocity, d.count);
            dump_array(f, d.ptr->molecules.lambda, d.count);
            dump_array(f, d.ptr->molecules.tracked_id, d.count);
            dump_array(f, d.ptr->molecules.e_int, d.count);
        }
        return static_cast<bool>(f);
    }

    // "LCNT" v1 — the RAW igw content block of every active domain of `layer`
    // (docs/snapshot_staged_plan.md §2.1): i32 magic 0x544E434C, i32 version,
    // i32 domains_count, u32 block_size, u32 bond_off (0 = bond-free world);
    // per domain, sorted by grid offset (y, then x): i32 dom_x, i32 dom_y,
    // then block_size bytes [Domain | BondCatalog?] verbatim. The persistent
    // state of a domain IS this block (whatever survives an update boundary
    // lives only here), so a byte compare is the strictest state check.
    bool SimulationController::debug_dump_content(const char* path, int layer)
    {
        if (m_world == nullptr || path == nullptr) return false;
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return false;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        if (slots == nullptr) return false;
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        collect_dump_domains(view, slots, domains);
        std::sort(domains.begin(), domains.end(),
            [](const DumpDomainInfo& a, const DumpDomainInfo& b) {
                return (a.offset.y != b.offset.y) ? a.offset.y < b.offset.y
                                                  : a.offset.x < b.offset.x;
            });

        const data_set::ContentLayout layout =
            data_set::compute_content_layout(m_bond_catalog_off != 0);
        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        const int32_t magic = 0x544E434C, version = 1, dc = view.count;
        f.write(reinterpret_cast<const char*>(&magic), 4);
        f.write(reinterpret_cast<const char*>(&version), 4);
        f.write(reinterpret_cast<const char*>(&dc), 4);
        f.write(reinterpret_cast<const char*>(&layout.block_size), 4);
        f.write(reinterpret_cast<const char*>(&layout.bond_off), 4);
        std::vector<char> staging(layout.block_size);
        for (const DumpDomainInfo& d : domains) {
            f.write(reinterpret_cast<const char*>(&d.offset.x), 4);
            f.write(reinterpret_cast<const char*>(&d.offset.y), 4);
            if (d.ptr == nullptr) {
                std::fill(staging.begin(), staging.end(), 0);
            } else {
                CHECK_CUDA_ERROR(cudaMemcpy(staging.data(), d.ptr,
                    layout.block_size, cudaMemcpyDeviceToHost));
            }
            f.write(staging.data(), staging.size());
        }
        return static_cast<bool>(f);
    }

    // "LPAL" v1 — the type palette of every active domain of `layer`
    // (docs/type_palette_plan.md step 2): i32 magic 0x4C41504C, i32 version,
    // i32 domains_count; per domain (slot order, like LMOL): i32 offset.x,
    // i32 offset.y, u32 molecules_count; when > 0: the 16-byte palette
    // header {u16 mol_count, u16 lj_count, u16 site_count, u16 present_count,
    // u32 overflow, u32 rejected_molecules}, i32 n_win, then
    // mol_global[mol_count] u16, lj_global[lj_count] u16,
    // site_base[mol_count + 1] u16, site_rel_pos[site_count] (4 B raw),
    // site_lj_pal[site_count] u8, inv_mass[mol_count] f32,
    // inv_moi[mol_count] f32, potential[lj_count] (4 B raw),
    // win mol_refs[n_win] u16 raw, win_mol_pal[n_win] u8.
    // The palette is the trailing prep's — index-aligned with LMOL while
    // Paused (no prep is re-run here).
    bool SimulationController::debug_dump_palette(const char* path, int layer)
    {
        if (m_world == nullptr || path == nullptr) return false;
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return false;
        const data_set::CurrentDomainsData data = current_domains_data(view);
        if (!data.is_valid() || !data.layer_present(layer)) return false;
        // One palette build per update (the Settle prep): rebuild it on the
        // trailing-sorted refs so the dump is index-aligned with LMOL.
        world_simulation_manager->debug_build_palette(
            data.layer_accessor(layer), data.layer_workspace(layer),
            data.neighbors, view.count);
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        collect_dump_domains(view, slots, domains);

        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        const int32_t magic = 0x4C41504C, version = 1, dc = view.count;
        f.write(reinterpret_cast<const char*>(&magic), 4);
        f.write(reinterpret_cast<const char*>(&version), 4);
        f.write(reinterpret_cast<const char*>(&dc), 4);
        const data_set::DomainWorkspaceAccessor layer_ws = data.layer_workspace(layer);
        for (int slot = 0; slot < static_cast<int>(domains.size()); ++slot) {
            const DumpDomainInfo& d = domains[slot];
            f.write(reinterpret_cast<const char*>(&d.offset.x), 4);
            f.write(reinterpret_cast<const char*>(&d.offset.y), 4);
            f.write(reinterpret_cast<const char*>(&d.count), 4);
            if (d.count == 0) continue;
            const data_set::DomainWorkspace* ws = layer_ws.workspace(slot);
            const data_set::TypePalette* pal = &ws->lj_data.palette;
            struct Header {
                uint16_t mol_count, lj_count, site_count, present_count;
                uint32_t overflow, rejected_molecules;
            } h{};
            static_assert(sizeof(Header) == 16, "palette header is 16 bytes");
            CHECK_CUDA_ERROR(cudaMemcpy(&h, pal, sizeof(Header), cudaMemcpyDeviceToHost));
            int32_t n_win = 0;
            CHECK_CUDA_ERROR(cudaMemcpy(&n_win,
                &ws->molecules_data.window.layout.total_elements, 4, cudaMemcpyDeviceToHost));
            if (n_win > core::operations::WinH2::MOLECULES_LIMIT) n_win = core::operations::WinH2::MOLECULES_LIMIT;
            f.write(reinterpret_cast<const char*>(&h), sizeof(Header));
            f.write(reinterpret_cast<const char*>(&n_win), 4);
            dump_array(f, pal->mol_global, h.mol_count);
            dump_array(f, pal->lj_global, h.lj_count);
            dump_array(f, pal->site_base, static_cast<uint32_t>(h.mol_count) + 1u);
            dump_array(f, pal->site_rel_pos, h.site_count);
            dump_array(f, pal->site_lj_pal, h.site_count);
            dump_array(f, pal->inv_mass, h.mol_count);
            dump_array(f, pal->inv_moi, h.mol_count);
            dump_array(f, pal->potential, h.lj_count);
            dump_array(f, ws->lj_data.win_molecular.mol_refs, static_cast<uint32_t>(n_win));
            dump_array(f, pal->win_mol_pal, static_cast<uint32_t>(n_win));
        }
        return static_cast<bool>(f);
    }

    // "LBSG" v1 — the bond segments of the LAST PUBLISHED snapshot, `layer`
    // (docs/bond_render_plan.md §5): i32 magic 0x4753424C, i32 version, i32 layer,
    // i32 display mode, i32 rect x0/y0/w/h, i32 slots_with_segments; per such
    // slot (slot order): i32 dom_x, i32 dom_y, i32 n; then n records of
    // f32 ax, ay, bx, by (the emitting domain's frame) + u32 packed. Segments
    // dropped over the capacity are absent (the slot's n is clamped).
    bool SimulationController::debug_dump_bond_segments(const char* path, int layer)
    {
        if (path == nullptr || snapshot_publisher == nullptr) return false;
        const visual::SnapshotBuffer* buffer = snapshot_publisher->buffer();
        if (buffer == nullptr || buffer->bond_capacity() <= 0) return false;
        const visual::Snapshot* snap = buffer->last_published();
        if (snap == nullptr || layer < 0 || layer >= snap->meta.layer_count) return false;
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        const visual::SnapshotMeta& meta = snap->meta;
        const visual::SnapshotBondLayer& bl = snap->bonds[layer];
        const int vn = meta.viewed_count;
        const int cap = meta.bond_capacity;
        std::vector<int> count(vn), prefix(vn);
        if (vn > 0) {
            CHECK_CUDA_ERROR(cudaMemcpy(count.data(), bl.count, sizeof(int) * vn, cudaMemcpyDeviceToHost));
            CHECK_CUDA_ERROR(cudaMemcpy(prefix.data(), bl.prefix, sizeof(int) * vn, cudaMemcpyDeviceToHost));
        }
        int total = 0;
        CHECK_CUDA_ERROR(cudaMemcpy(&total, bl.total, sizeof(int), cudaMemcpyDeviceToHost));
        if (total > cap) total = cap;
        std::vector<visual::BondVisualSegment> segs(static_cast<size_t>(total > 0 ? total : 0));
        if (total > 0) {
            CHECK_CUDA_ERROR(cudaMemcpy(segs.data(), bl.segments,
                sizeof(visual::BondVisualSegment) * total, cudaMemcpyDeviceToHost));
        }

        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        int32_t non_empty = 0;
        for (int s = 0; s < vn; ++s) if (count[s] > 0 && prefix[s] < total) ++non_empty;
        const int32_t header[9] = { 0x4753424C, 1, layer, meta.mode,
            meta.viewed_rect.x0, meta.viewed_rect.y0, meta.viewed_rect.w, meta.viewed_rect.h,
            non_empty };
        f.write(reinterpret_cast<const char*>(header), sizeof(header));
        for (int s = 0; s < vn; ++s) {
            if (count[s] <= 0 || prefix[s] >= total) continue;
            const int n = std::min(count[s], total - prefix[s]);
            const int32_t head[3] = { meta.viewed_rect.x0 + s % meta.viewed_rect.w,
                meta.viewed_rect.y0 + s / meta.viewed_rect.w, n };
            f.write(reinterpret_cast<const char*>(head), sizeof(head));
            for (int i = 0; i < n; ++i) {
                const visual::BondVisualSegment& g = segs[prefix[s] + i];
                const float2 a = g.a.to_float2();
                const float rec[4] = { a.x, a.y,
                    a.x + __half2float(g.d.x), a.y + __half2float(g.d.y) };
                f.write(reinterpret_cast<const char*>(rec), sizeof(rec));
                f.write(reinterpret_cast<const char*>(&g.packed), 4);
            }
        }
        return static_cast<bool>(f);
    }

    bool SimulationController::debug_dump_bonds(const char* path, int layer)
    {
        if (m_world == nullptr || path == nullptr) return false;
        if (m_bond_catalog_off == 0) return false;   // bond-free world: no section
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return false;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        if (slots == nullptr) return false;
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        collect_dump_domains(view, slots, domains);

        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        // "LBND" v1: per domain — offset, mol count, bond_tag[], mol_to_sites[],
        // total_rows, site_to_mol[], partner_count[] and the FULL row planes of
        // the live prefix (zero slots beyond a row's count included — the tests
        // verify the zero-tail discipline on them).
        const int32_t magic = 0x444E424C, version = 2, dc = view.count;   // v2: + the persistent phase
        f.write(reinterpret_cast<const char*>(&magic), 4);
        f.write(reinterpret_cast<const char*>(&version), 4);
        f.write(reinterpret_cast<const char*>(&dc), 4);
        for (const DumpDomainInfo& d : domains) {
            const auto* catalog = reinterpret_cast<const data_set::BondCatalog*>(
                reinterpret_cast<const char*>(d.ptr) + m_bond_catalog_off);
            f.write(reinterpret_cast<const char*>(&d.offset.x), 4);
            f.write(reinterpret_cast<const char*>(&d.offset.y), 4);
            f.write(reinterpret_cast<const char*>(&d.count), 4);
            if (d.count == 0) continue;
            dump_array(f, catalog->bond_tag, d.count);
            // v2 (schema Б′): the PERSISTENT phase coordinate. Without it a
            // consumer can only re-derive f(e) — and the stored value is NOT a
            // pure function of e (the anchor freezes inside the deadband), so
            // the plane could never be checked against its actual source.
            dump_array(f, catalog->liq, d.count);
            // mol_to_sites lands host-side first: total_rows = the row prefix sum.
            std::vector<data_set::Chunk> spans(d.count);
            CHECK_CUDA_ERROR(cudaMemcpy(spans.data(), catalog->mol_to_sites,
                sizeof(data_set::Chunk) * d.count, cudaMemcpyDeviceToHost));
            uint32_t total_rows = 0;
            for (const data_set::Chunk& s : spans) total_rows += s.length;
            f.write(reinterpret_cast<const char*>(spans.data()),
                sizeof(data_set::Chunk) * d.count);
            f.write(reinterpret_cast<const char*>(&total_rows), 4);
            if (total_rows == 0) continue;
            dump_array(f, catalog->site_to_mol, total_rows);
            dump_array(f, catalog->partner_count, total_rows);
            dump_array(f, &catalog->partner_tag[0][0],
                total_rows * data_set::BondCatalog::ROW_SLOTS);
            dump_array(f, &catalog->partner_ord[0][0],
                total_rows * data_set::BondCatalog::ROW_SLOTS);
        }
        return static_cast<bool>(f);
    }

    bool SimulationController::debug_dump_bond_prep(const char* path, int layer)
    {
        if (m_world == nullptr || path == nullptr) return false;
        if (m_bond_catalog_off == 0) return false;   // bond-free world: no resolve products
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return false;
        const data_set::CurrentDomainsData data = current_domains_data(view);
        if (!data.is_valid() || !data.layer_present(layer)) return false;

        // Re-run LJ prep + resolve on the CURRENT canonical arrays so the
        // LBNP/LBND/LMOL trio taken at this moment is index-aligned (the
        // trailing prep re-sorted molecules after the Stage built the packs).
        world_simulation_manager->debug_resolve_bonds(
            data.layer_accessor(layer), data.layer_workspace(layer),
            data.neighbors, view.count);
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        collect_dump_domains(view, slots, domains);

        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        // "LBNP" v2 (dynamics plan §A7): per domain — offset, mol count, the
        // own-site tables (n_dom, to_win_spatial[], to_molecule[], bond pack
        // words 0/1, wall pack words 0..2, wca pack words 0..2), then the
        // window tables (n_win, molecule_ref[], the baked liq plane) —
        // everything the CPU needs to decode pack identities AND cross-check
        // the Wall/WCA/liq products.
        const int32_t magic = 0x504E424C, version = 3, dc = view.count;   // v3: baked plane is liq_t (u16)
        f.write(reinterpret_cast<const char*>(&magic), 4);
        f.write(reinterpret_cast<const char*>(&version), 4);
        f.write(reinterpret_cast<const char*>(&dc), 4);
        const data_set::DomainWorkspaceAccessor layer_ws = data.layer_workspace(layer);
        for (int slot = 0; slot < static_cast<int>(domains.size()); ++slot) {
            const DumpDomainInfo& d = domains[slot];
            f.write(reinterpret_cast<const char*>(&d.offset.x), 4);
            f.write(reinterpret_cast<const char*>(&d.offset.y), 4);
            f.write(reinterpret_cast<const char*>(&d.count), 4);
            if (d.count == 0) continue;
            const data_set::DomainWorkspace* ws = layer_ws.workspace(slot);
            const data_set::BondWorkspace* bw = layer_ws.bond(slot);
            int32_t n_dom = 0, n_win = 0;
            CHECK_CUDA_ERROR(cudaMemcpy(&n_dom,
                &ws->lj_data.dom_spatial.layout.total_elements, 4, cudaMemcpyDeviceToHost));
            CHECK_CUDA_ERROR(cudaMemcpy(&n_win,
                &ws->lj_data.win_spatial.layout.total_elements, 4, cudaMemcpyDeviceToHost));
            f.write(reinterpret_cast<const char*>(&n_dom), 4);
            if (n_dom > 0) {
                dump_array(f, ws->lj_data.dom_spatial.to_win_spatial, n_dom);
                dump_array(f, ws->lj_data.dom_spatial.to_molecule, n_dom);
                dump_array(f, bw->pairlist.partners[0], n_dom);
                dump_array(f, bw->pairlist.partners[1], n_dom);
                dump_array(f, bw->wall_list.partners[0], n_dom);
                dump_array(f, bw->wall_list.partners[1], n_dom);
                dump_array(f, bw->wall_list.partners[2], n_dom);
                dump_array(f, bw->wca_list.partners[0], n_dom);
                dump_array(f, bw->wca_list.partners[1], n_dom);
                dump_array(f, bw->wca_list.partners[2], n_dom);
            }
            f.write(reinterpret_cast<const char*>(&n_win), 4);
            if (n_win > 0) {
                dump_array(f, ws->lj_data.win_spatial.molecule_ref, n_win);
                dump_array(f, bw->liq, n_win);
            }
        }
        return static_cast<bool>(f);
    }

    bool SimulationController::debug_dump_field_accel(const char* path, int layer)
    {
        if (m_world == nullptr || m_fields == nullptr || path == nullptr) return false;
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return false;
        const data_set::CurrentDomainsData data = current_domains_data(view);
        if (!data.is_valid() || !data.layer_present(layer)) return false;

        // Re-run the fields prep chain on the CURRENT canonical arrays of `layer`
        // before dumping: the trailing molecules prep of the last update re-sorted
        // molecule indices AFTER the tick's cache was built, so a stale cache
        // would not be index-aligned with a DumpMolecules taken now. The
        // rebuild makes the LFLD/LMOL pair self-consistent (debug-only cost).
        m_fields->refresh_runtime();
        const physics_engine::fields::FieldsTickInput* tick = m_fields->runtime(layer);
        if (tick == nullptr || (!tick->gravity.active && !tick->coulomb.active)) {
            return false;   // module dormant/blocked
        }
        world_simulation_manager->debug_run_fields_prep(*tick,
            data.layer_accessor(layer), data.layer_workspace(layer), data.neighbors,
            view.offsets, view.count);
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        collect_dump_domains(view, slots, domains);

        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        const int32_t magic = 0x444C464C, version = 2, dc = view.count;
        f.write(reinterpret_cast<const char*>(&magic), 4);
        f.write(reinterpret_cast<const char*>(&version), 4);
        f.write(reinterpret_cast<const char*>(&dc), 4);
        const std::vector<char> zeros(
            physics_engine::fields::CACHE_STRIDE * sizeof(float2), 0);
        // D4b: the caches are per-slot aux sections now — read them through the
        // layer's accessor by slot index (collect_dump_domains fills out[slot]).
        const data_set::DomainWorkspaceAccessor layer_ws = data.layer_workspace(layer);
        for (int slot = 0; slot < static_cast<int>(domains.size()); ++slot) {
            const DumpDomainInfo& d = domains[slot];
            const bool in_rect = tick->grid.contains_domain(d.offset);
            const uint32_t count = in_rect ? d.count : 0u;
            f.write(reinterpret_cast<const char*>(&d.offset.x), 4);
            f.write(reinterpret_cast<const char*>(&d.offset.y), 4);
            f.write(reinterpret_cast<const char*>(&count), 4);
            if (count == 0) continue;
            if (tick->gravity.active) {
                dump_array(f, layer_ws.gravity(slot)->mol_cache, count);
            } else {
                f.write(zeros.data(), sizeof(float2) * count);
            }
            if (tick->coulomb.active) {
                const data_set::CoulombWorkspace* cw = layer_ws.coulomb(slot);
                dump_array(f, cw->mol_cache_lin, count);
                dump_array(f, cw->mol_cache_ang, count);
            } else {
                f.write(zeros.data(), sizeof(float2) * count);
                f.write(zeros.data(), sizeof(float) * count);
            }
        }
        return static_cast<bool>(f);
    }

    // ------------------------------------------------------------------------
    // DEBUG (tracked-table tripwire). Owner thread, Paused only (gated in
    // MainController). Host-side D2H reads / a 2-byte poke — debug path.
    // ------------------------------------------------------------------------

    bool SimulationController::debug_stamp_tracked(int layer, double x, double y, uint16_t id)
    {
        if (m_world == nullptr || id == 0) return false;
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return false;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        if (slots == nullptr) return false;
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        collect_dump_domains(view, slots, domains);

        const double W = static_cast<double>(core::config::domains::WIDTH_F);
        const double H = static_cast<double>(core::config::domains::HEIGHT_F);
        const int tx = static_cast<int>(std::floor(x / W));
        const int ty = static_cast<int>(std::floor(y / H));

        for (const DumpDomainInfo& d : domains) {
            if (d.ptr == nullptr || d.count == 0) continue;
            if (d.offset.x != tx || d.offset.y != ty) continue;

            const float lx = static_cast<float>(x - static_cast<double>(d.offset.x) * W);
            const float ly = static_cast<float>(y - static_cast<double>(d.offset.y) * H);
            std::vector<float2> pos(d.count);
            CHECK_CUDA_ERROR(cudaMemcpy(pos.data(), d.ptr->molecules.position,
                sizeof(float2) * d.count, cudaMemcpyDeviceToHost));
            int best = -1;
            float best_d2 = std::numeric_limits<float>::max();
            for (uint32_t i = 0; i < d.count; ++i) {
                const float dx = pos[i].x - lx, dy = pos[i].y - ly;
                const float d2 = dx * dx + dy * dy;
                if (d2 < best_d2) { best_d2 = d2; best = static_cast<int>(i); }
            }
            if (best < 0) return false;
            const data_set::tracked_id_t tid = id;
            CHECK_CUDA_ERROR(cudaMemcpy(&d.ptr->molecules.tracked_id[best], &tid,
                sizeof(tid), cudaMemcpyHostToDevice));
            return true;
        }
        return false;   // no active domain at (x, y) on this layer
    }

    int SimulationController::debug_seed_e_int(int layer, unsigned salt)
    {
        if (m_world == nullptr) return 0;
        const igw::RawActiveView view = m_world->view();
        if (view.count <= 0) return 0;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        if (slots == nullptr) return 0;
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        std::vector<DumpDomainInfo> domains;
        collect_dump_domains(view, slots, domains);

        int seeded = 0;
        std::vector<float2> pos;
        std::vector<data_set::e_int_t> vals;
        for (const DumpDomainInfo& d : domains) {
            if (d.ptr == nullptr || d.count == 0) continue;
            pos.resize(d.count);
            vals.resize(d.count);
            CHECK_CUDA_ERROR(cudaMemcpy(pos.data(), d.ptr->molecules.position,
                sizeof(float2) * d.count, cudaMemcpyDeviceToHost));
            // Salt layout: low 15 bits — hash variety; bit 15 — UNIFORM mode
            // (every molecule gets exactly (high16)·64 quanta — the seam
            // bit-identity leg needs EQUAL pair buffers); high 16 bits — the
            // value multiplier (hash mode: (1+high16) scales the 1..1024-
            // quanta pattern; the E2 ledger scenes scale up to guarantee
            // gate/direction margins).
            const uint32_t mult_hi = salt >> 16;
            const bool uniform = (salt & 0x8000u) != 0u;
            const uint32_t mult = 1u + mult_hi;
            for (uint32_t i = 0; i < d.count; ++i) {
                if (uniform) {
                    vals[i] = static_cast<data_set::e_int_t>(mult_hi * 64u);
                    continue;
                }
                uint32_t hx, hy;
                std::memcpy(&hx, &pos[i].x, 4);
                std::memcpy(&hy, &pos[i].y, 4);
                // Positions are domain-local: mix the grid offset in so the
                // pattern is world-unique, then a splitmix32 finalizer.
                uint32_t h = hx ^ (hy << 16) ^ (hy >> 16) ^ salt
                    ^ (static_cast<uint32_t>(d.offset.x) * 0x9E3779B9u)
                    ^ (static_cast<uint32_t>(d.offset.y) * 0x85EBCA6Bu);
                h ^= h >> 16; h *= 0x7FEB352Du;
                h ^= h >> 15; h *= 0x846CA68Bu;
                h ^= h >> 16;
                vals[i] = static_cast<data_set::e_int_t>(
                    ((h & 0x3FFu) + 1u) * mult);
            }
            CHECK_CUDA_ERROR(cudaMemcpy(d.ptr->molecules.e_int, vals.data(),
                sizeof(data_set::e_int_t) * d.count, cudaMemcpyHostToDevice));
            seeded += static_cast<int>(d.count);
        }
        return seeded;
    }

    bool SimulationController::debug_collision_counters(unsigned& committed, unsigned& dropped)
    {
        committed = 0;
        dropped = 0;
        if (m_reactions == nullptr) return false;
        const uint32_t* dev = m_reactions->event_counters_dev();
        if (dev == nullptr) return false;   // empty catalog: module dormant
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));
        uint32_t host[2] = { 0, 0 };
        CHECK_CUDA_ERROR(cudaMemcpy(host, dev, sizeof(host), cudaMemcpyDeviceToHost));
        committed = host[0];
        dropped = host[1];
        return true;
    }

    bool SimulationController::debug_query_tracked(int layer, uint16_t id, TrackedDebugQuery& out)
    {
        if (m_world == nullptr || world_simulation_manager == nullptr) return false;
        if (id == 0 || id >= physics_engine::tracking::TRACKED_POOL_CAPACITY) return false;
        physics_engine::tracking::TrackedTable& table = world_simulation_manager->tracked_table();
        CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));

        physics_engine::tracking::TrackedEntry entry{};
        CHECK_CUDA_ERROR(cudaMemcpy(&entry, table.entries(layer) + id,
            sizeof(entry), cudaMemcpyDeviceToHost));
        out.domain_idx = entry.domain_idx;
        out.slot = entry.slot;
        out.epoch = entry.epoch;
        out.anchor = table.last_prep_epoch(layer);
        out.mol_x = 0.0; out.mol_y = 0.0; out.mol_tracked_id = 0;

        // Dereference only a FRESH entry within the active set — the address
        // is meaningless otherwise (read-validity window, design §3).
        const igw::RawActiveView view = m_world->view();
        if (out.epoch != out.anchor || out.anchor == 0) return true;
        if (static_cast<int>(entry.domain_idx) >= view.count) return true;
        void** slots = (layer == 1) ? view.back_slots : view.front_slots;
        if (slots == nullptr) return true;

        std::vector<DumpDomainInfo> domains;
        collect_dump_domains(view, slots, domains);
        const DumpDomainInfo& d = domains[entry.domain_idx];
        if (d.ptr == nullptr || entry.slot >= d.count) return true;

        float2 p{};
        data_set::tracked_id_t tid = 0;
        CHECK_CUDA_ERROR(cudaMemcpy(&p, &d.ptr->molecules.position[entry.slot],
            sizeof(float2), cudaMemcpyDeviceToHost));
        CHECK_CUDA_ERROR(cudaMemcpy(&tid, &d.ptr->molecules.tracked_id[entry.slot],
            sizeof(tid), cudaMemcpyDeviceToHost));
        const double W = static_cast<double>(core::config::domains::WIDTH_F);
        const double H = static_cast<double>(core::config::domains::HEIGHT_F);
        out.mol_x = static_cast<double>(d.offset.x) * W + static_cast<double>(p.x);
        out.mol_y = static_cast<double>(d.offset.y) * H + static_cast<double>(p.y);
        out.mol_tracked_id = tid;
        return true;
    }
}
