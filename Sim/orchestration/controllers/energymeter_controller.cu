#include "orchestration/controllers/energymeter_controller.h"

#include "infinite_gpu_world.h"
#include "physics/measurement/energymeter_phase.cuh"
#include "core/configs/gpu_log_config_flags.h"
#include "gcore/log_macro.h"

namespace particle_craft::orchestration
{
	namespace {
		// Meter channel capacity: 32K entries = 1 MB device + 1 MB pinned.
		// One measured update pushes W_ENTRIES_PER_RECORD (14) entries per
		// layer — the half-capacity drain threshold amortizes the flush sync
		// over ~580 measured updates (zero drops by construction).
		constexpr size_t METER_CHANNEL_CAPACITY = 32 * 1024;
	}

	EnergymeterController::EnergymeterController(igw::InfiniteGpuWorld* world,
		cudaStream_t sim_stream, int layer_count,
		data_set::DomainWorkspaceAccessor workspace_front,
		data_set::DomainWorkspaceAccessor workspace_back,
		data_set::DomainAccessor accessor_front,
		data_set::DomainAccessor accessor_back,
		int active_capacity)
		: m_world(world)
		, m_sim_stream(sim_stream)
		, m_layer_count(layer_count)
		, m_active_capacity(active_capacity)
	{
		m_workspace[0] = workspace_front;
		m_workspace[1] = workspace_back;
		m_accessor[0] = accessor_front;
		m_accessor[1] = accessor_back;
	}

	EnergymeterController::~EnergymeterController()
	{
		disable();
		if (m_session) {
			// The final best-effort flush in the session dtor must not touch
			// a stream we do not control the lifetime of past this point.
			m_session->set_ordering_stream(nullptr);
			m_session.reset();
		}
	}

	void EnergymeterController::ensure_session()
	{
		if (m_session) return;
		core::log::GpuLogConfig config;
		config.capacity = METER_CHANNEL_CAPACITY;
		m_session = std::make_unique<core::log::GpuLogSession>(config);
		m_session->set_ordering_stream(m_sim_stream);
		m_session->set_sink(
			[this](const core::log::GpuLogEntry* entries, uint32_t count,
			       uint32_t dropped, bool overflow) {
				drain_sink(entries, count, dropped, overflow);
			});
	}

	void EnergymeterController::flush_channel()
	{
		if (m_session) m_session->flush();
		m_entries_pending = 0;
	}

	void EnergymeterController::disable()
	{
		if (m_enabled) flush_channel();
		if (m_file.is_open()) m_file.close();
		m_enabled = false;
		m_last_mask = 0;
		m_tick.stride = 0;
		m_tick.layers_mask = 0;
		m_record_layer = -1;
		m_record_next_part = 0;
	}

	int EnergymeterController::apply(int stride, int layers, const std::string& path)
	{
#if PC_GPU_LOG_ENABLED
		if (stride <= 0) {
			disable();
			// Close the v2 flow gate: event-site kernels (thermostat rescale)
			// stop booking; the domain flow slots are left as-is (the session
			// is over, the file is closed).
			for (int L = 0; L < m_layer_count && L < 2; ++L) {
				phys_meter::EnergymeterPhase::execute_reset_all(
					m_workspace[L], m_accessor[L], m_active_capacity,
					/*flow_on=*/false, m_sim_stream);
			}
			LOG_MESSAGE("Energymeter: disabled");
			return 1;
		}
		// Re-enable = a fresh run: flush + close the previous file first,
		// then reset the flow counters and start the new file.
		disable();
		ensure_session();

		m_file.open(path, std::ios::binary | std::ios::trunc);
		if (!m_file.is_open()) {
			LOG_ERROR("Energymeter: cannot open output file '" + path + "'");
			return 0;
		}
		m_path = path;
		// The file contract (design §9.2): fixed header strings, one W line
		// per layer per measured update, ALL values decimal integers.
		// Schema 2 (Ф′ 2026-07-22): += u_fade_shortfall — the cumulative Д10
		// unpaid-freeze-debit injection (bond worlds; exact integer quanta).
		m_file << "# energymeter schema=2; e_quantum=2^-24; buf_quantum=2^-7;"
		          " float_fields=bit_cast_u32\n";
		m_file << "# W; update; layer; sys_flags; stride; layers; beta; G; gx; gy;"
		          " n_molecules; n_domains; zone_x0; zone_y0; zone_x1; zone_y1;"
		          " e_kin_trans; e_kin_rot; e_buf; e_chem; u_ext; u_lj; u_grav;"
		          " u_coulomb; n_events; saturations;"
		          " w_thermostat; w_forcehand; w_mech; de_tunnel;"
		          " u_fade_shortfall\n";

		// Hygiene + session start: clean meter-section bytes across the full
		// slot capacity of every layer, open the v2 flow gate (flow_on = 1)
		// and zero the DOMAIN flow slots of resident domains — the session
		// starts from a clean cumulative ledger.
		for (int L = 0; L < m_layer_count && L < 2; ++L) {
			phys_meter::EnergymeterPhase::execute_reset_all(
				m_workspace[L], m_accessor[L], m_active_capacity,
				/*flow_on=*/true, m_sim_stream);
		}

		// Event-point POD update (the WSM reads a per-update copy).
		const core::log::GpuLogBufferDesc desc = m_session->get_descriptor(0);
		m_tick.channel_entries  = desc.dev_entries;
		m_tick.channel_tail     = desc.dev_tail;
		m_tick.channel_dropped  = desc.dev_dropped;
		m_tick.channel_capacity = desc.capacity;
		m_tick.stride = stride;
		m_api_layers = layers;
		m_tick.layers_mask = (layers == 0) ? 0x1 : (layers == 1) ? 0x2 : 0x3;
		refresh_runtime();

		m_update_counter = 0;
		m_entries_pending = 0;
		m_last_mask = 0;
		m_enabled = true;
		LOG_MESSAGE("Energymeter: enabled (stride={}, layers={}, path='{}')",
			stride, layers, path);
		return 1;
#else
		if (stride > 0) {
			LOG_ERROR("Energymeter: rejected — this build has PC_GPU_LOG_ENABLED=0 "
			          "(the meter channel rides the gpu_log rails)");
			return 0;
		}
		disable();
		return 1;
#endif
	}

	int EnergymeterController::consume_update_mask()
	{
		if (!m_enabled || m_tick.stride <= 0) {
			m_last_mask = 0;
			return 0;
		}
		const bool measure =
			(m_update_counter % static_cast<uint64_t>(m_tick.stride)) == 0;
		++m_update_counter;
		int mask = measure ? m_tick.layers_mask : 0;
		if (m_layer_count < 2) mask &= 0x1;
		m_last_mask = mask;
		return mask;
	}

	void EnergymeterController::after_update()
	{
		if (m_last_mask == 0 || !m_session) return;
		const uint32_t layers = ((m_last_mask & 0x1) ? 1u : 0u)
		                      + ((m_last_mask & 0x2) ? 1u : 0u);
		m_entries_pending +=
			static_cast<uint32_t>(phys_meter::W_ENTRIES_PER_RECORD) * layers;
		// Drain before the NEXT record could cross half capacity — amortized
		// syncs, zero drops by construction (drop-new would lose records).
		const uint32_t next = static_cast<uint32_t>(
			phys_meter::W_ENTRIES_PER_RECORD) * 2u;
		if (m_tick.channel_capacity > 0 &&
			m_entries_pending + next >= m_tick.channel_capacity / 2u) {
			flush_channel();
		}
	}

	void EnergymeterController::refresh_runtime()
	{
		if (m_world == nullptr) return;
		const igw::GridRect rect = m_world->constant_active_bounds(0);
		if (rect.is_empty()) {
			// Degenerate marker (x1 < x0): no const-active zone this tick.
			m_tick.zone_x0 = 0; m_tick.zone_y0 = 0;
			m_tick.zone_x1 = -1; m_tick.zone_y1 = -1;
		} else {
			m_tick.zone_x0 = rect.x_min(); m_tick.zone_y0 = rect.y_min();
			m_tick.zone_x1 = rect.x_max(); m_tick.zone_y1 = rect.y_max();
		}
	}

	void EnergymeterController::drain_sink(const core::log::GpuLogEntry* entries,
		uint32_t count, uint32_t dropped, bool overflow)
	{
		if (!m_file.is_open()) return;
		for (uint32_t i = 0; i < count; ++i) {
			const core::log::GpuLogEntry& e = entries[i];
			if (!phys_meter::w_code_valid(e.code)) {
				m_file << "# UNEXPECTED ENTRY: code=" << e.code << "\n";
				continue;
			}
			const int layer = phys_meter::w_code_layer(e.code);
			const int part = phys_meter::w_code_part(e.code);
			if (part == 0) {
				m_record_tick = e.tick;
				m_record_layer = layer;
				m_record_next_part = 0;
			}
			if (layer != m_record_layer || part != m_record_next_part ||
				part >= phys_meter::W_ENTRIES_PER_RECORD) {
				m_file << "# DECODE ERROR: out-of-order part (code=" << e.code
				       << ", tick=" << e.tick << ")\n";
				m_record_layer = -1;
				m_record_next_part = 0;
				continue;
			}
			const int v0 = part * phys_meter::W_VALUES_PER_ENTRY;
			m_record_values[v0] = static_cast<long long>(
				static_cast<uint64_t>(e.a) | (static_cast<uint64_t>(e.b) << 32));
			if (v0 + 1 < phys_meter::W_VALUE_COUNT) {
				m_record_values[v0 + 1] = static_cast<long long>(
					static_cast<uint64_t>(e.c) | (static_cast<uint64_t>(e.d) << 32));
			}
			++m_record_next_part;
			if (m_record_next_part == phys_meter::W_ENTRIES_PER_RECORD) {
				m_file << "W; " << m_record_tick << "; " << m_record_layer;
				for (int v = 0; v < phys_meter::W_VALUE_COUNT; ++v) {
					m_file << "; " << m_record_values[v];
				}
				m_file << "\n";
				m_record_layer = -1;
				m_record_next_part = 0;
			}
		}
		if (dropped > 0 || overflow) {
			// Must never happen (host-scheduled drains) — loud, not silent.
			m_file << "# CHANNEL OVERFLOW: dropped=" << dropped << "\n";
			LOG_ERROR("Energymeter: channel overflow, dropped={} entries", dropped);
		}
		m_file.flush();
	}
}
