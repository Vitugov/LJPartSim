#pragma once

#include <cuda_runtime.h>
#include <fstream>
#include <memory>
#include <string>
#include "physics/measurement/energymeter_state.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/domain_accessor.cuh"
#include "core/log/gpu_log_session.h"

namespace igw { class InfiniteGpuWorld; }

namespace particle_craft::orchestration
{
	namespace phys_meter = physics_engine::measurement;

	// ========================================================================
	// EnergymeterController — owner-side home of the energymeter (design
	// docs/energy_meter_design.md, plan docs/energy_meter_plan.md): the meter
	// CHANNEL (a second GpuLogSession with a file sink — design decision 18),
	// the output file, the stride counter and the layers mask. The per-domain
	// accumulators are NOT here — they live in the always-present
	// DomainWorkspace.measurement section (plan C0 п.2, no standalone buffers).
	//
	// Threading: everything runs on the OWNER thread — apply() from the inbox
	// dispatch, consume_update_mask()/after_update() from the drive tick,
	// refresh_runtime() at the drain end. Dormant (stride 0) = the activity
	// bits stay false = zero launches, bit-exact with plain.
	// ========================================================================
	class EnergymeterController {
	public:
		EnergymeterController(igw::InfiniteGpuWorld* world,
		                      cudaStream_t sim_stream,
		                      int layer_count,
		                      data_set::DomainWorkspaceAccessor workspace_front,
		                      data_set::DomainWorkspaceAccessor workspace_back,
		                      data_set::DomainAccessor accessor_front,
		                      data_set::DomainAccessor accessor_back,
		                      int active_capacity);
		~EnergymeterController();

		EnergymeterController(const EnergymeterController&) = delete;
		EnergymeterController& operator=(const EnergymeterController&) = delete;

		// Stable pointer for the WSM wiring (event-updated POD).
		const phys_meter::EnergymeterTickInput* runtime() const { return &m_tick; }

		// --- owner thread: the inbox command (SimAPI_SetEnergyMeter) ---
		// stride 0 = disable (final flush + close the file; layers/path
		// ignored). stride > 0 = (re)enable: reset the flow counters, open
		// `path` fresh (existing file overwritten), write the schema header.
		// layers: 0 = front only, 1 = back only, 2 = both (validated at the
		// API surface against the world's layer count). Returns 1 = ok,
		// 0 = reject (file open failure / channel unavailable).
		int apply(int stride, int layers, const std::string& path);

		// --- owner thread: the drive tick boundary ---
		// Advance the stride counter ONCE per real update and return this
		// update's layer bitmask (0 = no measurement). Paused refreshes never
		// call this — a pause consumes no stride ticks.
		int consume_update_mask();
		// After finish_update: account the pushed records and drain the
		// channel when the buffer nears capacity (amortized — no per-tick
		// sync; zero drops by construction).
		void after_update();

		// Event-point context refresh (drain end, refresh_activity): the
		// const-active bounding rect ridden by every W record.
		void refresh_runtime();
		// F6 gravity register mirror (main drain, next to set_gravity).
		void set_gravity(float gx, float gy) { m_tick.gx = gx; m_tick.gy = gy; }

	private:
		void ensure_session();
		void flush_channel();
		void disable();
		// The channel drain sink: reassemble W records from the entries and
		// write text lines (all-integer contract, byte-identical across runs).
		void drain_sink(const core::log::GpuLogEntry* entries, uint32_t count,
		                uint32_t dropped, bool overflow);

		igw::InfiniteGpuWorld* m_world;   // non-owning (initializer owns both)
		cudaStream_t m_sim_stream;
		int  m_layer_count;
		int  m_active_capacity;
		data_set::DomainWorkspaceAccessor m_workspace[2];
		// v2 flows: the reset kernel zeroes the DOMAIN flow slots and stamps
		// the workspace flow gate over the full capacity (owner 2026-07-16).
		data_set::DomainAccessor m_accessor[2];

		phys_meter::EnergymeterTickInput m_tick{};
		std::unique_ptr<core::log::GpuLogSession> m_session;   // lazy (first enable)
		std::ofstream m_file;
		std::string   m_path;

		bool     m_enabled = false;
		int      m_api_layers = 0;         // raw API selector (context column)
		uint64_t m_update_counter = 0;     // advances once per real update
		int      m_last_mask = 0;          // mask returned by the last consume
		uint32_t m_entries_pending = 0;    // host estimate of buffered entries

		// W-record reassembly state (drain_sink).
		long long m_record_values[phys_meter::W_VALUE_COUNT] = {};
		uint32_t  m_record_tick = 0;
		int       m_record_layer = -1;
		int       m_record_next_part = 0;
	};
}
