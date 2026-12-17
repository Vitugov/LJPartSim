#pragma once

#include <atomic>
#include <chrono>
#include <deque>
#include <limits>
#include "gcore/log_macro.h"
#include "core/configs/simulation_core_config.h"   // core::config::base::NARROW_PHASE_ITERATIONS


namespace particle_craft::orchestration
{
	// ========================================================================
	// TempoController — the simulation tempo (D5): schedule math for the speed
	// LIMIT + the measured-rate readout. Owned by SimulationController.
	//
	// Pure schedule/bookkeeping — it never sleeps: the Running loop asks
	// time_until_next_tick() and does its own bounded inbox wait (commands stay
	// responsive under any cap). make_step / refresh never consult the schedule
	// (the limit paces only the self-driven loop).
	//
	// Threading: everything except ticksPerSecond() runs on the OWNER thread
	// (set_speed_limit is routed through the inbox register); the readout is a
	// pair of atomics readable from any thread.
	// ========================================================================
	class TempoController {
	public:
		using clock = std::chrono::steady_clock;

		// Unit contract (locked): INTEGRATION timesteps per second — same unit as
		// the readout. One update (tick) = NARROW_PHASE_ITERATIONS integrations, so
		// the schedule paces whole updates and the effective cap is quantized to
		// them. Default INT_MAX -> interval ~0 -> free-run, no special case.
		// Owner thread (inbox-routed). value <= 0 is ignored (freezing is Pause's job).
		void set_speed_limit(int integrations_per_second) {
			if (integrations_per_second <= 0) {
				LOG_WARNING("TempoController: speed limit <= 0 ignored (use Pause to freeze)");
				return;
			}
			m_interval = std::chrono::duration<double>(
				static_cast<double>(core::config::base::NARROW_PHASE_ITERATIONS) / integrations_per_second);
			// A stale far-future deadline (from an old slower cap) must not delay
			// the next tick beyond the NEW interval.
			const clock::time_point cap = clock::now() + std::chrono::duration_cast<clock::duration>(m_interval);
			if (m_next_deadline > cap) m_next_deadline = cap;
		}

		// Owner thread: how long until the schedule allows the next tick (zero =
		// due now / unlimited).
		clock::duration time_until_next_tick() const {
			const clock::time_point now = clock::now();
			return (m_next_deadline > now) ? (m_next_deadline - now) : clock::duration::zero();
		}

		// Owner thread, after every completed sim tick (Running AND make_step):
		// advance the schedule + the rate window.
		void tick_done() {
			const clock::time_point now = clock::now();

			// FIXED deadline grid: next += interval, so a late wake (Windows timer
			// quantum, ~1-1.6 ms per cv wait) shortens the NEXT wait instead of
			// shifting the grid — the average rate equals the cap EXACTLY while the
			// overshoot stays under one interval. (The previous max(now,next)+interval
			// scheme leaked the wake latency into every period: a 1000 integrations/s
			// cap measured ~860.) Anti-windup below caps the catch-up debt at ONE
			// interval, so a stall (pause / save barrier / deferred load) resumes
			// with at most one early tick — no burst storms.
			const clock::duration interval = std::chrono::duration_cast<clock::duration>(m_interval);
			m_next_deadline += interval;
			const clock::time_point debt_floor = now - interval;
			if (m_next_deadline < debt_floor) m_next_deadline = debt_floor;

			// Sliding 1-second rate window -> atomic readout.
			m_window.push_back(now);
			const clock::time_point cutoff = now - std::chrono::seconds(1);
			while (!m_window.empty() && m_window.front() < cutoff) m_window.pop_front();
			m_rate.store(static_cast<int>(m_window.size()), std::memory_order_relaxed);
			m_last_tick_ns.store(now.time_since_epoch().count(), std::memory_order_relaxed);
		}

		// Any thread: measured INTEGRATIONS over the last second (= updates in the
		// window x NARROW_PHASE_ITERATIONS — quantized to whole updates; decays
		// to 0 within ~1 s of the last tick — the owner cannot prune while idle).
		int integrations_per_second() const {
			const long long last_ns = m_last_tick_ns.load(std::memory_order_relaxed);
			if (last_ns == 0) return 0;
			const auto since = clock::now() - clock::time_point(clock::duration(last_ns));
			if (since > std::chrono::seconds(1)) return 0;
			return m_rate.load(std::memory_order_relaxed) * core::config::base::NARROW_PHASE_ITERATIONS;
		}

	private:
		// Owner-thread state. Default interval = NPI/INT_MAX (~5 ns) = free-run.
		std::chrono::duration<double> m_interval{
			static_cast<double>(core::config::base::NARROW_PHASE_ITERATIONS) / std::numeric_limits<int>::max() };
		clock::time_point             m_next_deadline{};   // epoch -> due immediately
		std::deque<clock::time_point> m_window;

		// Cross-thread readout.
		std::atomic<int>       m_rate{ 0 };
		std::atomic<long long> m_last_tick_ns{ 0 };
	};
}
