#pragma once

#include <cstdint>

namespace igw
{
	// ============================================================================
	// RebuildProtocol — the sans-IO deferred-rebuild state machine (Ход 3)
	// ============================================================================
	//
	// Pure host class: no CUDA, no threads, no storage — only the DECISIONS and
	// their ORDER. Everything that needs live data comes in as inputs; everything
	// with side effects goes out as commands. The facade (InfiniteGpuWorld) pumps
	// it; the unit test (SimTests.exe rebuildproto) enumerates event interleavings
	// over a mock executor.
	//
	// COMMAND-PUMP CONTRACT (the execution order IS the contract, not a
	// convention): one owner iteration is
	//
	//     begin(prefetch_done, const_pending);
	//     while ((cmd = next()) != Command::Done) { execute cmd; feed result }
	//
	// next() returns exactly one command at a time; the two commands with results
	// (ComputeDeltas, ApplySwap) BLOCK the pump until the result is fed back
	// (on_deltas / on_swap_result). The protocol emits commands in the only legal
	// order:
	//   phase B (finished flight): JoinLoad -> [ApplySwap -> NotifySwapApplied]
	//   phase C (new rebuild):     ComputeDeltas -> fast path: ApplySwap ->
	//                              [StartStorageUpdate] -> NotifySwapApplied
	//                              deferred path: StartStorageUpdate (swap waits)
	//                              forced path (nothing to load): ApplySwap ->
	//                              NotifySwapApplied
	// NotifySwapApplied always comes AFTER StartStorageUpdate of the same
	// iteration (eviction requests are collected inside the storage update; the
	// notify launches the collected batch's save) and only after an APPLIED swap.
	// A single iteration may chain phase B and phase C (a finished flight and a
	// pending target are both served — no one-iteration lag on transitions).
	//
	// TARGETS AND TICKETS: on_target() registers the latest pending target
	// (latest-wins: an unstarted older target is silently superseded) and returns
	// a monotonically increasing ticket. A ticket is CONSUMED when ComputeDeltas
	// runs for it, and terminates in exactly one of:
	//   - applied            (its swap was applied; reported via applied_ticket())
	//   - superseded         (a newer target arrived before its rebuild started)
	//   - consumed, no-op    (its deltas had no changes)
	//   - consumed, rejected (its swap was rejected — capacity overflow; the
	//                         calculators HAVE advanced, the deltas are dropped,
	//                         degraded mode; the protocol NEVER retries it)
	// A constant-active-only rebuild (const_pending with no new target) reuses
	// the last issued ticket.
	//
	// const_pending IS AN EXPLICIT INPUT (begin/pending): staged constant-active
	// changes must start a rebuild even with no camera target, and the owner's
	// paused-wait gate (pending()) must see them — both are protocol-visible and
	// unit-tested, not facade lore.
	class RebuildProtocol
	{
	public:
		enum class Command : uint8_t {
			Done,               // iteration finished
			JoinLoad,           // join the finished flight's load thread
			ApplySwap,          // apply the flight deltas; feed on_swap_result()
			NotifySwapApplied,  // storage.on_swap_applied(guard event)
			ComputeDeltas,      // advance calculators + const merge + residency
			                    // check; feed on_deltas()
			StartStorageUpdate, // storage.update_storage(storage deltas)
		};

		struct DeltasReport {
			bool has_changes = false;     // active deltas or merged const changes
			bool all_resident = false;    // every added domain has a resident slot
			bool storage_changed = false; // storage deltas non-empty
		};

		// --- events (any time on the owning thread, outside a pump) -----------

		// Latest-wins pending target. Returns its ticket (monotone, never 0).
		uint64_t on_target()
		{
			m_pending_ticket = ++m_ticket_seq;
			m_target_dirty = true;
			return m_pending_ticket;
		}

		// --- queries -----------------------------------------------------------

		bool in_flight() const { return m_flight_loading; }
		// The owner's keep-polling gate: unconsumed target OR staged const input.
		bool pending(bool const_pending) const { return m_target_dirty || const_pending; }
		// Ticket applied by the LAST completed iteration (0 = none).
		uint64_t applied_ticket() const { return m_applied_ticket; }

		// --- the pump ------------------------------------------------------------

		void begin(bool prefetch_done, bool const_pending)
		{
			m_applied_ticket = 0;
			m_const_pending = const_pending;
			m_swap_applied = false;
			if (m_flight_loading) {
				m_step = prefetch_done ? Step::B_Join : Step::Finished;
			} else {
				m_step = Step::C_Gate;
			}
		}

		Command next()
		{
			switch (m_step) {
			case Step::B_Join:
				// Phase B: the flight's load finished — join, then either resolve
				// the deferred swap or fall through to phase C.
				m_step = m_swap_pending ? Step::B_AwaitSwap : Step::C_Gate;
				if (!m_swap_pending) m_flight_loading = false;
				return Command::JoinLoad;

			case Step::B_AwaitSwap:
				m_awaiting = Await::SwapB;
				m_step = Step::Awaiting;
				return Command::ApplySwap;

			case Step::B_Notify:
				m_step = Step::C_Gate;
				return Command::NotifySwapApplied;

			case Step::C_Gate:
				if (m_target_dirty || m_const_pending) {
					// Consume the target: its ticket is now committed to this
					// rebuild (const-only rebuilds reuse the last ticket).
					m_target_dirty = false;
					m_flight_ticket = m_pending_ticket;
					m_awaiting = Await::Deltas;
					m_step = Step::Awaiting;
					return Command::ComputeDeltas;
				}
				m_step = Step::Finished;
				return Command::Done;

			case Step::C_Swap:
				m_awaiting = Await::SwapC;
				m_step = Step::Awaiting;
				return Command::ApplySwap;

			case Step::C_Storage:
				m_flight_loading = true;
				// Fast path with an applied swap notifies AFTER the storage
				// update (the update collects the eviction batch the notify
				// launches); a rejected swap or the deferred path ends here.
				m_step = (m_swap_applied && !m_swap_pending) ? Step::C_Notify : Step::Finished;
				return Command::StartStorageUpdate;

			case Step::C_Notify:
				m_step = Step::Finished;
				return Command::NotifySwapApplied;

			case Step::Awaiting:   // result not fed yet — misuse-tolerant no-op
			case Step::Finished:
			default:
				return Command::Done;
			}
		}

		// Result of Command::ComputeDeltas.
		void on_deltas(const DeltasReport& report)
		{
			if (m_awaiting != Await::Deltas) return;   // misuse guard (no-throw)
			m_awaiting = Await::None;

			if (!report.has_changes) {
				// Ticket consumed with no changes — nothing to do, no retry.
				m_step = Step::Finished;
				return;
			}
			m_storage_changed = report.storage_changed;
			if (report.all_resident) {
				// FAST PATH: swap now; the storage update (if any) follows it.
				m_swap_pending = false;
				m_step = Step::C_Swap;
			}
			else if (report.storage_changed) {
				// DEFERRED: the swap waits for the load the storage update starts.
				m_swap_pending = true;
				m_step = Step::C_Storage;
			}
			else {
				// FORCED: nothing will ever complete a deferred swap — apply now
				// (resolve may miss only on inconsistent state, as today).
				m_swap_pending = false;
				m_step = Step::C_Swap;
			}
		}

		// Result of Command::ApplySwap. applied == false is the capacity-reject
		// branch: the ticket is CONSUMED-WITHOUT-APPLIED (calculators advanced,
		// deltas dropped, degraded mode) — never notified, never retried.
		void on_swap_result(bool applied)
		{
			if (m_awaiting == Await::SwapB) {
				m_awaiting = Await::None;
				m_swap_pending = false;
				m_flight_loading = false;
				m_swap_applied = applied;
				if (applied) {
					m_applied_ticket = m_flight_ticket;
					m_step = Step::B_Notify;
				} else {
					m_step = Step::C_Gate;
				}
				return;
			}
			if (m_awaiting == Await::SwapC) {
				m_awaiting = Await::None;
				m_swap_applied = applied;
				if (applied) m_applied_ticket = m_flight_ticket;
				if (m_storage_changed) {
					m_step = Step::C_Storage;
				} else {
					m_step = applied ? Step::C_Notify : Step::Finished;
				}
				return;
			}
			// misuse guard (no-throw)
		}

	private:
		enum class Step : uint8_t {
			Finished, Awaiting,
			B_Join, B_AwaitSwap, B_Notify,
			C_Gate, C_Swap, C_Storage, C_Notify,
		};
		enum class Await : uint8_t { None, Deltas, SwapB, SwapC };

		// Target bookkeeping
		uint64_t m_ticket_seq = 0;
		uint64_t m_pending_ticket = 0;
		uint64_t m_flight_ticket = 0;
		uint64_t m_applied_ticket = 0;
		bool m_target_dirty = false;

		// Flight state
		bool m_flight_loading = false;
		bool m_swap_pending = false;

		// Per-iteration scratch
		Step  m_step = Step::Finished;
		Await m_awaiting = Await::None;
		bool  m_const_pending = false;
		bool  m_storage_changed = false;
		bool  m_swap_applied = false;
	};
}
