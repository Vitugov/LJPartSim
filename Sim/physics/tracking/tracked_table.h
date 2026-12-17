#pragma once

#include "physics/tracking/tracked_table.cuh"
#include "gcore/d_array.h"
#include <cstdint>
#include <vector>


namespace particle_craft::physics_engine::tracking
{
	// ========================================================================
	// TrackedTable — the host side of the tracking module.
	//
	// Owns (feature-blindness boundary, design §3 — owner-set):
	//  - the two per-layer device entry arrays (front/back),
	//  - the prep-epoch counter + per-layer "last prep" anchors,
	//  - the host id pool (LIFO free stack + high-water mark).
	// Knows NOTHING about bodies. WHEN an id returns to the pool (observed
	// death → immediately; tombstone → only after orphan scrubbing) is
	// mech-registry policy and lives in mech.
	//
	// Epoch discipline: the counter increments on EVERY PreparationPhase
	// launch (per prep, not per update — a per-update stamp cannot detect a
	// twin eaten between prep #1 and prep #1b). Host-side, inside the fixed
	// command schedule → determinism-neutral. u32 wrap after ~2³² preps
	// (hundreds of days of continuous simulation) is accepted by design —
	// no wrap logic.
	// ========================================================================
	class TrackedTable {
	public:
		// d_array zero-fills on allocate → every entry starts at epoch 0 =
		// "never stamped" (stale against any anchor: the first prep is 1).
		TrackedTable()
			: m_front(TRACKED_POOL_CAPACITY)
			, m_back(TRACKED_POOL_CAPACITY) {}

		// Device entry array of a layer (0 = front, 1 = back).
		TrackedEntry* entries(const int layer) {
			return layer == 0 ? m_front.data() : m_back.data();
		}
		const TrackedEntry* entries(const int layer) const {
			return layer == 0 ? m_front.data() : m_back.data();
		}

		// Called ONCE per PreparationPhase launch, BEFORE the launch; returns
		// the epoch that launch's scatter stamps into the entries.
		uint32_t begin_prep(const int layer) {
			++m_epoch;
			m_last_prep_epoch[layer] = m_epoch;
			return m_epoch;
		}

		// Freshness anchor: an entry of layer L is fresh ⇔ its epoch equals
		// last_prep_epoch(L). Passed as a plain kernel parameter to consumers.
		uint32_t last_prep_epoch(const int layer) const { return m_last_prep_epoch[layer]; }

		// ---- id pool (host-only; id 0 reserved as "not tracked") ----
		// Allocation lives inside the fixed command schedule (inbox commands),
		// LIFO is reproducible → determinism is free (design §3).

		// Pop a free id (or advance the high-water mark). 0 = pool exhausted —
		// the caller must reject loudly.
		data_set::tracked_id_t allocate() {
			if (!m_free.empty()) {
				const data_set::tracked_id_t id = m_free.back();
				m_free.pop_back();
				return id;
			}
			if (m_high_water + 1 >= TRACKED_POOL_CAPACITY) return 0;
			return static_cast<data_set::tracked_id_t>(++m_high_water);
		}

		// Push an id back. The CALLER guarantees the id is provably owned by
		// nobody — including disk content (mech gates: observed death → free
		// now; tombstone → only after the orphan scrub on page-in).
		void free(const data_set::tracked_id_t id) {
			if (id != 0) m_free.push_back(id);
		}

		// Load-path pool rebuild: mark `used` ids as taken; every other id in
		// [1, max(used)] returns to the free stack (pushed descending →
		// popped ascending). Deterministic — runs once inside the fixed load
		// schedule.
		void reset_reservations(const std::vector<data_set::tracked_id_t>& used) {
			m_free.clear();
			uint32_t hw = 0;
			for (const data_set::tracked_id_t id : used) {
				if (id > hw) hw = id;
			}
			m_high_water = hw;
			std::vector<bool> taken(static_cast<size_t>(hw) + 1, false);
			for (const data_set::tracked_id_t id : used) {
				if (id != 0) taken[id] = true;
			}
			for (uint32_t id = hw; id >= 1; --id) {
				if (!taken[id]) m_free.push_back(static_cast<data_set::tracked_id_t>(id));
			}
		}

	private:
		gcore::d_array<TrackedEntry> m_front;
		gcore::d_array<TrackedEntry> m_back;
		uint32_t m_epoch = 0;
		uint32_t m_last_prep_epoch[2] = { 0, 0 };
		std::vector<data_set::tracked_id_t> m_free;
		uint32_t m_high_water = 0;   // highest id ever issued (0 = none yet)
	};
}
