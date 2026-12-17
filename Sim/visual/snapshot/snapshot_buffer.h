#pragma once

#include <atomic>
#include "visual/snapshot/snapshot.h"
#include "gcore/d_array.h"
#include "gcore/h_array.h"


// ============================================================================
//  SnapshotBuffer — triple-buffered Snapshot channel (lock-free SPSC, latest-wins).
//
//  Owns the device arrays (via d_array), the pinned host meta, and the two
//  per-slot CUDA events (ready/free). Producer (owner thread) fills
//  producer_slot() and publish()es; consumer (render thread) acquire_latest()s.
//
//  Two correctness layers (see docs/decouple_sim_render_decisions.md):
//   - CPU triple-buffer indices: the producer-write slot and the consumer-read
//     slot are always distinct, so the producer never overwrites the slot the
//     consumer currently holds.
//   - GPU events per slot: ready_event (gather done -> fill may read) and
//     free_event (fill done -> producer may re-gather). The record/wait calls
//     live in the publisher (owner) and the render consumer, which own the
//     streams; this class only owns the event objects.
// ============================================================================

namespace particle_craft::visual
{
	class SnapshotBuffer {
	public:
		static constexpr int BUFFER_SLOTS = 3;

		// viewed_capacity = max viewed rectangle area (W_max * H_max), per-slot per-layer
		// array size. layer_count = 1..MAX_LAYERS (runtime topology). bond_capacity =
		// bond segments per slot per layer (0 = no bond snapshot — bond-free worlds
		// and renderers without a bond buffer allocate nothing).
		SnapshotBuffer(int viewed_capacity, int layer_count, int bond_capacity);
		~SnapshotBuffer();

		SnapshotBuffer(const SnapshotBuffer&) = delete;
		SnapshotBuffer& operator=(const SnapshotBuffer&) = delete;

		// --- Producer (owner thread) ---
		Snapshot& producer_slot();          // the slot to fill (producer-owned)
		void      publish();               // make producer_slot the latest; advance to a free slot

		// --- Consumer (render thread) ---
		const Snapshot& acquire_latest();   // latest published slot (reserved until next acquire)

		// --- Count contract (host API) ---
		int latest_count() const;           // last published instance count (sum of layer totals)
		int latest_layer_count(int layer) const;   // the same, one layer (layer display modes)
		int latest_bond_count(int layer) const;    // landed bond segment total of one layer

		// DEBUG (owner thread = the producer): the slot published LAST (nullptr
		// before the first publish). Its GPU data is final once the stream that
		// produced it is synchronized — the bond-segment dump reads it.
		const Snapshot* last_published() const {
			return (m_last_published_idx >= 0) ? &m_slots[m_last_published_idx] : nullptr;
		}

		int bond_capacity() const { return m_bond_capacity; }

		int viewed_capacity() const { return m_viewed_capacity; }
		int layer_count()     const { return m_layer_count; }

	private:
		// RAII device-array owners for one slot's one layer.
		struct LayerArrays {
			gcore::d_array<int>                  count;     // [viewed_capacity]
			gcore::d_array<int>                  prefix;    // [viewed_capacity]
			gcore::d_array<int>                  total;     // [1]
			gcore::d_array<DomainVisualSnapshot> domains;   // [viewed_capacity]
		};

		// RAII device-array owners for one slot's one layer of bond segments.
		struct BondArrays {
			gcore::d_array<int>               count;      // [viewed_capacity]
			gcore::d_array<int>               prefix;     // [viewed_capacity]
			gcore::d_array<int>               total;      // [1]
			gcore::d_array<int>               multi;      // [viewed_capacity] the multiplicity vote
			gcore::d_array<BondVisualSegment> segments;   // [bond_capacity]
		};

		int m_viewed_capacity;
		int m_layer_count;
		int m_bond_capacity;
		bool m_bond_overflow_reported = false;   // producer-owned (publish)

		// Pinned host slots (POD views, RAII); meta lives here so total[] is a valid
		// async-D2H destination. The layer[] pointers reference the d_arrays below.
		// Declared before m_arrays but freed AFTER them (reverse member order) — the
		// dtor body has already drained the device by then.
		gcore::h_array<Snapshot> m_slots;
		LayerArrays m_arrays[BUFFER_SLOTS][MAX_LAYERS];
		BondArrays  m_bond_arrays[BUFFER_SLOTS][MAX_LAYERS];

		// Lock-free triple buffer: producer owns m_write_idx, consumer owns m_read_idx,
		// m_shared holds the published slot index (low bits) + a dirty flag. The three
		// indices stay distinct -> the producer never writes the consumer's current slot.
		int                   m_write_idx;
		int                   m_read_idx;
		int                   m_last_published_idx;   // producer-owned; count contract (see publish)
		std::atomic<unsigned> m_shared;
		std::atomic<int>      m_published_count[MAX_LAYERS];   // per layer (landed totals)
		std::atomic<int>      m_published_bond_count[MAX_LAYERS];   // per layer (landed bond totals)

		static constexpr unsigned INDEX_MASK = 0x3u;
		static constexpr unsigned DIRTY_BIT  = 0x4u;
	};
}
