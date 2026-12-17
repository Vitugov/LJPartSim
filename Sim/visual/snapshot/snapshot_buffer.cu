#include "visual/snapshot/snapshot_buffer.h"
#include "gcore/cuda_utils.h"
#include "gcore/cuda_error_check.h"
#include <cstring>
#include <string>
#include "gcore/log_macro.h"


namespace particle_craft::visual
{
	namespace cuda_utils = ::gcore::cuda_utils;

	SnapshotBuffer::SnapshotBuffer(int viewed_capacity, int layer_count, int bond_capacity)
		: m_viewed_capacity(viewed_capacity)
		, m_layer_count(layer_count)
		, m_bond_capacity(bond_capacity > 0 ? bond_capacity : 0)
		, m_write_idx(0)
		, m_read_idx(1)
		, m_last_published_idx(-1)
		, m_shared(2u)            // slot 2 is the initial published spare (not dirty)
	{
		for (int l = 0; l < MAX_LAYERS; ++l) {
			m_published_count[l].store(0, std::memory_order_relaxed);
			m_published_bond_count[l].store(0, std::memory_order_relaxed);
		}
		// Pinned host slots so meta (incl. total) is a valid async-D2H destination
		// (h_array allocates pinned and zero-fills).
		m_slots.allocate(BUFFER_SLOTS);

		for (int s = 0; s < BUFFER_SLOTS; ++s) {
			Snapshot& snap = m_slots[s];
			snap.meta.layer_count = layer_count;

			for (int l = 0; l < layer_count; ++l) {
				LayerArrays& a = m_arrays[s][l];
				a.count.allocate(viewed_capacity);
				a.prefix.allocate(viewed_capacity);
				a.total.allocate(1);
				a.domains.allocate(viewed_capacity);

				snap.layer[l].count   = a.count.data();
				snap.layer[l].prefix  = a.prefix.data();
				snap.layer[l].total   = a.total.data();
				snap.layer[l].domains = a.domains.data();

				// Bond segments (bond render plan §3.1) — only when a bond buffer
				// exists in a bond world; otherwise the pointers stay null.
				if (m_bond_capacity > 0) {
					BondArrays& b = m_bond_arrays[s][l];
					b.count.allocate(viewed_capacity);
					b.prefix.allocate(viewed_capacity);
					b.total.allocate(1);
					b.multi.allocate(viewed_capacity);
					b.segments.allocate(m_bond_capacity);
					snap.bonds[l].count    = b.count.data();
					snap.bonds[l].prefix   = b.prefix.data();
					snap.bonds[l].total    = b.total.data();
					snap.bonds[l].multi    = b.multi.data();
					snap.bonds[l].segments = b.segments.data();
				}
			}
			snap.meta.bond_capacity = m_bond_capacity;
			// Layers >= layer_count keep null pointers (from the memset).

			CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&snap.ready_event, cudaEventDisableTiming));
			CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&snap.free_event, cudaEventDisableTiming));
			CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&snap.count_event, cudaEventDisableTiming));
			// A freshly created event is already "complete", so a streamWaitEvent on
			// free_event before the first gather into a slot is a no-op (nothing has read
			// this slot yet).
		}
	}

	SnapshotBuffer::~SnapshotBuffer()
	{
		if (m_slots.data() != nullptr) {
			// Drain any GPU work still referencing the slots/events before teardown
			// (an async D2H may still target the pinned meta; a fill may still read a slot).
			cudaDeviceSynchronize();
			for (int s = 0; s < BUFFER_SLOTS; ++s) {
				if (m_slots[s].ready_event) cudaEventDestroy(m_slots[s].ready_event);
				if (m_slots[s].free_event)  cudaEventDestroy(m_slots[s].free_event);
				if (m_slots[s].count_event) cudaEventDestroy(m_slots[s].count_event);
			}
		}
		// m_arrays (device) and m_slots (pinned) free via RAII after this body —
		// i.e. after the device drain above.
	}

	Snapshot& SnapshotBuffer::producer_slot()
	{
		return m_slots[m_write_idx];
	}

	void SnapshotBuffer::publish()
	{
		// Count contract (L14): the CURRENT slot's total D2H was only just enqueued
		// (in flight); the slot published LAST time is our candidate — but with
		// bounded in-flight the host can run ahead of the GPU by more than one
		// publish, so "previous" is NOT a landing guarantee. Trust its totals only
		// after its count_event (recorded right after the total D2Hs) has fired;
		// otherwise keep the older published count — still a valid recent value.
		// The producer re-gathers into a slot only after it cycles back through
		// m_shared, and always after this read (own program order), so no newer
		// D2H targets the slot being read. First publish leaves the count 0.
		if (m_last_published_idx >= 0) {
			const Snapshot& prev = m_slots[m_last_published_idx];
			const cudaError_t landed = cudaEventQuery(prev.count_event);
			if (landed == cudaSuccess) {
				for (int l = 0; l < m_layer_count; ++l) {
					m_published_count[l].store(prev.meta.total[l], std::memory_order_relaxed);
					// Bond totals ride the same count_event (their D2H precedes it).
					// The total is UNCLAMPED: past the capacity the emit dropped
					// segments — say so once, and publish the clamped count.
					int bonds = prev.meta.bond_total[l];
					if (bonds > m_bond_capacity) {
						if (!m_bond_overflow_reported) {
							m_bond_overflow_reported = true;
							LOG_ERROR("SnapshotBuffer: " + std::to_string(bonds)
								+ " bond segments exceed the bond buffer capacity "
								+ std::to_string(m_bond_capacity)
								+ " — drawing is truncated (raise bondBufferSize)");
						}
						bonds = m_bond_capacity;
					}
					m_published_bond_count[l].store(bonds, std::memory_order_relaxed);
				}
			}
			else if (landed != cudaErrorNotReady) {
				CHECK_CUDA_ERROR(landed);   // a real CUDA error, not an in-flight D2H
			}
		}
		m_last_published_idx = m_write_idx;

		// Publish: the producer's slot becomes the latest; take the old spare to write next.
		const unsigned new_shared = static_cast<unsigned>(m_write_idx) | DIRTY_BIT;
		const unsigned old = m_shared.exchange(new_shared, std::memory_order_acq_rel);
		m_write_idx = static_cast<int>(old & INDEX_MASK);
	}

	const Snapshot& SnapshotBuffer::acquire_latest()
	{
		const unsigned cur = m_shared.load(std::memory_order_acquire);
		if (cur & DIRTY_BIT) {
			// A newer snapshot is available: swap our read slot in, take the published one out.
			const unsigned new_shared = static_cast<unsigned>(m_read_idx);   // dirty cleared
			const unsigned old = m_shared.exchange(new_shared, std::memory_order_acq_rel);
			m_read_idx = static_cast<int>(old & INDEX_MASK);
		}
		return m_slots[m_read_idx];
	}

	int SnapshotBuffer::latest_count() const
	{
		int c = 0;
		for (int l = 0; l < m_layer_count; ++l) c += latest_layer_count(l);
		return c;
	}

	int SnapshotBuffer::latest_layer_count(int layer) const
	{
		if (layer < 0 || layer >= m_layer_count) return 0;
		return m_published_count[layer].load(std::memory_order_relaxed);
	}

	int SnapshotBuffer::latest_bond_count(int layer) const
	{
		if (layer < 0 || layer >= m_layer_count) return 0;
		return m_published_bond_count[layer].load(std::memory_order_relaxed);
	}
}
