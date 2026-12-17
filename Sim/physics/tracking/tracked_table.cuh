#pragma once

#include <cstdint>
#include <cuda_runtime.h>
#include "data_set/structures/base_types_declaration.h"


namespace particle_craft::physics_engine::tracking
{
	// ========================================================================
	// Tracked table — device-visible schema
	// (docs/tracked_molecules_design.md §3, pair-id scheme).
	//
	// TWO device arrays (front/back) indexed by the SHARED pair id: both twins
	// of a mech body carry the SAME tracked_id; the layer picks the array.
	// There is NO layer field — a tracked molecule cannot change layer at all
	// (the tunnel weigh excludes tracked_id != 0, inter-domain transfer is
	// intra-layer), so each (id, layer-array) entry has exactly ONE possible
	// writer per prep: unique-index writes are order-free and deterministic.
	//
	// The table is FEATURE-BLIND infrastructure: it knows addresses and
	// epochs, never bodies. Body policy (DYING/DORMANT, free timing) is mech.
	// ========================================================================

	// Pool capacity (pairs). Id 0 is reserved as "not tracked" — working id
	// range is 1..TRACKED_POOL_CAPACITY-1. 4096 pairs × 2 layers × 8 B = 64 KB
	// of device memory, headroom for thousands of objects.
	static constexpr int TRACKED_POOL_CAPACITY = 4096;
	static_assert(TRACKED_POOL_CAPACITY - 1 <= 0xFFFF,
		"tracked ids must fit tracked_id_t (uint16)");
	static_assert(sizeof(data_set::tracked_id_t) == 2,
		"the capacity assert above assumes the u16 alias");

	// One entry: the molecule's CURRENT address, stamped by the chunk-sort
	// scatter on every prep. domain_idx is the ACTIVE-SET index — entries are
	// legal to read only between the current update's prep and the next set
	// mutation (design §3, read-validity window). Freshness of an entry of
	// layer L ⇔ epoch == the epoch of layer L's LAST prep (host anchors).
	struct alignas(8) TrackedEntry {
		uint16_t domain_idx;
		uint16_t slot;
		uint32_t epoch;
	};
	static_assert(sizeof(TrackedEntry) == 8, "TrackedEntry is one 64-bit store");

	// Scatter-side maintenance write (schema-level side effect of the sort):
	// one molecule owns one (id, layer) entry — unique-index, order-free.
	__device__ __forceinline__
	void store_entry(TrackedEntry* entries, const data_set::tracked_id_t id,
		const uint16_t domain_idx, const uint16_t slot, const uint32_t epoch)
	{
		entries[id] = TrackedEntry{ domain_idx, slot, epoch };
	}
}
