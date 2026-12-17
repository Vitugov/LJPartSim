#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include <cstring>
#include <memory>
#include "gcore/cuda_error_check.h"
#include "gcore/d_array.h"


namespace particle_craft::data_set
{
	// ============================================================================
	// SoA buffer for spawning molecules.
	// A single contiguous memory block; the layout is recomputed for the actual count.
	// The CPU and GPU use the same offset logic (build).
	//
	// Memory layout (for count elements):
	// [ domain_index: count×int | localX: count×float | localY: count×float |
	//   velocityX: count×float  | velocityY: count×float | orientation: count×float |
	//   angularVelocity: count×float | moleculeTypeId: count×uint16 |
	//   trackedId: count×uint16 | bondTag: count×uint32 |
	//   bondRowOffset: count×uint16 | bondSiteCount: count×uint8 ]
	// ============================================================================
	// One staged catalog half-record of a bonded batch (solid authoring S2):
	// host-built (2 per bond, both halves), sorted by (v, site, partner_tag) —
	// the bond kernel walks runs of one site and writes the canonical row.
	struct SpawnBondRecord {
		uint32_t partner_tag;
		uint16_t v;            // index in the batch (== SpawnBuffer index)
		uint8_t  site;         // own site ordinal
		uint8_t  partner_ord;  // partner's site ordinal
	};

	struct SpawnBuffer {

		static constexpr int CAPACITY = 100000;

		int       count;
		int*      domain_index;
		// Ordinal of the request WITHIN its domain (CPU-computed): the spawn
		// kernel derives the target slot as molecules_count + ordinal — a
		// deterministic layout (an atomicAdd slot draw shuffled slots between
		// runs and broke reaction-identity reproducibility, F13-R9).
		int*      ordinal;
		float*    localX;
		float*    localY;
		float*    velocityX;
		float*    velocityY;
		float*    orientation;
		float*    angularVelocity;
		uint16_t* moleculeTypeId;
		// Tracked pair id (0 = not tracked). Only the mech twin spawn passes
		// a nonzero value; every other producer leaves 0.
		uint16_t* trackedId;
		// Birth bond-tag (solid authoring S1): HOST-computed pure function of
		// the birth facts (spawn_birth_tag, bond_birth_tag.cuh). The spawn
		// kernel writes it to the catalog ONLY in bond worlds (m_bond_off gate)
		// — plain worlds see zero extra writes.
		uint32_t* bondTag;
		// S2 (bonded batches only; zero otherwise): the molecule's row offset
		// within its DOMAIN's batch row block (host prefix over the batch in
		// ordinal order) and its site count — the bond kernel appends rows at
		// domain_row_tail + bondRowOffset.
		uint16_t* bondRowOffset;
		uint8_t*  bondSiteCount;

		// Total size of one element across all arrays
		static constexpr size_t ELEMENT_STRIDE =
			sizeof(int) +        // domain_index
			sizeof(int) +        // ordinal
			sizeof(float) +      // localX
			sizeof(float) +      // localY
			sizeof(float) +      // velocityX
			sizeof(float) +      // velocityY
			sizeof(float) +      // orientation
			sizeof(float) +      // angularVelocity
			sizeof(uint16_t) +   // moleculeTypeId
			sizeof(uint16_t) +   // trackedId
			sizeof(uint32_t) +   // bondTag
			sizeof(uint16_t) +   // bondRowOffset
			sizeof(uint8_t);     // bondSiteCount

		// Full buffer size in bytes for CAPACITY elements
		static constexpr size_t BUFFER_SIZE_BYTES = CAPACITY * ELEMENT_STRIDE;

		// Data size in bytes for count elements
		static size_t data_size_bytes(int n) {
			return n * ELEMENT_STRIDE;
		}

		// Build the array pointers relative to the base pointer for the given count
		void build(char* base, int n) {
			count = n;
			size_t offset = 0;

			domain_index    = reinterpret_cast<int*>(base + offset);
			offset += n * sizeof(int);

			ordinal         = reinterpret_cast<int*>(base + offset);
			offset += n * sizeof(int);

			localX          = reinterpret_cast<float*>(base + offset);
			offset += n * sizeof(float);

			localY          = reinterpret_cast<float*>(base + offset);
			offset += n * sizeof(float);

			velocityX       = reinterpret_cast<float*>(base + offset);
			offset += n * sizeof(float);

			velocityY       = reinterpret_cast<float*>(base + offset);
			offset += n * sizeof(float);

			orientation     = reinterpret_cast<float*>(base + offset);
			offset += n * sizeof(float);

			angularVelocity = reinterpret_cast<float*>(base + offset);
			offset += n * sizeof(float);

			moleculeTypeId  = reinterpret_cast<uint16_t*>(base + offset);
			offset += n * sizeof(uint16_t);

			trackedId       = reinterpret_cast<uint16_t*>(base + offset);
			offset += n * sizeof(uint16_t);

			bondTag         = reinterpret_cast<uint32_t*>(base + offset);
			offset += n * sizeof(uint32_t);

			bondRowOffset   = reinterpret_cast<uint16_t*>(base + offset);
			offset += n * sizeof(uint16_t);

			bondSiteCount   = reinterpret_cast<uint8_t*>(base + offset);
		}
	};

	// ============================================================================
	// Owner of the paired CPU/GPU buffers for SpawnBuffer (RAII: allocated on
	// creation, freed on destruction).
	// Provides host_buffer / device_buffer and the upload() method.
	// ============================================================================
	class SpawnBufferStorage {
	private:
		std::unique_ptr<char[]> h_base;   // CPU block
		gcore::d_array<char>    d_base;   // GPU block

	public:
		SpawnBuffer host_buffer{};
		SpawnBuffer device_buffer{};

		SpawnBufferStorage()
			: h_base(std::make_unique<char[]>(SpawnBuffer::BUFFER_SIZE_BYTES))
			, d_base(SpawnBuffer::BUFFER_SIZE_BYTES) {
		}

		// Non-copyable
		SpawnBufferStorage(const SpawnBufferStorage&) = delete;
		SpawnBufferStorage& operator=(const SpawnBufferStorage&) = delete;

		// Prepare both buffers for count elements
		void prepare(int count) {
			host_buffer.build(h_base.get(), count);
			device_buffer.build(d_base.data(), count);
		}

		// Upload the data to the GPU (a single cudaMemcpy sized exactly for count)
		void upload() {
			const size_t bytes = SpawnBuffer::data_size_bytes(host_buffer.count);
			if (bytes > 0) {
				CHECK_CUDA_ERROR(cudaMemcpy(d_base.data(), h_base.get(), bytes, cudaMemcpyHostToDevice));
			}
		}
	};
}
