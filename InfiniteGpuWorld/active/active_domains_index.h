#pragma once
#include "domain_pointers.h"
#include "domain_neighbors.h"
#include "domains_index.h"
#include "domain_working_set.h"
#include "neighbors_manager.h"
#include "domains_update_calculator.h"
#include "core/uni_pos.h"
#include <vector>


namespace igw
{
		namespace active
		{
			/**
			* Index of active domains
			* Provides operations for managing domain positions
			* Coordinates the work of DomainWorkingSet, NeighborsManager and DomainsIndex.
			*
			* Content-opaque (Block 4): the device surface is raw — void* slot tables,
			* raw AUX scratch, DomainOffsets/DomainNeighbors tables and the count.
			* The consumer types it through the igw typed facade.
			*/
			class ActiveDomainsIndex {
			private:
				// Domain management components
				DomainsIndex domains_index;         // Domain indexing by universal positions
				DomainWorkingSet working_set;       // Working set of domains on the GPU
				NeighborsManager* neighbors_manager; // Management of domain neighbors

				// Total number of domains
				int domains_count;

				// Index capacity
				int capacity;

				// D2: the active-set table uploads (working_set + neighbors) are async
				// H2D on the sim stream. m_guard_event closes the one hazard that
				// creates: the host tables must not be MUTATED (next apply_deltas)
				// while a previous async copy may still be reading them. Recorded
				// after both copies; synchronized at the point of reuse.
				cudaStream_t m_sim_stream;
				cudaEvent_t  m_guard_event = nullptr;

				// Resource initialization and release
				void initialize();
				void free();

				// Internal operations
				void add_domain(UniPos position, const DomainPointers& domain_pointer);
				void remove_domain(UniPos position);
				void add_domains(const int2* positions, int count, int world_index, const DomainPointers* pointers);
				void remove_domains(const int2* positions, int count, int world_index);
				void sync_to_gpu();

			public:
				// sim_stream — the dedicated sim stream (owner-thread work); the async
				// table uploads ride it so stream FIFO orders them before the next step.
				// aux_block_size — per-slot AUX scratch element size (0 = no scratch).
				ActiveDomainsIndex(int max_domains, bool has_back, size_t aux_block_size, cudaStream_t sim_stream);
				~ActiveDomainsIndex();

				// ====================================================================
				// Main interface
				// ====================================================================

				// Apply deltas: add + remove + sync.
				// Returns true on success, false if applying them would
				// exceed capacity (in that case nothing is applied,
				// and a single error message is written to the log).
				bool apply_deltas(const DomainsUpdateSet& deltas, const DomainPointers* domain_pointers);

				// ====================================================================
				// Queries
				// ====================================================================

				int get_domain_index(int2 position, int world_index) const;
				std::vector<int> get_domain_indexes(const int2* positions, int count, int world_index) const;

				int get_domains_count() const { return domains_count; }
				int get_capacity() const { return capacity; }

				// D2 guard: recorded after every table upload on the sim stream. D3 uses
				// it as the "removing swap done" marker for the eviction-save ordering.
				cudaEvent_t sync_guard_event() const { return m_guard_event; }

				// ====================================================================
				// Raw device surface (typed by the consumer-side facade)
				// ====================================================================

				void** get_back_table() { return working_set.get_back_table(); }
				void** get_front_table() { return working_set.get_front_table(); }
				DomainOffsets** get_domain_offsets_link() { return working_set.get_domain_offsets_link(); }
				void* get_back_aux() { return working_set.get_back_aux(); }
				void* get_front_aux() { return working_set.get_front_aux(); }
				size_t get_aux_block_size() const { return working_set.get_aux_block_size(); }
				DomainNeighbors* get_neighbors_gpu_link() { return neighbors_manager->get_neighbors_gpu_link(); }
			};
		}
}
