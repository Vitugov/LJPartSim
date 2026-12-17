#pragma once

#include "domain_pointers.h"
#include "triple_array_layout.h"
#include <cuda_runtime.h>
#include <cstddef>


namespace igw
{
    namespace active
    {
            /**
             * Domain working set - a structure that stores GPU buffers for active domains
             * Provides low-level memory and buffer operations for working with domains.
             *
             * Content-opaque (Block 4): the slot tables hold raw void* content
             * pointers, and the optional per-slot AUX scratch is a raw byte array
             * with a runtime element size (aux_block_size). The consumer types both
             * sides (see the igw typed facade); the working set itself never
             * interprets them. Aux slots are NOT shuffled by move_domain — they are
             * per-slot scratch the consumer rebuilds each step, not per-domain state.
             */
            class DomainWorkingSet {
            private:
                using SyncLayout = TripleArrayLayout<void*, void*, DomainOffsets*>;

                SyncLayout layout;

                // Single memory block: [back_pointers | front_pointers | offsets]
                char* h_sync_block;                       // CPU block
                char* d_sync_block;                       // GPU block

                // Named pointers into the blocks (computed in initialize)
                void**          h_back_pointers;
                void**          h_front_pointers;
                DomainOffsets** h_offsets;
                void**          d_back_pointers;
                void**          d_front_pointers;
                DomainOffsets** d_domain_offsets;

                // Per-slot AUX scratch, raw bytes (aux_block_size per slot).
                // Back is null in one-layer mode; both are null when aux_block_size == 0.
                char* d_back_aux;
                char* d_front_aux;
                size_t m_aux_block_size;

                // Two-layer topology: when false, the back domain layer is absent —
                // d_back_aux is not allocated and back slot pointers stay null.
                bool m_has_back;

                // Resource initialization and release
                void initialize();
                void free();

            public:
                DomainWorkingSet(int h_capacity, bool has_back, size_t aux_block_size);
                ~DomainWorkingSet();

                // Domain operations
                void add_domain(const DomainPointers& domain_pointer, int slot_index);
                void move_domain(int source_index, int target_index);
                // Async H2D of the pointer table on the given stream (D2). h_sync_block is
                // pinned; the caller (ActiveDomainsIndex) guards its reuse with an event.
                void sync_to_gpu(cudaStream_t stream);

                // Raw device tables (typed by the consumer-side facade)
                void** get_back_table() const { return d_back_pointers; }
                void** get_front_table() const { return d_front_pointers; }
                DomainOffsets** get_domain_offsets_link() const { return d_domain_offsets; }
                void* get_back_aux() const { return d_back_aux; }
                void* get_front_aux() const { return d_front_aux; }
                size_t get_aux_block_size() const { return m_aux_block_size; }
            };
    }
}
