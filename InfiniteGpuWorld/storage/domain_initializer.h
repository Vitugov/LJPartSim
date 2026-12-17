#pragma once

#include "core/domain_offset.h"
#include "domain_slot_layout.h"
#include "core/igw_config.h"
#include "gcore/cuda_utils.h"
#include <vector>

namespace igw
{
        namespace storage
        {
            /**
             * Domain initializer (per world).
             * Stores a [back|front] template and staging buffers for the broadcast kernel.
             * A single kernel launch initializes all domains in the batch:
             * reads the template once, writes it into all slots (broadcast).
             */
            class DomainInitializer {
            private:
                // Slot layout (needed by the kernel to compute the offsets address)
                DomainSlotLayout layout;

                // Template
                void* d_template = nullptr;      // single block [back | front]
                size_t template_size = 0;         // 2 * domain_block_size

                // Staging capacity = the max domains that can be activated in one batch
                // (= the active-domain pool capacity). Runtime, threaded from init.
                int m_staging_capacity = 0;

                // Host staging for slot pointers (heap, sized to m_staging_capacity at
                // initialize) — replaces the former fixed-size stack array.
                std::vector<void*> m_h_slot_ptrs;

                // Max domains broadcast in a single kernel launch.
                // The broadcast kernel caches chunk_count slot pointers in dynamic shared
                // memory (chunk_count * sizeof(void*)). The default per-block dynamic
                // shared-memory limit is 48 KB (sm_80, no opt-in) => 6144 pointers. We cap
                // well below that so the launch never trips the hardware limit; larger
                // batches (e.g. wide viewports activating >6k domains at once) are split
                // across multiple launches on the same stream.
                static constexpr int MAX_DOMAINS_PER_LAUNCH = 4096;
                void** d_slot_ptrs = nullptr;              // pointers to the start of slots (slot.d_back)
                int2* d_positions = nullptr;               // world positions of the domains

                bool initialized = false;

            public:
                DomainInitializer() = default;
                ~DomainInitializer();

                // Initializes the template and staging buffers
                // Takes ownership of d_template_block (will be freed in free()/destructor)
                void initialize(DomainSlotLayout slot_layout, void* d_template_block, size_t template_block_size,
                    int staging_capacity);

                // Batched async domain initialization (one broadcast kernel per stream)
                void create_domains_async(
                    const DomainSlot* slots,
                    const int2* positions,
                    int count,
                    cudaStream_t stream);

                // Releases all resources
                void free();
            };
        }
}
