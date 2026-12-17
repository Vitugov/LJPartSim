#pragma once

#include "domain_slot_layout.h"
#include <cuda_runtime.h>
#include <cstddef>

namespace igw
{
        namespace storage
        {
            // Content provider of a world: how new domains get their content.
            // Owned by the world for its lifetime (free() is called at teardown).
            class DomainContentProvider {
            public:
                virtual ~DomainContentProvider() {}

                // Release of the resources used by the provider (teardown; the
                // provider stays alive until then — generate_domains may run at
                // any point of the world's life).
                virtual void free() = 0;

                // FAST PATH: fill the template domains with content, once at world
                // initialization. Every newly created domain is stamped from this
                // template by a broadcast kernel. The templates have already been
                // allocated and zeroed by the caller; d_back_template is null in
                // one-layer mode.
                virtual void prepare_template(
                    void* d_back_template,
                    void* d_front_template,
                    size_t domain_block_size) = 0;

                // PER-DOMAIN batch hook: called on the LOAD THREAD right after the
                // template stamp, for the domains created for the FIRST time only
                // (cache-restored domains are never re-generated). slots/positions
                // are HOST arrays valid for the duration of the call; GPU work must
                // be issued on `stream` (the template stamp precedes it in FIFO
                // order, and the D3 load-completion event covers it).
                //
                // DETERMINISM CONTRACT: the generated content must be a pure
                // function of (position, seed) — a region whose cache file is lost
                // is silently re-generated through this hook.
                //
                // Default: no-op (template-only worlds).
                virtual void generate_domains(
                    const DomainSlot* slots,
                    const int2* positions,
                    int count,
                    cudaStream_t stream)
                {
                    (void)slots; (void)positions; (void)count; (void)stream;
                }
            };
        }
}
