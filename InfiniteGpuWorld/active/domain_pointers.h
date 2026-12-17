#pragma once

#include "core/domain_offset.h"


namespace igw
{
        // Structure that stores direct GPU pointers to a domain's data
        struct DomainPointers {
            void*          d_back;             // GPU address of the back Domain directly
            void*          d_front;            // GPU address of the front Domain directly
            DomainOffsets* d_domain_offset;    // GPU address of the domain offset (in the spatial page)

            DomainPointers() : d_back(nullptr), d_front(nullptr), d_domain_offset(nullptr) {}

            DomainPointers(void* back, void* front, DomainOffsets* domain_offset)
                : d_back(back), d_front(front), d_domain_offset(domain_offset) {
            }
        };
}
