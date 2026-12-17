#pragma once

#include <vector_types.h>

// Structure that stores domain offsets

namespace igw
{
    struct DomainOffsets {
        int2    domain_offset;     // Domain position in the world grid (in domain coordinates)
    };
}
