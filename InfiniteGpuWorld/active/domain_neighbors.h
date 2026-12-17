#pragma once

#include "core/directions_operations.h"

// Structure that stores information about neighboring domains

namespace igw
{
    struct DomainNeighbors {
        int     neighbor_indices[directions::COUNT]; // Neighbor slot indices, ROW-MAJOR 3x3: idx = 3*sy + sx + 4 (0=SW .. 4=SELF .. 8=NE)
        bool    has_neighbor    [directions::COUNT]; // Presence flags; SELF (idx 4) is registered as its own
                                                     // neighbour — the molecules IW-build relies on has_neighbor[4]
    };
}
