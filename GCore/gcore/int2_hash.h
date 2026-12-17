#pragma once

#include <cuda_runtime.h>


namespace gcore
{
    // Structure for hashing int2
    struct Int2Hash {
        size_t operator()(const int2& p) const noexcept {
            return static_cast<size_t>(p.x) * 73856093 ^ static_cast<size_t>(p.y) * 19349663;
        }
    };

    struct Int2Equal {
        bool operator()(const int2& a, const int2& b) const noexcept {
            return a.x == b.x && a.y == b.y;
        }
    };
}