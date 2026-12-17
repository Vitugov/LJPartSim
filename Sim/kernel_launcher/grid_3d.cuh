#pragma once

#include <cuda_runtime.h>


namespace particle_craft::kernel_launcher {

    struct Grid3D {
        unsigned int x, y, z;

        constexpr Grid3D(const unsigned int x_, const unsigned int y_, const unsigned int z_)
            : x(x_), y(y_), z(z_) {
        }

        // Implicit conversion to dim3
        __host__ __device__ __forceinline__
            operator dim3() const {
            return dim3(x, y, z);
        }
    };
}
