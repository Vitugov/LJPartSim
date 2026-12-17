#pragma once

#include <cuda_runtime.h>


namespace particle_craft::data_set
{
    struct Pack4 {
    public:
		static constexpr int ELEMENTS_CAPACITY = 4;
		using ElementType = uint8_t;

        // Default constructor
        __host__ __device__ __forceinline__
            Pack4() : data(0) {}

        // Get an element by index
        __host__ __device__ __forceinline__
            uint8_t get(int index) const {
            return (data >> (index * 8)) & 0xFF;
        }

        // Set an element by index
        __host__ __device__ __forceinline__
            void set(int index, uint8_t value) {
            const uint32_t shift = index * 8;
            data = (data & ~(0xFFU << shift)) | (static_cast<uint32_t>(value) << shift);
        }

    private:
        uint32_t data;
    };
}