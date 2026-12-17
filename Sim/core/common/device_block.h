#pragma once

#include "gcore/cuda_utils.h"


namespace particle_craft::lookup {

    // Owning RAII block of raw device memory (move-only). Holds the packed
    // lookup-tables block built by DeviceBlockAssembler.
    struct DeviceBlock {
        void* device_ptr = nullptr;
        size_t bytes = 0;

        DeviceBlock() = default;

        // Allocates `byte_count` bytes of device memory (throws on failure).
        explicit DeviceBlock(size_t byte_count) {
            ::gcore::cuda_utils::allocRawMemory(&device_ptr, byte_count);
            bytes = byte_count;
        }

        ~DeviceBlock() {
            free();
        }

        DeviceBlock(const DeviceBlock&) = delete;
        DeviceBlock& operator=(const DeviceBlock&) = delete;

        DeviceBlock(DeviceBlock&& other) noexcept
            : device_ptr(other.device_ptr), bytes(other.bytes) {
            other.device_ptr = nullptr;
            other.bytes = 0;
        }

        DeviceBlock& operator=(DeviceBlock&& other) noexcept {
            if (this != &other) {
                free();
                device_ptr = other.device_ptr;
                bytes = other.bytes;
                other.device_ptr = nullptr;
                other.bytes = 0;
            }
            return *this;
        }

        void free() {
            using namespace ::gcore::cuda_utils;
            if (device_ptr) {
                freeCudaPointer(&device_ptr);
                bytes = 0;
            }
        }
    };

}
