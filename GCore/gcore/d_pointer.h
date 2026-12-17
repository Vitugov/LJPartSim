#pragma once

#include <cuda_runtime.h>
#include "cuda_error_check.h"
#include "device_memory_ledger.h"

namespace gcore
{
    template<class T>
    struct d_pointer {
        d_pointer()
            : dev_ptr_(nullptr)
        {
            CHECK_CUDA_ERROR(cudaMalloc(&dev_ptr_, sizeof(T)));
            device_ledger::on_alloc(dev_ptr_, sizeof(T));
        }

        ~d_pointer() noexcept
        {
            if (dev_ptr_) {
                device_ledger::on_free(dev_ptr_);
                cudaFree(dev_ptr_);
                dev_ptr_ = nullptr;
            }
        }

        // Copying and moving are forbidden
        d_pointer(const d_pointer&) = delete;
        d_pointer& operator=(const d_pointer&) = delete;
        d_pointer(d_pointer&&) = delete;
        d_pointer& operator=(d_pointer&&) = delete;

        /**
         * GPU pointer to pass into kernels
         */
        T* get_ptr() noexcept { return dev_ptr_; }
        const T* get_ptr() const noexcept { return dev_ptr_; }

    private:
        T* dev_ptr_;
    };
}
