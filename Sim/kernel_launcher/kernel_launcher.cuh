#pragma once

#include <cuda_runtime.h>
#include "gcore/cuda_error_check.h"
#include "kernel_launcher/generic_kernel.cuh"
#include "kernel_launcher/kernel_launcher_concepts.h"


namespace particle_craft::kernel_launcher {

    struct KernelLauncher {
        template<class Operation>
        requires OperationConcept<Operation>
        static void launch(typename Operation::Data& data,
            const int domains_count,
            cudaStream_t stream = nullptr)
        {
            constexpr int BLOCK_SIZE = Operation::BLOCK_SIZE;
            const dim3 grid = Operation::GridMap::template MAKE_GRID<BLOCK_SIZE>(domains_count);

            generic_kernel<Operation>
        	<< <grid, BLOCK_SIZE, Operation::DYNAMIC_SHARED_MEMORY_BYTES, stream >> >
        	(data, domains_count);

            CHECK_CUDA_ERROR(cudaGetLastError());
        }
    };

}
