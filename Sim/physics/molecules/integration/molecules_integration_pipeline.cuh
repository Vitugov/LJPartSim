#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"

// Transfer operations
#include "physics/molecules/integration/molecules_integration_operation.cuh"


namespace particle_craft::physics_engine::molecules::integration {

    struct IntegrationPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {

            launch<LeapfrogIntegrationOperation>(data, domains_count, stream);
            DEBUG_SYNC();
        }
    };
}