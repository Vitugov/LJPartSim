#pragma once

#include "physics/molecules/integration/molecules_integration_pipeline.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::molecules {

    struct IntegrationPhase {
        static void execute(KernelDataSet& data,
            const int domains_count,
            cudaStream_t stream = nullptr)
        {
            using namespace integration;

            nvtx3::scoped_range _nvtx{ "molecular_integration" };

            IntegrationPipeline::run(data, domains_count, stream);
        }
    };
}
