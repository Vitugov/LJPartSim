#pragma once

#include "physics/lj/prep/lj_preparation_pipeline.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::lj {

    struct PreparationPhase {
        static void execute(KernelDataSet& data,
            const int domains_count,
            cudaStream_t stream = nullptr)
        {
            using namespace preparation;

            nvtx3::scoped_range _nvtx{ "lj_preparation" };

            LJPreparationPipeline::run(data, domains_count, stream);
        }
    };
}
