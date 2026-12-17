#pragma once

#include "physics/lj/pairlist/base_pairlist_build_pipeline.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::lj {

    struct BasePairListBuildPhase {
        static void execute(KernelDataSet& data,
            const int domains_count,
            cudaStream_t stream = nullptr)
        {
            using namespace pairlist_build;

            nvtx3::scoped_range _nvtx{ "pairlist_build" };

            BasePairListBuildPipeline::run(data, domains_count, stream);
        }
    };
}
