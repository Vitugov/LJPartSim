#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"

// PairList build operations
#include "physics/lj/pairlist/build_base_pairlist_operation.cuh"


namespace particle_craft::physics_engine::lj::pairlist_build {

    struct BasePairListBuildPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {
            launch<BuildBasePairListOperation>(data, domains_count, stream);
            DEBUG_SYNC();
        }
    };
}
