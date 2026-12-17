#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"

// Transfer operations
#include "physics/molecules/prep/build_molecules_iw_operation.cuh"


namespace particle_craft::physics_engine::molecules::preparation {

    struct IWBuildPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {
            using namespace iw_build;

            launch<BuildMoleculesIWOperation>(data, domains_count, stream);
            DEBUG_SYNC();
        }
    };
}