#pragma once

#include "physics/lj/forces/lj_forces_pipeline.cuh"
#include "physics/kernel_data_set.h"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::lj {

    // The fused LJ force pass of the narrow loop (4A step 1a: renamed from
    // IntegrationPhase — it never integrated; molecules::IntegrationPhase is
    // the integrator). The NVTX range name is a bench.ps1 -Phase key —
    // rename them TOGETHER (kernel_bench_spec.md §3/§7).
    struct ForcesPhase {
        static void execute(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {
            nvtx3::scoped_range _nvtx{ "lj_forces" };

            forces::LJForcesPipeline::run(data, domains_count, stream);
        }
    };
}
