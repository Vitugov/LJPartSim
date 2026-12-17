#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"

// LJ preparation operations
#include "physics/lj/prep/1_build_lj_histograms_operation.cuh"
#include "physics/lj/prep/2_build_lj_offsets_operation.cuh"
#include "physics/lj/prep/3_build_lj_scatter_operation.cuh"
#include "physics/lj/prep/4_build_domain_spatial_indices_operation.cuh"
#include "physics/lj/prep/4_build_lj_type_lambda_operation.cuh"
#include "physics/lj/prep/4_update_lj_positions_operation.cuh"


namespace particle_craft::physics_engine::lj::preparation {

    struct LJPreparationPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {
            using namespace histograms;
            using namespace offsets;
            using namespace scatter;
            using namespace domain_indices;
            using namespace build_type_lambda;
            using namespace update_positions;


            launch<BuildLJHistogramsOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            launch<BuildLJOffsetsOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            launch<BuildLJScatterOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            launch<BuildDomainSpatialIndicesOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            launch<BuildLJTypeLambdaOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            launch<UpdateLJPositionsOperation>(data, domains_count, stream);
            DEBUG_SYNC();
        }
    };
}
