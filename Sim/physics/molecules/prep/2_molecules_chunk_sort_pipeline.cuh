#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"

// Transfer operations
#include "physics/molecules/prep/0_build_molecules_chunk_histogram_operation.cuh"
#include "physics/molecules/prep/1_scatter_molecules_by_chunks_operation.cuh"


namespace particle_craft::physics_engine::molecules::preparation {

    struct ChunkSortPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {
            using namespace chunk_sort;

            launch<BuildChunkHistogramOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            launch<ScatterMoleculesByChunksOperation>(data, domains_count, stream);
            DEBUG_SYNC();
        }
    };
}