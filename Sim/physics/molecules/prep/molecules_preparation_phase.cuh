#pragma once

#include "physics/molecules/prep/1_molecules_transfer_pipeline.cuh"
#include "physics/molecules/prep/2_molecules_chunk_sort_pipeline.cuh"
#include "physics/molecules/prep/3_molecules_build_iw_pipeline.cuh"
#include "physics/molecules/prep/4_molecules_window_refs_pipeline.cuh"
#include <nvtx3/nvtx3.hpp>


namespace particle_craft::physics_engine::molecules {

    struct PreparationPhase {
        // build_palette: the window type palette rides the refs pipeline on
        // the Settle prep (default); the TRAILING prep passes false (see
        // WindowRefsPipeline).
        static void execute(KernelDataSet& data,
            const int domains_count,
            cudaStream_t stream = nullptr,
            const bool build_palette = true)
        {
            using namespace preparation;

            nvtx3::scoped_range _nvtx{ "molecular_preparation" };

            TransferPipeline    ::run(data, domains_count, stream);
            ChunkSortPipeline   ::run(data, domains_count, stream);
			IWBuildPipeline     ::run(data, domains_count, stream);
            WindowRefsPipeline  ::run(data, domains_count, stream, build_palette);
        }

        // Variant with a post-transfer injection point (mech T3/M5): the hook
        // runs AFTER the transfer pipeline (PrepareTransfer has reassigned
        // every leave flag; arrivals are appended) and BEFORE the chunk sort
        // (which consumes the flags) — the only window where an externally
        // set leave flag survives to the histogram/scatter. The hook launches
        // kernels on the same stream; this phase knows nothing about them.
        template<typename PostTransferHook>
        static void execute(KernelDataSet& data,
            const int domains_count,
            cudaStream_t stream,
            PostTransferHook&& post_transfer,
            const bool build_palette = true)
        {
            using namespace preparation;

            nvtx3::scoped_range _nvtx{ "molecular_preparation" };

            TransferPipeline    ::run(data, domains_count, stream);
            post_transfer();
            ChunkSortPipeline   ::run(data, domains_count, stream);
			IWBuildPipeline     ::run(data, domains_count, stream);
            WindowRefsPipeline  ::run(data, domains_count, stream, build_palette);
        }
    };
}
