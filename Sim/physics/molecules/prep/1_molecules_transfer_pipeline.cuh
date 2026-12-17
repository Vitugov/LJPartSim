#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"

// Transfer operations
#include "physics/molecules/prep/0_prepare_transfer_operation.cuh"
#include "physics/molecules/prep/2_transfer_molecules_operation.cuh"

namespace particle_craft::physics_engine::molecules::preparation {

    struct TransferPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr)
        {
            using namespace transfer;

            // Fused flags+collect+build (former Cleaning -> CollectLeaving ->
            // BuildTransferData; see the operation header). The launch gap to
            // TransferMolecules is the required global barrier: receivers pull
            // from SENDER transfer buffers, so every sender must have finished
            // building before any receiver starts.
            launch<PrepareTransferOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            launch<TransferMoleculesOperation>(data, domains_count, stream);
            DEBUG_SYNC();
        }
    };
}
