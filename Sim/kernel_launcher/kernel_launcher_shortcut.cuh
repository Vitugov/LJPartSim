#pragma once

#include "physics/kernel_data_set.h"
#include "kernel_launcher/kernel_launcher.cuh"

namespace particle_craft::physics_engine {

    // Helper function for concise launching of operations
    template<typename Operation>
    inline void launch(KernelDataSet& data, int domains_count, cudaStream_t stream = nullptr) {
        kernel_launcher::KernelLauncher::launch<Operation>(data, domains_count, stream);
    }
}