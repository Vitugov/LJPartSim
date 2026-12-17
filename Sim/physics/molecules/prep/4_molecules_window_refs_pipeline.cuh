#pragma once

#include "gcore/cuda_error_check.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"

// Window refs operations
#include "physics/molecules/prep/build_mol_window_refs_operation.cuh"
#include "physics/molecules/prep/build_type_palette_operation.cuh"


namespace particle_craft::physics_engine::molecules::preparation {

    struct WindowRefsPipeline {
        static void run(KernelDataSet& data, const int domains_count, cudaStream_t stream = nullptr,
                        const bool build_palette = true)
        {
            using namespace mol_refs;

            launch<BuildMolWindowRefsOperation>(data, domains_count, stream);
            DEBUG_SYNC();
            // The type palette of the window (docs/type_palette_plan.md §4) —
            // a product of the fresh ref list. Built on the Settle prep (and
            // the debug re-preps): its consumers are the LJ prep and the
            // Stage/Viewable kernels, all of which follow a Settle. The
            // TRAILING prep skips it (nothing reads the palette between the
            // trailing sort and the next Settle; the LPAL dump rebuilds it) —
            // one launch per update instead of two (ncu, plan step 7).
            if (build_palette) {
                launch<palette::BuildTypePaletteOperation>(data, domains_count, stream);
                DEBUG_SYNC();
            }
        }
    };
}
