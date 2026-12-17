#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"



namespace particle_craft::physics_engine::molecules::preparation::iw_build {

    struct BuildMoleculesIWOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::PerElementTraversal,
            WinH2Ops::Cfg::CHUNKS_COUNT>;

        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
            WinH2Ops::Cfg::ROWS * sizeof(uint32_t) +     // row_particle_totals[]
            WinH2Ops::Cfg::CHUNKS_COUNT * sizeof(uint16_t);     // row_chunk_lengths[]

        static constexpr int BLOCK_SIZE = WinH2Ops::Cfg::CHUNKS_COUNT;

        static_assert(WinH2Ops::Cfg::CHUNKS_COUNT >= 32,
            "WinH2Ops::Cfg::CHUNKS_COUNT must be >= 32 (minimum CUDA block size)");
        static_assert(WinH2Ops::Cfg::CHUNKS_COUNT <= 1024,
            "WinH2Ops::Cfg::CHUNKS_COUNT must be <= 1024 (maximum CUDA block size)");

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            const int chunk_linear_index = GridMap::thread_in_block_idx();
            if (chunk_linear_index >= WinH2Ops::Cfg::CHUNKS_COUNT) return;

            // Get references to the domain data
            data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
            data_set::WinDataH2& interaction_window = domain_workspace->molecules_data.window;
            const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];

            // Shared memory for the prefix scan
            __shared__ uint32_t row_particle_totals[WinH2Ops::Cfg::ROWS];
            __shared__ uint16_t row_chunk_lengths[WinH2Ops::Cfg::CHUNKS_COUNT];

            // Get the chunk coordinates within the window
            const char2 chunk_coords = WinH2Ops::Grid::chunk_index_to_coords(chunk_linear_index);

            // Determine the source chunk and the domain direction
            const char2 domain_chunk = WinH2Ops::Window::window_to_domain_chunk(chunk_coords);
            const char2 direction_vec = WinH2Ops::Window::get_chunk_domain_direction(chunk_coords);
            const uint8_t domain_direction = igw::directions::idx_from_vec(direction_vec);
            const uint16_t source_chunk_id = DomOps::Grid::chunk_coords_to_index(domain_chunk);

            // Initialize row_particle_totals
            if (chunk_linear_index < WinH2Ops::Cfg::ROWS) {
                row_particle_totals[chunk_linear_index] = 0;
            }

            // Initialize row_chunk_lengths
            row_chunk_lengths[chunk_linear_index] = 0;
            __syncthreads();

            // Stage 2: Fetch the chunk data from the source domain
            uint16_t chunk_particle_count = 0;
            data_set::ChunkLoadingInfo loading_info{0, 0};

            // Check whether there is a neighbor in this direction
            const bool has_neighbor_or_self = domain_neighbors.has_neighbor[domain_direction];

            if (has_neighbor_or_self) {
                const int target_domain_idx = domain_neighbors.neighbor_indices[domain_direction];
                const data_set::Chunk source_chunk = data.workspaces.workspace(target_domain_idx)
                    ->molecules_data.chunks.chunks[source_chunk_id];
                chunk_particle_count = source_chunk.length;
                loading_info = { source_chunk.start, domain_direction };
            }

            // Store the chunk length in shared memory
            row_chunk_lengths[chunk_linear_index] = chunk_particle_count;

            // Atomically add to the total particle count in the row
            atomicAdd(&row_particle_totals[chunk_coords.y], static_cast<uint32_t>(chunk_particle_count));
            __syncthreads();

            // Stage 3: Prefix scan over the rows (performed by a single thread)
            if (chunk_linear_index == 0) {
                uint32_t running_sum = 0;
                for (int row = 0; row < WinH2Ops::Cfg::ROWS; ++row) {
                    const uint32_t tmp = row_particle_totals[row];
                    row_particle_totals[row] = running_sum; // exclusive prefix
                    running_sum += tmp;
                }
            }
            __syncthreads();

            // Stage 4: Compute destination_offset for the chunk
            uint16_t destination_offset = static_cast<uint16_t>(row_particle_totals[chunk_coords.y]);

            // Prefix scan within the row
            for (char col = 0; col < chunk_coords.x; ++col) {
                const uint16_t prev_chunk_idx = WinH2Ops::Grid::chunk_coords_to_index(
                    make_char2(col, chunk_coords.y));
                destination_offset += row_chunk_lengths[prev_chunk_idx];
            }

            // Stage 5: Window data write — CAPPED to the window molecule buffer (MOLECULES_LIMIT).
            // Under flow pile-up at a boundary domain the aggregated count can exceed the buffer; loading
            // molecules past it corrupts adjacent workspace memory (e.g. win_spatial.layout.total_elements)
            // — the root of the high-density single-site crash. Truncate each chunk so no molecule lands
            // past the buffer; the excess is dropped (logged once by the last chunk).
            interaction_window.chunks_loading_info[chunk_linear_index] = loading_info;

            constexpr int WIN_MOL_LIMIT = WinH2Ops::Cfg::MOLECULES_LIMIT;
            const int chunk_end = static_cast<int>(destination_offset) + static_cast<int>(chunk_particle_count);
            uint16_t capped_count = chunk_particle_count;
            if (static_cast<int>(destination_offset) >= WIN_MOL_LIMIT) {
                capped_count = 0;                                       // chunk entirely past the buffer
            } else if (chunk_end > WIN_MOL_LIMIT) {
                capped_count = static_cast<uint16_t>(WIN_MOL_LIMIT - static_cast<int>(destination_offset));
            }
            interaction_window.layout.chunks[chunk_linear_index] = { destination_offset, capped_count };

            // The last chunk holds the running total: clamp it to the buffer and shout on overflow.
            if (chunk_linear_index == WinH2Ops::Cfg::CHUNKS_COUNT - 1) {
                if (chunk_end > WIN_MOL_LIMIT) {
                    data.gpu_log.push_fields(core::log::CAP_OVERFLOW_MOL_WINDOW,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(chunk_end),
                        static_cast<uint32_t>(WIN_MOL_LIMIT),
                        0u);
                }
                interaction_window.layout.total_elements =
                    (chunk_end < WIN_MOL_LIMIT) ? chunk_end : WIN_MOL_LIMIT;
            }
        }
    };
}