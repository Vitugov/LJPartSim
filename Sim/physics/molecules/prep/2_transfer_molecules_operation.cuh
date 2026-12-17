#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/domains_particle_offset.h"

namespace particle_craft::physics_engine::molecules::preparation::transfer {

    struct TransferMoleculesOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::ThreadsPerDomainGrid<igw::directions::COUNT>;

        // Sync-free by design (one thread = one receiver×direction, atomics only) —
        // required for the non-block-uniform grid map above (see generic_kernel.cuh).
        static constexpr bool BLOCK_COOPERATIVE = false;

        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;
		static constexpr int BLOCK_SIZE = 64 * igw::directions::COUNT;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
    	{
            const int receiver_domain_idx = GridMap::domain_idx();
            const int direction = GridMap::thread_in_domain_idx();
			const igw::DomainNeighbors* receiver_domain_neighbors = &data.domains_neighbors[receiver_domain_idx];

            // Check whether there is a neighbor in this direction
            if (!receiver_domain_neighbors->has_neighbor[direction]) {
                return;
            }

            const int sender_domain_idx = receiver_domain_neighbors->neighbor_indices[direction];
            if (sender_domain_idx < 0) return;

            data_set::Domain* receiver_domain = data.get_domain(receiver_domain_idx);
            if (receiver_domain == nullptr) return;

            const data_set::MoleculesTransfer* sender_transfer =
                &data.workspaces.workspace(sender_domain_idx)->molecules_data.transfer;


            // Get the opposite direction to extract the particles
            const int opposite_dir = igw::directions::opposite_idx(direction);

            // Get information about the particles to transfer
            const int transfer_in_direction_particles_count = sender_transfer->leave_count[opposite_dir];
            if (transfer_in_direction_particles_count <= 0) return;

            const int start_idx = sender_transfer->leave_start[opposite_dir];

            // Reserve space in the receiver domain.
            // The domain must hold, SIMULTANEOUSLY, its resident molecules (staying + leaving — the
            // chunk-sort that compacts leaving out runs AFTER transfer) plus the arriving ones.
            // target_start already accounts for resident+leaving; if target_start + arriving exceeds the
            // buffer there is no room for all arriving in this direction.
            const int target_start = atomicAdd(&receiver_domain->molecules_count,
                transfer_in_direction_particles_count);

            // Bond-phase artifact (bond_storage_plan §2): publish this
            // direction's arrival base — arrival i sits at target_start + i
            // and corresponds linearly to the sender's buffer slot
            // start_idx + i. Written under the SAME conditions the bond
            // scatter reads it (has_neighbor && sender count > 0) — a stale
            // value is never consumed.
            if (data.workspaces.m_bond_off != 0) {
                data.workspaces.workspace(receiver_domain_idx)->molecules_data
                    .transfer.arrival_start[direction] =
                        static_cast<uint16_t>(min(target_start,
                            static_cast<int>(DomOps::Cfg::MOLECULES_LIMIT)));
            }

            // Capacity overflow: write ONLY the prefix that fits in [target_start, MOLECULES_LIMIT) and
            // drop the rest. We must NOT skip the whole write (the old behavior): the counter is clamped
            // to the limit, so any slot in [target_start, LIMIT) left unwritten would be counted-but-stale
            // — a phantom molecule the chunk sort then processes as real -> data corruption. Writing the
            // fitting prefix keeps the counted range [.., LIMIT) fully initialized.
            const int room = static_cast<int>(DomOps::Cfg::MOLECULES_LIMIT) - target_start;
            const int writable = (room <= 0) ? 0
                               : (transfer_in_direction_particles_count < room
                                  ? transfer_in_direction_particles_count : room);

            if (writable < transfer_in_direction_particles_count) {
                data.gpu_log.push_fields(core::log::CAP_OVERFLOW_MOL_TRANSFER,
                    data.gpu_log.encode_dom(static_cast<uint32_t>(receiver_domain_idx)),
                    static_cast<uint32_t>(target_start),
                    static_cast<uint32_t>(transfer_in_direction_particles_count),
                    static_cast<uint32_t>(DomOps::Cfg::MOLECULES_LIMIT));
                atomicMin(&receiver_domain->molecules_count, DomOps::Cfg::MOLECULES_LIMIT);
            }

            // Sequentially copy the particles that fit
            for (int i = 0; i < writable; i++) {
                const int source_idx = start_idx + i;
                const int target_idx = target_start + i;
                auto new_pos = core::operations::offset::offset_position(sender_transfer->transferred_molecules.position[source_idx], direction);
				DomOps::Bounds::clamp_position(new_pos);
                // Copy the particle data with coordinate recomputation
				receiver_domain->molecules.position[target_idx] = new_pos;
                receiver_domain->molecules.copy_dynamics_from(sender_transfer->transferred_molecules, source_idx, target_idx);
            }
        }
    };

}