#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/helpers/domains_tiling.h"
#include "physics/bond/bond_obituary.cuh"   // S3: death points publish obituaries

namespace particle_craft::physics_engine::molecules::preparation::transfer {

    // ========================================================================
    // Fused transfer preparation: the former Cleaning -> CollectLeaving ->
    // BuildTransferData trio in ONE per-domain launch.
    //
    // Why (NCU, 2026-07-09): every (1, 2025) launch in prep pays a ~12-13 us
    // grid-wave floor regardless of payload, and CollectLeaving paid it x3-4
    // by launching (4, 2025) blocks over the SLOT limit (its duration was flat
    // across densities — wave-bound, not work-bound). All three stages are
    // strictly domain-local (each block touches only its own workspace; the
    // only cross-domain hop, TransferMolecules, stays a SEPARATE launch = the
    // global "all senders finished" barrier), so one block per domain with
    // __syncthreads between stages does the same work for a single launch
    // floor. Per stage:
    //   flags   — leave_flags[i] for EVERY slot in one pass: is_outside for
    //             residents, false past molecules_count (arrivals appended by
    //             TransferMolecules inherit clean flags, exactly as with the
    //             old Cleaning wipe; the mech post-transfer hook contract —
    //             "every flag reassigned before it may set its own" — holds);
    //   collect — a leaving resident reserves a compacted slot (shared
    //             counter: the block IS the domain) and bumps its direction's
    //             histogram bin (the old BuildTransferData counting loop,
    //             fused into the reservation);
    //   build   — thread-0 prefix over directions + the grouped copy into the
    //             transfer buffer (the old BuildTransferData tail, verbatim).
    //
    // The leave list keeps its arrival order (as before the fusion): the
    // chunk sort canonicalizes the receiver's layout by state bits (D1), so
    // the order is not a determinism surface. total_leaves_count is bounded
    // by construction here (private shared counter with rollback), which is
    // why the old PC_SAFE_LOOP_BOUND guards on the global value are gone.
    //
    // Open-boundary vanish path: leaving toward a missing neighbour is the
    // NORMAL exit — the leave flag alone makes the chunk sort compact the
    // molecule out; no transfer slot is reserved (no false pressure on
    // PER_DOMAIN_TRANSFER_LIMIT under outward flow) and no anomaly is logged.
    // In the closed world this cannot happen off the frozen skin, and the
    // thread-0 stage keeps counting it loudly (MOL_LEAVE_NO_RECEIVER).
    //
    // Capacity: overflow of the leave list rolls the reservation back and
    // logs CAP_OVERFLOW_LEAVE_LIST. NOTE: the molecule keeps leave_flags ==
    // true but gets no transfer slot — the chunk sort compacts it out and no
    // receiver pulls it, i.e. overflow LOSES the molecule (same class as
    // MOL_LEAVE_NO_RECEIVER). The marker makes that observable; fixing the
    // policy is a physics-track decision, not this kernel's.
    // ========================================================================
    struct PrepareTransferOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal,
            DomOps::Cfg::MOLECULES_LIMIT>;

        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
            (igw::directions::COUNT * 2 + 1) * sizeof(int); // local_counts[] + current_positions[] + leaves_count

        static constexpr int BLOCK_SIZE = 128;

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
    	{
            const int domain_idx = GridMap::domain_idx();
            data_set::Domain* domain = data.get_domain(domain_idx);
            if (domain == nullptr) return;

            data_set::MoleculesTransferHelper* transfer_helper =
                &data.workspaces.workspace(domain_idx)->molecules_data.transfer_helper;
            data_set::MoleculesTransfer* transfer =
                &data.workspaces.workspace(domain_idx)->molecules_data.transfer;

            __shared__ int local_counts[igw::directions::COUNT];
            __shared__ int current_positions[igw::directions::COUNT];
            __shared__ int leaves_count;

            const int thread_idx = GridMap::thread_in_block_idx();
            const int stride = GridMap::block_size();

            if (thread_idx < igw::directions::COUNT) {
                local_counts[thread_idx] = 0;
            }
            if (thread_idx == 0) {
                leaves_count = 0;
            }
            __syncthreads();

            // Stage 1: flags for every slot; leaving residents reserve a slot
            // and bump their direction bin.
            const int particles_count = domain->molecules_count;
            for (int i = thread_idx; i < DomOps::Cfg::MOLECULES_LIMIT; i += stride) {
                if (i >= particles_count) {
                    transfer_helper->leave_flags[i] = false;
                    continue;
                }

                const float2 pos = domain->molecules.position[i];
                const bool is_outside = DomOps::Bounds::is_outside(pos);
                transfer_helper->leave_flags[i] = is_outside;
                if (!is_outside) continue;

                const int direction = tiling::compute_direction(pos);

                if (data.open_boundary != 0
                    && !data.domains_neighbors[domain_idx].has_neighbor[direction]) {
                    // S3 death point: the open-boundary exit deletes the
                    // molecule (flag set, no slot) — publish its obituary so
                    // the partners' half-records drop instead of sleeping.
                    bond::publish_obituaries(data.workspaces, data.domain_accessor,
                        domain_idx, i, data.gpu_log);
                    continue;
                }

                const int slot = atomicAdd(&leaves_count, 1);
                if (slot >= core::config::molecules::PER_DOMAIN_TRANSFER_LIMIT) {
                    atomicAdd(&leaves_count, -1);
                    data.gpu_log.push_fields(core::log::CAP_OVERFLOW_LEAVE_LIST,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(i),
                        static_cast<uint32_t>(core::config::molecules::PER_DOMAIN_TRANSFER_LIMIT),
                        0u);
                    // S3 death point: leave-list overflow LOSES the molecule
                    // (see the capacity note above) — obituary published.
                    bond::publish_obituaries(data.workspaces, data.domain_accessor,
                        domain_idx, i, data.gpu_log);
                    continue;
                }
                transfer_helper->leave_ids[slot] = static_cast<uint16_t>(i);
                transfer_helper->directions[slot] = static_cast<int8_t>(direction);
                atomicAdd(&local_counts[direction], 1);
            }
            __syncthreads();

            const int total_leaves = leaves_count;

            // Stage 2: thread zero publishes the count and computes
            // leave_start[] / leave_count[].
            if (thread_idx == 0) {
                transfer_helper->total_leaves_count = total_leaves;

                // Bond-phase artifact (bond_storage_plan §2): the pre-transfer
                // count — the residents/arrivals boundary for the bond scatter.
                if (data.workspaces.m_bond_off != 0) {
                    data.workspaces.workspace(domain_idx)->molecules_data
                        .pretransfer_count = particles_count;
                }

                transfer->leave_start[0] = 0;
                transfer->leave_count[0] = local_counts[0];
                current_positions[0] = 0;

                for (int dir = 1; dir < igw::directions::COUNT; dir++) {
                    transfer->leave_start[dir] = transfer->leave_start[dir - 1] + local_counts[dir - 1];
                    transfer->leave_count[dir] = local_counts[dir];
                    current_positions[dir] = transfer->leave_start[dir];
                }

                // 7a step 1 (L6 observability): a batch pointing at a direction
                // with no receiver is silently LOST — nobody pulls it, and the
                // chunk sort compacts the molecules out of the sender. The
                // cardinal frozen skin cannot stop diagonal exits at concave
                // corners; count every loss loudly while the skin-extension
                // decision is open. Cold path, thread 0 only.
                // Open-boundary mode: vanishing outward is the NORMAL exit (and
                // stage 1 reserves no slot for it) — closed world only.
                if (data.open_boundary == 0) {
                    const auto& hn = data.domains_neighbors[domain_idx].has_neighbor;
                    uint32_t hn_mask = 0;
                    for (int dir = 0; dir < igw::directions::COUNT; dir++) {
                        hn_mask |= static_cast<uint32_t>(hn[dir] ? 1u : 0u) << dir;
                    }
                    for (int dir = 0; dir < igw::directions::COUNT; dir++) {
                        if (local_counts[dir] > 0 && !hn[dir]) {
                            data.gpu_log.push_fields(core::log::MOL_LEAVE_NO_RECEIVER,
                                data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                                static_cast<uint32_t>(dir),
                                static_cast<uint32_t>(local_counts[dir]),
                                hn_mask);
                            // S3 death point: nobody pulls this direction —
                            // the batch is LOST; publish every member's
                            // obituary (cold path, thread 0, serial).
                            for (int s = 0; s < total_leaves; ++s) {
                                if (transfer_helper->directions[s] != static_cast<int8_t>(dir))
                                    continue;
                                bond::publish_obituaries(data.workspaces,
                                    data.domain_accessor, domain_idx,
                                    transfer_helper->leave_ids[s], data.gpu_log);
                            }
                        }
                    }
                }
            }
            __syncthreads();

            // Stage 3: copy particle data grouped by direction.
            for (int i = thread_idx; i < total_leaves; i += stride) {
                const int particle_idx = transfer_helper->leave_ids[i];
                const int8_t direction = transfer_helper->directions[i];

                const int target_pos = atomicAdd(&current_positions[direction], 1);

                transfer->transferred_molecules.copy_from(domain->molecules, particle_idx, target_pos);

                // Bond-phase artifact (bond_storage_plan §2): remember the
                // atomic draw — bond packages must land at the SAME buffer
                // positions so the receiver's linear correspondence holds.
                if (data.workspaces.m_bond_off != 0) {
                    transfer_helper->buffer_pos[i] = static_cast<uint16_t>(target_pos);
                }
            }
        }
    };
}
