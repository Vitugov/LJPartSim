#pragma once

#include <cuda_runtime.h>
#include "core/common/float2_operations.h"
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/physics_aliases.h"
#include "physics/helpers/acceleration_helpers.cuh"
#include "core/log/loop_bound_check.cuh"

namespace particle_craft::physics_engine::molecules::integration {

    // ============================================================================
    // Leapfrog integrator (Kick-Drift)
    // Velocities are stored at the half step: v(t+dt/2)
    // Scheme: v(t+dt/2) = v(t-dt/2) + a(t)*dt  (kick)
    //        x(t+dt)   = x(t) + v(t+dt/2)*dt  (drift)
    //
    // Frozen-skin paging boundary (docs/domain_paging_boundary_design.md §3.A):
    // a molecule sitting in the outer FROZEN_SKIN_CHUNKS chunks on a side that has no
    // neighbour (paging seam / container edge) is pinned -- its stored v/x/orientation
    // are left untouched so the skin stays consistent with frozen storage and the live
    // interior never overlaps it on page-in. The freeze is a pure integrator-side
    // concern (the LJ hot path treats skin sites as ordinary force sources); it is
    // derived on the fly from the chunk coordinates + the missing-neighbour mask, so
    // nothing is stored or maintained across frames.
    // ============================================================================
    struct LeapfrogIntegrationOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal,
            DomOps::Cfg::MOLECULES_LIMIT>;

        using Shmem = SharedLayout<
            Slot<data_set::PhysicsConstantsLookup>>;                    // 0: sh_physics_constants
        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;
        static constexpr int BLOCK_SIZE = 256;

        // Frozen-skin mask/thresholds/predicate live in frozen_skin.cuh (5l):
        // shared with the content editor (spawn/remove are forbidden in the skin).

        __device__ __forceinline__
        static void process(const Data& data, const int domains_count)
        {
            const int domain_idx = GridMap::domain_idx();

            data_set::Domain* domain = data.get_domain(domain_idx);
            if (domain == nullptr) return;

            const int molecules_count = domain->molecules_count;

            const int thread_idx = GridMap::thread_in_block_idx();
            const int stride = GridMap::block_size();

            // ============================================================
            // STAGE 1: Load lookups + frozen-skin side mask into shared memory
            // ============================================================
            extern __shared__ char shared_mem[];
            data_set::PhysicsConstantsLookup* sh_physics_constants = Shmem::get<0>(shared_mem);

            sh_physics_constants->load_from(data.lookup_tables.physics_constants.ptr,
                                            thread_idx, blockDim.x);

            // Frozen-skin sides packed into one word and broadcast to the whole block:
            // a missing neighbour means that side is a paging seam / container edge whose
            // outer chunks must freeze. Filled by one thread, read by all after the
            // existing barrier (interior domains resolve to skin == 0 -> never frozen).
            __shared__ uint32_t sh_skin;
            if (thread_idx == 0) {
                sh_skin = frozen_skin::build_side_mask(data.domains_neighbors[domain_idx],
                                                       data.open_boundary);
            }

            __syncthreads();

            const uint32_t skin = sh_skin;   // 1x LDS.32, broadcast into a register

            // ============================================================
            // STAGE 2: Leapfrog integration (frozen skin molecules skip kick/drift)
            // ============================================================
            PC_SAFE_LOOP_BOUND(n_mol, thread_idx == 0, data.gpu_log, domain_idx,
                molecules_count, DomOps::Cfg::MOLECULES_LIMIT, core::log::LBS_MOL_INTEGRATION_1);
            for (int mol_idx = thread_idx; mol_idx < n_mol; mol_idx += stride)
            {
                // Position is needed both for the freeze test (its chunk) and the drift.
                float2 position = domain->molecules.position[mol_idx];
                const char2 chunk_coords = DomOps::Grid::pos_to_chunk_coords_raw(position);

                // Live molecules only: read dynamics, kick + drift, write back. Frozen
                // skin molecules keep their stored v/x/orientation untouched. The branch
                // is uniform in interior domains (skin == 0 -> always taken) and in
                // fully-frozen skin warps (always skipped); it only diverges on the few
                // chunk-zone seams. This is a cold kernel (LJ is the hot path), so the
                // store + math savings on whole frozen warps outweigh that.
                if (!frozen_skin::is_frozen(skin, chunk_coords))
                {
                    const uint16_t mol_type = domain->molecules.molecule_type_id[mol_idx].index();

                    // 2.1. Accelerations from the Domain (written by LJ Interaction).
                    // D2: decode from the int32 fixed-point accumulators; the
                    // existing full-sum clamp stays — it absorbs the bounded
                    // (<=16 contributions) overshoot of per-contribution clamping.
                    float2 acc = clamp_acceleration(decode_accel(make_int2(
                        domain->molecules.acceleration_x[mol_idx],
                        domain->molecules.acceleration_y[mol_idx])),
                        data.gpu_log, static_cast<uint32_t>(domain_idx), static_cast<uint32_t>(mol_idx));
                    // F6: 2D gravity vector. The NEW x-term is guarded so the
                    // dormant path (gx == 0) stays bit-identical with the old
                    // scalar arithmetic (incl. the -0.0 sign edge of x += 0.0f);
                    // the y-term is unconditional, exactly like today.
                    const float2 gravity = sh_physics_constants->get_gravity();
                    if (gravity.x != 0.0f) acc.x += gravity.x;
                    acc.y += gravity.y;
                    float ang_acc = clamp_angular_acceleration(
                        decode_ang_accel(domain->molecules.angular_acceleration[mol_idx]));

                    float2 velocity = domain->molecules.velocity[mol_idx];
                    float angular_velocity = domain->molecules.angular_velocity[mol_idx].to_float();
                    data_set::orient_t orientation = domain->molecules.orientation[mol_idx];

                    // 2.2. Leapfrog Kick: v(t+dt/2) = v(t-dt/2) + a(t)*dt
                    velocity += acc * core::config::base::TIME_STEP;
                    angular_velocity += ang_acc * core::config::base::TIME_STEP;

                    // 2.3. Clamp velocities
                    float v_mag_sq = velocity.x * velocity.x + velocity.y * velocity.y;
                    if (v_mag_sq > core::config::physics::VELOCITY_LIMIT_SQ) {
                        const float inv_v_mag = rsqrtf(v_mag_sq);
                        velocity *= (core::config::physics::VELOCITY_LIMIT * inv_v_mag);
                        v_mag_sq = core::config::physics::VELOCITY_LIMIT_SQ;
                    }

                    angular_velocity = fminf(fabsf(angular_velocity), core::config::molecules::ANGULAR_VELOCITY_LIMIT)
                                       * copysignf(1.0f, angular_velocity);

                    // 2.4. Combined check (conservative estimate)
                    // Per molecule, global type: one catalog read (the old
                    // [TYPES_LIMIT] shared slot is gone with the palette switch).
                    const float r_max = data.lookup_tables.catalog.max_lj_radius_of(mol_type);
                    const float v_linear = sqrtf(v_mag_sq);
                    const float v_max_estimate = v_linear + fabsf(angular_velocity) * r_max;

                    if (v_max_estimate > core::config::physics::VELOCITY_LIMIT) {
                        const float inv_v_max = __frcp_rn(v_max_estimate);
                        const float scale = core::config::physics::VELOCITY_LIMIT * inv_v_max;

                        velocity *= scale;
                        angular_velocity *= scale;
                    }

                    // 2.5. Leapfrog Drift: x(t+dt) = x(t) + v(t+dt/2)*dt
                    position += velocity * core::config::base::TIME_STEP;
                    orientation.rotate_by_velocity(angular_velocity, core::config::base::TIME_STEP);

                    // 2.6. Write the results back to the Domain
                    domain->molecules.velocity[mol_idx] = velocity;
                    domain->molecules.angular_velocity[mol_idx] = data_set::ang_vel_t(angular_velocity);

                    domain->molecules.position[mol_idx] = position;
                    domain->molecules.orientation[mol_idx] = orientation;
                }

                // (2.7 zeroing MOVED to the start of each narrow iteration —
                // ZeroAccumulatorsOperation, tracked design §6.1: the last
                // iteration's accelerations survive the update boundary for
                // the head tunnel weigh; frozen molecules stay covered there.)
            }
        }
    };
}
