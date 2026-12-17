#pragma once

#include "data_set/structures/base_types_declaration.h"

namespace particle_craft::data_set {
    template<int N>
    struct Molecules {

        mol_pos_t   position            [N];
        vel_t       velocity            [N];
        // D2: int32 fixed-point accumulators (same 4-byte footprint as the old
        // floats — no interop, transfer or save-format impact; copy_from stays
        // bitwise). See accel_accum_t in base_types_declaration.h.
        accel_accum_t acceleration_x      [N];
        accel_accum_t acceleration_y      [N];
        orient_t    orientation         [N];
        ang_vel_t   angular_velocity    [N];
        accel_accum_t angular_acceleration[N];
        MolType     molecule_type_id    [N];
		lambda_t	lambda              [N];
        tracked_id_t tracked_id         [N];
        e_int_t     e_int               [N];

        // Copies all fields except position from source[source_idx] into this[target_idx]
        template<int M>
        __device__ __forceinline__
        void copy_dynamics_from(const Molecules<M>& source, int source_idx, int target_idx) {
            velocity[target_idx]             = source.velocity[source_idx];
            acceleration_x[target_idx]       = source.acceleration_x[source_idx];
            acceleration_y[target_idx]       = source.acceleration_y[source_idx];
            orientation[target_idx]          = source.orientation[source_idx];
            angular_velocity[target_idx]     = source.angular_velocity[source_idx];
            angular_acceleration[target_idx] = source.angular_acceleration[source_idx];
            molecule_type_id[target_idx]     = source.molecule_type_id[source_idx];
            lambda[target_idx]               = source.lambda[source_idx];
            tracked_id[target_idx]           = source.tracked_id[source_idx];
            e_int[target_idx]                = source.e_int[source_idx];
        }

        // Copies all fields including position from source[source_idx] into this[target_idx]
        template<int M>
        __device__ __forceinline__
        void copy_from(const Molecules<M>& source, int source_idx, int target_idx) {
            position[target_idx] = source.position[source_idx];
            copy_dynamics_from(source, source_idx, target_idx);
        }
    };

    struct __align__(128) Domain {
        Molecules<molecules_config::PER_DOMAIN_LIMIT> molecules;
        uint32_t molecules_count;
        // v2 energymeter flow slot (owner 2026-07-16): cumulative thermostat
        // work booked at the rescale site (meter quanta 2^-24, ledger door in
        // measurement_workspace.h). Lives in the DOMAIN — the structure that
        // survives paging and saves — so the flow follows its molecules;
        // zeroed by the meter reset over the ACTIVE set at SetEnergyMeter.
        // Caveat (accepted): a domain paged in from an OLDER metered session
        // carries its stale flow — the balance gates live on const-active
        // zones, which never page.
        long long meter_w_thermostat;
        // Ф′ fade-shortfall flow slot (owner 2026-07-22), under Б′ a PURE
        // TRIPWIRE: NOTHING feeds it — the Д10 clamp/injection is dead, the
        // latch stall DEFERS an unpayable step instead (BOND_PHASE_STALL).
        // The meter column u_fade_shortfall must read identically 0; any
        // nonzero value is a BUG, not a named regime (plan §4). The slot and
        // column stay so the tripwire is measurable. Same lifecycle and
        // caveats as meter_w_thermostat above.
        long long meter_fade_shortfall;
        // mech v2 drive flow slot (step 3): cumulative work of the body drive
        // regulators, booked in BodyResolve for the body's FIRST payload
        // (one booking per body — the inter-layer transfer itself is already
        // flagged WFLAG_MECH). Same ledger door, lifecycle and caveats as
        // meter_w_thermostat above; feeds the existing W_W_MECH column.
        long long meter_w_mech;
    };

    static_assert(sizeof(Domain) % 128 == 0, "Domain must be 128-byte aligned");
    // The flow slots live inside the tail 128-byte alignment block: adding one
    // must NOT change the content block size (saves/goldens byte compatibility
    // — the silent-size-change trap class). Pinned to the measured pre-Ф′
    // value; if this fires, the save format changed and that must be a
    // DECISION, not a side effect.
    static_assert(sizeof(Domain) == 92288,
        "sizeof(Domain) drifted — the content block/save format changed");
}
