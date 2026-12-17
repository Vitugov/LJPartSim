#pragma once

#include "data_set/structures/domain.h"
#include "shared_structures.h"
#include "core/substances/substances_data.h"


namespace particle_craft::domains_management::storage
{
    // Fill parameters for FlowFillStrategy.
    // Difference from FillDomainParams (UniformFill): instead of a random direction
    // velocity_magnitude × random_angle, all particles have the same velocity
    // (velocity_x, velocity_y) — precomputed from flowSpeed × (cos θ, sin θ).
    struct FlowFillDomainParams {
        int particles_count;
        int particles_in_width;
        int particles_in_height;
        float particle_distance;
        float offset_x;
        float offset_y;
        uint16_t particle_type;
        float velocity_x;
        float velocity_y;
    };

    __global__ void initialize_flow_particles_kernel(data_set::Domain* domain, FlowFillDomainParams params);

    // Fills the domain with particles in a hexagonal lattice with the same velocity
    // and direction for all particles (directional flow).
    class FlowFillDomainParticleFiller {
    private:
        static FlowFillDomainParams calculate_fill_parameters(const core::shared::FlowFillStrategyParameters& parameters,
            const substances::SubstancesData& substances);

    public:
        static bool fill_domain(data_set::Domain* domain, const core::shared::FlowFillStrategyParameters& parameters,
            const substances::SubstancesData& substances);
    };
}
