#pragma once

#include "data_set/structures/domain.h"
#include "shared_structures.h"
#include "core/substances/substances_data.h"


namespace particle_craft::domains_management::storage
{
    // Struct of parameters computed on the CPU
    struct FillDomainParams {
        int particles_count;        // Number of particles
        int particles_in_width;     // Particles across the width
        int particles_in_height;    // Particles across the height
        float particle_distance;    // Distance between particles
        float offset_x;             // X offset for centering
        float offset_y;             // Y offset for centering
        uint16_t particle_type;        // Particle type
        float velocity_magnitude;   // Velocity magnitude
        unsigned int seed;          // Seed for the random number generator
    };

    // Declaration of the global CUDA function
    __global__ void initialize_particles_kernel(data_set::Domain* domain, FillDomainParams params);

    // Class for filling a domain with particles in a hexagonal lattice
    class UniformDomainParticleFiller {
    public:
        // Method for computing the domain fill parameters. Public since the
        // bond lattice fill: its generate hook needs the SAME grid geometry
        // (w/h/count) the template fill used, to stamp lattice-neighbor bonds.
        static FillDomainParams calculate_fill_parameters(const core::shared::UniformFillStrategyParameters& parameters,
            const substances::SubstancesData& substances);

        // Method for filling a domain with particles
        static bool fill_domain(data_set::Domain* domain, const core::shared::UniformFillStrategyParameters& parameters,
            const substances::SubstancesData& substances);

        // The same fill from PRE-COMPUTED parameters (the bond lattice fill
        // computes the grid geometry itself and reuses it).
        static bool fill_domain(data_set::Domain* domain, const FillDomainParams& fillParams);
    };
}
