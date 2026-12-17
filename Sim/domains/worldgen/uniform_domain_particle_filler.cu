//uniform_domain_particle_filler.cu

#include "domains/worldgen/uniform_domain_particle_filler.h"
#include "core/configs/domains_config.h"
#include "core/configs/simulation_core_config.h"
#include "core/configs/domains_config.h"
#include "core/configs/molecules_config.h"
#include "data_set/primitives/molecule_packing.h"
#include <cmath>
#include <ctime>
#include "gcore/cuda_error_check.h"

namespace particle_craft::domains_management::storage
{
	using ang_vel_t = data_set::ang_vel_t;
	using orient_t = data_set::orient_t;
	using lambda_t = data_set::lambda_t;
    // CUDA kernel for initializing particles (positions, velocities, types)
    __global__ void initialize_particles_kernel(data_set::Domain* domain, FillDomainParams params) {
        const int idx = blockIdx.x * blockDim.x + threadIdx.x;

        // Update the particle counter in the first thread
        if (idx == 0) {
            domain->molecules_count = params.particles_count;
        }

        if (idx >= params.particles_count) return;

        // ======== Initialization of positions and types ========

        // Determine the position in the hexagonal lattice
        const int i = idx % params.particles_in_width;
        const int j = idx / params.particles_in_width;

        float x = i * params.particle_distance;
        float y = j * params.particle_distance * core::config::base::SQRT3_HALF;

        // For even rows shift x by half the distance
        if (j % 2 == 0) {
            x += params.particle_distance * 0.5f;
        }

        // Set the position taking the offset into account
        domain->molecules.position[idx] = data_set::mol_pos_t(make_float2(x + params.offset_x, y + params.offset_y));

        // Set the particle type
        domain->molecules.molecule_type_id[idx] =
            data_set::MolType::from_index(static_cast<uint16_t>(params.particle_type));

        // Initialize the acceleration to zero
        domain->molecules.acceleration_x[idx] = 0;
        domain->molecules.acceleration_y[idx] = 0;
		domain->molecules.angular_acceleration[idx] = 0;
		domain->molecules.angular_velocity[idx] = ang_vel_t(0.0f);
		domain->molecules.orientation[idx] = orient_t(0.0f);
		domain->molecules.lambda[idx] = lambda_t();
		domain->molecules.tracked_id[idx] = 0;
		domain->molecules.e_int[idx] = 0;

        // ======== Initialization of velocities ========

        unsigned int hash = params.seed + idx;
        hash = ((hash >> 16) ^ hash) * 0x45d9f3b;
        hash = ((hash >> 16) ^ hash) * 0x45d9f3b;
        hash = (hash >> 16) ^ hash;

        // Convert to an angle from 0 to 2*PI
        const float angle = static_cast<float>(hash % 628318) / 100000.0f; // 628318 = 2*PI*100000

        // Compute the velocity components with the given magnitude
        float sin_val, cos_val;
        __sincosf(angle, &sin_val, &cos_val);
        const float vx = params.velocity_magnitude * cos_val;
        const float vy = params.velocity_magnitude * sin_val;

        // Set the velocity
        domain->molecules.velocity[idx] = make_float2(vx, vy);
    }

    // Method for computing the domain fill parameters
    FillDomainParams UniformDomainParticleFiller::calculate_fill_parameters(const core::shared::UniformFillStrategyParameters& parameters,
        const substances::SubstancesData& substances) {
        FillDomainParams fillParams;

        // densityFactor in (0,1] is a fraction of the substance's hex close-pack density.
        // factor=1 -> nearest-neighbor distance == spacing (same packing the draw tool uses);
        // the result is clamped so the achieved density never exceeds FILL_DENSITY_LIMIT.
        const float spacing = packing::molecule_spacing(substances, parameters.particleType);
        fillParams.particle_distance = packing::fill_distance_for_factor(spacing, parameters.densityFactor);
        const float indent = fillParams.particle_distance * 0.25f;

        // Compute the number of particles
        const float effective_width = core::config::domains::WIDTH_F - 2 * indent; // accounting for the indents
        const float effective_height = core::config::domains::HEIGHT_F - 2 * indent * core::config::base::SQRT3_HALF;

        fillParams.particles_in_width = static_cast<int>(effective_width / fillParams.particle_distance);
        fillParams.particles_in_height = static_cast<int>(effective_height / (fillParams.particle_distance * core::config::base::SQRT3_HALF));
        //fillParams.particles_in_height = static_cast<int>(effective_height / (fillParams.particle_distance * core::config::base::SQRT3_HALF) / 2);

        fillParams.particles_count = fillParams.particles_in_width * fillParams.particles_in_height;

        // Offset for centering the lattice
        const float margin = fillParams.particle_distance * 0.5f;
        fillParams.offset_x = fmaxf((core::config::domains::WIDTH_F - fillParams.particles_in_width * fillParams.particle_distance) * 0.5f, margin);
        fillParams.offset_y = fmaxf((core::config::domains::HEIGHT_F - fillParams.particles_in_height * fillParams.particle_distance * core::config::base::SQRT3_HALF) * 0.5f, margin);
        //fillParams.offset_y = core::config::domains::HEIGHT / 2.0f;

        // Particle parameters
        fillParams.particle_type = static_cast<uint16_t>(parameters.particleType);
        fillParams.velocity_magnitude = parameters.temperatureFactor;
        // Client-supplied seed makes the fill reproducible. seed == 0 keeps the old
        // behavior (derive from wall-clock time -> a different random fill every run).
        fillParams.seed = (parameters.seed != 0u)
            ? parameters.seed
            : static_cast<unsigned int>(time(nullptr));

        return fillParams;
    }

    // Method for filling a domain with particles
    bool UniformDomainParticleFiller::fill_domain(data_set::Domain* domain, const core::shared::UniformFillStrategyParameters& parameters,
        const substances::SubstancesData& substances) {
        if (domain == nullptr) {
            return false;
        }

        // Empty density factor — the domain is already initialized empty, nothing to fill
        if (parameters.densityFactor < 1e-6f) {
            return true;
        }

        // Compute the fill parameters on the CPU
        const FillDomainParams fillParams = calculate_fill_parameters(parameters, substances);
        printf("type = %d, densityFactor = %f, temp = %f\n",
            parameters.particleType,
            parameters.densityFactor,
            parameters.temperatureFactor);
        // Invalid spacing (unknown type) or zero particle count — the domain remains empty
        if (fillParams.particle_distance <= 0.0f || fillParams.particles_count <= 0) {
            return true;
        }

        return fill_domain(domain, fillParams);
    }

    bool UniformDomainParticleFiller::fill_domain(data_set::Domain* domain,
        const FillDomainParams& fillParams) {
        if (domain == nullptr) {
            return false;
        }
        // Invalid spacing (unknown type) or zero particle count — the domain remains empty
        if (fillParams.particle_distance <= 0.0f || fillParams.particles_count <= 0) {
            return true;
        }

        // Launch the kernel to initialize the particles
        constexpr int blockSize = 256;
        const int gridSize = (fillParams.particles_count + blockSize - 1) / blockSize;

        initialize_particles_kernel << <gridSize, blockSize >> > (domain, fillParams);
        CHECK_CUDA_ERROR(cudaGetLastError());

        // Synchronize the kernel execution
        CHECK_CUDA_ERROR(cudaDeviceSynchronize());

        return true;
    }
}