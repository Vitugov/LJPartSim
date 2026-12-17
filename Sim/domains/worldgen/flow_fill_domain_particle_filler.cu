#include "domains/worldgen/flow_fill_domain_particle_filler.h"
#include "core/configs/domains_config.h"
#include "core/configs/simulation_core_config.h"
#include "core/configs/domains_config.h"
#include "core/configs/molecules_config.h"
#include "data_set/primitives/molecule_packing.h"
#include <cmath>
#include "gcore/cuda_error_check.h"

namespace particle_craft::domains_management::storage
{
    using ang_vel_t = data_set::ang_vel_t;
    using orient_t = data_set::orient_t;
    using lambda_t = data_set::lambda_t;

    __global__ void initialize_flow_particles_kernel(data_set::Domain* domain, FlowFillDomainParams params) {
        const int idx = blockIdx.x * blockDim.x + threadIdx.x;

        if (idx == 0) {
            domain->molecules_count = params.particles_count;
        }

        if (idx >= params.particles_count) return;

        // ======== Position in the hexagonal lattice (as in UniformFill) ========
        const int i = idx % params.particles_in_width;
        const int j = idx / params.particles_in_width;

        float x = i * params.particle_distance;
        float y = j * params.particle_distance * core::config::base::SQRT3_HALF;

        if (j % 2 == 0) {
            x += params.particle_distance * 0.5f;
        }

        domain->molecules.position[idx] = data_set::mol_pos_t(make_float2(x + params.offset_x, y + params.offset_y));

        domain->molecules.molecule_type_id[idx] =
            data_set::MolType::from_index(static_cast<uint16_t>(params.particle_type));

        domain->molecules.acceleration_x[idx] = 0;
        domain->molecules.acceleration_y[idx] = 0;
        domain->molecules.angular_acceleration[idx] = 0;
        domain->molecules.angular_velocity[idx] = ang_vel_t(0.0f);
        domain->molecules.orientation[idx] = orient_t(0.0f);
        domain->molecules.lambda[idx] = lambda_t();
        domain->molecules.tracked_id[idx] = 0;
        domain->molecules.e_int[idx] = 0;

        // ======== Directional flow: the same velocity for all particles ========
        domain->molecules.velocity[idx] = make_float2(params.velocity_x, params.velocity_y);
    }

    FlowFillDomainParams FlowFillDomainParticleFiller::calculate_fill_parameters(const core::shared::FlowFillStrategyParameters& parameters,
        const substances::SubstancesData& substances) {
        FlowFillDomainParams fillParams;

        // densityFactor in (0,1] — fraction of the substance's hex close-pack density
        // (same convention as UniformFill; both fillers share the packing math).
        const float spacing = packing::molecule_spacing(substances, parameters.particleType);
        fillParams.particle_distance = packing::fill_distance_for_factor(spacing, parameters.densityFactor);
        const float indent = fillParams.particle_distance * 0.25f;

        const float effective_width = core::config::domains::WIDTH_F - 2 * indent;
        const float effective_height = core::config::domains::HEIGHT_F - 2 * indent * core::config::base::SQRT3_HALF;

        fillParams.particles_in_width = static_cast<int>(effective_width / fillParams.particle_distance);
        fillParams.particles_in_height = static_cast<int>(effective_height / (fillParams.particle_distance * core::config::base::SQRT3_HALF));
        fillParams.particles_count = fillParams.particles_in_width * fillParams.particles_in_height;

        const float margin = fillParams.particle_distance * 0.5f;
        fillParams.offset_x = fmaxf((core::config::domains::WIDTH_F - fillParams.particles_in_width * fillParams.particle_distance) * 0.5f, margin);
        fillParams.offset_y = fmaxf((core::config::domains::HEIGHT_F - fillParams.particles_in_height * fillParams.particle_distance * core::config::base::SQRT3_HALF) * 0.5f, margin);

        fillParams.particle_type = static_cast<uint16_t>(parameters.particleType);

        // Precompute the flow direction: (vx, vy) = flowSpeed × (cos θ, sin θ).
        // direction in radians, 0 = +X, π/2 = +Y (Unity 2D / standard math convention).
        fillParams.velocity_x = parameters.flowSpeed * cosf(parameters.direction);
        fillParams.velocity_y = parameters.flowSpeed * sinf(parameters.direction);

        return fillParams;
    }

    bool FlowFillDomainParticleFiller::fill_domain(data_set::Domain* domain, const core::shared::FlowFillStrategyParameters& parameters,
        const substances::SubstancesData& substances) {
        if (domain == nullptr) return false;

        if (parameters.densityFactor < 1e-6f) {
            return true;
        }

        const FlowFillDomainParams fillParams = calculate_fill_parameters(parameters, substances);
        printf("FlowFill: type = %d, densityFactor = %f, flowSpeed = %f, direction = %f rad (vx=%f vy=%f)\n",
            parameters.particleType,
            parameters.densityFactor,
            parameters.flowSpeed,
            parameters.direction,
            fillParams.velocity_x,
            fillParams.velocity_y);

        if (fillParams.particle_distance <= 0.0f || fillParams.particles_count <= 0) {
            return true;
        }

        constexpr int blockSize = 256;
        const int gridSize = (fillParams.particles_count + blockSize - 1) / blockSize;

        initialize_flow_particles_kernel<<<gridSize, blockSize>>>(domain, fillParams);
        CHECK_CUDA_ERROR(cudaGetLastError());

        CHECK_CUDA_ERROR(cudaDeviceSynchronize());

        return true;
    }
}
