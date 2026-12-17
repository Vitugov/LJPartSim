#pragma once

#include "core/directions_operations.h"
#include "active/domain_neighbors.h"
#include "physics/physics_aliases.h"

/**
 * Domain tiling utilities: determining the direction in which a
 * particle exits the domain boundaries and interacting with igw::DomainNeighbors.
 */
namespace particle_craft::physics_engine::tiling
{
    /**
     * Computes the exit direction from the domain for the given position
     * @param pos Particle position in the domain's world coordinates
     * @return Direction index (0-8, where 4=SELF if inside the domain)
     */
    __device__ __host__ __forceinline__
    int compute_direction(const float2 pos)
    {
        const char2 direction_vector = DomOps::Bounds::get_direction(pos);
        return igw::directions::idx_from_vec(direction_vector);
    }

    /**
     * Checks whether there is a neighbor in the direction the particle exits the domain boundaries
     * IMPORTANT: This method is intended ONLY for positions outside the domain boundaries!
     * @param pos Particle position OUTSIDE the domain boundaries
     * @param neighbors Information about the domain's neighbors
     * @return true if there is a neighbor in the particle's exit direction
     */
    __device__ __host__ __forceinline__
    bool has_neighbor(const float2 pos, const igw::DomainNeighbors& neighbors)
    {
        return neighbors.has_neighbor[compute_direction(pos)];
    }

    /**
     * Checks whether the particle needs to be reflected off the domain boundaries
     * @param pos Particle position
     * @param neighbors Information about the domain's neighbors
     * @return true if reflection is needed (particle is outside the boundaries and there is no neighbor)
     * UNUSED/LEGACY: the reflection kernel was removed in 0abd213 (the closed
     * world bounces off the frozen-skin LJ cores; the open world vanishes the
     * molecule). Kept as documentation of the old boundary predicate.
     */
    __device__ __host__ __forceinline__
    bool needs_reflection(const float2 pos, const igw::DomainNeighbors& neighbors)
    {
        return DomOps::Bounds::is_outside(pos) && !has_neighbor(pos, neighbors);
    }
}
