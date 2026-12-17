#pragma once

#include <cuda_runtime.h>
#include "core/configs/domains_config.h"

namespace particle_craft::core::common {
    // Structure representing a global position in the simulation world
    // Consists of a domain index and a local position inside the domain
    struct GlobalPosition {
        int2 domainPosition;      // Domain position (domain index in the domain grid)
        float2 localPosition;     // Local position inside the domain in absolute units

        // Default constructor
        GlobalPosition()
            : domainPosition(make_int2(0, 0)),
            localPosition(make_float2(0.0f, 0.0f)) {
        }

        // Parameterized constructor
        GlobalPosition(int2 domain, float2 local)
            : domainPosition(domain),
            localPosition(local) {
        }

        // Constructor from world coordinates
        GlobalPosition(double2 worldPosition) {

            // Compute the domain index
            domainPosition.x = static_cast<int>(floor(worldPosition.x * config::domains::WIDTH_INV));
            domainPosition.y = static_cast<int>(floor(worldPosition.y * config::domains::HEIGHT_INV));

            // Compute the local position inside the domain
            localPosition.x = static_cast<float>(worldPosition.x - domainPosition.x * config::domains::WIDTH);
            localPosition.y = static_cast<float>(worldPosition.y - domainPosition.y * config::domains::HEIGHT);
        }

        // Conversion to world coordinates
        double2 to_world_position() const {

            double worldX = domainPosition.x * config::domains::WIDTH + static_cast<double>(localPosition.x);
            double worldY = domainPosition.y * config::domains::HEIGHT + static_cast<double>(localPosition.y);

            return make_double2(worldX, worldY);
        }
    };
}