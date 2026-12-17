#pragma once

#include "core/common/global_position.h"
#include "core/domain_grid_rect.h"

namespace particle_craft::core::common {
    // Structure for passing camera info from Unity to the simulation
    struct CameraInfo {
        GlobalPosition centerPosition; // Camera center position in the world
        double viewportWidth;         // Width of the visible area in world units
        double viewportHeight;        // Height of the visible area in world units

        // Default constructor
        CameraInfo()
            : centerPosition(),
            viewportWidth(0.0),
            viewportHeight(0.0) {
        }

        // Constructor with parameters
        CameraInfo(const GlobalPosition& pos, double width, double height)
            : centerPosition(pos),
            viewportWidth(width),
            viewportHeight(height) {
        }

        // Constructor with detailed parameters
        CameraInfo(int2 domainPos, float2 localPos, double width, double height)
            : centerPosition(domainPos, localPos),
            viewportWidth(width),
            viewportHeight(height) {
        }

        // Constructor from world coordinates
        CameraInfo(double2 worldPosition, double width, double height)
            : centerPosition(worldPosition),
            viewportWidth(width),
            viewportHeight(height) {
        }

        // Get the world position
        double2 get_world_position() const {
            return centerPosition.to_world_position();
        }
    };

    // Domain rectangle covering the camera's viewport, expanded by
    // extraDomains. Lives with the camera (not on igw::GridRect): the grid
    // primitive belongs to the domain-system library and must not know
    // the camera (Block-4 boundary inversion).
    inline igw::GridRect grid_rect_for(const CameraInfo& cameraInfo, int extraDomains = 0) {
        const double2 worldPos = cameraInfo.get_world_position();

        // Bounds of the visible area in world coordinates
        const GlobalPosition minPos(make_double2(
            worldPos.x - cameraInfo.viewportWidth * 0.5,
            worldPos.y - cameraInfo.viewportHeight * 0.5));
        const GlobalPosition maxPos(make_double2(
            worldPos.x + cameraInfo.viewportWidth * 0.5,
            worldPos.y + cameraInfo.viewportHeight * 0.5));

        // The rectangle of domains that covers the visible area
        igw::GridRect rect(minPos.domainPosition, maxPos.domainPosition);
        return (extraDomains > 0) ? rect.expanded(extraDomains) : rect;
    }
}