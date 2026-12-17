#pragma once


#include <cuda_runtime.h>
#include <vector>

namespace igw
{
            // Rectangle in an integer grid (domains, regions, etc.)
            struct GridRect {
                int2 minCorner;  // Minimum coordinates (bottom-left corner)
                int2 maxCorner;  // Maximum coordinates (top-right corner)

                // Default constructor
                GridRect() : minCorner(make_int2(0, 0)), maxCorner(make_int2(0, 0)) {}

                // Parameterized constructor
                GridRect(int2 min, int2 max) : minCorner(min), maxCorner(max) {}

                // (Block-4 boundary) The CameraInfo-based constructor moved out:
                // GridRect is a library-side primitive and must not know the
                // camera — see grid_rect_for(camera, extra) in camera_info.h.

                // Static method for computing the rectangle width
                static int calculateWidth(int x_min, int x_max) {
                    return x_max - x_min + 1;
                }

                // Static method for computing the rectangle height
                static int calculateHeight(int y_min, int y_max) {
                    return y_max - y_min + 1;
                }

                // Static method for computing the rectangle area
                static int calculateArea(int x_min, int x_max, int y_min, int y_max) {
                    return calculateWidth(x_min, x_max) * calculateHeight(y_min, y_max);
                }

                // Helper methods
                int width() const { return calculateWidth(minCorner.x, maxCorner.x); }
                int height() const { return calculateHeight(minCorner.y, maxCorner.y); }
                int area() const { return calculateArea(minCorner.x, maxCorner.x, minCorner.y, maxCorner.y); }

                // Boundary accessor methods (for compatibility with existing code)
                int x_min() const { return minCorner.x; }
                int x_max() const { return maxCorner.x; }
                int y_min() const { return minCorner.y; }
                int y_max() const { return maxCorner.y; }

                // Rectangle comparison
                bool operator==(const GridRect& other) const {
                    return minCorner.x == other.minCorner.x && minCorner.y == other.minCorner.y
                        && maxCorner.x == other.maxCorner.x && maxCorner.y == other.maxCorner.y;
                }

                // Check whether a point lies within the rectangle
                bool contains(int2 point) const {
                    return point.x >= minCorner.x && point.x <= maxCorner.x &&
                        point.y >= minCorner.y && point.y <= maxCorner.y;
                }

                // Check for intersection with another rectangle
                bool intersects(const GridRect& other) const {
                    return minCorner.x <= other.maxCorner.x && maxCorner.x >= other.minCorner.x &&
                        minCorner.y <= other.maxCorner.y && maxCorner.y >= other.minCorner.y;
                }

                // Check for an empty rectangle (min > max)
                bool is_empty() const {
                    return minCorner.x > maxCorner.x || minCorner.y > maxCorner.y;
                }

                // Create an empty rectangle
                static GridRect empty() {
                    return GridRect(make_int2(0, 0), make_int2(-1, -1));
                }

                // Expand the rectangle by the specified number of cells
                GridRect expanded(int cells) const {
                    return GridRect(
                        make_int2(minCorner.x - cells, minCorner.y - cells),
                        make_int2(maxCorner.x + cells, maxCorner.y + cells)
                    );
                }

                // Static method for adding all positions from a rectangle into a vector
                static void addRectPositionsToVector(std::vector<int2>& positions, int x_min, int x_max, int y_min, int y_max) {
                    // Compute the number of positions that will be added
                    int positionsCount = calculateArea(x_min, x_max, y_min, y_max);

                    // Reserve memory for the new elements
                    size_t currentSize = positions.size();
                    positions.reserve(currentSize + positionsCount);

                    // Add the positions
                    for (int y = y_min; y <= y_max; y++) {
                        for (int x = x_min; x <= x_max; x++) {
                            positions.push_back(make_int2(x, y));
                        }
                    }
                }

                // Add all positions from the rectangle into a vector
                void addPositionsToVector(std::vector<int2>& positions) const {
                    addRectPositionsToVector(positions, minCorner.x, maxCorner.x, minCorner.y, maxCorner.y);
                }

                // Compute the difference with another rectangle and add the result into a vector
                void computeDifference(const GridRect& other, std::vector<int2>& positions) const {
                    // Check whether there is an intersection
                    if (!intersects(other)) {
                        // If there is no intersection, add this entire rectangle
                        addPositionsToVector(positions);
                        return;
                    }

                    // Compute the intersection of the rectangles
                    int intersect_x_min = std::max(minCorner.x, other.minCorner.x);
                    int intersect_x_max = std::min(maxCorner.x, other.maxCorner.x);
                    int intersect_y_min = std::max(minCorner.y, other.minCorner.y);
                    int intersect_y_max = std::min(maxCorner.y, other.maxCorner.y);

                    // Compute the maximum possible number of positions to add (upper bound)
                    int maxAdditionalPositions = area() - calculateArea(
                        intersect_x_min, intersect_x_max,
                        intersect_y_min, intersect_y_max
                    );

                    // If there are no positions to add, exit
                    if (maxAdditionalPositions <= 0) {
                        return;
                    }

                    // Reserve memory for the new elements
                    positions.reserve(positions.size() + maxAdditionalPositions);

                    // Add the left strip
                    if (minCorner.x < intersect_x_min) {
                        addRectPositionsToVector(positions, minCorner.x, intersect_x_min - 1, minCorner.y, maxCorner.y);
                    }

                    // Add the right strip
                    if (maxCorner.x > intersect_x_max) {
                        addRectPositionsToVector(positions, intersect_x_max + 1, maxCorner.x, minCorner.y, maxCorner.y);
                    }

                    // Add the top strip (only within the X intersection range)
                    if (minCorner.y < intersect_y_min) {
                        addRectPositionsToVector(positions, intersect_x_min, intersect_x_max, minCorner.y, intersect_y_min - 1);
                    }

                    // Add the bottom strip (only within the X intersection range)
                    if (maxCorner.y > intersect_y_max) {
                        addRectPositionsToVector(positions, intersect_x_min, intersect_x_max, intersect_y_max + 1, maxCorner.y);
                    }
                }
            };
}