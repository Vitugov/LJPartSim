#pragma once

#include <cuda_runtime.h>


namespace igw
{
        // Universal position that includes the world and coordinates
        struct UniPos {
            int world_id;
            int2 position;

            // Constructors
            UniPos() : world_id(0), position(make_int2(0, 0)) {}

            UniPos(const int world_id, const int2 position)
                : world_id(world_id), position(position) {
            }

            UniPos(const int world_id, const int x, const int y)
                : world_id(world_id), position(make_int2(x, y)) {
            }

            // Comparison operators
            bool operator==(const UniPos& other) const {
                return world_id == other.world_id &&
                    position.x == other.position.x &&
                    position.y == other.position.y;
            }

            bool operator!=(const UniPos& other) const {
                return !(*this == other);
            }

            // "Less than" operator for use in ordered containers
            bool operator<(const UniPos& other) const {
                if (world_id != other.world_id)
                    return world_id < other.world_id;
                if (position.x != other.position.x)
                    return position.x < other.position.x;
                return position.y < other.position.y;
            }

            // Addition operators with UniPos
            UniPos operator+(const UniPos& other) const {
                // Assume that world_id is taken from the left operand during addition
                return { world_id, position.x + other.position.x, position.y + other.position.y };
            }

            // Addition operators with int2
            UniPos operator+(const int2& offset) const {
                return { world_id, position.x + offset.x, position.y + offset.y };
            }

            // Addition operators with char2
            UniPos operator+(const char2& offset) const {
                return { world_id, position.x + offset.x, position.y + offset.y };
            }

            // Assignment operators with UniPos
            UniPos& operator+=(const UniPos& other) {
                position.x += other.position.x;
                position.y += other.position.y;
                return *this;
            }

            // Assignment operators with int2
            UniPos& operator+=(const int2& offset) {
                position.x += offset.x;
                position.y += offset.y;
                return *this;
            }
        };
}
