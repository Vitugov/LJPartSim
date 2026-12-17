#pragma once

#include <vector>
#include "core/domain_grid_rect.h"
#include "vector_types.h"


namespace igw
{
        namespace active
        {
            /**
             * Set of deltas: domains to add and to remove.
             * add_world_index and remove_world_index may differ when the world changes.
             */
            struct DomainsUpdateSet {
                std::vector<int2> domains_to_add;
                std::vector<int2> domains_to_remove;
                int add_world_index = 0;
                int remove_world_index = 0;
                GridRect current_rect;
                GridRect previous_rect;
                bool has_changes = false;
            };

            /**
             * Calculator of deltas between consecutive rectangles.
             * Stores the previous state (rect + world_index).
             * When the world changes, automatically produces a full replacement.
             */
            class DomainsUpdateCalculator {
            private:
                GridRect prev_rect;
                int prev_world_index = -1;
                bool first_update = true;

            public:
                DomainsUpdateCalculator() = default;

                /**
                 * Computes the delta between current_rect and the previous rect.
                 * When world_index changes: the entire prev_rect → to_remove, the entire current_rect → to_add.
                 */
                DomainsUpdateSet calculateUpdate(const GridRect& current_rect, int world_index);
            };
        }
}
