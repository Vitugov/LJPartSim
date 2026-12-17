#pragma once

#include "core/uni_pos.h"
#include <unordered_map>
#include <vector>
#include "core/uni_pos_std_hash.h"
#include "gcore/int2_hash.h"


namespace igw
{
        namespace active
        {
            class DomainsIndex {
            private:
                // Dictionary for looking up a domain index by universal position
                std::unordered_map<UniPos, int, UniPosHash, UniPosEqual> domains_grid_map;

                // Array for looking up a position by index
                UniPos* positions_array;

                // Array capacity
                int capacity;

                // Resource initialization and release
                void initialize();
                void free();

            public:
                explicit DomainsIndex(int max_domains);
                ~DomainsIndex();

                // Index operations
                void add_domain(UniPos position, int domain_index);
                void update_domain_index(UniPos position, int new_domain_index);
                void remove_domain(UniPos position);

                // Retrieving the index and position
                int get_domain_index(UniPos position) const;

                // Reverse lookup with consistency check: false if the reverse table and
                // the map disagree for this slot (stale entry / corrupt index state).
                bool try_get_position_by_index(int index, UniPos& out_position) const;
            };
        }
}
