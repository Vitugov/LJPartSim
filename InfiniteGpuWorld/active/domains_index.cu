#include "domains_index.h"


namespace igw
{
        namespace active
        {
            DomainsIndex::DomainsIndex(const int max_domains) : capacity(max_domains), positions_array(nullptr) {
                initialize();
            }

            DomainsIndex::~DomainsIndex() {
                free();
            }

            void DomainsIndex::initialize() {
                domains_grid_map.clear();
                positions_array = new UniPos[capacity];
            }

            void DomainsIndex::free() {
                domains_grid_map.clear();
                if (positions_array) {
                    delete[] positions_array;
                    positions_array = nullptr;
                }
            }

            void DomainsIndex::add_domain(const UniPos position, const int domain_index) {
                domains_grid_map[position] = domain_index;
                positions_array[domain_index] = position;
            }

            void DomainsIndex::update_domain_index(const UniPos position, const int new_domain_index) {
                int old_domain_index = domains_grid_map[position];
                domains_grid_map[position] = new_domain_index;
                positions_array[new_domain_index] = position;
            }

            void DomainsIndex::remove_domain(const UniPos position) {
                domains_grid_map.erase(position);
            }

            int DomainsIndex::get_domain_index(const UniPos position) const {
                const auto it = domains_grid_map.find(position);
                if (it != domains_grid_map.end()) {
                    return it->second;
                }
                return -1;
            }

            bool DomainsIndex::try_get_position_by_index(const int index, UniPos& out_position) const {
                const UniPos position = positions_array[index];
                // positions_array may hold a stale entry (remove_domain only erases the
                // map), and a stale position can even coincide with another live domain's
                // — so require the map to point back at exactly this index.
                const auto it = domains_grid_map.find(position);
                if (it == domains_grid_map.end() || it->second != index) {
                    return false;
                }
                out_position = position;
                return true;
            }
        }
}
