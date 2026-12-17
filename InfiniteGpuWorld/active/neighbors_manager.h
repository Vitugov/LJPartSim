#pragma once
#include "domain_neighbors.h"
#include "domains_index.h"
#include "gcore/cuda_utils.h"
#include "core/uni_pos.h"


namespace igw
{
        namespace active
        {
            struct NeighborsManager {
            private:
                DomainNeighbors* cpu_neighbors;
                DomainNeighbors* d_neighbors;
                DomainsIndex* domains_index;

                int capacity;

                inline void write_slot(const int self_index, const int direction, const int neighbor_index);
                inline void erase_slot(const int domain_index, const int direction);
                inline int  neighbor_idx(const int domain_idx, const int direction) const;
                inline bool has_slot(const int domain_idx, const int direction) const;
                inline void connect(const int self_index, const int direction, const int neighbor_index);
                inline void connect_by_pos(const int self_index, const UniPos self_position, const int direction);
                inline void disconnect(const int self_index, const int direction);
                void initialize();
                void free();

            public:
                NeighborsManager(DomainsIndex* index, int h_capacity);
                ~NeighborsManager();

                void clear();
                void add_domain(const int domain_index, const UniPos domain_position);
                void move_domain(const int source_index, const int target_index, const UniPos position);
                void exclude_domain(const int domain_index);
                // Async H2D of the neighbor table on the given stream (D2). cpu_neighbors is
                // pinned; the caller (ActiveDomainsIndex) guards its reuse with an event.
                void sync_to_gpu(cudaStream_t stream);

                DomainNeighbors* get_neighbors_gpu_link() const { return d_neighbors; }
            };
        }
}
