#include "neighbors_manager.h"
#include <cstring>
#include <cuda_runtime.h>
#include "core/directions_operations.h"
#include "gcore/cuda_error_check.h"
#include "gcore/cuda_utils.h"


namespace igw
{
        namespace active
        {
            namespace dir_ops = ::igw::directions;
            namespace cuda_utils = ::gcore::cuda_utils;

            inline void NeighborsManager::write_slot(const int self_index, const int direction, const int neighbor_index) {
                cpu_neighbors[self_index].neighbor_indices[direction] = neighbor_index;
                cpu_neighbors[self_index].has_neighbor[direction] = true;
            }

            inline void NeighborsManager::erase_slot(const int domain_index, const int direction) {
                cpu_neighbors[domain_index].has_neighbor[direction] = false;
            }

            inline int NeighborsManager::neighbor_idx(const int domain_idx, const int direction) const {
                return cpu_neighbors[domain_idx].neighbor_indices[direction];
            }

            inline bool NeighborsManager::has_slot(const int domain_idx, const int direction) const {
                return cpu_neighbors[domain_idx].has_neighbor[direction];
            }

            inline void NeighborsManager::connect(const int self_index, const int direction, const int neighbor_index) {
                write_slot(self_index, direction, neighbor_index);
                write_slot(neighbor_index, dir_ops::opposite_idx(direction), self_index);
            }

            inline void NeighborsManager::connect_by_pos(const int self_index, const UniPos self_position, const int direction) {
                UniPos neighbor_position = self_position + dir_ops::vec_from_idx(direction);
                int neighbor_index = domains_index->get_domain_index(neighbor_position);
                if (neighbor_index == -1) {
                    erase_slot(self_index, direction);
                }
                else {
                    connect(self_index, direction, neighbor_index);
                }
            }

            inline void NeighborsManager::disconnect(const int self_index, const int direction) {
                if (!has_slot(self_index, direction)) { return; }
                const int neighbor_index = neighbor_idx(self_index, direction);
                erase_slot(self_index, direction);
                erase_slot(neighbor_index, dir_ops::opposite_idx(direction));
            }

            NeighborsManager::NeighborsManager(DomainsIndex* index, const int h_capacity)
	            : cpu_neighbors(nullptr)
        		, d_neighbors(nullptr)
                , domains_index(index)
        		, capacity(h_capacity)
            {
                initialize();
            }

            NeighborsManager::~NeighborsManager()
            {
                free();
            }

            void NeighborsManager::initialize()
            {
                // PINNED host table (D2): the sync_to_gpu H2D is async on the sim stream;
                // async from pageable memory silently degrades back to a synchronous copy.
                // DomainNeighbors is a POD — raw pinned bytes + the clear() memset suffice.
                cuda_utils::allocPinnedMemory(reinterpret_cast<void**>(&cpu_neighbors),
                                              sizeof(DomainNeighbors) * capacity);
                cuda_utils::allocMemory(&d_neighbors, capacity);
                clear();
            }

            void NeighborsManager::free()
            {
                if (cpu_neighbors != nullptr) {
                    cuda_utils::freePinnedMemory(cpu_neighbors);
                }
                cpu_neighbors = nullptr;
                cuda_utils::freeCudaPointer(&d_neighbors);
            }

            void NeighborsManager::clear()
            {
                memset(cpu_neighbors, 0, sizeof(DomainNeighbors) * capacity);
                cuda_utils::initMemoryZero(d_neighbors, capacity);
            }

            void NeighborsManager::add_domain(const int domain_index, const UniPos domain_position)
            {
                for (int direction = 0; direction < dir_ops::COUNT; ++direction) {
                    connect_by_pos(domain_index, domain_position, direction);
                }
            }

            void NeighborsManager::exclude_domain(const int domain_index)
            {
                for (int direction = 0; direction < dir_ops::COUNT; ++direction) {
                    disconnect(domain_index, direction);
                }
            }

            void NeighborsManager::move_domain(
                const int source_index,
                const int target_index,
                const UniPos position)
            {
                exclude_domain(source_index);
                add_domain(target_index, position);
            }

            void NeighborsManager::sync_to_gpu(cudaStream_t stream)
            {
                // Async on the sim stream (D2) — see DomainWorkingSet::sync_to_gpu.
                cuda_utils::copyHostToDeviceAsync(d_neighbors, cpu_neighbors,
                                                  sizeof(DomainNeighbors) * capacity, stream);
            }
        }
}