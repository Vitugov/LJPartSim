#include "domain_working_set.h"
#include "gcore/cuda_utils.h"
#include <cstring>


namespace igw::active
{
    namespace cuda_utils = ::gcore::cuda_utils;

    DomainWorkingSet::DomainWorkingSet(const int h_capacity, const bool has_back, const size_t aux_block_size) :
        layout(h_capacity),
        h_sync_block(nullptr),
        d_sync_block(nullptr),
        h_back_pointers(nullptr),
        h_front_pointers(nullptr),
        h_offsets(nullptr),
        d_back_pointers(nullptr),
        d_front_pointers(nullptr),
        d_domain_offsets(nullptr),
        d_back_aux(nullptr),
        d_front_aux(nullptr),
        m_aux_block_size(aux_block_size),
        m_has_back(has_back)
    {
        initialize();
    }

    DomainWorkingSet::~DomainWorkingSet() {
        free();
    }

    void DomainWorkingSet::initialize() {

        const size_t sync_block_bytes = layout.total_bytes();

        // CPU block — PINNED (D2): the sync_to_gpu H2D is async on the sim stream;
        // async from pageable memory silently degrades back to a synchronous copy.
        cuda_utils::allocPinnedMemory(reinterpret_cast<void**>(&h_sync_block), sync_block_bytes);
        std::memset(h_sync_block, 0, sync_block_bytes);
        layout.apply_to(h_sync_block, h_back_pointers, h_front_pointers, h_offsets);

        // GPU block
        cuda_utils::allocRawMemory(reinterpret_cast<void**>(&d_sync_block), sync_block_bytes);
        cuda_utils::initRawMemoryZero(d_sync_block, sync_block_bytes);
        layout.apply_to(d_sync_block, d_back_pointers, d_front_pointers, d_domain_offsets);

        // AUX scratch (separate raw allocations, zeroed once). The back array is
        // the single largest GPU line; skip it entirely in one-layer mode. The back
        // pointer array (above) is kept — it costs only 8 B * capacity and avoids
        // reshaping the sync-block layout; its entries stay null (see add_domain).
        if (m_aux_block_size > 0) {
            const size_t aux_bytes = m_aux_block_size * static_cast<size_t>(layout.capacity);
            if (m_has_back) {
                cuda_utils::allocRawMemory(reinterpret_cast<void**>(&d_back_aux), aux_bytes);
                cuda_utils::initRawMemoryZero(d_back_aux, aux_bytes);
            }
            cuda_utils::allocRawMemory(reinterpret_cast<void**>(&d_front_aux), aux_bytes);
            cuda_utils::initRawMemoryZero(d_front_aux, aux_bytes);
        }
    }

    void DomainWorkingSet::free() {

        if (h_sync_block != nullptr) {
            cuda_utils::freePinnedMemory(h_sync_block);
        }
        h_sync_block = nullptr;
        h_back_pointers = nullptr;
        h_front_pointers = nullptr;
        h_offsets = nullptr;

        cuda_utils::freeCudaPointer(&d_sync_block);
        d_back_pointers = nullptr;
        d_front_pointers = nullptr;
        d_domain_offsets = nullptr;

        cuda_utils::freeCudaPointer(&d_back_aux);
        cuda_utils::freeCudaPointer(&d_front_aux);
    }

    void DomainWorkingSet::add_domain(const DomainPointers& domain_pointer, const int slot_index) {

        h_back_pointers[slot_index] = domain_pointer.d_back;
        h_front_pointers[slot_index] = domain_pointer.d_front;
        h_offsets[slot_index] = domain_pointer.d_domain_offset;
    }

    void DomainWorkingSet::move_domain(const int source_index, const int target_index) {

        h_back_pointers[target_index] = h_back_pointers[source_index];
        h_front_pointers[target_index] = h_front_pointers[source_index];
        h_offsets[target_index] = h_offsets[source_index];
    }

    void DomainWorkingSet::sync_to_gpu(cudaStream_t stream) {

        // Async on the sim stream (D2): no host stall, no null-stream device-wide
        // barrier; stream FIFO lands the table before the next step's kernels.
        cuda_utils::copyHostToDeviceAsync(d_sync_block, h_sync_block, layout.total_bytes(), stream);
    }
}
