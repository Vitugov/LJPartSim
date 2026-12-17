#pragma once

#include "core/domain_offset.h"


namespace igw::storage
{
	// Result of slot allocation — pointers to back/front/offsets within the page
	struct DomainSlot {
		void* d_back;
		void* d_front;
		DomainOffsets* d_offsets;
	};

	// Layout of a single slot within the spatial page
	// Slot (two-layer): [back_domain | front_domain | DomainOffsets | padding]
	// Slot (one-layer): [front_domain | DomainOffsets | padding]
	// slot_size is aligned to 128 bytes so that each slot starts on an aligned boundary
	//
	// has_back == DomainTopology::two_layers (the single bit threaded from init).
	// When false, the back domain block is omitted — front lives at offset 0,
	// halving the per-slot domain memory. d_back resolves to nullptr.
	struct DomainSlotLayout {
		static constexpr size_t SLOT_ALIGNMENT = 128;
		size_t domain_block_size;
		bool   has_back = true;
		// Consumer-declared content schema version (WorldDesc.content_version).
		// Stamped into every .spp page and validated on restore/import — a
		// mismatch means the opaque content bytes have a different layout than
		// the consumer expects (loud reject, no migration).
		uint32_t content_version = 0;

		// Number of physical domain blocks in a slot (2 with back, 1 without).
		__host__ __device__ int domain_count() const { return has_back ? 2 : 1; }

		__host__ __device__ size_t back_offset() const { return 0; }
		__host__ __device__ size_t front_offset() const { return has_back ? domain_block_size : 0; }
		__host__ __device__ size_t offsets_offset() const { return static_cast<size_t>(domain_count()) * domain_block_size; }
		__host__ __device__ size_t slot_size() const {
			size_t raw = static_cast<size_t>(domain_count()) * domain_block_size + sizeof(DomainOffsets);
			return (raw + SLOT_ALIGNMENT - 1) / SLOT_ALIGNMENT * SLOT_ALIGNMENT;
		}

		// Size of the [back?|front] template block broadcast into each slot.
		__host__ __device__ size_t template_size() const { return static_cast<size_t>(domain_count()) * domain_block_size; }

		// Computes pointers to the slot's components from the base address.
		// d_back is nullptr in one-layer mode (no back block).
		__host__ __device__ DomainSlot resolve(char* slot_base) const {
			return {
				has_back ? static_cast<void*>(slot_base + back_offset()) : nullptr,
				static_cast<void*>(slot_base + front_offset()),
				reinterpret_cast<DomainOffsets*>(slot_base + offsets_offset())
			};
		}

		// Base address to broadcast the template into: the slot start, which holds
		// the back block in two-layer mode and the front block in one-layer mode.
		// (resolve() sets d_back = nullptr off, so it cannot be used as the base.)
		__host__ __device__ char* broadcast_base(const DomainSlot& slot) const {
			return static_cast<char*>(has_back ? slot.d_back : slot.d_front);
		}
	};
}
