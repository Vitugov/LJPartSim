#include "domain_initializer.h"
#include "gcore/log_macro.h"

using DomainOffsets = igw::DomainOffsets;
using DomainSlotLayout = igw::storage::DomainSlotLayout;

// ============================================================================
// Broadcast kernel: reads the template once, writes it into all slots
// ============================================================================

__global__ void kernel_broadcast_template_and_init_offsets(
	const int4* __restrict__ src_template,
	void** __restrict__ dst_slots,
	int2* __restrict__ positions,
	DomainSlotLayout layout,
	int template_words,
	int domain_count)
{
	// Load slot pointers into shared memory (once per block)
	extern __shared__ void* sh_slot_ptrs[];

	for (int i = threadIdx.x; i < domain_count; i += blockDim.x) {
		sh_slot_ptrs[i] = dst_slots[i];
	}
	__syncthreads();

	// Each thread processes one int4 (16 bytes) of the template
	for (int word_idx = blockIdx.x * blockDim.x + threadIdx.x;
		 word_idx < template_words;
		 word_idx += blockDim.x * gridDim.x)
	{
		// A single read from the template → register
		int4 val = src_template[word_idx];

		// Broadcast: write into all slots (coalesced writes)
		for (int d = 0; d < domain_count; d++) {
			int4* dst = reinterpret_cast<int4*>(sh_slot_ptrs[d]);
			dst[word_idx] = val;
		}
	}

	// Offsets initialization: stride loop over domains in block 0.
	// Previously it was `if (blockIdx.x == 0 && threadIdx.x < domain_count)` — this
	// initialized only the first BLOCK_SIZE=256 domains. If more are activated in a
	// single batch (for example viewport 5600×3150 → ~3150 domains),
	// the remaining ones kept domain_offset (0,0) from cudaMalloc, and during render
	// they were all drawn in Unity world (-cam_sim_x, -cam_sim_y).
	if (blockIdx.x == 0) {
		for (int d = threadIdx.x; d < domain_count; d += blockDim.x) {
			char* slot_base = static_cast<char*>(sh_slot_ptrs[d]);
			auto* offsets = reinterpret_cast<DomainOffsets*>(slot_base + layout.offsets_offset());
			offsets->domain_offset = positions[d];
		}
	}
}


namespace igw
{
		namespace storage
		{
			namespace cuda_utils = ::gcore::cuda_utils;

			DomainInitializer::~DomainInitializer() {
				free();
			}

			void DomainInitializer::initialize(DomainSlotLayout slot_layout, void* d_template_block, size_t template_block_size,
				int staging_capacity) {
				assert(template_block_size % sizeof(int4) == 0
					&& "template_size must be aligned to sizeof(int4)");

				layout = slot_layout;
				d_template = d_template_block;
				template_size = template_block_size;

				// Force the broadcast kernel's module to load NOW. Under CUDA lazy
				// module loading (default since 12.x) the module of this TU would
				// otherwise load on the FIRST kernel launch — a one-time ~150 ms
				// stall in the middle of the first rebuild's load thread (surfaced
				// when the initializer moved into the static library: its device
				// code became a separately-loaded unit).
				cudaFuncAttributes warm_attr;
				CHECK_CUDA_ERROR(cudaFuncGetAttributes(&warm_attr, kernel_broadcast_template_and_init_offsets));

				// Staging buffers for kernel parameters, sized to the runtime pool capacity.
				m_staging_capacity = staging_capacity;
				m_h_slot_ptrs.resize(static_cast<size_t>(staging_capacity));
				cuda_utils::allocMemory(&d_slot_ptrs, staging_capacity);
				cuda_utils::allocMemory(&d_positions, staging_capacity);

				initialized = true;
			}

			void DomainInitializer::create_domains_async(
				const DomainSlot* slots,
				const int2* positions,
				int count,
				cudaStream_t stream)
			{
				if (!initialized) {
					LOG_ERROR("DomainInitializer::create_domains_async: not initialized");
					return;
				}
				if (count == 0) return;
				if (count > m_staging_capacity) {
					LOG_ERROR("create_domains_async: count exceeds staging capacity (active pool)");
					return;
				}

				// Assemble the host staging array (heap, sized to the pool capacity).
				// The broadcast base is the slot start — the back block in two-layer
				// mode, the front block in one-layer mode (slot.d_back is nullptr off).
				void** h_slot_ptrs = m_h_slot_ptrs.data();

				for (int i = 0; i < count; i++) {
					h_slot_ptrs[i] = layout.broadcast_base(slots[i]);
				}

				// H2D: staging → device buffers (on the stream)
				cuda_utils::copyHostToDeviceAsync(
					d_slot_ptrs, h_slot_ptrs, count * sizeof(void*), stream);
				cuda_utils::copyHostToDeviceAsync(
					d_positions, positions, count * sizeof(int2), stream);

				// Launch the broadcast kernel.
				// The kernel caches all slot pointers of a batch in dynamic shared memory
				// (count * sizeof(void*)). The default per-block dynamic shared-memory limit
				// is 48 KB (sm_80, no opt-in), i.e. 6144 pointers. A single viewport can
				// activate more domains than that (zooming far out → >6k domains), which
				// previously made the launch fail silently with cudaErrorInvalidValue:
				// no kernel ran, the freshly allocated slots kept their zeroed template,
				// and the camera reported 0 molecules with no error logged.
				// Fix: split the batch into chunks bounded by MAX_DOMAINS_PER_LAUNCH so the
				// shared-memory request always stays within the hardware limit, and check
				// the launch error explicitly instead of swallowing it.
				const int template_words = static_cast<int>(template_size / sizeof(int4));
				constexpr int BLOCK_SIZE = 256;
				const int grid_size = (template_words + BLOCK_SIZE - 1) / BLOCK_SIZE;

				for (int offset = 0; offset < count; offset += MAX_DOMAINS_PER_LAUNCH) {
					const int chunk_count = std::min(MAX_DOMAINS_PER_LAUNCH, count - offset);
					const size_t shared_mem_size = static_cast<size_t>(chunk_count) * sizeof(void*);

					kernel_broadcast_template_and_init_offsets<<<grid_size, BLOCK_SIZE, shared_mem_size, stream>>>(
						reinterpret_cast<const int4*>(d_template),
						d_slot_ptrs + offset,
						d_positions + offset,
						layout,
						template_words,
						chunk_count);

					// The broadcast launch is the only CUDA call in the add-domains path that
					// is not already wrapped by CHECK_CUDA_ERROR; surface failures loudly.
					cudaError_t launch_err = cudaGetLastError();
					if (launch_err != cudaSuccess) {
						LOG_ERROR("create_domains_async: broadcast kernel launch failed: {} ({}), chunk_count={}, shared_mem={}B",
							cudaGetErrorString(launch_err),
							static_cast<int>(launch_err),
							chunk_count,
							shared_mem_size);
					}
				}
			}

			void DomainInitializer::free() {
				// freeCudaPointer (not a bare cudaFree): the blocks were allocated
				// through cuda_utils, so the device-memory ledger must see the free.
				cuda_utils::freeCudaPointer(&d_template);
				cuda_utils::freeCudaPointer(&d_slot_ptrs);
				cuda_utils::freeCudaPointer(&d_positions);
				template_size = 0;
				initialized = false;
			}
		}
}
