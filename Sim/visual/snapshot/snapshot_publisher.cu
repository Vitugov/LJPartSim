#include "visual/snapshot/snapshot_publisher.h"
#include "core/domain_offset.h"
#include "visual/snapshot/snapshot_gather_operation.cuh"
#include "visual/snapshot/bond_gather_operation.cuh"
#include "core/common/mini_prefixsum_kernel.cuh"
#include "core/domain_grid_rect.h"
#include "gcore/cuda_error_check.h"


namespace particle_craft::visual
{
	namespace kp = core::common::kernel_prefabs;
	using core::common::CameraInfo;
	using igw::GridRect;

	// Prefix-sum value extractor over a plain device count array (count[idx]).
	struct ArrayCountExtractor {
		const int* count;
		__device__ int operator()(int idx) const { return count[idx]; }
	};

	SnapshotPublisher::SnapshotPublisher(SnapshotBuffer* buffer, int render_margin, cudaStream_t stream,
	                                     const data_set::LookupTables& lookups)
		: m_buffer(buffer)
		, m_render_margin(render_margin)
		, m_stream(stream)
		, m_lookups(lookups)
	{
	}

	void SnapshotPublisher::build_and_publish(const CameraInfo& camera,
	                                        const data_set::CurrentDomainsData& data,
	                                        igw::DomainOffsets** domain_offsets)
	{
		if (m_buffer == nullptr || domain_offsets == nullptr || data.domains_count <= 0) return;
		// No camera yet -> nothing to build (avoids a degenerate rectangle).
		if (camera.viewportWidth <= 0.0 || camera.viewportHeight <= 0.0) return;

		Snapshot& slot = m_buffer->producer_slot();
		const int layer_count = slot.meta.layer_count;

		// Viewed rectangle from the (last-applied) camera + render margin.
		const igw::GridRect grid = core::common::grid_rect_for(camera, m_render_margin);
		const RectPod rect{ grid.x_min(), grid.y_min(), grid.width(), grid.height() };
		const int cap = m_buffer->viewed_capacity();
		int vn = grid.area();
		if (vn > cap) vn = cap;              // extreme zoom-out: clamp to capacity (drops the tail)
		if (vn <= 0) return;

		// Handshake: do not overwrite this slot until the consumer's fill of it has
		// completed on the GPU (free_event). Fresh event -> no-op on the first uses.
		CHECK_CUDA_ERROR(cudaStreamWaitEvent(m_stream, slot.free_event, 0));

		constexpr int BLOCK = 256;
		const dim3 grid_dim(1, data.domains_count);

		for (int l = 0; l < layer_count; ++l) {
			SnapshotLayer& layer = slot.layer[l];

			// Pre-zero the viewed count range (async, ordered on the stream): cells
			// without an active domain stay 0.
			CHECK_CUDA_ERROR(cudaMemsetAsync(layer.count, 0,
				sizeof(int) * static_cast<size_t>(vn), m_stream));

			// Gather (mode-parameterized; layer 0 = front, layer 1 = back).
			// F4: the layer's accessor + the slot-indexed neighbor table ride
			// along for the speed channel (atoms resolve their molecule's COM
			// velocity through them; molecules use the accessor only).
			const data_set::DomainAccessor accessor =
				(l == 0) ? data.front_accessor : data.back_accessor;
			if (m_mode == DisplayModeId::Molecules) {
				snapshot_gather::gather_snapshot_kernel<snapshot_gather::MoleculesSource>
					<<<grid_dim, BLOCK, 0, m_stream>>>(accessor, accessor, data.neighbors,
						domain_offsets, rect, layer, data.domains_count, vn);
			}
			else {
				data_set::DomainWorkspaceAccessor ws =
					(l == 0) ? data.front_workspace : data.back_workspace;
				snapshot_gather::gather_snapshot_kernel<snapshot_gather::AtomsSource>
					<<<grid_dim, BLOCK, 0, m_stream>>>(ws, accessor, data.neighbors,
						domain_offsets, rect, layer, data.domains_count, vn);
			}
			CHECK_CUDA_ERROR(cudaGetLastError());

			// Prefix pass: count[] -> prefix[] (base offsets) + total (instance subtotal).
			kp::PrefixSumKernel::launch(ArrayCountExtractor{ layer.count },
				kp::PrefixSumWriter{ layer.prefix }, vn, layer.total, m_stream);

			// Async D2H of the layer total into the pinned host meta (count contract).
			CHECK_CUDA_ERROR(cudaMemcpyAsync(&slot.meta.total[l], layer.total,
				sizeof(int), cudaMemcpyDeviceToHost, m_stream));

			// Bond segments (docs/bond_render_plan.md §3.1): only when the slot
			// carries a bond snapshot AND this layer's world has bonds — a
			// bond-free world launches nothing. count -> prefix -> emit.
			const data_set::DomainWorkspaceAccessor ws =
				(l == 0) ? data.front_workspace : data.back_workspace;
			SnapshotBondLayer& bonds = slot.bonds[l];
			slot.meta.bond_total[l] = 0;
			if (slot.meta.bond_capacity > 0 && bonds.count != nullptr && ws.m_bond_off != 0) {
				CHECK_CUDA_ERROR(cudaMemsetAsync(bonds.count, 0,
					sizeof(int) * static_cast<size_t>(vn), m_stream));
				CHECK_CUDA_ERROR(cudaMemsetAsync(bonds.multi, 0,
					sizeof(int) * static_cast<size_t>(vn), m_stream));
				const bool molecules = (m_mode == DisplayModeId::Molecules);
				const bond_gather::BondGatherInput in{
					ws, accessor, data.neighbors, domain_offsets, rect, bonds,
					data.domains_count, vn, slot.meta.bond_capacity,
					molecules ? 1 : 0, m_lookups };
				bond_gather::bond_count_kernel<<<grid_dim, bond_gather::BLOCK_SIZE, 0, m_stream>>>(in);
				CHECK_CUDA_ERROR(cudaGetLastError());
				kp::PrefixSumKernel::launch(ArrayCountExtractor{ bonds.count },
					kp::PrefixSumWriter{ bonds.prefix }, vn, bonds.total, m_stream);
				// The split EMIT (docs/bond_multiplicity_perf_problem.md): every
				// slot is served by exactly ONE of the two launches, routed by
				// COUNT's multiplicity vote — the light kernel (strain only, the
				// small register footprint) takes the unvoted slots, the full one
				// (multiplicity) the voted; Atoms mode never votes.
				bond_gather::bond_emit_kernel<false><<<grid_dim, bond_gather::BLOCK_SIZE, 0, m_stream>>>(in);
				CHECK_CUDA_ERROR(cudaGetLastError());
				if (molecules) {
					bond_gather::bond_emit_kernel<true><<<grid_dim, bond_gather::BLOCK_SIZE, 0, m_stream>>>(in);
					CHECK_CUDA_ERROR(cudaGetLastError());
				}
				CHECK_CUDA_ERROR(cudaMemcpyAsync(&slot.meta.bond_total[l], bonds.total,
					sizeof(int), cudaMemcpyDeviceToHost, m_stream));
			}
		}

		// Count contract (L14): all layer totals are in the pinned meta once this
		// fires; publish() queries it before trusting the previous publish's totals.
		CHECK_CUDA_ERROR(cudaEventRecord(slot.count_event, m_stream));

		// GPU happens-before for the consumer: slot data is ready after this event.
		CHECK_CUDA_ERROR(cudaEventRecord(slot.ready_event, m_stream));

		// Host-authored scalars (passed by value to the render kernel later).
		slot.meta.mode          = static_cast<int>(m_mode);
		slot.meta.viewed_rect   = rect;
		slot.meta.viewed_count  = vn;
		slot.meta.render_margin = m_render_margin;
		slot.meta.set_camera    = camera.centerPosition;
		slot.meta.z_offset[0]   = 0.0f;                 // front
		if (layer_count > 1) slot.meta.z_offset[1] = -2.0f;   // back

		m_buffer->publish();
	}
}
