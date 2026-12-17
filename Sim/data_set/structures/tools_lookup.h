#pragma once

#include <cuda_runtime.h>
#include "core/common/device_span.h"
#include "gcore/h_array.h"
#include "gcore/cuda_error_check.h"


namespace particle_craft::data_set
{
	// ========================================================================
	// ToolsLookup (4A step 5, TZ §2.6) — the runtime tool parameters, read by
	// the tool kernels from the lookup block (LookupTables already reaches
	// every kernel — zero new plumbing; records are LAYER-indexed, the kernel
	// picks by its launch layer). Written by the ToolsController's channel
	// (the §2.5-2б pattern; multi-word payload => event-guarded staging) at
	// EVENT points only: a user command drain or a rebuild re-resolve.
	//
	// The ANCHOR payload: the host does ONE domain_index(center) per event;
	// the kernel spans a FIXED 9 blocks — the anchor slot + its 8 neighbors
	// via DomainNeighbors, re-basing center_local by −dir·(W,H) per block
	// (tool radius ≤ domain size, so 3×3 always covers the disk).
	// Declared shift §5.4: a center in an INACTIVE domain = inactive anchor
	// = tool no-op, NO fallback search of active neighbors (owner: absurd).
	// ========================================================================

	struct ToolAnchor {
		int    active = 0;        // tool on AND its center domain is active
		int    anchor_slot = -1;  // active-set slot of the center's domain
		float2 center_local = { 0.0f, 0.0f };   // center in the anchor's local frame
	};

	struct ToolsHandParams {
		ToolAnchor anchor;
		float radius = 0.0f;
		float strength = 0.0f;    // > 0 push, < 0 pull
	};

	struct ToolsBrushParams {
		ToolAnchor anchor;
		float radius = 0.0f;
		float target_kin = 0.0f;
		float coupling = 0.0f;
	};

	struct ToolsLookup {
		ToolsHandParams  hand[2];    // [layer]
		ToolsBrushParams brush[2];   // [layer]
		// Device-side stamp-list length per layer: the zone kernel's grid is
		// capacity-sized with an early exit on this count (§2.6).
		int stamp_count[2] = { 0, 0 };
	};

	// ========================================================================
	// ToolsLookupChannel — the host-side writer (owner thread only), mirroring
	// PhysicsConstantsChannel with ONE addition: the payload is MULTI-WORD, so
	// the pinned staging slot is event-guarded against a still-queued previous
	// H2D (the refresh_stamps precedent) before being rewritten. Latest-wins.
	// ========================================================================
	class ToolsLookupChannel {
	public:
		explicit ToolsLookupChannel(core::common::DeviceSpan<ToolsLookup> span)
			: m_device(const_cast<ToolsLookup*>(span.ptr))
			, m_staging(1)
		{
			m_staging[0] = ToolsLookup{};
			CHECK_CUDA_ERROR(cudaEventCreateWithFlags(&m_staging_event, cudaEventDisableTiming));
		}
		~ToolsLookupChannel() {
			if (m_staging_event != nullptr) cudaEventDestroy(m_staging_event);
		}
		ToolsLookupChannel(const ToolsLookupChannel&) = delete;
		ToolsLookupChannel& operator=(const ToolsLookupChannel&) = delete;

		void push(const ToolsLookup& value, cudaStream_t stream) {
			CHECK_CUDA_ERROR(cudaEventSynchronize(m_staging_event));
			m_staging[0] = value;
			CHECK_CUDA_ERROR(cudaMemcpyAsync(m_device, m_staging.data(),
				sizeof(ToolsLookup), cudaMemcpyHostToDevice, stream));
			CHECK_CUDA_ERROR(cudaEventRecord(m_staging_event, stream));
		}

	private:
		ToolsLookup* m_device;                    // device slot (memory owned by the lookup block)
		gcore::h_array<ToolsLookup> m_staging;    // pinned staging slot
		cudaEvent_t m_staging_event = nullptr;
	};
}
