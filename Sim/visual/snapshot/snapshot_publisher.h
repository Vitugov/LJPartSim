#pragma once

#include <cuda_runtime.h>
#include "visual/snapshot/snapshot_buffer.h"
#include "core/common/display_mode.h"          // visual::DisplayModeId
#include "core/common/camera_info.h"           // core::common::CameraInfo
#include "data_set/structures/current_domains_data.h"  // data_set::CurrentDomainsData
#include "core/domain_offset.h"         // igw::DomainOffsets
#include "data_set/structures/lookup_tables.h"   // data_set::LookupTables (bond gather)


// ============================================================================
//  SnapshotPublisher — host-side orchestrator of the snapshot build (the
//  producer of the owner->render channel). Given the last-applied camera and the
//  current domain data, it computes the viewed rectangle (view + renderMargin),
//  gathers per-layer particle data into a producer slot, bakes the prefix/total,
//  stamps the meta, and publishes. Kernels live in snapshot_gather_operation.cuh.
//
//  Called on a LEGAL snapshot state (constitution part A; the drive asserts
//  it): between WorldSimulationManager::stage_update and finish_update
//  (Staged — docs/snapshot_staged_plan.md step 2) in a real update, right
//  after view_update (Viewable) on a paused refresh.
// ============================================================================

namespace particle_craft::visual
{
	class SnapshotPublisher {
	public:
		// buffer — shared (owned by SimulationInitializer); render_margin — display
		// ring radius (>= sim halo is invalid); stream — the gather stream (owner side).
		// lookups — the device lookup spans (by value; valid for the init lifetime):
		// the bond gather reads σ halves, site layouts and site counts.
		SnapshotPublisher(SnapshotBuffer* buffer, int render_margin, cudaStream_t stream,
		                  const data_set::LookupTables& lookups);

		void set_display_mode(DisplayModeId mode) { m_mode = mode; }

		// DEBUG (owner thread = the producer): the channel, for dumps of the last
		// published snapshot.
		const SnapshotBuffer* buffer() const { return m_buffer; }

		// Full produce cycle: acquire producer slot -> gather/prefix/D2H/events -> publish.
		void build_and_publish(const core::common::CameraInfo& camera,
		                     const data_set::CurrentDomainsData& data,
		                     igw::DomainOffsets** domain_offsets);

	private:
		SnapshotBuffer* m_buffer;
		int             m_render_margin;
		cudaStream_t    m_stream;
		DisplayModeId   m_mode = DisplayModeId::Molecules;
		data_set::LookupTables m_lookups;
	};
}
