#pragma once

#include <cuda_runtime.h>
#include "visual/snapshot/snapshot.h"
#include "data_set/primitives/raw_particle.h"
#include "core/configs/domains_config.h"


// ============================================================================
//  Unity buffer fill — the render-side consumer of the snapshot. Reads a published
//  Snapshot (per-viewed-slot particle blocks, baked prefix/total) and writes the
//  single unified Unity particle buffer, applying the camera transform. Mode-agnostic
//  (the snapshot is uniform; type_id is interpreted by the shader via the mode tag).
//
//  Replaces the old per-mode writeRawParticlesKernel: positions come from the
//  snapshot (vis_pos_t-decoded), not live domains; the viewed rectangle maps a slot
//  back to a world domain position (inverse of the gather mapping).
// ============================================================================

namespace particle_craft::visual::unity_fill
{
	namespace dom_cfg = core::config::domains;

	// GPU mirror of the Unity `_SnapshotMeta` StructuredBuffer element
	// (int4: [mode, count, layer_mode, reserved] — docs/layer_display_plan.md).
	struct SnapshotMetaGpu {
		int mode;         // visual::DisplayModeId
		int count;        // instance count (Σ VISIBLE layer totals, clamped to the buffer capacity)
		int layer_mode;   // 0 front only / 1 back only / 2 front over back (shader dims the back)
		int bond_count;   // bond segments in the bond buffer (Σ VISIBLE, clamped)
	};

	// One block per viewed slot; stride over the slot's particles. `count` is the
	// per-slot particle count; `base_offset_ptr` is the device layer base (back total
	// for the front layer, nullptr → 0 for the back layer), read on the GPU so it is
	// always the current frame's value.
	__global__ void unity_buffer_fill_kernel(
		SnapshotMeta   meta,             // by value (implicit H2D)
		SnapshotLayer  layer,            // by value (device pointers)
		RawParticle*   out_particles,
		const int*     base_offset_ptr,
		uint32_t       layer_flag,
		int            buffer_size)
	{
		const int slot = blockIdx.y;
		if (slot >= meta.viewed_count) return;

		const int n = layer.count[slot];
		if (n <= 0) return;

		const int base_offset = (base_offset_ptr != nullptr) ? *base_offset_ptr : 0;
		const int global_base = layer.prefix[slot] + base_offset;
		// On churn inconsistency prefix/base may yield an invalid (incl. negative) base;
		// skip the whole slot rather than write outside the buffer.
		if (global_base < 0 || global_base >= buffer_size) return;

		// Slot -> world domain position (inverse of the gather: slot = ly*w + lx).
		const RectPod rect = meta.viewed_rect;
		const int lx = slot % rect.w;
		const int ly = slot / rect.w;
		const int dom_x = rect.x0 + lx;
		const int dom_y = rect.y0 + ly;

		// Camera transform: snapshot-baked set_camera (fork 3; hybrid deferred to D4).
		const float domain_offset_x =
			(dom_x - meta.set_camera.domainPosition.x) * dom_cfg::WIDTH_F - meta.set_camera.localPosition.x;
		const float domain_offset_y =
			(dom_y - meta.set_camera.domainPosition.y) * dom_cfg::HEIGHT_F - meta.set_camera.localPosition.y;

		const DomainVisualSnapshot& block = layer.domains[slot];

		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			const int global_idx = global_base + i;
			if (global_idx < 0 || global_idx >= buffer_size) return;

			const float2 local = block.local_pos[i].to_float2();   // decode vis_pos_t

			RawParticle particle;
			particle.x = domain_offset_x + local.x;
			particle.y = domain_offset_y + local.y;
			particle.packed = block.type_id[i] | layer_flag;

			out_particles[global_idx] = particle;
		}
	}

	// Writes the Unity `_SnapshotMeta` element in the SAME interop pass (D4 decision
	// i): the display mode and the layer mode stay atomic with the particles they
	// describe. count = Σ totals of the VISIBLE layers (null = hidden / absent),
	// clamped to the buffer capacity.
	// A device total clamped to [0, cap] (null = hidden / absent layer = 0).
	__device__ __forceinline__ int clamped_total(const int* total, const int cap) {
		if (total == nullptr) return 0;
		const int t = *total;
		return (t < 0) ? 0 : ((cap > 0 && t > cap) ? cap : t);
	}

	__global__ void write_snapshot_meta_kernel(
		int              mode,
		int              layer_mode,
		const int*       front_total,
		const int*       back_total,
		const int*       front_bond_total,
		const int*       back_bond_total,
		SnapshotMetaGpu* meta_out,
		int              buffer_size,
		int              bond_capacity,
		int              bond_buffer_size)
	{
		if (threadIdx.x != 0 || blockIdx.x != 0) return;
		int count = (front_total != nullptr) ? *front_total : 0;
		if (back_total != nullptr) count += *back_total;
		if (buffer_size > 0 && count > buffer_size) count = buffer_size;
		int bonds = clamped_total(front_bond_total, bond_capacity)
		          + clamped_total(back_bond_total, bond_capacity);
		if (bonds > bond_buffer_size) bonds = bond_buffer_size;
		meta_out->mode       = mode;
		meta_out->count      = count;
		meta_out->layer_mode = layer_mode;
		meta_out->bond_count = bonds;
	}

	// Bond segments -> the Unity bond buffer (docs/bond_render_plan.md §3.2).
	// Block per viewed slot, the particle fill's slot -> world mapping + camera
	// transform; `base_total` = the device bond total of the layer packed BEFORE
	// this one (back, for the front layer), clamped to the snapshot capacity —
	// exactly the number of segments that layer wrote.
	__global__ void unity_bond_fill_kernel(
		SnapshotMeta      meta,
		SnapshotBondLayer layer,
		RawBond*          out_bonds,
		const int*        base_total,
		uint32_t          layer_flag,
		int               capacity,      // snapshot segments per layer
		int               buffer_size)   // RawBond capacity of the Unity buffer
	{
		const int slot = blockIdx.y;
		if (slot >= meta.viewed_count) return;
		const int n = layer.count[slot];
		if (n <= 0) return;

		const int src_base = layer.prefix[slot];
		const int base_offset = clamped_total(base_total, capacity);

		const RectPod rect = meta.viewed_rect;
		const int dom_x = rect.x0 + slot % rect.w;
		const int dom_y = rect.y0 + slot / rect.w;
		const float domain_offset_x =
			(dom_x - meta.set_camera.domainPosition.x) * dom_cfg::WIDTH_F - meta.set_camera.localPosition.x;
		const float domain_offset_y =
			(dom_y - meta.set_camera.domainPosition.y) * dom_cfg::HEIGHT_F - meta.set_camera.localPosition.y;

		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			const int src = src_base + i;
			if (src < 0 || src >= capacity) return;   // dropped at the gather (over capacity)
			const int dst = base_offset + src;
			if (dst < 0 || dst >= buffer_size) return;

			const BondVisualSegment s = layer.segments[src];
			const float2 a = s.a.to_float2();
			const float2 d = __half22float2(s.d);

			RawBond bond;
			bond.ax = domain_offset_x + a.x;
			bond.ay = domain_offset_y + a.y;
			bond.bx = bond.ax + d.x;
			bond.by = bond.ay + d.y;
			bond.packed = s.packed | layer_flag;
			out_bonds[dst] = bond;
		}
	}
}
