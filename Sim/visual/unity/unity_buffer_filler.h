#pragma once

#include <cuda_runtime.h>
#ifdef _WIN32
#include <d3d11.h>
#include <d3d11_4.h>   // ID3D11Multithread (interop-hang fix, preserved from VisualPipeline)
#include <cuda_d3d11_interop.h>
#endif
#include "shared_structures.h"   // core::shared::UnityRenderSettings
#include "visual/snapshot/snapshot_buffer.h"


// ============================================================================
//  UnityBufferFiller — the single render-side consumer of the snapshot. Everything
//  it does is subordinate to one job: fill the Unity particle buffer from the latest
//  published snapshot.
//
//  Owns the CUDA-D3D11 interop context (the unified particle buffer + the
//  `_SnapshotMeta` buffer), the render stream, and the ID3D11Multithread handle
//  (the high-FPS interop-hang fix, moved verbatim from VisualPipeline). Holds a
//  non-owning SnapshotBuffer*. Display mode is snapshot-authoritative (read from the
//  snapshot; no mode state here). A future VulkanBufferFiller is a later extraction.
// ============================================================================

namespace particle_craft::visual
{
	using UnityRenderSettings = core::shared::UnityRenderSettings;

	class UnityBufferFiller {
	public:
		explicit UnityBufferFiller(SnapshotBuffer* buffer);
		~UnityBufferFiller();

		UnityBufferFiller(const UnityBufferFiller&) = delete;
		UnityBufferFiller& operator=(const UnityBufferFiller&) = delete;

		// Register the unified particle buffer + the meta buffer (called once from Unity init).
		void register_graphics_buffer(UnityRenderSettings settings);

		// D4 camera hybrid: store the latest VIEW camera center (posted by Unity via
		// SimAPI_UpdateCamera; forwarded by Sim under g_api_mutex — same guard as
		// render(), no extra synchronization). render() resolves the transform camera
		// from it vs the snapshot's set_camera stamp (fresh / clamp-to-coverage / hold).
		void set_view_camera(double world_x, double world_y);

		// Layer display (docs/layer_display_plan.md): 0 = front only, 1 = back
		// only, 2 = front over back (default). render() writes only the visible
		// layers and stamps the mode into `_SnapshotMeta`; latest_count() sums
		// only the visible layers. Same guard as set_view_camera (g_api_mutex).
		void set_layer_mode(int mode) { m_layer_mode = mode; }

		// Acquire the latest snapshot and fill the Unity buffer + `_SnapshotMeta`.
		void render();

		// Instance count for the API (DrawMeshInstancedIndirect), clamped to the buffer
		// capacity. 1-frame-late (the snapshot's published count) — see B_snapshot.md.
		int latest_count() const;

		// Bond segment count for the API (the bond draw count): Σ visible layers'
		// landed bond totals, clamped to the bond buffer capacity.
		int latest_bond_count() const;

	private:
		SnapshotBuffer* m_buffer;
		cudaStream_t    m_stream = nullptr;

		// Latest view camera (D4). Valid after the first set_view_camera; until then
		// the transform falls back to the snapshot's set_camera.
		GlobalPosition m_view_camera{};
		bool           m_view_camera_valid = false;

		int            m_layer_mode = 2;   // 0 front only / 1 back only / 2 front over back

		bool front_visible() const { return m_layer_mode != 1; }
		bool back_visible() const  { return m_layer_mode != 0; }

		// Interop resources: the unified particle buffer + the small meta buffer.
		cudaGraphicsResource* m_particle_resource = nullptr;
		cudaGraphicsResource* m_meta_resource     = nullptr;
		cudaGraphicsResource* m_bond_resource     = nullptr;   // RawBond segments (optional)
		int                   m_particle_capacity = 0;   // in RawParticle instances
		int                   m_bond_capacity     = 0;   // in RawBond segments
#ifdef _WIN32
		ID3D11Multithread*    m_d3d_multithread   = nullptr;
#endif

		void register_resource(cudaGraphicsResource** res, void* native_ptr);
		void setup_multithread(void* native_ptr);
		void unregister_all();

		// D3D11 device critical section around interop map/unmap (interop-hang fix).
		void d3dLockEnter() {
#ifdef _WIN32
			if (m_d3d_multithread != nullptr) m_d3d_multithread->Enter();
#endif
		}
		void d3dLockLeave() {
#ifdef _WIN32
			if (m_d3d_multithread != nullptr) m_d3d_multithread->Leave();
#endif
		}
	};
}
