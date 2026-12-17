#include "visual/unity/unity_buffer_filler.h"
#include "visual/unity/unity_buffer_fill_operation.cuh"
#include "data_set/primitives/raw_particle.h"
#include "core/common/scope_exit.h"
#include "gcore/cuda_error_check.h"
#include "core/common/nvtx_profiling.h"
#include "core/configs/domains_config.h"
#include <algorithm>
#include <cmath>


namespace particle_craft::visual
{
	using unity_fill::SnapshotMetaGpu;

	// ========================================================================
	// D4 camera hybrid (see D4_camera_hybrid.md): resolve the transform camera
	// from the latest VIEW camera vs the snapshot's applicability stamp.
	// Per-axis, world units:
	//   1. disp within the render_margin ring        -> fresh view camera (smooth pan)
	//   2. disp within half the coverage             -> set + clamp(disp, ±margin)
	//                                                    (follow the pan to the coverage edge)
	//   3. beyond (teleport)                         -> hold set_camera (freeze -> cut)
	// Case 1 is the identity region of case 2's clamp -> 1<->2 continuous; the 2<->3
	// boundary is a <=margin jump-back (unreachable in normal pan; hysteresis if ever seen).
	// ========================================================================
	static GlobalPosition resolveRenderCamera(const SnapshotMeta& meta,
	                                          const GlobalPosition& view_camera,
	                                          bool view_camera_valid)
	{
		if (!view_camera_valid) return meta.set_camera;

		namespace dom = core::config::domains;
		const double2 set_w  = meta.set_camera.to_world_position();
		const double2 view_w = view_camera.to_world_position();
		const double dx = view_w.x - set_w.x;
		const double dy = view_w.y - set_w.y;

		// Coverage = view(set_camera) + a render_margin ring of domains: any center
		// shift <= margin*domain keeps the viewport inside it, viewport-size-free.
		const double margin_x = meta.render_margin * static_cast<double>(dom::WIDTH);
		const double margin_y = meta.render_margin * static_cast<double>(dom::HEIGHT);

		if (std::abs(dx) < margin_x && std::abs(dy) < margin_y) {
			return view_camera;                                   // 1: fresh
		}

		const double half_w = meta.viewed_rect.w * static_cast<double>(dom::WIDTH)  * 0.5;
		const double half_h = meta.viewed_rect.h * static_cast<double>(dom::HEIGHT) * 0.5;
		if (std::abs(dx) >= half_w || std::abs(dy) >= half_h) {
			return meta.set_camera;                               // 3: hold
		}

		return GlobalPosition(make_double2(                       // 2: clamp to the ring
			set_w.x + std::clamp(dx, -margin_x, margin_x),
			set_w.y + std::clamp(dy, -margin_y, margin_y)));
	}

	// Layer flag packed into RawParticle.packed. F4 moved it from bit 16 to
	// bit 15: bits 0-14 type id, bit 15 layer, bits 16-31 quantized speed
	// (speed_encoding.cuh — already present in the snapshot type word).
	// Bit 15 = the API layer index (0 = front, 1 = back) since the layer
	// display plan — it used to be inverted (1 = front).
	static constexpr uint32_t FRONT_LAYER_FLAG = 0u;
	static constexpr uint32_t BACK_LAYER_FLAG  = (1u << 15);

	// Scope-exit guard (scope_exit.h): render() can fail mid-body (CHECK_CUDA_ERROR
	// throws), and an unreleased D3D critical section or a still-mapped resource
	// would deadlock Unity's Present.
	using core::common::ScopeExit;

	UnityBufferFiller::UnityBufferFiller(SnapshotBuffer* buffer)
		: m_buffer(buffer)
	{
		// Render stream (D1b): NON-BLOCKING — does not serialize at null-stream ops (the
		// rebuild's still-synchronous sync_to_gpu barriers the blocking sim stream, not
		// render; render reads only snapshot arrays + the interop buffer, disjoint from
		// the working-set tables). HIGH priority — the fill preempts queued sim kernels
		// at the hardware scheduler (CUDA-only; does not order the D3D graphics engine).
		int least = 0, greatest = 0;
		CHECK_CUDA_ERROR(cudaDeviceGetStreamPriorityRange(&least, &greatest));
		CHECK_CUDA_ERROR(cudaStreamCreateWithPriority(&m_stream, cudaStreamNonBlocking, greatest));
	}

	UnityBufferFiller::~UnityBufferFiller()
	{
		// A fill kernel may still read the snapshot / write the mapped buffer on m_stream;
		// drain before releasing interop resources and the stream.
		cudaDeviceSynchronize();
		unregister_all();
		if (m_stream != nullptr) {
			cudaStreamDestroy(m_stream);
			m_stream = nullptr;
		}
	}

	void UnityBufferFiller::register_resource(cudaGraphicsResource** res, void* native_ptr)
	{
#ifdef _WIN32
		if (native_ptr == nullptr) return;
		ID3D11Resource* resource = reinterpret_cast<ID3D11Resource*>(native_ptr);
		CHECK_CUDA_ERROR(cudaGraphicsD3D11RegisterResource(
			res, resource, cudaGraphicsRegisterFlagsNone));
#else
		(void)res; (void)native_ptr;
#endif
	}

	void UnityBufferFiller::setup_multithread(void* native_ptr)
	{
#ifdef _WIN32
		// Enable D3D11 multithread protection and keep the ID3D11Multithread interface so
		// render() can wrap its map/unmap in Enter()/Leave(). Query it from the IMMEDIATE
		// CONTEXT (the single-threaded one) — serializes our interop against Unity's Present
		// (the CUDA-D3D11 interop driver-hang fix at high FPS; NVIDIA forum #232326).
		if (native_ptr == nullptr) return;
		ID3D11Resource* resource = reinterpret_cast<ID3D11Resource*>(native_ptr);
		ID3D11Device* device = nullptr;
		resource->GetDevice(&device);
		if (device != nullptr) {
			ID3D11DeviceContext* ctx = nullptr;
			device->GetImmediateContext(&ctx);
			if (ctx != nullptr) {
				ID3D11Multithread* mt = nullptr;
				if (SUCCEEDED(ctx->QueryInterface(__uuidof(ID3D11Multithread),
						reinterpret_cast<void**>(&mt))) && mt != nullptr) {
					mt->SetMultithreadProtected(TRUE);
					m_d3d_multithread = mt;   // released in unregister_all()
				}
				ctx->Release();
			}
			device->Release();
		}
#else
		(void)native_ptr;
#endif
	}

	void UnityBufferFiller::unregister_all()
	{
		if (m_particle_resource != nullptr) {
			cudaGraphicsUnregisterResource(m_particle_resource);
			m_particle_resource = nullptr;
		}
		if (m_meta_resource != nullptr) {
			cudaGraphicsUnregisterResource(m_meta_resource);
			m_meta_resource = nullptr;
		}
		if (m_bond_resource != nullptr) {
			cudaGraphicsUnregisterResource(m_bond_resource);
			m_bond_resource = nullptr;
		}
		m_particle_capacity = 0;
		m_bond_capacity = 0;
#ifdef _WIN32
		if (m_d3d_multithread != nullptr) {
			m_d3d_multithread->Release();
			m_d3d_multithread = nullptr;
		}
#endif
	}

	void UnityBufferFiller::register_graphics_buffer(UnityRenderSettings settings)
	{
		unregister_all();
		register_resource(&m_particle_resource, settings.particleBuffer);
		register_resource(&m_meta_resource, settings.snapshotMetaBuffer);
		register_resource(&m_bond_resource, settings.bondBuffer);
		m_particle_capacity = settings.particleBufferSize;
		m_bond_capacity = (settings.bondBufferSize > 0) ? settings.bondBufferSize : 0;
		// One multithread handle for the device (both buffers live on the same device).
		setup_multithread(settings.particleBuffer);
	}

	void UnityBufferFiller::set_view_camera(double world_x, double world_y)
	{
		m_view_camera = GlobalPosition(make_double2(world_x, world_y));
		m_view_camera_valid = true;
	}

	void UnityBufferFiller::render()
	{
		PC_NVTX_SCOPE("UnityBufferFiller.render");
		if (m_buffer == nullptr || m_particle_resource == nullptr) return;

		const Snapshot& snap = m_buffer->acquire_latest();
		const int layer_count = snap.meta.layer_count;
		if (snap.meta.viewed_count <= 0) return;

		// D4 camera hybrid: substitute the resolved transform camera into the LOCAL
		// meta copy (kernels take it by value) — the fill kernel stays camera-agnostic.
		SnapshotMeta meta = snap.meta;
		meta.set_camera = resolveRenderCamera(snap.meta, m_view_camera, m_view_camera_valid);

		// Map particle (+ meta) and hold the D3D critical section across map -> kernels ->
		// unmap so our immediate-context access can't race Unity's Present. Both the
		// lock and the mapping are scope-guarded: guards run in reverse order (unmap,
		// then leave) on every exit path, including a throwing CHECK_CUDA_ERROR.
		d3dLockEnter();
		ScopeExit lock_guard([this] { d3dLockLeave(); });

		// Resources mapped together: particles (always), meta and bonds (optional).
		cudaGraphicsResource* resources[3] = { m_particle_resource, nullptr, nullptr };
		int n_res = 1;
		if (m_meta_resource != nullptr) resources[n_res++] = m_meta_resource;
		if (m_bond_resource != nullptr) resources[n_res++] = m_bond_resource;
		CHECK_CUDA_ERROR(cudaGraphicsMapResources(n_res, resources, m_stream));
		ScopeExit unmap_guard([&] {
			CHECK_CUDA_ERROR_NOTHROW(cudaGraphicsUnmapResources(n_res, resources, m_stream));
		});

		RawParticle* particles = nullptr;
		size_t p_size = 0;
		CHECK_CUDA_ERROR(cudaGraphicsResourceGetMappedPointer(
			reinterpret_cast<void**>(&particles), &p_size, m_particle_resource));

		SnapshotMetaGpu* meta_out = nullptr;
		if (m_meta_resource != nullptr) {
			size_t m_size = 0;
			CHECK_CUDA_ERROR(cudaGraphicsResourceGetMappedPointer(
				reinterpret_cast<void**>(&meta_out), &m_size, m_meta_resource));
		}

		RawBond* bonds_out = nullptr;
		if (m_bond_resource != nullptr) {
			size_t b_size = 0;
			CHECK_CUDA_ERROR(cudaGraphicsResourceGetMappedPointer(
				reinterpret_cast<void**>(&bonds_out), &b_size, m_bond_resource));
		}

		if (particles == nullptr) {
			return;   // guards unmap + release the lock
		}

		// GPU happens-before: the gather (producer, sim stream) must complete before the
		// fill reads the slot. Fresh event on the first frames -> no-op.
		CHECK_CUDA_ERROR(cudaStreamWaitEvent(m_stream, snap.ready_event, 0));

		constexpr int BLOCK = 256;
		const dim3 grid(1, snap.meta.viewed_count);
		const int cap = m_particle_capacity;

		// Snapshot layer order: layer[0]=front (z=0), layer[1]=back (z=-2). Only the
		// VISIBLE layers reach the buffer (layer plan, variant 2): back at
		// [0, back.total), front after it; a hidden or absent layer contributes
		// nothing (its total pointer stays null — base offset 0, not counted).
		const int layer_mode = m_layer_mode;
		const int* back_total = (back_visible() && layer_count > 1) ? snap.layer[1].total : nullptr;
		const int* front_total = front_visible() ? snap.layer[0].total : nullptr;

		if (back_total != nullptr) {
			unity_fill::unity_buffer_fill_kernel<<<grid, BLOCK, 0, m_stream>>>(
				meta, snap.layer[1], particles, nullptr, BACK_LAYER_FLAG, cap);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}

		if (front_total != nullptr) {
			unity_fill::unity_buffer_fill_kernel<<<grid, BLOCK, 0, m_stream>>>(
				meta, snap.layer[0], particles, back_total, FRONT_LAYER_FLAG, cap);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}

		// Bond segments (docs/bond_render_plan.md §3.2): the same visible-layers
		// contract — back at [0, back bonds), front after it.
		const int bond_cap = snap.meta.bond_capacity;
		const bool bonds_on = bonds_out != nullptr && bond_cap > 0 && snap.bonds[0].count != nullptr;
		const int* back_bonds  = (bonds_on && back_total != nullptr)  ? snap.bonds[1].total : nullptr;
		const int* front_bonds = (bonds_on && front_total != nullptr) ? snap.bonds[0].total : nullptr;
		if (back_bonds != nullptr) {
			unity_fill::unity_bond_fill_kernel<<<grid, BLOCK, 0, m_stream>>>(
				meta, snap.bonds[1], bonds_out, nullptr, BACK_LAYER_FLAG, bond_cap, m_bond_capacity);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
		if (front_bonds != nullptr) {
			unity_fill::unity_bond_fill_kernel<<<grid, BLOCK, 0, m_stream>>>(
				meta, snap.bonds[0], bonds_out, back_bonds, FRONT_LAYER_FLAG, bond_cap, m_bond_capacity);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}

		// _SnapshotMeta [mode, count, layer_mode, bond_count] written in the same pass
		// (D4 i) -> both modes atomic with the data. count / bond_count = Σ visible
		// totals (device), clamped to the capacities.
		if (meta_out != nullptr) {
			unity_fill::write_snapshot_meta_kernel<<<1, 1, 0, m_stream>>>(
				meta.mode, layer_mode, front_total, back_total, front_bonds, back_bonds,
				meta_out, cap, bond_cap, m_bond_capacity);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}

		// The consumer is done reading this slot after the fill: allow the producer to
		// re-gather into it (cross-stream). No host sync — unmap orders the kernels before
		// the D3D draw on the GPU; the host runs ahead (sync-optimization discipline).
		// The scope guards perform the unmap and release the D3D lock.
		CHECK_CUDA_ERROR(cudaEventRecord(snap.free_event, m_stream));
	}

	int UnityBufferFiller::latest_count() const
	{
		if (m_buffer == nullptr) return 0;
		// Σ of the VISIBLE layers only — the draw count must match what render()
		// packs into the buffer.
		int c = 0;
		if (front_visible()) c += m_buffer->latest_layer_count(0);
		if (back_visible() && m_buffer->layer_count() > 1) c += m_buffer->latest_layer_count(1);
		if (m_particle_capacity > 0 && c > m_particle_capacity) c = m_particle_capacity;
		return c;
	}

	int UnityBufferFiller::latest_bond_count() const
	{
		if (m_buffer == nullptr) return 0;
		int c = 0;
		if (front_visible()) c += m_buffer->latest_bond_count(0);
		if (back_visible() && m_buffer->layer_count() > 1) c += m_buffer->latest_bond_count(1);
		// Snapshot-only (no bond buffer registered): the snapshot count stands —
		// tests read it; a real renderer clamps to its buffer.
		if (m_bond_capacity > 0 && c > m_bond_capacity) c = m_bond_capacity;
		return c;
	}
}
