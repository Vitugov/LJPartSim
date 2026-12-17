#pragma once

#include <cuda_runtime.h>
#include "core/common/device_span.h"
#include "gcore/h_array.h"
#include "gcore/cuda_error_check.h"


namespace particle_craft::data_set
{
	struct PhysicsConstantsLookup {

		// Default constructor
		__host__ __forceinline__
		PhysicsConstantsLookup() : gravity(make_float2(0.0f, 0.0f)) {}

		// Constructor with gravity vector (F6: runtime-settable 2D gravity)
		__host__ __forceinline__
		explicit PhysicsConstantsLookup(float2 gravity_param)
			: gravity(gravity_param) {}

		// Set gravity vector
		__host__ __forceinline__
		void set_gravity(float2 value) {
			gravity = value;
		}

		// Get gravity vector on device
		__device__ __forceinline__
		float2 get_gravity() const {
			return gravity;
		}

		// Load from global memory to shared memory
		__device__ __forceinline__
		void load_from(const PhysicsConstantsLookup* global, int thread_idx, int block_size) {
			if (thread_idx == 0) {
				gravity = global->gravity;
			}
		}

	private:
		float2 gravity;
	};

	// ========================================================================
	// PhysicsConstantsChannel — host-side writer for the device
	// PhysicsConstantsLookup (F6). Owns a pinned staging slot; set_gravity()
	// enqueues the H2D on the given (sim) stream — ordered after the in-flight
	// update, applied from the next one. Latest-wins: a second set before the
	// first copy lands re-stages the newer value (both queued copies then
	// carry it — transiently applying the newest one update early is fine).
	// Single writer: the owner thread. This class is the template for every
	// later "host writes a small device constant" need.
	// ========================================================================
	class PhysicsConstantsChannel {
	public:
		// span: the device lookup slot (the DeviceSpan is a const VIEW of the
		// mutable lookup-block memory; the channel is its single runtime writer,
		// hence the const_cast). initial: the init-time gravity for the mirror.
		PhysicsConstantsChannel(core::common::DeviceSpan<PhysicsConstantsLookup> span,
		                        float2 initial)
			: m_device(const_cast<PhysicsConstantsLookup*>(span.ptr))
			, m_staging(1)
			, m_current(initial) {
			m_staging[0] = PhysicsConstantsLookup(initial);
		}

		void set_gravity(float2 g, cudaStream_t stream) {
			m_current = g;
			m_staging[0] = PhysicsConstantsLookup(g);
			CHECK_CUDA_ERROR(cudaMemcpyAsync(m_device, m_staging.data(),
				sizeof(PhysicsConstantsLookup), cudaMemcpyHostToDevice, stream));
		}

		// Host mirror of the last SET value (persistence: the save path writes
		// this, not the init-time settings value).
		float2 current() const { return m_current; }

	private:
		PhysicsConstantsLookup* m_device;                  // device slot (memory owned by the lookup block)
		gcore::h_array<PhysicsConstantsLookup> m_staging;  // pinned staging slot
		float2 m_current;
	};
}
