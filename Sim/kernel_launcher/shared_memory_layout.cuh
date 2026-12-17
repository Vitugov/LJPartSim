#pragma once

#include <cuda_runtime.h>
#include <cstddef>
#include <tuple>


namespace particle_craft::physics_engine
{
	// ========================================================================
	// Compile-time DYNAMIC shared-memory layout descriptor.
	//
	// One Slot<T, COUNT> list per operation declares the layout; the aligned
	// slot offsets AND the operation's DYNAMIC_SHARED_MEMORY_BYTES are both
	// derived from it — the hand-summed byte constants and the pointer-
	// arithmetic chains cannot drift apart anymore, and every slot is
	// alignof-aligned by construction.
	//
	// Usage inside an operation:
	//   using Shmem = SharedLayout<
	//       Slot<palette::PalPotentialsShared>,        // 0: sh_potentials
	//       Slot<lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>>;  // 1: sh_positions
	//   static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
	//   ...
	//   extern __shared__ char shared_mem[];
	//   auto* sh_lj_potentials_lookup = Shmem::get<0>(shared_mem);
	//   auto* sh_positions            = Shmem::get<1>(shared_mem);
	//
	// (STATIC shared memory — the __shared__ variables inside process() — is
	// deliberately NOT covered: operations document it via their
	// STATIC_SHARED_MEMORY_BYTES constant.)
	// ========================================================================

	template<typename T, size_t COUNT = 1>
	struct Slot {
		using type = T;
		static constexpr size_t count = COUNT;
	};

	namespace shmem_detail
	{
		__host__ __device__
		constexpr size_t align_up(size_t value, size_t alignment) {
			return (value + alignment - 1) / alignment * alignment;
		}

		template<size_t N>
		struct LayoutMeta {
			size_t offsets[N];
			size_t bytes;
		};

		template<class... Slots>
		__host__ __device__
		constexpr LayoutMeta<sizeof...(Slots)> compute_layout() {
			LayoutMeta<sizeof...(Slots)> meta{};
			size_t offset = 0;
			size_t i = 0;
			((offset = align_up(offset, alignof(typename Slots::type)),
			  meta.offsets[i++] = offset,
			  offset += sizeof(typename Slots::type) * Slots::count), ...);
			meta.bytes = offset;
			return meta;
		}
	}

	template<class... Slots>
	struct SharedLayout {
		static constexpr size_t SLOT_COUNT = sizeof...(Slots);

		// Total dynamic shared bytes (aligned offsets included).
		static constexpr size_t BYTES = shmem_detail::compute_layout<Slots...>().bytes;

		// Typed pointer to slot I inside the dynamic shared block.
		template<size_t I>
		__device__ __forceinline__
		static auto get(char* shared_mem) {
			static_assert(I < SLOT_COUNT, "SharedLayout: slot index out of range");
			using T = typename std::tuple_element_t<I, std::tuple<Slots...>>::type;
			constexpr size_t offset = shmem_detail::compute_layout<Slots...>().offsets[I];
			return reinterpret_cast<T*>(shared_mem + offset);
		}
	};
}
