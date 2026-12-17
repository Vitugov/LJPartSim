#pragma once

#include "infinite_gpu_world.h"
#include "core/accessor.cuh"


namespace igw
{
	/**
	 * Header-only typed facade over the type-erased engine: the consumer
	 * instantiates it with its own content struct and per-slot AUX scratch
	 * struct, and gets a typed device view + a size-correct WorldDesc while the
	 * engine itself stays compiled once and byte-oriented.
	 */
	template<class Content, class Aux>
	class TypedWorld {
	public:
		explicit TypedWorld(InfiniteGpuWorld& world) : m_world(&world) {}

		// WorldDesc with the content/aux sizes derived from the types.
		static WorldDesc make_desc(std::unique_ptr<storage::DomainContentProvider> provider,
		                           bool two_layers, int active_capacity)
		{
			WorldDesc desc;
			desc.provider = std::move(provider);
			desc.content_block_size = sizeof(Content);
			desc.aux_block_size = sizeof(Aux);
			desc.two_layers = two_layers;
			desc.active_capacity = active_capacity;
			return desc;
		}

		ActiveView<Content, Aux> view() const
		{
			const RawActiveView raw = m_world->view();
			ActiveView<Content, Aux> v;
			v.back = Accessor<Content>{ raw.back_slots };
			v.front = Accessor<Content>{ raw.front_slots };
			v.offsets = raw.offsets;
			v.back_aux = static_cast<Aux*>(raw.back_aux);
			v.front_aux = static_cast<Aux*>(raw.front_aux);
			v.neighbors = raw.neighbors;
			v.count = raw.count;
			return v;
		}

		InfiniteGpuWorld& world() const { return *m_world; }

	private:
		InfiniteGpuWorld* m_world;
	};
}
