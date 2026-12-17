#pragma once

#include <cuda_runtime.h>
#include "domain_offset.h"


namespace igw
{
	struct DomainNeighbors;

	/**
	 * GPU accessor typing a void** slot table as Content* (a single load).
	 * Member/method names match the historical consumer-side accessor so it is
	 * a drop-in replacement at kernel call sites.
	 */
	template<class Content>
	struct Accessor {
		void** domains;

		__device__ __forceinline__ Content* get_domain(int idx) const {
			return static_cast<Content*>(domains[idx]);
		}
	};

	/**
	 * Typed device view of the active set: the raw facade surface
	 * (InfiniteGpuWorld::view) with the content and AUX scratch typed by the
	 * consumer (see typed_world.h).
	 */
	template<class Content, class Aux>
	struct ActiveView {
		Accessor<Content> back;
		Accessor<Content> front;
		DomainOffsets**   offsets;
		Aux*              back_aux;
		Aux*              front_aux;
		DomainNeighbors*  neighbors;
		int               count;
	};
}
