#pragma once

#include <cuda_runtime.h>
#include <cstdint>

// Block 4 made this the library's typed-facade template (igw::Accessor); the
// bond step promotes it back to a Sim-side struct — same member and method
// names (drop-in), extended with the optional bond CONTENT section:
//     [ Domain | BondCatalog? ]         (content_layout.h)
// The slot table stays the library's void** surface; the bond section sits at
// a fixed byte offset inside each slot's content block. m_bond_off == 0 means
// bonds are disabled for the world (the section is never read then — bond
// kernels are host-gated off).
namespace particle_craft::data_set
{
	struct Domain;
	struct BondCatalog;

	struct DomainAccessor {
		void**   domains = nullptr;
		uint32_t m_bond_off = 0;

		__device__ __forceinline__ Domain* get_domain(int idx) const {
			return static_cast<Domain*>(domains[idx]);
		}
		__device__ __forceinline__ BondCatalog* bond_catalog(int idx) const {
			return reinterpret_cast<BondCatalog*>(
				static_cast<char*>(domains[idx]) + m_bond_off);
		}
	};
}
