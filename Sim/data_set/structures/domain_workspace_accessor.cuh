#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include <cstddef>

// Strided view over the igw per-slot AUX block (D2). The single door to the
// per-slot workspaces: the block is one contiguous [capacity x stride] array
// per layer, so slot i lives at base + i*stride and the optional feature
// sections sit at fixed byte offsets inside each slot's block:
//     [ DomainWorkspace | GravityWorkspace? | CoulombWorkspace? | BondWorkspace? ]
// No pointer table — pure arithmetic. Assembled host-side by the Sim bridge
// from RawActiveView (base = layer aux, stride = aux_block_size).
//
// At the 4a accessor sweep the block is exactly one DomainWorkspace
// (stride == sizeof(DomainWorkspace), section offsets 0), so workspace(i) is
// bit-identical to the old &domains_workspaces[i]. The section offsets are
// filled by the layout calculator when the sections land (4b).
namespace particle_craft::data_set
{
	struct DomainWorkspace;
	struct GravityWorkspace;
	struct CoulombWorkspace;
	struct BondWorkspace;

	struct DomainWorkspaceAccessor {
		char*    m_base = nullptr;      // layer aux base (front or back)
		uint32_t m_stride = 0;          // bytes per slot
		uint32_t m_gravity_off = 0;     // section byte offsets (0 = disabled, never read)
		uint32_t m_coulomb_off = 0;
		uint32_t m_bond_off = 0;

		__host__ __device__ __forceinline__
		DomainWorkspace* workspace(const int i) const {
			return reinterpret_cast<DomainWorkspace*>(
				m_base + static_cast<size_t>(i) * m_stride);
		}
		__host__ __device__ __forceinline__
		GravityWorkspace* gravity(const int i) const {
			return reinterpret_cast<GravityWorkspace*>(
				m_base + static_cast<size_t>(i) * m_stride + m_gravity_off);
		}
		__host__ __device__ __forceinline__
		CoulombWorkspace* coulomb(const int i) const {
			return reinterpret_cast<CoulombWorkspace*>(
				m_base + static_cast<size_t>(i) * m_stride + m_coulomb_off);
		}
		__host__ __device__ __forceinline__
		BondWorkspace* bond(const int i) const {
			return reinterpret_cast<BondWorkspace*>(
				m_base + static_cast<size_t>(i) * m_stride + m_bond_off);
		}
	};
}
