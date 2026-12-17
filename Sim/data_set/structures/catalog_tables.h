#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <cstdint>
#include "core/common/device_span.h"
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/lj_potential.h"
#include "data_set/structures/lj_bond_scalars.h"
#include "data_set/structures/liq_bounds.h"
#include "data_set/primitives/half.h"


namespace particle_craft::data_set
{
	// ========================================================================
	// Catalog tables — the GLOBAL per-type data, indexed by the GLOBAL type
	// ids (MolType::index() for molecule types, the catalog's LJ id for atom
	// types), RUNTIME-SIZED by the loaded catalog (docs/type_palette_plan.md
	// §3.1). Global memory only — never staged into shared as a whole: the
	// hot kernels read their per-window PALETTE (step 3 of the plan), cold
	// kernels that resolve a molecule's type through `Domain` read these.
	//
	// Sites are a CSR: site_base[t] .. site_base[t+1] are the rows of
	// molecule type t in canonical site order (rank = the catalog's site
	// ordinal, the same ordinal the bond catalog rows and `lj_id` carry).
	// ========================================================================
	struct CatalogTables {
		using Span32 = core::common::DeviceSpan<uint32_t>;

		// ---- molecule types (global id) ----
		core::common::DeviceSpan<uint32_t>  site_base;        // [mol_types + 1]
		core::common::DeviceSpan<rel_pos_t> site_rel_pos;     // [sum of sites]
		core::common::DeviceSpan<uint16_t>  site_lj_type;     // [sum of sites], global LJ id
		core::common::DeviceSpan<float>     inv_mass;         // [mol_types]
		core::common::DeviceSpan<float>     inv_moi;          // [mol_types] (0 = rotation disabled)
		core::common::DeviceSpan<float>     max_lj_radius;    // [mol_types]
		core::common::DeviceSpan<float>     chemical_energy;  // [mol_types]
		core::common::DeviceSpan<__half>    heat_capacity;    // [mol_types] fp16 (catalog v3)
		core::common::DeviceSpan<LiqBounds> liq_bounds;       // [mol_types]

		// ---- LJ types (global id) ----
		core::common::DeviceSpan<LJPotential>   potential;    // [lj_types]
		core::common::DeviceSpan<LJBondScalars> bond_scalars; // [lj_types]

		int mol_types = 0;
		int lj_types = 0;

		// ---- device accessors (the only way kernels read the catalog) ----
		__device__ __forceinline__ int site_count(const int mol_type) const {
			return static_cast<int>(site_base.ptr[mol_type + 1] - site_base.ptr[mol_type]);
		}
		__device__ __forceinline__ int site_row(const int mol_type, const int rank) const {
			return static_cast<int>(site_base.ptr[mol_type]) + rank;
		}
		__device__ __forceinline__ rel_pos_t site_rel_pos_of(const int mol_type, const int rank) const {
			return site_rel_pos.ptr[site_row(mol_type, rank)];
		}
		__device__ __forceinline__ int site_lj_type_of(const int mol_type, const int rank) const {
			return static_cast<int>(site_lj_type.ptr[site_row(mol_type, rank)]);
		}
		__device__ __forceinline__ float inv_mass_of(const int mol_type) const {
			return inv_mass.ptr[mol_type];
		}
		__device__ __forceinline__ float inv_moi_of(const int mol_type) const {
			return inv_moi.ptr[mol_type];
		}
		__device__ __forceinline__ float max_lj_radius_of(const int mol_type) const {
			return max_lj_radius.ptr[mol_type];
		}
		__device__ __forceinline__ float chemical_energy_of(const int mol_type) const {
			return chemical_energy.ptr[mol_type];
		}
		__device__ __forceinline__ float heat_capacity_of(const int mol_type) const {
			return primitives::HalfPolicy::to_float(heat_capacity.ptr[mol_type]);
		}
		__device__ __forceinline__ LiqBounds liq_bounds_of(const int mol_type) const {
			return liq_bounds.ptr[mol_type];
		}
		__device__ __forceinline__ LJPotential potential_of(const int lj_type) const {
			return potential.ptr[lj_type];
		}
		__device__ __forceinline__ LJBondScalars bond_scalars_of(const int lj_type) const {
			return bond_scalars.ptr[lj_type];
		}
	};
}
