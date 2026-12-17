#pragma once

#include "data_set/structures/domain.h"
#include "core/domain_offset.h"
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/spawn_buffer.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/spatial_ops.h"
#include "core/configs/spatial_config.h"
#include "data_set/structures/domains_particle_offset.h"


// Namespace-import aliases for the domain-content-edit kernels (spawn / remove), mirroring
// sim_data_set_import.h / sim_core_import.h. The content kernels operate on domain data via
// CORE spatial ops + data_set types (NOT physics dynamics), so this pulls exactly those into
// the domains_management::content namespace — keeping the layering clean (content -> core +
// data_set, no dependency on physics_engine). double4_16a / make_double4_16a are CUDA-global
// (the aligned successors of the deprecated double4) and need no alias.
namespace particle_craft::domains_management::content
{
	using Domain               = data_set::Domain;
	using DomainOffsets        = ::igw::DomainOffsets;
	using DomainAccessor = data_set::DomainAccessor;
	using SpawnBuffer          = data_set::SpawnBuffer;

	// Domain-window spatial ops: AABB bounds test + per-domain molecule cap.
	using DomOps = core::operations::MakeSpatialOps<core::config::spatial::WinGridConfigH0>;

	// Local-coordinate offset helpers (world <-> domain-local).
	namespace offset = core::operations::offset;
}
