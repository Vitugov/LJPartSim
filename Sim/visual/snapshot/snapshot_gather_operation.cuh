#pragma once

#include <cuda_runtime.h>
#include "visual/snapshot/snapshot.h"
#include "visual/speed_encoding.cuh"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/lj_workspace.h"
#include "data_set/structures/domain_accessor.cuh"
#include "active/domain_neighbors.h"
#include "core/domain_offset.h"


// ============================================================================
//  Snapshot gather — reads the ORIGINAL per-domain data (win_spatial/dom_spatial
//  for atoms, domain->molecules for molecules) and writes it into the snapshot's
//  fixed per-domain slots. One block per active domain; the domain's world
//  position maps to a viewed-slot inside the rectangle: slot = (y-y0)*w + (x-x0).
//
//  Positions are stored vis_pos_t-native: atoms are a direct copy (win_spatial
//  position is already lj_pos_t == vis_pos_t), molecules quantize float2 into it.
//  Mode-parameterized on the source trait; the output is uniform.
// ============================================================================

namespace particle_craft::visual::snapshot_gather
{
	using data_set::vis_pos_t;
	using igw::DomainOffsets;

	// --- mode sources (read the ORIGINAL location; vis_pos_t-native) ---
	// F4: type_id() also packs the quantized molecule-COM speed into bits 16–31
	// (speed_encoding.cuh); atoms share their molecule's speed via the existing
	// dom_spatial.to_molecule reverse map + the shared 9-entry neighbor-domain
	// pointer table (same resolve pattern as the fused LJ kernel).

	struct MoleculesSource {
		using DataSource = data_set::DomainAccessor;
		// Molecules read their OWN domain only — no neighbor table needed.
		static constexpr bool NEEDS_NEIGHBOR_DOMAINS = false;
		const data_set::Domain* domain;

		__device__ __forceinline__ MoleculesSource(DataSource ds, int idx,
			const data_set::Domain* const* /*sh_domains*/)
			: domain(ds.get_domain(idx)) {}

		__device__ __forceinline__ bool valid() const { return domain != nullptr; }
		__device__ __forceinline__ int count() const { return static_cast<int>(domain->molecules_count); }
		__device__ __forceinline__ vis_pos_t local_pos(int i) const {
			return vis_pos_t(domain->molecules.position[i]);   // quantize float2 -> vis_pos_t
		}
		__device__ __forceinline__ uint32_t type_id(int i) const {
			// .index(): bit A (REACTION_BLOCKED) must not leak into visuals.
			return static_cast<uint32_t>(domain->molecules.molecule_type_id[i].index())
			     | encode_speed16(domain->molecules.velocity[i]);
		}
	};

	struct AtomsSource {
		using DataSource = data_set::DomainWorkspaceAccessor;
		// Sites may belong to neighbor-domain molecules (halo window) — resolve
		// the COM velocity through the shared neighbor-domain pointer table.
		static constexpr bool NEEDS_NEIGHBOR_DOMAINS = true;
		const data_set::LJWorkspace* lj;
		const data_set::Domain* const* sh_domains;

		__device__ __forceinline__ AtomsSource(DataSource ds, int idx,
			const data_set::Domain* const* sh_domains_)
			: lj(&ds.workspace(idx)->lj_data), sh_domains(sh_domains_) {}

		__device__ __forceinline__ bool valid() const { return lj != nullptr; }
		__device__ __forceinline__ int count() const { return lj->dom_spatial.layout.total_elements; }
		__device__ __forceinline__ vis_pos_t local_pos(int i) const {
			const uint16_t w = lj->dom_spatial.to_win_spatial[i];
			return lj->win_spatial.position[w];                // lj_pos_t == vis_pos_t -> direct copy
		}
		__device__ __forceinline__ uint32_t type_id(int i) const {
			const uint16_t w = lj->dom_spatial.to_win_spatial[i];
			// The window byte is a PALETTE index — decode to the global LJ id for the client.
			const uint32_t type = static_cast<uint32_t>(
				lj->palette.lj_global[lj->win_spatial.lj_type_lambda[w].lj_type]);
			// Site -> molecule (coalesced 4 B) -> COM velocity (one dependent
			// gather-class load, same locality class as the win_spatial reads).
			const data_set::mol_scatter_ref ref = lj->dom_spatial.to_molecule[i];
			const data_set::Domain* src = sh_domains[ref.get_domain_dir()];
			return type | encode_speed16(src->molecules.velocity[ref.get_mol_idx()]);
		}
	};

	// --- gather kernel: block per active domain, stride over particles ---
	// count[] must be pre-zeroed (viewed cells without an active domain stay 0).
	// slot_bound = viewed_count: domains mapping to slot >= slot_bound are dropped
	//              (only reachable at extreme zoom-out where area > viewed capacity).

	template<typename Source>
	__global__ void gather_snapshot_kernel(
		typename Source::DataSource data_source,
		data_set::DomainAccessor accessor,     // F4: the layer's domain accessor (speed resolve)
		igw::DomainNeighbors* neighbors,       // F4: slot-indexed 3x3 neighbor table
		igw::DomainOffsets** domain_offsets,
		RectPod rect,
		SnapshotLayer layer,
		int domains_count,
		int slot_bound)
	{
		const int domain_idx = blockIdx.y;
		if (domain_idx >= domains_count) return;

		const igw::DomainOffsets* off = domain_offsets[domain_idx];
		if (off == nullptr) return;

		// World position -> viewed-slot; skip domains outside the rectangle.
		const int lx = off->domain_offset.x - rect.x0;
		const int ly = off->domain_offset.y - rect.y0;
		if (lx < 0 || lx >= rect.w || ly < 0 || ly >= rect.h) return;
		const int slot = ly * rect.w + lx;
		if (slot < 0 || slot >= slot_bound) return;

		// Neighbor-domain pointer table (F4 atoms speed resolve) — exactly the
		// fused LJ kernel's sh_domains pattern. Compile-time skipped (and the
		// barrier with it) for sources that read their own domain only.
		__shared__ const data_set::Domain* sh_domains[igw::directions::COUNT];
		if constexpr (Source::NEEDS_NEIGHBOR_DOMAINS) {
			if (threadIdx.x < igw::directions::COUNT) {
				sh_domains[threadIdx.x] =
					accessor.get_domain(neighbors[domain_idx].neighbor_indices[threadIdx.x]);
			}
			__syncthreads();
		}

		Source src(data_source, domain_idx, sh_domains);
		if (!src.valid()) return;

		int n = src.count();
		if (n > VIS_PER_DOMAIN_LIMIT) n = VIS_PER_DOMAIN_LIMIT;

		DomainVisualSnapshot& block = layer.domains[slot];
		for (int i = threadIdx.x; i < n; i += blockDim.x) {
			block.local_pos[i] = src.local_pos(i);
			block.type_id[i]   = src.type_id(i);
		}
		if (threadIdx.x == 0) {
			layer.count[slot] = n;
		}
	}
}
