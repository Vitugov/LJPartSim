#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/bond/bond_obituary.cuh"
#include "data_set/structures/bond_catalog.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::bond {

	// ========================================================================
	// The DEATH DROP (владелец 2026-07-28, «вариант 1» — закрыть смерть в её
	// собственном апдейте): rides IMMEDIATELY AFTER each ring consolidation
	// (Settle and TrailingSettle) and removes the surviving partners' half-
	// records of every molecule that died since the previous drop — the
	// obituary lists are consumed IN THE SAME begin/complete half they were
	// published in, and cleared right after. BondWorkspace carries NOTHING
	// across an update boundary (the constitution restored): an active-set
	// rebuild, a save/load or a paused camera pan can never see a pending
	// list — none exists.
	//
	// This retires the prune's obituary MISS-branch (the prune is back to
	// pure mutuality + sleep — «промах словаря → сон» is pure paging
	// semantics again) and the Stage clear rider. The rule of three outcomes
	// becomes: резолв → жива; смерть → дроп В СВОЁМ апдейте (this pass);
	// промах → сон (пейджинг).
	//
	// Coverage per call site: the Settle drop consumes the prep-#1
	// publishers (rect removals, obj-removals hook, transit deaths of the
	// first scatter) — including PAUSED refreshes, where the update never
	// reaches its tail; the TrailingSettle drop consumes the Tail (reaction
	// deaths) and the trailing-prep publishers (tunnel removals, transit).
	//
	// Race-freedom in ONE launch: each domain rewrites ONLY ITS OWN rows;
	// the neighbours' obituary lists are read-only here (the clear is a
	// separate launch behind the boundary). Determinism: membership-based
	// drops with stable in-row compaction — canonical bytes, no ordering.
	//
	// Early exit (owner directive): one 9-neighbourhood count scan — the
	// pass is a handful of reads on every update without nearby deaths.
	// ========================================================================
	struct BondDeathDropOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			DomOps::Cfg::LJ_LIMIT>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::Domain* domain = data.get_domain(domain_idx);
			if (domain == nullptr) return;
			const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

			// Early exit: no deaths published in the 9-neighbourhood. Uniform
			// per-thread evaluation — a handful of reads, no sync needed.
			bool any = data.workspaces.bond(domain_idx)->obituary_count != 0;
			for (int dir = 0; dir < igw::directions::COUNT && !any; ++dir) {
				if (!neighbors.has_neighbor[dir]) continue;
				const int n_idx = neighbors.neighbor_indices[dir];
				if (n_idx < 0 || n_idx == domain_idx) continue;
				any = data.workspaces.bond(n_idx)->obituary_count != 0;
			}
			if (!any) return;

			data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(domain_idx);
			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			for (int r = thread_idx; r < data_set::BondCatalog::SITE_ROWS;
				r += block_size)
			{
				const int cnt = min(static_cast<int>(catalog->partner_count[r]),
					ROW_SLOTS);
				if (cnt == 0) continue;
				int keep = 0;
				bool changed = false;
				for (int s = 0; s < cnt; ++s) {
					const uint32_t tag = catalog->partner_tag[r][s];
					const uint8_t ord = catalog->partner_ord[r][s];
					if (tag != 0u && obituary_lists_contain(data.workspaces,
							neighbors, domain_idx, tag)) {
						changed = true;
						continue;   // the partner died this update — drop the half
					}
					if (keep != s) {
						catalog->partner_tag[r][keep] = tag;
						catalog->partner_ord[r][keep] = ord;
					}
					++keep;
				}
				if (changed) {
					catalog->partner_count[r] = static_cast<uint8_t>(keep);
					for (int s = keep; s < cnt; ++s) {
						catalog->partner_tag[r][s] = 0;
						catalog->partner_ord[r][s] = 0;
					}
				}
			}
		}
	};

	// Drop, then clear — the clear is its own launch so every domain's
	// neighbourhood reads complete first (the launch boundary is the barrier).
	struct BondDeathDropPhase {
		static void execute(KernelDataSet& data,
			const int domains_count,
			cudaStream_t stream = nullptr)
		{
			nvtx3::scoped_range _nvtx{ "bond_death_drop" };
			launch<BondDeathDropOperation>(data, domains_count, stream);
			DEBUG_SYNC();
			BondObituaryClearLaunch::execute(data.workspaces, domains_count, stream);
			DEBUG_SYNC();
		}
	};
}
