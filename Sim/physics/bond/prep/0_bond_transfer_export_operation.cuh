#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"

namespace particle_craft::physics_engine::bond::preparation {

	// ========================================================================
	// Bond transfer EXPORT (bond_storage_plan §3): pack the leaving molecules'
	// bond data (tag + site rows) from the OLD catalog layout into this
	// domain's out-buffer, at the SAME buffer positions the molecular transfer
	// used (the buffer_pos artifact) — the receiver's linear correspondence
	// (arrival_start[d] + i <-> leave_start[opp] + i) then addresses the
	// packages with zero extra bookkeeping.
	//
	// Row offsets inside the out-buffer are a prefix over sites in BUFFER-
	// POSITION order (not leave-slot arrival order) — deterministic content.
	// Capacity overflow (BOND_TRANSFER_ROWS_LIMIT) clamps PER MOLECULE:
	// rows_span = {0,0} + a loud CAP_OVERFLOW_BOND_TRANSFER marker — the
	// molecule transfers fine, its BOND data is dropped (never corrupted).
	//
	// One block per domain (the PrepareTransfer shape); runs AFTER the
	// molecular prep pipeline (manifest + buffer_pos ready, catalog still in
	// the OLD layout) and BEFORE the bond row scatter (which consumes peer
	// out-buffers for arrivals).
	// ========================================================================
	struct BondTransferExportOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			core::config::molecules::PER_DOMAIN_TRANSFER_LIMIT>;

		static constexpr int BLOCK_SIZE = 128;
		static constexpr int TRANSFER_LIMIT =
			core::config::molecules::PER_DOMAIN_TRANSFER_LIMIT;

		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
			TRANSFER_LIMIT * sizeof(uint16_t) * 3;   // sites/mol/row_start by pos

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			const data_set::Domain* domain = data.get_domain(domain_idx);
			if (domain == nullptr) return;

			const data_set::MoleculesTransferHelper* helper =
				&data.workspaces.workspace(domain_idx)->molecules_data.transfer_helper;
			const int total_leaves = helper->total_leaves_count;
			if (total_leaves <= 0) return;

			const data_set::BondCatalog* catalog =
				data.domain_accessor.bond_catalog(domain_idx);
			data_set::BondTransfer* out =
				&data.workspaces.bond(domain_idx)->transfer;

			__shared__ uint16_t sh_sites_by_pos[TRANSFER_LIMIT];
			__shared__ uint16_t sh_mol_by_pos[TRANSFER_LIMIT];
			__shared__ uint16_t sh_row_start_by_pos[TRANSFER_LIMIT];

			const int thread_idx = GridMap::thread_in_block_idx();
			const int stride = GridMap::block_size();

			// Phase 1: gather per-package facts by buffer POSITION + the tag.
			for (int i = thread_idx; i < total_leaves; i += stride) {
				const int mol = helper->leave_ids[i];
				const int pos = helper->buffer_pos[i];
				const data_set::Chunk span = catalog->mol_to_sites[mol];
				sh_sites_by_pos[pos] = span.length;
				sh_mol_by_pos[pos] = static_cast<uint16_t>(mol);
				out->tag[pos] = catalog->bond_tag[mol];
				out->liq[pos] = catalog->liq[mol];   // Д5: the liq coordinate rides the package
			}
			__syncthreads();

			// Phase 2: thread zero — prefix over positions (deterministic:
			// position order, not arrival order) + the per-molecule capacity
			// clamp with the loud marker.
			if (thread_idx == 0) {
				int cursor = 0;
				for (int pos = 0; pos < total_leaves; ++pos) {
					const int sites = sh_sites_by_pos[pos];
					if (cursor + sites > data_set::BondTransfer::ROWS) {
						data.gpu_log.push_fields(core::log::CAP_OVERFLOW_BOND_TRANSFER,
							data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
							static_cast<uint32_t>(sh_mol_by_pos[pos]),
							static_cast<uint32_t>(cursor + sites),
							static_cast<uint32_t>(data_set::BondTransfer::ROWS));
						sh_row_start_by_pos[pos] = 0;
						sh_sites_by_pos[pos] = 0;      // dropped: span = {0,0}
						continue;
					}
					sh_row_start_by_pos[pos] = static_cast<uint16_t>(cursor);
					cursor += sites;
				}
			}
			__syncthreads();

			// Phase 3: publish spans + copy the rows (source = the OLD catalog
			// layout; disjoint destination ranges by construction).
			for (int i = thread_idx; i < total_leaves; i += stride) {
				const int mol = helper->leave_ids[i];
				const int pos = helper->buffer_pos[i];
				const int sites = sh_sites_by_pos[pos];
				const int dst_start = sh_row_start_by_pos[pos];
				out->rows_span[pos] =
					data_set::Chunk{ static_cast<uint16_t>(dst_start),
					                 static_cast<uint16_t>(sites) };

				const int src_start = catalog->mol_to_sites[mol].start;
				for (int k = 0; k < sites; ++k) {
					const int src = src_start + k;
					const int dst = dst_start + k;
					out->partner_count[dst] = catalog->partner_count[src];
					#pragma unroll
					for (int s = 0; s < data_set::BondTransfer::ROW_SLOTS; ++s) {
						out->partner_tag[dst][s] = catalog->partner_tag[src][s];
						out->partner_ord[dst][s] = catalog->partner_ord[src][s];
					}
				}
			}
		}
	};
}
