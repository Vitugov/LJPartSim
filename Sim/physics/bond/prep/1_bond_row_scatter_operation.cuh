#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "core/directions_operations.h"

namespace particle_craft::physics_engine::bond::preparation {

	// ========================================================================
	// Bond row scatter (bond_storage_plan §3, worklog design session): the
	// catalog follows the molecule chunk sort. A sibling of
	// ScatterMoleculesByChunks — one block per domain, register-staged
	// IN-PLACE permutation (stage everything -> zero the planes -> write), no
	// atomics anywhere (every destination is unique by construction: the
	// molecule permutation is a bijection and rows_span ranges are disjoint).
	//
	// Sources: resident rows via the OLD site_to_mol (+ leave_flags gate,
	// old_to_new artifact); resident tags via the OLD bond_tag plane
	// ([0, pretransfer_count)); arrivals (tags + rows) directly from the
	// SENDERS' bond out-buffers via the linear correspondence
	// arrival_start[d] + i <-> leave_start[opp] + i (no import staging —
	// the TransferMolecules peer-read precedent).
	//
	// Rebuilds mol_to_sites / site_to_mol wholesale from the sorted content
	// (the KD-2 maintenance contract) and zero-fills everything unowned —
	// the catalog bytes stay canonical (bit-exact dumps; all-zero = no
	// bonds). KD-3 hook point: a per-row canonical insertion sort would ride
	// this staging for free if multi-writer mutations ever appear.
	// ========================================================================
	struct BondRowScatterOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			DomOps::Cfg::MOLECULES_LIMIT>;

		static constexpr int BLOCK_SIZE = 512;
		static constexpr int SITE_ROWS = data_set::BondCatalog::SITE_ROWS;
		static constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;
		static constexpr int ORD_WORDS = ROW_SLOTS / 4;   // u8[12] = 3 aligned words
		static constexpr int MOLS = core::config::molecules::PER_DOMAIN_LIMIT;
		static constexpr int ROWS_PER_THREAD = (SITE_ROWS + BLOCK_SIZE - 1) / BLOCK_SIZE;
		static constexpr int MOLS_PER_THREAD = (MOLS + BLOCK_SIZE - 1) / BLOCK_SIZE;
		static constexpr uint16_t INVALID = 0xFFFFu;

		static_assert(ROW_SLOTS % 4 == 0, "ord rows must stay whole 4-byte words");

		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
			MOLS * sizeof(data_set::Chunk)    // sh_new_rows[]
			+ SITE_ROWS * sizeof(uint8_t)     // sh_old_count[]
			+ sizeof(int);                    // sh_total_new_rows

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::Domain* domain = data.get_domain(domain_idx);
			if (domain == nullptr) return;

			data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(domain_idx);
			const data_set::MoleculesWorkspace* mol_ws =
				&data.workspaces.workspace(domain_idx)->molecules_data;
			const bool* leave_flags = mol_ws->transfer_helper.leave_flags;
			const uint16_t* old_to_new = mol_ws->old_to_new;

			const int thread_idx = GridMap::thread_in_block_idx();
			const int n_post = domain->molecules_count;         // post-sort survivors
			const int n_resident = mol_ws->pretransfer_count;   // residents/arrivals split

			__shared__ data_set::Chunk sh_new_rows[MOLS];
			__shared__ uint8_t sh_old_count[SITE_ROWS];   // pre-move snapshot (dirty-row filter)
			__shared__ int sh_total_new_rows;

			// ---- Phase P: new row bases = exclusive scan over the sites of
			// the SORTED molecule order (pure function of the new content).
			for (int j = thread_idx; j < n_post; j += BLOCK_SIZE) {
				sh_new_rows[j].length = data.lookup_tables.catalog.site_count(
					domain->molecules.molecule_type_id[j].index());
			}
			__syncthreads();
			if (thread_idx == 0) {
				int cursor = 0;
				for (int j = 0; j < n_post; ++j) {
					sh_new_rows[j].start = static_cast<uint16_t>(cursor);
					cursor += sh_new_rows[j].length;
				}
				sh_total_new_rows = cursor;
			}
			__syncthreads();

			// ---- Phase S: stage EVERY live source into registers before any
			// write (the in-place trick of the molecule scatter).
			uint8_t  st_cnt [ROWS_PER_THREAD];
			uint16_t st_dst [ROWS_PER_THREAD];
			uint32_t st_tags[ROWS_PER_THREAD][ROW_SLOTS];
			uint32_t st_ords[ROWS_PER_THREAD][ORD_WORDS];
			uint32_t st_mol_tag[MOLS_PER_THREAD];
			data_set::liq_t st_mol_liq[MOLS_PER_THREAD];
			uint16_t st_tag_dst[MOLS_PER_THREAD];

			#pragma unroll
			for (int k = 0; k < ROWS_PER_THREAD; ++k) {
				st_cnt[k] = 0;
				const int r = thread_idx + k * BLOCK_SIZE;
				if (r >= SITE_ROWS) continue;
				const uint8_t cnt = catalog->partner_count[r];
				sh_old_count[r] = cnt;   // dirty-row snapshot for Phase Z
				if (cnt == 0) continue;
				const data_set::Chunk ref = catalog->site_to_mol[r];   // {mol, rank}
				const int owner = ref.start;
				if (leave_flags[owner]) continue;                      // rows left with the molecule
				const int new_owner = old_to_new[owner];
				st_cnt[k] = cnt;
				st_dst[k] = static_cast<uint16_t>(sh_new_rows[new_owner].start + ref.length);
				const uint32_t* src_tags = catalog->partner_tag[r];
				const uint32_t* src_ords = reinterpret_cast<const uint32_t*>(catalog->partner_ord[r]);
				#pragma unroll
				for (int s = 0; s < ROW_SLOTS; ++s) st_tags[k][s] = src_tags[s];
				#pragma unroll
				for (int w = 0; w < ORD_WORDS; ++w) st_ords[k][w] = src_ords[w];
			}
			#pragma unroll
			for (int k = 0; k < MOLS_PER_THREAD; ++k) {
				st_tag_dst[k] = INVALID;
				const int i = thread_idx + k * BLOCK_SIZE;
				if (i >= n_resident || leave_flags[i]) continue;
				st_mol_tag[k] = catalog->bond_tag[i];
				st_mol_liq[k] = catalog->liq[i];
				st_tag_dst[k] = old_to_new[i];
			}
			__syncthreads();

			// ---- Phase Z: zero ONLY what can be dirty (owner's skip rule —
			// the measured v1 full-plane zeroing dominated the kernel).
			// Canonical bytes still hold: (a) rows that were live get a full
			// zero here (and live dst rows are re-written whole in W);
			// (b) untouched rows were zero by the inductive invariant (every
			// scatter leaves the tail zero; generation stamps only live data);
			// (c) the site_to_mol tail is cheap (4 B/row) — zeroed wholesale.
			for (int r = thread_idx; r < SITE_ROWS; r += BLOCK_SIZE) {
				if (sh_old_count[r] != 0) {
					catalog->partner_count[r] = 0;
					uint32_t* tags = catalog->partner_tag[r];
					uint32_t* ords = reinterpret_cast<uint32_t*>(catalog->partner_ord[r]);
					#pragma unroll
					for (int s = 0; s < ROW_SLOTS; ++s) tags[s] = 0;
					#pragma unroll
					for (int w = 0; w < ORD_WORDS; ++w) ords[w] = 0;
				}
				if (r >= sh_total_new_rows) {
					catalog->site_to_mol[r] = data_set::Chunk{ 0, 0 };
				}
			}
			// Tag / span planes: new writes cover [0, n_post); the only
			// possibly-dirty tail is [n_post, n_resident) — molecules that
			// left/died this update (slots beyond were zeroed by the previous
			// scatter or never written).
			for (int i = n_post + thread_idx; i < n_resident; i += BLOCK_SIZE) {
				catalog->bond_tag[i] = 0;
				catalog->liq[i] = 0;
				catalog->mol_to_sites[i] = data_set::Chunk{ 0, 0 };
			}
			__syncthreads();

			// ---- Phase W: write the new layout (all destinations unique).
			// (a) mappings, wholesale from the sorted content (KD-2).
			for (int j = thread_idx; j < n_post; j += BLOCK_SIZE) {
				const data_set::Chunk span = sh_new_rows[j];
				catalog->mol_to_sites[j] = span;
				for (int k = 0; k < span.length; ++k) {
					catalog->site_to_mol[span.start + k] =
						data_set::Chunk{ static_cast<uint16_t>(j),
						                 static_cast<uint16_t>(k) };
				}
			}
			// (b) staged resident rows + tags.
			#pragma unroll
			for (int k = 0; k < ROWS_PER_THREAD; ++k) {
				if (st_cnt[k] == 0) continue;
				const int dst = st_dst[k];
				catalog->partner_count[dst] = st_cnt[k];
				uint32_t* tags = catalog->partner_tag[dst];
				uint32_t* ords = reinterpret_cast<uint32_t*>(catalog->partner_ord[dst]);
				#pragma unroll
				for (int s = 0; s < ROW_SLOTS; ++s) tags[s] = st_tags[k][s];
				#pragma unroll
				for (int w = 0; w < ORD_WORDS; ++w) ords[w] = st_ords[k][w];
			}
			#pragma unroll
			for (int k = 0; k < MOLS_PER_THREAD; ++k) {
				if (st_tag_dst[k] == INVALID) continue;
				catalog->bond_tag[st_tag_dst[k]] = st_mol_tag[k];
				catalog->liq[st_tag_dst[k]] = st_mol_liq[k];
			}
			// (c) arrivals: tags + rows straight from the senders' out-buffers
			// (linear correspondence; senders' exports finished — separate
			// launch = the global barrier, the TransferMolecules precedent).
			const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];
			for (int dir = 0; dir < igw::directions::COUNT; ++dir) {
				if (!neighbors.has_neighbor[dir]) continue;
				const int sender = neighbors.neighbor_indices[dir];
				if (sender < 0) continue;
				const int opp = igw::directions::opposite_idx(dir);
				const data_set::MoleculesTransfer* peer_transfer =
					&data.workspaces.workspace(sender)->molecules_data.transfer;
				const int count = peer_transfer->leave_count[opp];
				if (count <= 0) continue;
				const int src0 = peer_transfer->leave_start[opp];
				const int base = mol_ws->transfer.arrival_start[dir];
				const data_set::BondTransfer* peer_out =
					&data.workspaces.bond(sender)->transfer;

				for (int i = thread_idx; i < count; i += BLOCK_SIZE) {
					const int presort = base + i;
					// Overflowing arrivals were dropped by TransferMolecules.
					// S3 death point: the molecule died in transit — publish
					// ITS OWN TAG (it rides the peer out-buffer) into THIS
					// domain's obituary; its surviving partners are within 2σ
					// of the arrival point — the prune's 9-neighbourhood
					// lookup covers them. (Own-tag semantics — the part-B
					// пересмотр in bond_obituary.cuh; the old partner-tag
					// publish left lone deaths as zombies.)
					if (presort >= DomOps::Cfg::MOLECULES_LIMIT) {
						const data_set::Chunk dead_span = peer_out->rows_span[src0 + i];
						bool dead_bonded = false;
						for (int k = 0; k < dead_span.length && !dead_bonded; ++k) {
							dead_bonded = peer_out->partner_count[dead_span.start + k] != 0;
						}
						const uint32_t dead_tag = peer_out->tag[src0 + i];
						if (dead_bonded && dead_tag != 0u) {
							data_set::BondWorkspace* obit_ws = data.workspaces.bond(domain_idx);
							const int slot = atomicAdd(&obit_ws->obituary_count, 1);
							if (slot < core::config::bondwca::BOND_OBITUARY_CAPACITY) {
								obit_ws->obituary[slot] = dead_tag;
							} else if (atomicExch(&obit_ws->obituary_overflow, 1) == 0) {
								data.gpu_log.push_fields(core::log::BOND_OBITUARY_CAP,
									data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
									static_cast<uint32_t>(presort), dead_tag, 0u);
							}
						}
						continue;
					}
					const int j = old_to_new[presort];
					const int pos = src0 + i;
					catalog->bond_tag[j] = peer_out->tag[pos];
					catalog->liq[j] = peer_out->liq[pos];
					const data_set::Chunk span = peer_out->rows_span[pos];
					const int dbase = sh_new_rows[j].start;
					for (int k = 0; k < span.length; ++k) {
						const int src = span.start + k;
						const int dst = dbase + k;
						catalog->partner_count[dst] = peer_out->partner_count[src];
						uint32_t* tags = catalog->partner_tag[dst];
						uint32_t* ords = reinterpret_cast<uint32_t*>(catalog->partner_ord[dst]);
						const uint32_t* stags = peer_out->partner_tag[src];
						const uint32_t* sords = reinterpret_cast<const uint32_t*>(peer_out->partner_ord[src]);
						#pragma unroll
						for (int s = 0; s < ROW_SLOTS; ++s) tags[s] = stags[s];
						#pragma unroll
						for (int w = 0; w < ORD_WORDS; ++w) ords[w] = sords[w];
					}
				}
			}
		}
	};
}
