#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "core/log/loop_bound_check.cuh"
#include "physics/helpers/palette_shared.cuh"


namespace particle_craft::physics_engine::bond::resolve {

	// ========================================================================
	// Formation notes pass (dynamics plan §C3): per OWN dom site, walk the
	// fresh WallList segment through the §0 gate cascade in CHEAP-FIRST
	// order and write the argmin-r² candidate as a note into the row's HOME
	// plane. Two-phase by necessity — the mutual-argmin needs a barrier;
	// the CONFIRM/APPEND rides the fused resolve kernel (§C4).
	//
	//   σ_AB² <= r² <= 2·σ_AB²          — the distance window [1.0σ, √2σ]
	//   liq_i, liq_j < LIQ_FULL         — neither is above T_hi (the gates read
	//                                     the stored COORDINATE, never the
	//                                     derived weight — under a runway band
	//                                     the weight saturates across the whole
	//                                     band and would ban formation there)
	//   max(liq_i, liq_j) > 0           — someone in the transition window
	//   count_i < LIMIT ∧ count_j < LIMIT — capacity BOTH sides (direct peer
	//                                     partner_count reads, same-update)
	//   λ_i = 1 ∧ λ_j = 1               — both mature (raw index == 1.0f)
	//   both bond_tags != 0             — tagless (content-spawned) molecules
	//                                     cannot bond: a 0 partner_tag would
	//                                     break the zero-tail invariant
	//   not already bonded              — dedup by own-row (tag, ord) scan:
	//                                     bond identity is PER-ATOM (owner
	//                                     2026-08-07) — one record per touching
	//                                     SITE pair, not per molecule pair
	//   -> argmin r²; ties -> smaller partner bond_tag -> smaller partner
	//      position bits; ONE bond per SITE per round (Q&A В3)
	//
	// liq is PEER-READ from the home catalogs (order (б), owner 2026-07-27):
	// the bake now rides AFTER this block, so the window plane holds last
	// update's layout here — stale ADDRESSING, not just stale values. The
	// persistent catalog value (pre-bake, one update of lag) is the honest
	// input: a gate is eligibility, not accounting, and the δ credit in the
	// fused confirm reads the SAME pre-bake values — gate and cashier see
	// one snapshot. The reads ride the peer-gate stage, where the candidate
	// already pays several catalog reads (tag/capacity/dedup).
	//
	// The r²/argmin run on the WINDOW positions (staged, like the WallList
	// builder). A cross-frame argmin desync is BENIGN here (a lost round —
	// the confirm's mutual check on SHARED note bytes makes a half-record
	// impossible); only the RUPTURE verdict needed the canonical frame.
	//
	// The note write is possibly CROSS-DOMAIN (area owner -> home plane) —
	// the LJI precedent; unique writer per row (one site = one area owner).
	// Host-gated by bond_formation (zero launches off).
	// ========================================================================
	struct BondFormationNotesOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;

		using Shmem = SharedLayout<
			Slot<palette::PalPotentialsShared>,                     // 0: sh_potentials (palette, whole)
			Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,      // 1: sh_positions
			Slot<data_set::sigma_half_t, WinH1Ops::Cfg::LJ_LIMIT>,  // 2: sh_sigma_half
			Slot<uint8_t, WinH1Ops::Cfg::LJ_LIMIT>>;                // 3: sh_mature (λ == 1)
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();

			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			const data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);
			const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			extern __shared__ char shared_mem[];
			auto* sh_potentials = Shmem::get<0>(shared_mem);
			auto* sh_positions = Shmem::get<1>(shared_mem);
			auto* sh_sigma_half = Shmem::get<2>(shared_mem);
			auto* sh_mature = Shmem::get<3>(shared_mem);

			// ============================================================
			// STAGE 1: stage positions, per-site sigma_half, maturity
			// (liq is NOT staged — the plane is not filled yet under order
			// (б); the gates peer-read the home catalogs instead)
			// ============================================================
			sh_potentials->load_from(&lj_data.palette, thread_idx, block_size);
			__syncthreads();

			const int total_win_lj = lj_data.win_spatial.layout.total_elements;
			PC_SAFE_LOOP_BOUND(n_win_lj, thread_idx == 0, data.gpu_log, domain_idx,
				total_win_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_FORMATION_NOTES);
			for (int w = thread_idx; w < n_win_lj; w += block_size) {
				sh_positions[w] = lj_data.win_spatial.position[w];
				const data_set::LjTypeLambda tl = lj_data.win_spatial.lj_type_lambda[w];
				sh_sigma_half[w] = sh_potentials->get(tl.lj_type).get_sigma_half_raw();
				sh_mature[w] = (tl.lambda.get_index() == 1.0f) ? 1 : 0;
			}
			__syncthreads();

			// ============================================================
			// STAGE 2: per own dom site — the §0 cascade + argmin
			// ============================================================
			const int total_dom_lj = lj_data.dom_spatial.layout.total_elements;
			const int dom_lj_count = (total_dom_lj > DomOps::Cfg::LJ_LIMIT)
				? DomOps::Cfg::LJ_LIMIT : total_dom_lj;

			for (int dom_idx = thread_idx; dom_idx < dom_lj_count; dom_idx += block_size)
			{
				const uint16_t own_win = lj_data.dom_spatial.to_win_spatial[dom_idx];

				// Own-side cheap gate first: maturity (staged).
				if (!sh_mature[own_win]) continue;

				// Own home addressing + own-side liq/capacity/tag/dedup data.
				const data_set::mol_scatter_ref own_ref = lj_data.dom_spatial.to_molecule[dom_idx];
				const uint8_t own_dir = own_ref.get_mol_ref().get_domain_dir();
				const int own_src_idx = domain_neighbors.neighbor_indices[own_dir];
				const data_set::Domain* own_src = data.get_domain(own_src_idx);
				if (lj::preparation::is_phantom_slot(domain_neighbors, own_dir, own_src)) continue;
				const data_set::BondCatalog* own_catalog =
					data.domain_accessor.bond_catalog(own_src_idx);
				const int own_mol = own_ref.get_mol_ref().get_mol_idx();
				const uint32_t own_tag = own_catalog->bond_tag[own_mol];
				if (own_tag == 0) continue;     // tagless molecules cannot bond
				// THE GATES READ THE STORED COORDINATE, not the derived force
				// weight (schema Б′): with a runway band the weight saturates
				// at 1 across the band's whole width, so a `liq < 1` test
				// would ban formation exactly where it must happen.
				// Saturation of the COORDINATE is the honest «hotter than
				// T_hi» predicate. Peer-read, pre-bake value (order (б)).
				const data_set::liq_t own_liq = own_catalog->liq[own_mol];
				// BondZone (S4): a pair whose BOTH ends are inside a zone rect
				// bypasses the liq gates (forced formation — welding). The
				// own-side liq reject is deferred into the walker for
				// zone-capable owns (the pair verdict needs the partner).
				// NATURAL formation (out-of-zone pairs) additionally requires
				// bond_formation != 0 — a zone in a formation-off world welds
				// its rect and nothing else.
				bool own_in_zone = false;
				for (int z = 0; z < data.bond_zone_count; ++z) {
					const bond::BondZoneEntry& ze = data.bond_zone_entries[z];
					if (ze.domain_idx != domain_idx) continue;
					const float2 p = sh_positions[own_win].to_float2();
					if (p.x >= ze.rect.x && p.x < ze.rect.z &&
					    p.y >= ze.rect.y && p.y < ze.rect.w) { own_in_zone = true; break; }
				}
				if (own_liq == data_set::LIQ_FULL && !own_in_zone) continue;   // above the window
				const int own_row = own_catalog->mol_to_sites[own_mol].start + own_ref.get_lj_id();
				const int own_cnt = own_catalog->partner_count[own_row];
				if (own_cnt >= ROW_SLOTS) continue;   // capacity, own side

				uint32_t own_row_tags[ROW_SLOTS];
				uint8_t own_row_ords[ROW_SLOTS];
				for (int s = 0; s < own_cnt; ++s) {
					own_row_tags[s] = own_catalog->partner_tag[own_row][s];
					own_row_ords[s] = own_catalog->partner_ord[own_row][s];
				}

				const float2 own_pos = sh_positions[own_win].to_float2();
				const float own_sh = sh_sigma_half[own_win].to_float();

				// argmin state (ties: smaller tag, then smaller position bits).
				float best_r2 = 0.0f;
				uint32_t best_tag = 0;
				unsigned long long best_pos_key = 0;
				uint32_t best_note = data_set::BOND_NOTE_NONE;

				auto pack0 = bond_ws->wall_list.partners[0][dom_idx];
				lj::pairlist::walk_pairlist(bond_ws->wall_list,
					dom_idx, pack0, own_win, n_win_lj,
					[&](const uint16_t w)
					{
						// --- cheap gates: distance window, maturity ---
						const float2 nb_pos = sh_positions[w].to_float2();
						const float dx = nb_pos.x - own_pos.x;
						const float dy = nb_pos.y - own_pos.y;
						const float r2 = dx * dx + dy * dy;
						const float sigma = own_sh + sh_sigma_half[w].to_float();
						const float sigma2 = sigma * sigma;
						if (r2 < sigma2 || r2 > 2.0f * sigma2) return;
						if (!sh_mature[w]) return;

						// --- peer gates: tag, liq window, capacity, dedup
						// (the liq reads ride here — the candidate already
						// pays catalog reads in this stage; order (б)) ---
						const data_set::mol_lj_ref nb_ref = lj_data.win_spatial.molecule_ref[w];
						const uint8_t nb_dir = nb_ref.get_domain_dir();
						const int nb_src_idx = domain_neighbors.neighbor_indices[nb_dir];
						const data_set::Domain* nb_src = data.get_domain(nb_src_idx);
						if (lj::preparation::is_phantom_slot(domain_neighbors, nb_dir, nb_src)) return;
						const data_set::BondCatalog* nb_catalog =
							data.domain_accessor.bond_catalog(nb_src_idx);
						const int nb_mol = nb_ref.get_mol_idx();
						const uint32_t nb_tag = nb_catalog->bond_tag[nb_mol];
						if (nb_tag == 0) return;
						const data_set::liq_t nb_liq = nb_catalog->liq[nb_mol];
						// BondZone (S4): the pair verdict — both ends inside a
						// zone => the liq gates are bypassed; otherwise the
						// natural gates stand AND natural formation must be
						// enabled at all (see the own-side deferral above).
						bool zone_pair = false;
						if (own_in_zone) {
							for (int z = 0; z < data.bond_zone_count; ++z) {
								const bond::BondZoneEntry& ze = data.bond_zone_entries[z];
								if (ze.domain_idx != domain_idx) continue;
								if (nb_pos.x >= ze.rect.x && nb_pos.x < ze.rect.z &&
								    nb_pos.y >= ze.rect.y && nb_pos.y < ze.rect.w) {
									zone_pair = true;
									break;
								}
							}
						}
						if (!zone_pair) {
							if (data.bond_formation == 0) return;
							if (own_liq == data_set::LIQ_FULL) return;
							if (nb_liq == data_set::LIQ_FULL) return;
							if (own_liq == 0 && nb_liq == 0) return;   // max(liq) > 0
						}
						const int nb_row = nb_catalog->mol_to_sites[nb_mol].start + nb_ref.get_lj_id();
						if (nb_catalog->partner_count[nb_row] >= ROW_SLOTS) return;
						// Bond identity is PER-ATOM (owner 2026-08-07): a record
						// is (partner_tag, partner_ord), so the same molecule
						// may be bonded AGAIN through a different site — a
						// multi-site hub takes one weld per touching atom.
						// Single-site worlds compare ord 0 == ord 0: the dedup
						// is bit-identical to the old tag-only scan there.
						const uint8_t nb_ord = static_cast<uint8_t>(nb_ref.get_lj_id());
						for (int s = 0; s < own_cnt; ++s) {
							if (own_row_tags[s] == nb_tag && own_row_ords[s] == nb_ord) return;
						}

						// --- argmin with the §0 tie-breaks: strict lexicographic
						// (r², partner tag, partner position bits, note) — a
						// pure function of state bits (D1); the order only
						// has to be total WITHIN this thread's argmin. The
						// pos_key is read eagerly — candidates passing the
						// full cascade are few (the window is thin) and have
						// already paid several peer reads.
						const float2 p = nb_src->molecules.position[nb_mol];
						const unsigned long long pos_key =
							(static_cast<unsigned long long>(__float_as_uint(p.x)) << 32)
							| __float_as_uint(p.y);
						const uint32_t note = data_set::bond_note_encode(
							static_cast<uint16_t>(nb_src_idx), static_cast<uint16_t>(nb_row));

						bool better;
						if (best_note == data_set::BOND_NOTE_NONE) better = true;
						else if (r2 != best_r2) better = r2 < best_r2;
						else if (nb_tag != best_tag) better = nb_tag < best_tag;
						else if (pos_key != best_pos_key) better = pos_key < best_pos_key;
						else better = note < best_note;
						if (!better) return;

						best_r2 = r2;
						best_tag = nb_tag;
						best_pos_key = pos_key;
						best_note = note;
					},
					[](const uint16_t) { /* observer: LJI is the canonical OOB logger */ });

				if (best_note != data_set::BOND_NOTE_NONE) {
					// The row's HOME plane (possibly cross-domain — the LJI
					// precedent; this thread is the row's unique writer).
					data.workspaces.bond(own_src_idx)->notes[own_row] = best_note;
				}
			}
		}
	};
}
