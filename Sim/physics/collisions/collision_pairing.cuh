#pragma once

#include <cuda_runtime.h>
#include <cooperative_groups.h>
#include <cassert>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/collisions/collision_format.cuh"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "core/log/loop_bound_check.cuh"

namespace particle_craft::physics_engine::collisions
{
	namespace cg = cooperative_groups;

	// ========================================================================
	// Collision pairing — pass 1 of the note scheme (plan §4/§4a).
	//
	// K0 zeroes every domain's notes to the sentinel; K1 walks the BasePairList
	// lists of the domain's OWN-AREA sites (only the area owner has a site's
	// full list), tracks the minimum site-site distance per site, folds the
	// winner site into its molecule, re-bases the direction into the frame of
	// the OWN molecule's owner and lands ONE packed atomicMin note per warp
	// fragment. Min is commutative AND idempotent -> the note is bit-stable
	// for any writer order/count (D2-class seam exception, sanctioned).
	//
	// The skeleton is LJInteractionOperation's (owner's advice): window
	// staging, packed-list decoding with one-ahead prefetch, the in-warp
	// aggregation over a molecule's adjacent sites (D1b) — with the force
	// math replaced by min-distance tracking and the acceleration atomics by
	// the atomicMin note.
	//
	// Filters: frozen molecules neither write notes (their own-area sites are
	// skipped) nor appear as partners (window-wide frozen bitset) — propose
	// parity: the skin is invisible to pairing. Interior domains skip the
	// whole bitset build (no freezing side in the 3x3 neighborhood).
	// ========================================================================

	static constexpr int PAIRING_BLOCK_SIZE = 256;

	// K0 — sentinel init. A SEPARATE launch is mandatory: notes are written
	// by FOREIGN domains, so the init must complete globally before the first
	// write — kernel boundaries on the stream give exactly that (plan §4a).
	static __global__ void collision_notes_init_kernel(
		KernelDataSet data,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		uint32_t* notes =
			data.workspaces.workspace(domain_idx)->lj_data.collision_notes;
		for (int i = threadIdx.x; i < core::config::molecules::PER_DOMAIN_LIMIT;
			i += blockDim.x) {
			notes[i] = NOTE_NONE;
		}
	}

	// K1 — one packed note per molecule via atomicMin.
	struct CollisionPairingShmem {
		using Layout = SharedLayout<
			Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,      // 0: positions
			Slot<uint32_t, WinH1Ops::Cfg::LJ_LIMIT / 32>,           // 1: frozen bitset
			Slot<data_set::Domain*, igw::directions::COUNT>,        // 2: neighbor domains
			Slot<uint32_t*, igw::directions::COUNT>,                // 3: neighbor note arrays
			Slot<uint32_t, igw::directions::COUNT>>;                // 4: neighbor side masks
		static constexpr size_t BYTES = Layout::BYTES;
	};
	static_assert(WinH1Ops::Cfg::LJ_LIMIT % 32 == 0,
		"frozen bitset packs 32 sites per word");

	static __global__ void __launch_bounds__(PAIRING_BLOCK_SIZE)
	collision_pairing_kernel(
		KernelDataSet data,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		const int thread_idx = threadIdx.x;
		const int block_size = blockDim.x;

		extern __shared__ char shared_mem[];
		using Shmem = CollisionPairingShmem::Layout;
		auto* sh_positions = Shmem::get<0>(shared_mem);
		auto* sh_frozen = Shmem::get<1>(shared_mem);
		auto* sh_domains = Shmem::get<2>(shared_mem);
		auto* sh_notes = Shmem::get<3>(shared_mem);
		auto* sh_masks = Shmem::get<4>(shared_mem);

		// ---- STAGE 1: neighbor tables + window positions + frozen bitset ----
		if (thread_idx < igw::directions::COUNT) {
			const bool has = neighbors.has_neighbor[thread_idx];
			const int n_idx = neighbors.neighbor_indices[thread_idx];
			sh_domains[thread_idx] = has ? data.get_domain(n_idx) : nullptr;
			sh_notes[thread_idx] = has
				? data.workspaces.workspace(n_idx)->lj_data.collision_notes
				: nullptr;
			sh_masks[thread_idx] = has
				? frozen_skin::build_side_mask(data.domains_neighbors[n_idx],
					data.open_boundary)
				: 0u;
		}

		const int total_win_lj = lj_data.win_spatial.layout.total_elements;
		PC_SAFE_LOOP_BOUND(n_win_lj, thread_idx == 0, data.gpu_log, domain_idx,
			total_win_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_COLLISION_PAIRING);
		for (int i = thread_idx; i < n_win_lj; i += block_size) {
			sh_positions[i] = lj_data.win_spatial.position[i];
		}
		for (int w = thread_idx; w < WinH1Ops::Cfg::LJ_LIMIT / 32; w += block_size) {
			sh_frozen[w] = 0u;
		}
		__syncthreads();

		// Frozen molecules exist only where some 3x3 neighbor has a freezing
		// side — interior domains skip the whole gather.
		uint32_t mask_or = 0u;
		for (int d = 0; d < igw::directions::COUNT; ++d) mask_or |= sh_masks[d];
		if (mask_or != 0u) {
			for (int i = thread_idx; i < n_win_lj; i += block_size) {
				const data_set::mol_lj_ref ref = lj_data.win_spatial.molecule_ref[i];
				const uint8_t dir = ref.get_domain_dir();
				const uint32_t mask = sh_masks[dir];
				if (mask == 0u) continue;
				const data_set::Domain* src = sh_domains[dir];
				if (src == nullptr) continue;
				// Pinning is per MOLECULE (COM in the owner frame) — matches
				// the integrator's predicate exactly.
				const float2 mol_pos = src->molecules.position[ref.get_mol_idx()];
				if (frozen_skin::is_frozen_position(mask, mol_pos)) {
					atomicOr(&sh_frozen[i >> 5], 1u << (i & 31));
				}
			}
			__syncthreads();
		}

		// ---- STAGE 2: per-site min-distance scan + in-warp min + atomicMin ----
		const int total_dom_lj = lj_data.dom_spatial.layout.total_elements;
		// Same clamp as the force kernel (which already logs the overflow —
		// no second log here): the BasePairList/to_* arrays are sized for the limit.
		const int dom_lj_count = (total_dom_lj < core::config::lj::PER_DOMAIN_LIMIT)
			? total_dom_lj : core::config::lj::PER_DOMAIN_LIMIT;

		// Static 32-lane tile + inactive-lane sentinel key — the fused-LJ
		// aggregation mechanics (see LJInteractionOperation for the rationale).
		cg::thread_block_tile<32> warp = cg::tiled_partition<32>(cg::this_thread_block());
		static constexpr uint8_t INACTIVE_DIR = 0xF;
		const data_set::mol_ref INACTIVE_REF = data_set::mol_ref(INACTIVE_DIR, 0);
		const int iters = (dom_lj_count + block_size - 1) / block_size;
		const int dom_idx_end = iters * block_size;

		for (int dom_idx = thread_idx; dom_idx < dom_idx_end; dom_idx += block_size)
		{
			uint32_t packed_note = NOTE_NONE;
			data_set::mol_ref my_ref = INACTIVE_REF;

			if (dom_idx < dom_lj_count)
			{
				auto packed_neighbors =
					lj_data.base_pairlist.partners[0][dom_idx];
				const uint16_t win_idx = lj_data.dom_spatial.to_win_spatial[dom_idx];
				my_ref = lj_data.dom_spatial.to_molecule[dom_idx].get_mol_ref();

				// Own molecule frozen -> writes no note (its note stays the
				// sentinel; the skin never fusions — mutuality is impossible).
				const bool my_frozen =
					(sh_frozen[win_idx >> 5] >> (win_idx & 31)) & 1u;
				if (!my_frozen)
				{
					const float2 my_pos = sh_positions[win_idx].to_float2();
					float best_dist_sq = 1e30f;
					int best_win = -1;

					// Shared walker (pairlist_walk.cuh): pack decode + prefetch +
					// the 10-bit OOB guard. OOB is a no-op here — the force
					// kernel already logs the corruption; we only stay in bounds.
					// The bound is the CLAMPED n_win_lj (= what sh_positions /
					// sh_frozen actually hold), not the raw window total.
					lj::pairlist::walk_pairlist(lj_data.base_pairlist, dom_idx,
						packed_neighbors, win_idx, n_win_lj,
						[&](const uint16_t nwin)
						{
							// Frozen partners are invisible to pairing.
							if ((sh_frozen[nwin >> 5] >> (nwin & 31)) & 1u) return;

							const float2 np = sh_positions[nwin].to_float2();
							const float dx = np.x - my_pos.x;
							const float dy = np.y - my_pos.y;
							const float dist_sq = dx * dx + dy * dy;
							// Strict < keeps the first-seen winner on float
							// ties (deterministic traversal order); the packed
							// atomicMin resolves cross-writer ties by ref16.
							if (dist_sq < best_dist_sq) {
								best_dist_sq = dist_sq;
								best_win = static_cast<int>(nwin);
							}
						},
						[](const uint16_t) {});

					if (best_win >= 0) {
						// Winner site -> its molecule; direction re-based into
						// the frame of MY owner: dir(M→N) = vec(a→N) − vec(a→M).
						// Geometry guarantees the result stays in the 3x3
						// (plan §4: reachability + molecule radii).
						const data_set::mol_lj_ref pref =
							lj_data.win_spatial.molecule_ref[best_win];
						const char2 vm = igw::directions::vec_from_idx(my_ref.get_domain_dir());
						const char2 vn = igw::directions::vec_from_idx(pref.get_domain_dir());
						const char2 d = make_char2(
							static_cast<signed char>(vn.x - vm.x),
							static_cast<signed char>(vn.y - vm.y));
						assert(d.x >= -1 && d.x <= 1 && d.y >= -1 && d.y <= 1);
						const uint16_t ref16 = data_set::mol_ref(
							igw::directions::idx_from_vec(d), pref.get_mol_idx()).get_raw();
						packed_note = make_note(quantize_dist_sq(best_dist_sq), ref16);
					}
				}
			}

			// In-warp segmented MIN over the molecule's adjacent sites (D1b) —
			// atomic-pressure optimization, not a correctness condition.
			const uint32_t mol_key = static_cast<uint32_t>(my_ref.get_raw());
			cg::coalesced_group group = cg::labeled_partition(warp, mol_key);
			const int grp_rank = group.thread_rank();
			const int grp_size = group.size();
			uint32_t min_note = packed_note;
			for (int off = 1; off < grp_size; off <<= 1) {
				const bool acc = (grp_rank + off < grp_size);
				const uint32_t o = group.shfl_down(min_note, off);
				if (acc && o < min_note) min_note = o;
			}

			if (grp_rank == 0 && my_ref.get_domain_dir() != INACTIVE_DIR
				&& min_note != NOTE_NONE) {
				// Cross-domain write into the owner's note — the sanctioned
				// order-indifferent seam exception (same category as the
				// force-bus int atomics; spatial reference §7.2).
				uint32_t* owner_notes = sh_notes[my_ref.get_domain_dir()];
				if (owner_notes != nullptr) {
					atomicMin(&owner_notes[my_ref.get_mol_idx()], min_note);
				}
			}
		}
	}
}
