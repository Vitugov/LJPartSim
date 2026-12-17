#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include "physics/fields/fields_state.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/lj/prep/1_build_lj_histograms_operation.cuh"   // compute_digit_mask (warp-aggregated histogram)
#include "physics/lj/pairlist/pairlist_writer.cuh"
#include "physics/helpers/segment_sort.cuh"
#include "physics/helpers/chunk_coord_validator.cuh"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "core/log/gpu_log_desc.cuh"

namespace particle_craft::physics_engine::fields
{
	// ========================================================================
	// Charge-site instance machinery (Coulomb near tier, v3 — the LJ-prep
	// image, MAXIMALLY uniform):
	//  - the charge window IS the LJ window grid (ChargeSpDataH1::Grid =
	//    WinH1: the 6x6 domain + one halo chunk layer = 8x8 over
	//    [-12.5, 87.5)²) — chunk math, bounds and neighbor walks all come
	//    from the shared WinH1Ops machinery, nothing hand-rolled;
	//  - build_charge_window_kernel iterates the FLAT molecule list
	//    lj_data.win_molecular.mol_refs (built by BuildMolWindowRefs at the
	//    molecules-prep tail — one molecule per thread, the flat pattern of
	//    BuildLJHistograms/BuildLJScatter; the old per-chunk H2 walk
	//    serialized ~100 chunk steps at ~5% block utilization) —
	//    histogram (warp-aggregated) -> scan -> scatter -> CANONICAL rank
	//    copy-out under the exact BuildLJScatter key (mol_ref raw << 8 |
	//    charge rank) + the own-domain list (single-warp ballot compaction).
	//    NOTE the phase contract: fields prep CONSUMES a molecules-prep
	//    product (win_molecular.mol_refs) — the ring runs Settle before
	//    Stage always, and a paused refresh is begin_update
	//    (Settle+Prepare), so the input is fresh on every path.
	//  - update_charge_positions_kernel: the 4_update_lj_positions analog —
	//    ONCE per update, for the pairlist build and the grid splat (the
	//    narrow-loop interaction recomputes positions into shared itself).
	//  - build_charge_pairlist_kernel: the BuildBasePairList image — window
	//    staged to shared, chunk_idx + neighbor_bounds walk, packed 10-bit
	//    deltas through PairListWriter.
	// All launches are host-gated by the Coulomb dormancy flag.
	// ========================================================================

	static constexpr int CHARGE_BUILD_BLOCK_SIZE = 256;

	// --------------------------------------------------------------------
	// Window build. Shared staging for the canonical copy-out: refs + q +
	// (chunk | is_dom bit) in scatter (arrival) order, then every site lands
	// at segment_start + rank under the unique key (mol_ref raw, charge
	// rank). is_dom = an INNER window chunk (= position inside [0, 75)² —
	// the same criterion the LJ window uses to split domain from halo).
	// --------------------------------------------------------------------
	using ChargeBuildShmem = SharedLayout<
		Slot<data_set::mol_lj_ref, core::config::fields::CHARGE_WIN_LIMIT>,  // 0: staged refs
		Slot<data_set::ChargeLambda, core::config::fields::CHARGE_WIN_LIMIT>, // 1: staged charge+λ
		Slot<uint8_t, core::config::fields::CHARGE_WIN_LIMIT>,               // 2: chunk | is_dom<<7
		Slot<uint8_t, core::config::fields::CHARGE_WIN_LIMIT>,               // 3: canonical is_dom flags
		Slot<int, WinH1Ops::Cfg::CHUNKS_COUNT>,                               // 4: hist / cursors
		Slot<int, WinH1Ops::Cfg::CHUNKS_COUNT>>;                              // 5: packed seg start|len
	static constexpr size_t CHARGE_BUILD_SHMEM_BYTES = ChargeBuildShmem::BYTES;

	static __global__ void build_charge_window_kernel(
		KernelDataSet data,
		const float2* __restrict__ charge_rel_pos,
		const __half* __restrict__ charge_q,
		const uint8_t* __restrict__ charge_count,
		const int domains_count)
	{
		namespace cfg = core::config::fields;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;

		data_set::CoulombWorkspace& ws = *data.workspaces.coulomb(domain_idx);
		data_set::ChargeSpDataH1& win = ws.win_spatial;
		const data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		const int thread_idx = threadIdx.x;
		const int block_size = blockDim.x;

		extern __shared__ char shared_mem[];
		auto* sh_refs = ChargeBuildShmem::get<0>(shared_mem);
		auto* sh_ql = ChargeBuildShmem::get<1>(shared_mem);
		auto* sh_meta = ChargeBuildShmem::get<2>(shared_mem);
		auto* sh_dom_flag = ChargeBuildShmem::get<3>(shared_mem);
		auto* sh_hist = ChargeBuildShmem::get<4>(shared_mem);
		auto* sh_segs = ChargeBuildShmem::get<5>(shared_mem);

		for (int i = thread_idx; i < WinH1Ops::Cfg::CHUNKS_COUNT; i += block_size) sh_hist[i] = 0;
		__syncthreads();

		// The FLAT H2 molecule list (LJ prep product, canonical order).
		const int total_win_mols = lj_data.win_molecular.layout.part_count;
		const int n_win_mols = (total_win_mols < WinH2Ops::Cfg::MOLECULES_LIMIT)
			? total_win_mols : WinH2Ops::Cfg::MOLECULES_LIMIT;   // overflow logged by LJ prep

		// PASS A (flat, one molecule per thread): histogram of site chunks.
		for (int mol_win_idx = thread_idx; mol_win_idx < n_win_mols; mol_win_idx += block_size)
		{
			const data_set::mol_ref mol_info = lj_data.win_molecular.mol_refs[mol_win_idx];
			const uint8_t domain_direction = mol_info.get_domain_dir();
			const data_set::Domain* source =
				data.get_domain(neighbors.neighbor_indices[domain_direction]);
			// Phantom: silent skip — LJ prep logs the same anomaly on the same
			// window (NULL_SRC_DOMAIN_HIST) every update.
			if (lj::preparation::is_phantom_slot(neighbors, domain_direction, source)) continue;

			const uint16_t mol_idx = mol_info.get_mol_idx();
			const uint16_t mol_type = source->molecules.molecule_type_id[mol_idx].index();
			const int n_charges = charge_count[mol_type];
			if (n_charges == 0) continue;
			const lj::preparation::MoleculePose pose =
				lj::preparation::fetch_molecule_pose(source, mol_idx, domain_direction, mol_type);   // pose only: the charge tables are GLOBAL-type indexed
			for (int r = 0; r < n_charges; ++r) {
				const float2 rel = charge_rel_pos[
					mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT + r];
				const float2 pos = lj::preparation::lj_site_position(pose, rel);
				if (WinH1Ops::Bounds::is_outside(pos)) continue;
				const int sc = ChunkCoordValidator::define_chunk_index_validated<WinH1Ops::Grid>(
					pos, core::log::CHUNK_CLAMP_CHARGE_WIN, data.gpu_log);
				// Warp-aggregated increment (the BuildLJHistograms mechanics).
				const unsigned int lane = threadIdx.x & 31;
				const unsigned int group_mask =
					lj::preparation::histograms::compute_digit_mask(static_cast<uint8_t>(sc));
				if ((group_mask & ((1u << lane) - 1)) == 0) {
					atomicAdd(&sh_hist[sc], __popc(group_mask));
				}
			}
		}
		__syncthreads();

		// Scan + per-chunk cap (the BuildMoleculesIW truncation discipline).
		if (thread_idx == 0) {
			int running = 0;
			for (int c = 0; c < WinH1Ops::Cfg::CHUNKS_COUNT; ++c) {
				const int len = sh_hist[c];
				const int start = (running < cfg::CHARGE_WIN_LIMIT)
					? running : cfg::CHARGE_WIN_LIMIT;
				int capped = len;
				if (start + capped > cfg::CHARGE_WIN_LIMIT) {
					capped = cfg::CHARGE_WIN_LIMIT - start;
				}
				win.layout.chunks[c] = data_set::Chunk{
					static_cast<uint16_t>(start), static_cast<uint16_t>(capped) };
				sh_hist[c] = start;                    // repurposed: scatter cursor
				sh_segs[c] = start | (capped << 16);   // packed segment bounds
				running += len;
			}
			win.layout.total_elements =
				(running < cfg::CHARGE_WIN_LIMIT) ? running : cfg::CHARGE_WIN_LIMIT;
			if (running > cfg::CHARGE_WIN_LIMIT) {
				data.gpu_log.push_fields(core::log::CAP_OVERFLOW_CHARGE_WIN,
					data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
					static_cast<uint32_t>(running),
					static_cast<uint32_t>(cfg::CHARGE_WIN_LIMIT), 0u);
			}
		}
		__syncthreads();

		// PASS B (flat, pose refetched — the BuildLJScatter discipline):
		// scatter into the SHARED staging (racy within-chunk order —
		// canonicalized by the copy-out below, never observed outside).
		for (int mol_win_idx = thread_idx; mol_win_idx < n_win_mols; mol_win_idx += block_size)
		{
			const data_set::mol_ref mol_info = lj_data.win_molecular.mol_refs[mol_win_idx];
			const uint8_t domain_direction = mol_info.get_domain_dir();
			const data_set::Domain* source =
				data.get_domain(neighbors.neighbor_indices[domain_direction]);
			if (lj::preparation::is_phantom_slot(neighbors, domain_direction, source)) continue;

			const uint16_t mol_idx = mol_info.get_mol_idx();
			const uint16_t mol_type = source->molecules.molecule_type_id[mol_idx].index();
			const int n_charges = charge_count[mol_type];
			if (n_charges == 0) continue;
			const lj::preparation::MoleculePose pose =
				lj::preparation::fetch_molecule_pose(source, mol_idx, domain_direction, mol_type);   // pose only: the charge tables are GLOBAL-type indexed
			// The molecule's intro-ramp λ (the BuildLJTypeLambda source): every
			// charge site of the molecule carries it — the pair rule downstream
			// is min(λᵢ, λⱼ), exactly the LJ combination.
			const data_set::lambda_t mol_lambda = source->molecules.lambda[mol_idx];
			for (int r = 0; r < n_charges; ++r) {
				const float2 rel = charge_rel_pos[
					mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT + r];
				const float2 pos = lj::preparation::lj_site_position(pose, rel);
				if (WinH1Ops::Bounds::is_outside(pos)) continue;
				const int sc = ChunkCoordValidator::define_chunk_index_validated<WinH1Ops::Grid>(
					pos, core::log::CHUNK_CLAMP_CHARGE_WIN, data.gpu_log);
				const int slot = atomicAdd(&sh_hist[sc], 1);
				const data_set::Chunk placed = win.layout.chunks[sc];
				if (slot >= placed.start + placed.length) continue;   // capped chunk
				// Inner window chunk <=> own-domain force target (the LJ
				// domain/halo split criterion).
				const char2 cc = WinH1Ops::Grid::chunk_index_to_coords(sc);
				const bool is_dom = !WinH1Ops::Window::is_outer_chunk(cc);
				sh_refs[slot] = data_set::mol_lj_ref(mol_info, static_cast<uint8_t>(r));
				sh_ql[slot] = data_set::ChargeLambda{
					charge_q[mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT + r],
					mol_lambda, 0 };
				sh_meta[slot] = static_cast<uint8_t>(sc)
					| (is_dom ? uint8_t(0x80) : uint8_t(0));
			}
		}
		__syncthreads();

		// Canonical copy-out (D1): site -> segment_start + rank under the
		// unique key (mol_ref raw << 8 | charge rank) — the BuildLJScatter
		// STAGE 2 discipline: within a chunk, sites sort by molecule, then by
		// charge rank (the exact LJ window order).
		const int win_count = win.layout.total_elements;
		auto site_key = [&](const int idx) {
			const data_set::mol_lj_ref ref = sh_refs[idx];
			return (static_cast<uint32_t>(ref.get_mol_ref().get_raw()) << 8)
			     | ref.get_lj_id();
		};
		for (int i = thread_idx; i < win_count; i += block_size) {
			const int chunk = sh_meta[i] & 63;
			const int packed = sh_segs[chunk];
			const int seg_start = packed & 0xFFFF;
			const int seg_len = packed >> 16;
			const int me = i - seg_start;
			int canonical = i;
			if (me >= 0 && me < seg_len) {
				const uint32_t my_key = site_key(i);
				const int rank = helpers::segment_rank(seg_len, me,
					[&](int j, int) { return site_key(seg_start + j) < my_key; });
				canonical = seg_start + rank;
			}
			win.molecule_ref[canonical] = sh_refs[i];
			win.charge_lambda[canonical] = sh_ql[i];
			win.chunk_idx[canonical] = static_cast<uint8_t>(chunk);
			sh_dom_flag[canonical] = sh_meta[i] >> 7;
		}
		__syncthreads();

		// dom_to_win: single-warp ballot compaction over the canonical flags —
		// deterministic order (ascending canonical window index).
		if (thread_idx < 32) {
			const int lane = thread_idx;
			int out = 0;
			for (int base = 0; base < win_count; base += 32) {
				const int idx = base + lane;
				const bool f = (idx < win_count) && (sh_dom_flag[idx] != 0);
				const uint32_t mask = __ballot_sync(0xFFFFFFFFu, f);
				if (f) {
					const int slot = out + __popc(mask & ((1u << lane) - 1));
					if (slot < cfg::CHARGE_DOM_LIMIT) {
						ws.dom_to_win[slot] = static_cast<uint16_t>(idx);
					}
				}
				out += __popc(mask);
			}
			if (lane == 0) {
				ws.dom_count = (out < cfg::CHARGE_DOM_LIMIT) ? out : cfg::CHARGE_DOM_LIMIT;
				if (out > cfg::CHARGE_DOM_LIMIT) {
					data.gpu_log.push_fields(core::log::CAP_OVERFLOW_CHARGE_DOM,
						data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
						static_cast<uint32_t>(out),
						static_cast<uint32_t>(cfg::CHARGE_DOM_LIMIT), 0u);
				}
			}
		}
	}

	// --------------------------------------------------------------------
	// Position refresh (the 4_update_lj_positions analog): ONCE per update,
	// after the window build — the pairlist build and the grid splat consume
	// these; the narrow-loop interaction kernel recomputes positions into
	// shared itself (fused-LJ scheme) and never reads or writes this array.
	// --------------------------------------------------------------------
	static __global__ void update_charge_positions_kernel(
		KernelDataSet data,
		const float2* __restrict__ charge_rel_pos,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::ChargeSpDataH1& win = data.workspaces.coulomb(domain_idx)->win_spatial;
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		__shared__ data_set::Domain* sh_domains[igw::directions::COUNT];
		if (threadIdx.x < igw::directions::COUNT) {
			sh_domains[threadIdx.x] =
				data.get_domain(neighbors.neighbor_indices[threadIdx.x]);
		}
		__syncthreads();

		const int win_count = win.layout.total_elements;
		for (int i = threadIdx.x; i < win_count; i += blockDim.x) {
			const data_set::mol_lj_ref site_ref = win.molecule_ref[i];
			const uint8_t dir = site_ref.get_domain_dir();
			const data_set::Domain* source =
				neighbors.has_neighbor[dir] ? sh_domains[dir] : nullptr;
			if (source == nullptr) {
				win.position[i] = lj::preparation::phantom_park_position();
				continue;
			}
			const uint16_t mol_idx = site_ref.get_mol_idx();
			const uint16_t mol_type = source->molecules.molecule_type_id[mol_idx].index();
			const lj::preparation::MoleculePose pose =
				lj::preparation::fetch_molecule_pose(source, mol_idx, dir, mol_type);   // pose only: the charge tables are GLOBAL-type indexed
			const float2 rel = charge_rel_pos[
				mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT
				+ site_ref.get_lj_id()];
			win.position[i] = data_set::lj_pos_t(
				lj::preparation::lj_site_position(pose, rel));
		}
	}

	// --------------------------------------------------------------------
	// ChargePairList build (the BuildBasePairList image): window staged to
	// shared, the site's stored chunk_idx + the WinH1 neighbor-bounds walk,
	// radius r_pair + skin, same-molecule exclusion (covers self), packed
	// 10-bit deltas through PairListWriter. Deltas are relative to the
	// site's WINDOW index; lists are indexed by the site's DOM index.
	// --------------------------------------------------------------------
	using ChargePairlistShmem = SharedLayout<
		Slot<data_set::lj_pos_t, core::config::fields::CHARGE_WIN_LIMIT>,   // 0: positions (32-bit quantized)
		Slot<data_set::mol_lj_ref, core::config::fields::CHARGE_WIN_LIMIT>, // 1: refs (same-mol exclusion)
		Slot<data_set::Chunk, WinH1Ops::Cfg::CHUNKS_COUNT>>;                 // 2: chunk layout
	static constexpr size_t CHARGE_PAIRLIST_SHMEM_BYTES = ChargePairlistShmem::BYTES;

	static __global__ void build_charge_pairlist_kernel(
		KernelDataSet data,
		const float r_pair,
		const int domains_count)
	{
		namespace cfg = core::config::fields;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::CoulombWorkspace& ws = *data.workspaces.coulomb(domain_idx);
		data_set::ChargeSpDataH1& win = ws.win_spatial;

		extern __shared__ char shared_mem[];
		auto* sh_pos = ChargePairlistShmem::get<0>(shared_mem);
		auto* sh_refs = ChargePairlistShmem::get<1>(shared_mem);
		auto* sh_chunks = ChargePairlistShmem::get<2>(shared_mem);

		for (int i = threadIdx.x; i < WinH1Ops::Cfg::CHUNKS_COUNT; i += blockDim.x) {
			sh_chunks[i] = win.layout.chunks[i];
		}
		const int win_count = (win.layout.total_elements < cfg::CHARGE_WIN_LIMIT)
			? win.layout.total_elements : cfg::CHARGE_WIN_LIMIT;
		for (int i = threadIdx.x; i < win_count; i += blockDim.x) {
			sh_pos[i] = win.position[i];
			sh_refs[i] = win.molecule_ref[i];
		}
		__syncthreads();

		const float r_search = r_pair + cfg::CHARGE_PAIRLIST_SKIN;
		const float r_search_sq = r_search * r_search;

		for (int t = threadIdx.x; t < ws.dom_count; t += blockDim.x) {
			const uint16_t win_idx = ws.dom_to_win[t];
			const float2 pos = sh_pos[win_idx].to_float2();
			const data_set::mol_lj_ref my_ref = sh_refs[win_idx];

			// Neighbor chunk walk from the stored chunk index — the
			// BuildBasePairList pattern (WinH1Ops::Window bounds).
			const uint8_t chunk_idx = win.chunk_idx[win_idx];
			const char2 window_chunk_coords = WinH1Ops::Grid::chunk_index_to_coords(chunk_idx);
			const auto bounds = WinH1Ops::Window::neighbor_bounds_unsafe(window_chunk_coords);

			lj::pairlist::PairListWriter writer;
			for (int chunk_y = bounds.min.y; chunk_y <= bounds.max.y; ++chunk_y) {
				for (int chunk_x = bounds.min.x; chunk_x <= bounds.max.x; ++chunk_x)
				{
					const char2 neighbor_chunk_coords = make_char2(chunk_x, chunk_y);
					const uint16_t neighbor_chunk_id =
						WinH1Ops::Grid::chunk_coords_to_index(neighbor_chunk_coords);
					const data_set::Chunk neighbor_chunk = sh_chunks[neighbor_chunk_id];
					const uint16_t chunk_start = neighbor_chunk.start;
					const uint16_t chunk_end = chunk_start + neighbor_chunk.length;

					for (uint16_t j = chunk_start; j < chunk_end; ++j)
					{
						// Warp-uniform flush point every MAX_PARTNERS chunk
						// elements, BEFORE any divergent continue (the writer
						// protocol — pairlist_writer.cuh).
						if ((j - chunk_start) % data_set::PairListPartners6::MAX_PARTNERS == 0) {
							writer.flush_pending(ws.charge_pairlist, t);
						}
						// Same-molecule exclusion (covers j == win_idx).
						const data_set::mol_lj_ref jr = sh_refs[j];
						if (jr.get_domain_dir() == my_ref.get_domain_dir()
							&& jr.get_mol_idx() == my_ref.get_mol_idx()) continue;
						const float2 jp = sh_pos[j].to_float2();
						const float dx = jp.x - pos.x;
						const float dy = jp.y - pos.y;
						if (dx * dx + dy * dy > r_search_sq) continue;
						const int relative_idx = j - win_idx;
						if (!data_set::PairListPartners6::delta_in_range(relative_idx)) {
							data.gpu_log.push_fields(core::log::CHARGE_ENCODE_OOR,
								data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
								static_cast<uint32_t>(t),
								static_cast<uint32_t>(relative_idx),
								static_cast<uint32_t>(win_idx));
							continue;
						}
						writer.push(static_cast<int16_t>(relative_idx));
					}
				}
			}
			writer.finish(ws.charge_pairlist, t);

			if (writer.blocks() > data_set::ChargePairList::PARTNERS_STRUCT_LIMIT) {
				data.gpu_log.push_fields(core::log::CAP_OVERFLOW_CHARGE_VERLET,
					data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
					static_cast<uint32_t>(t),
					static_cast<uint32_t>(writer.blocks()),
					static_cast<uint32_t>(data_set::ChargePairList::PARTNERS_STRUCT_LIMIT));
			}
		}
	}
}
