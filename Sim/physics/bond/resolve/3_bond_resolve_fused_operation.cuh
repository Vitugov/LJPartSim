#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/lj/pairlist/pairlist_writer.cuh"
#include "physics/bond/bond_canonical_frame.cuh"
#include "physics/bond/bond_book_math.cuh"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "core/configs/energy_config.h"
#include "core/directions_operations.h"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::bond::resolve {

	// ========================================================================
	// The FUSED resolve kernel (dynamics plan §B2; grew out of the stage-A
	// packs builder): for every OWN dom site — stage the catalog row into
	// registers, resolve each record through the dictionary, CUT the
	// over-stretched ones, sort the survivors' deltas, emit the packs, and
	// write the row back ONLY if it changed:
	//
	//   record (partner_tag, partner_ord)
	//     -> dictionary: tag -> h2            (bucket segment scan)
	//     -> CUT: r² > 6.25·σ_AB² -> drop     (UNCONDITIONAL — the ONLY reaper
	//        in schema Б′; 2.5σ since package 2-minimal 2026-08-01 (was 2σ);
	//        the CANONICAL FRAME — home bits of both molecules
	//        via bond_canonical_frame, bit-identical verdicts on both halves,
	//        Q&A В2(б). Identically FREE: both book forms are zero at 2.5σ —
	//        the taper clamp moved out with the cut)
	//     -> slot = win_molecular.chunks[h2].start + partner_ord
	//     -> win  = to_win_spatial[slot]      (sentinel -> no emission)
	//     -> delta = win - own_site_win_idx   (unencodable -> LOUD
	//        BOND_DELTA_OVERFLOW, unconditionally: after the cut the surviving
	//        reach is <= 2.5σ + drift — same scale as the LJ cut the pack
	//        format already spans; the loud marker is the tripwire, §B3)
	//     -> insertion sort of the emitted deltas (§A5 — ascending segments)
	//     -> PairListWriter emit              (6/word, 2 packs/site)
	//
	// Dictionary MISS = SLEEP, never rupture ("абонент недоступен —
	// перезвоните позднее"): the record stays in the row untouched and is
	// not emitted. The write-back keeps the ORIGINAL stable record order
	// (survivor compaction is stable; the emission sort NEVER enters the
	// catalog — delta-sorted rows would defeat dirty-skip and make the
	// canonical bytes breathe, §B2).
	//
	// Writes are peer-row PLAIN stores into the HOME catalog (the site's
	// area owner is the row's unique writer — the LJI line-340 precedent,
	// stronger: no atomics needed). `data.bond_cut` is 1 in every real update
	// and 0 ONLY on the debug-dump path — an INTERNAL hygiene switch, not a
	// catalog knob (the user-facing BondSettings.rupture flag died with schema
	// Б′): a dump must never mutate the catalog, and the cut is the one
	// mutation the resolve chain would otherwise perform.
	//
	// Dictionary collisions (birthday-real at ~3K tags/window): entries with
	// an equal tag sit in one CANONICAL run (sorted by (tag, h2 index)) —
	// a single match is taken as-is; a run is disambiguated by partner_ord
	// validity against the candidate's type (lj_count), first valid in run
	// order = the canonical minimum.
	// ========================================================================
	struct BondResolveFusedOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			DomOps::Cfg::LJ_LIMIT>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;
		static constexpr uint32_t BUCKET_MASK =
			static_cast<uint32_t>(data_set::BondDictionary::BUCKETS - 1);
		static constexpr uint16_t NO_SITE = data_set::LjDataH1ByMolH2::TO_WIN_SPATIAL_NONE;

		// The row stage lives in SHARED, slot-major ([slot][thread]: lane-
		// consecutive words, conflict-free), not in per-thread arrays: with
		// dynamic slot indices those were LOCAL memory — measured 28 % (dimers)
		// to 39 % (water) of this kernel's LSU requests (2026-10-23). The
		// staged row and the kept (compacted) row share one buffer: the keep
		// index never exceeds the slot being read (stable compaction), so the
		// compaction is in place.
		using Shmem = SharedLayout<
			Slot<uint32_t, ROW_SLOTS * BLOCK_SIZE>,   // 0: tag   (staged | kept, in place)
			Slot<uint8_t,  ROW_SLOTS * BLOCK_SIZE>,   // 1: ord   (staged | kept, in place)
			Slot<int16_t,  ROW_SLOTS * BLOCK_SIZE>>;  // 2: sorted emission deltas
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();

			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			const data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);
			const data_set::BondDictionary& dict = bond_ws->dict;
			const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];
			const data_set::CatalogTables& cat = data.lookup_tables.catalog;
			// ref => palette, Domain => global id (docs/type_palette_plan.md §5.2):
			// the own ref's extra byte is a palette slot, the partner's type
			// comes from its Domain and goes through the catalog.
			const data_set::TypePalette* pal = &lj_data.palette;

			// Schema Б′: no rupture FLAG, no thermal channel — the geometric 2σ
			// cut is the ONLY reaper and is on in every real update. Its
			// always-on-ness is load-bearing: it keeps the surviving reach
			// <= 2σ + drift, which is what makes a 10-bit pack delta always
			// encodable (so BOND_DELTA_OVERFLOW screams unconditionally below).
			// `bond_cut` is the dump-hygiene switch only (see the head comment).
			const bool cut_on = data.bond_cut != 0;

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			extern __shared__ char shared_mem[];
			uint32_t* sh_tag   = Shmem::get<0>(shared_mem);
			uint8_t*  sh_ord   = Shmem::get<1>(shared_mem);
			int16_t*  sh_delta = Shmem::get<2>(shared_mem);
			// This thread's slot s of each plane (slot-major: s * BLOCK_SIZE + lane).
			auto TAG   = [&](const int s) -> uint32_t& { return sh_tag  [s * BLOCK_SIZE + thread_idx]; };
			auto ORD   = [&](const int s) -> uint8_t&  { return sh_ord  [s * BLOCK_SIZE + thread_idx]; };
			auto DELTA = [&](const int s) -> int16_t&  { return sh_delta[s * BLOCK_SIZE + thread_idx]; };

			PC_SAFE_LOOP_BOUND(n_dom_sites, thread_idx == 0, data.gpu_log, domain_idx,
				lj_data.dom_spatial.layout.total_elements, DomOps::Cfg::LJ_LIMIT,
				core::log::LBS_BOND_PACKS_SITES);
			// The per-domain producer flag (docs/bond_render_plan.md §2): did
			// ANY own site of this domain emit a pack delta this update.
			bool emitted = false;
			for (int r = thread_idx; r < n_dom_sites; r += block_size)
			{
				const uint16_t own_win = lj_data.dom_spatial.to_win_spatial[r];
				const data_set::mol_scatter_ref own_ref = lj_data.dom_spatial.to_molecule[r];

				lj::pairlist::PairListWriter writer;

				// The site's records live in its molecule's HOME catalog: a dom
				// site of a multi-site HALO molecule (a site crossing the border)
				// resolves through the peer-read pattern like everything else.
				const uint8_t own_dir = own_ref.get_mol_ref().get_domain_dir();
				const int own_src_idx = domain_neighbors.neighbor_indices[own_dir];
				const data_set::Domain* own_src = data.get_domain(own_src_idx);
				if (lj::preparation::is_phantom_slot(domain_neighbors, own_dir, own_src)) {
					writer.finish(bond_ws->pairlist, r);   // canonical empty pack
					continue;
				}
				data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(own_src_idx);
				const int own_mol = own_ref.get_mol_ref().get_mol_idx();
				const int row = catalog->mol_to_sites[own_mol].start + own_ref.get_lj_id();
				const int cnt = min(static_cast<int>(catalog->partner_count[row]), ROW_SLOTS);

				// ---- stage the row (the consolidation-scatter idiom, in shared) ----
				for (int s = 0; s < cnt; ++s) {
					TAG(s) = catalog->partner_tag[row][s];
					ORD(s) = catalog->partner_ord[row][s];
				}

				// Own endpoint of the canonical-frame prune, built ONCE per
				// row on first use (rupture only).
				BondEndpoint ep_own;
				float own_sigma_half = 0.0f;
				bool own_ep_ready = false;

				// The kept row compacts IN PLACE over the staged one (n_keep <= s).
				int n_keep = 0;
				int n_emit = 0;
				// EXPLICIT dirty flag — never infer from counts: a prune drop
				// and a formation append in the SAME row cancel in n_keep and
				// a count compare would SKIP the write-back, losing the
				// append and keeping the corpse (caught by the bondformation
				// E-phase mirror gate — 33 odd groups).
				bool row_dirty = false;

				for (int s = 0; s < cnt; ++s)
				{
					const uint32_t tag = TAG(s);
					const uint8_t  ord = ORD(s);
					if (tag == 0) {   // zero-tail insurance: keep, never resolve
						TAG(n_keep) = tag; ORD(n_keep) = ord; ++n_keep;
						continue;
					}

					// ---- dictionary: tag -> h2 (canonical bucket segment) ----
					const int b = static_cast<int>(tag & BUCKET_MASK);
					const int seg_end = dict.bucket_start[b + 1];
					int e = dict.bucket_start[b];
					while (e < seg_end && dict.entry_tag[e] != tag) ++e;
					if (e == seg_end) {   // MISS: sleep — keep, no emission
						TAG(n_keep) = tag; ORD(n_keep) = ord; ++n_keep;
						continue;
					}

					int h2 = dict.entry_mol[e];
					if (e + 1 < seg_end && dict.entry_tag[e + 1] == tag) {
						// Collision run (rare): first candidate whose type has
						// a site of this rank wins — canonical run order.
						h2 = -1;
						for (; e < seg_end && dict.entry_tag[e] == tag; ++e) {
							const data_set::mol_ref cand = lj_data.win_molecular.mol_refs[dict.entry_mol[e]];
							const int src_idx = domain_neighbors.neighbor_indices[cand.get_domain_dir()];
							const data_set::Domain* src = data.get_domain(src_idx);
							if (lj::preparation::is_phantom_slot(domain_neighbors, cand.get_domain_dir(), src)) continue;
							const int cand_type = src->molecules.molecule_type_id[cand.get_mol_idx()].index();
							if (ord < cat.site_count(cand_type)) {
								h2 = dict.entry_mol[e];
								break;
							}
						}
						if (h2 < 0) {   // MISS: no valid candidate — sleep
							TAG(n_keep) = tag; ORD(n_keep) = ord; ++n_keep;
							continue;
						}
					}

					// ---- partner molecule (needed by the prune AND, via the
					// slot chain below, by the emission) ----
					const data_set::mol_ref p_ref = lj_data.win_molecular.mol_refs[h2];
					const uint8_t p_dir = p_ref.get_domain_dir();
					const int p_src_idx = domain_neighbors.neighbor_indices[p_dir];
					const data_set::Domain* p_src = data.get_domain(p_src_idx);
					if (lj::preparation::is_phantom_slot(domain_neighbors, p_dir, p_src)) {
						TAG(n_keep) = tag; ORD(n_keep) = ord; ++n_keep;
						continue;   // MISS class: sleep
					}
					const int p_mol = p_ref.get_mol_idx();

					// ---- the 2σ cut: the ONLY reaper (§B2, the canonical frame —
					// bit-identical verdicts on both halves) ----
					if (cut_on)
					{
						if (!own_ep_ready) {
							const uint16_t own_type = own_ref.get_additional_data();
							const uint8_t own_ord = own_ref.get_lj_id();
							ep_own.pos = own_src->molecules.position[own_mol];
							ep_own.cos_sin = own_src->molecules.orientation[own_mol].cos_sin();
							ep_own.rel_pos = pal->site_rel_pos[pal->site_row(own_type, own_ord)].to_float2();
							const char2 v = igw::directions::vec_from_idx(own_dir);
							ep_own.dom_x = v.x; ep_own.dom_y = v.y;
							ep_own.tag = catalog->bond_tag[own_mol];
							ep_own.ord = own_ord;
							own_sigma_half = pal->potential[
								pal->site_lj_pal[pal->site_row(own_type, own_ord)]].get_sigma_half();
							own_ep_ready = true;
						}

						const int p_type = p_src->molecules.molecule_type_id[p_mol].index();
						BondEndpoint ep_p;
						ep_p.pos = p_src->molecules.position[p_mol];
						ep_p.cos_sin = p_src->molecules.orientation[p_mol].cos_sin();
						ep_p.rel_pos = cat.site_rel_pos_of(p_type, ord).to_float2();
						const char2 pv = igw::directions::vec_from_idx(p_dir);
						ep_p.dom_x = pv.x; ep_p.dom_y = pv.y;
						ep_p.tag = tag;
						ep_p.ord = ord;

						{
							const float p_sigma_half = cat.potential_of(
								cat.site_lj_type_of(p_type, ord)).get_sigma_half();
							// r_bond_cut = 2.5·σ_AB (package 2-minimal 2026-08-01;
							// §0 had 2.0): the test is r² > 6.25σ_AB².
							// Addition/multiplication are IEEE-commutative — no
							// canonical operand order needed here (unlike the
							// frame shift inside bond_pair_r2).
							const float cut = 2.5f * (own_sigma_half + p_sigma_half);
							if (bond_pair_r2(ep_own, ep_p) > cut * cut) {
								row_dirty = true;
								continue;   // DROP: not kept, not emitted
							}
						}

						// (The thermal matching kill lived here in variant Г: a hash draw
						// from pass-1, matched against BOTH endpoints' thermal notes, with
						// the mirrored price debited per side. It died whole with the
						// channel — schema Б′, plan §4/§5: melting is now carried by the
						// blend WEIGHT (1-liq_pair) -> 0, not by events, so a record needs
						// no price and no verdict pass. e_int is not touched here at all.)
					}

					// ---- survivor: keep + try to emit ----
					TAG(n_keep) = tag; ORD(n_keep) = ord; ++n_keep;

					const int slot = lj_data.win_molecular.layout.chunks[h2].start + ord;
					if (slot >= data_set::WinH2::LJ_LIMIT) continue;   // cap-truncated span
					const uint16_t win = lj_data.win_molecular.to_win_spatial[slot];
					if (win == NO_SITE) continue;                      // site not in H1

					const int delta = static_cast<int>(win) - static_cast<int>(own_win);
					if (!data_set::PairListPartners6::delta_in_range(delta)) {
						if (cut_on) {   // no real-update mode makes this routine
							// §B3: impossible by construction after the cut
							// (surviving reach <= 2σ + drift) — scream.
							data.gpu_log.push_fields(core::log::BOND_DELTA_OVERFLOW,
								data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
								static_cast<uint32_t>(r),
								static_cast<uint32_t>(static_cast<int16_t>(delta)),
								tag);
						}
						continue;   // the record sleeps this update
					}

					// Insertion into the sorted emission buffer (§A5).
					const int16_t d16 = static_cast<int16_t>(delta);
					int p = n_emit;
					while (p > 0 && DELTA(p - 1) > d16) {
						DELTA(p) = DELTA(p - 1);
						--p;
					}
					DELTA(p) = d16;
					++n_emit;
				}

				// ---- formation CONFIRM/APPEND (§C4): read the own note +
				// the partner's note — ONE shared set of bytes for both
				// sides, so the mutual decision is symmetric by construction
				// and a half-record is impossible. ----
				if (data.bond_formation != 0 || data.bond_zone_count > 0)
				{
					const uint32_t my_note = data.workspaces.bond(own_src_idx)->notes[row];
					if (my_note != data_set::BOND_NOTE_NONE) {
						const int p_slot = static_cast<int>(my_note >> 16);
						const int p_row = static_cast<int>(my_note & 0xFFFFu);
						const uint32_t p_note = data.workspaces.bond(p_slot)->notes[p_row];
						if (p_note == data_set::bond_note_encode(
							static_cast<uint16_t>(own_src_idx), static_cast<uint16_t>(row)))
						{
							// Mutual. EXACT capacity re-check on the staged
							// row — DEAD BRANCH under current rules (Q&A
							// В14: counts only shrink between notes and
							// confirm — the prune; append in-degree <= 1 per
							// row — mutuality; consolidation preserves
							// counts). Kept as insurance for future
							// mutation classes.
							if (n_keep < ROW_SLOTS)
							{
								// Partner identity from its home catalog.
								const data_set::BondCatalog* p_catalog =
									data.domain_accessor.bond_catalog(p_slot);
								const data_set::Chunk p_sm = p_catalog->site_to_mol[p_row];
								const uint32_t p_tag = p_catalog->bond_tag[p_sm.start];
								const uint8_t p_ord = static_cast<uint8_t>(p_sm.length);

								// ---- The birth verdict + credit (Б′ §2.4) ----
								// δ = ½(1−liq_pair)(U_WCA(ε_wall) − U_bond) at
								// T ≡ 1 (the formation window sits inside the
								// full-force zone). Evaluated in the CANONICAL
								// FRAME from home bits + the persistent liq
								// values — the PRE-BAKE snapshot (order (б):
								// events book the composition change at the
								// OLD liq; the latch, riding after this block,
								// sees the credit the same update). Pure
								// shared bytes, so the δ < 0 REFUSAL (П2) is
								// symmetric by construction (a half-append is
								// impossible). δ ≥ 0 credits each side's OWN
								// buffer (int atomicAdd — the О8 fused
								// discipline).
								bool delta_ok = false;
								{
									// The partner's home slot is inside the 3×3
									// neighborhood (the formation window √2σ ⊂
									// H1) — recover its direction for the frame.
									int p_dir2 = -1;
									for (int d = 0; d < igw::directions::COUNT; ++d) {
										if (domain_neighbors.neighbor_indices[d] == p_slot) {
											p_dir2 = d;
											break;
										}
									}
									data_set::Domain* p_dom = data.get_domain(p_slot);
									if (p_dir2 >= 0 && p_dom != nullptr) {
										const int p_mol2 = p_sm.start;
										const int p_type2 =
											p_dom->molecules.molecule_type_id[p_mol2].index();
										if (!own_ep_ready) {
											const uint16_t own_type = own_ref.get_additional_data();
											const uint8_t own_ord2 = own_ref.get_lj_id();
											ep_own.pos = own_src->molecules.position[own_mol];
											ep_own.cos_sin = own_src->molecules.orientation[own_mol].cos_sin();
											ep_own.rel_pos = pal->site_rel_pos[pal->site_row(own_type, own_ord2)].to_float2();
											const char2 v = igw::directions::vec_from_idx(own_dir);
											ep_own.dom_x = v.x; ep_own.dom_y = v.y;
											ep_own.tag = catalog->bond_tag[own_mol];
											ep_own.ord = own_ord2;
											own_sigma_half = pal->potential[
												pal->site_lj_pal[pal->site_row(own_type, own_ord2)]].get_sigma_half();
											own_ep_ready = true;
										}
										BondEndpoint ep_f;
										ep_f.pos = p_dom->molecules.position[p_mol2];
										ep_f.cos_sin = p_dom->molecules.orientation[p_mol2].cos_sin();
										ep_f.rel_pos = cat.site_rel_pos_of(p_type2, p_ord).to_float2();
										const char2 pv = igw::directions::vec_from_idx(
											static_cast<uint8_t>(p_dir2));
										ep_f.dom_x = pv.x; ep_f.dom_y = pv.y;
										ep_f.tag = p_tag;
										ep_f.ord = p_ord;

										const int own_lj_pal = pal->site_lj_pal[pal->site_row(
											own_ref.get_additional_data(), own_ref.get_lj_id())];
										const int p_type_id = cat.site_lj_type_of(p_type2, p_ord);
										const BondPairScalars pairs2 = combine_bond_pair(
											pal->bond_scalars[own_lj_pal],
											cat.bond_scalars_of(p_type_id),
											pal->potential[own_lj_pal].get_sigma_half(),
											cat.potential_of(p_type_id).get_sigma_half());
										// Per-side weight saturate (Ф5): the
										// band pins the weight at 1 — a birth
										// with both sides in the band has
										// liq_pair = 1 and δ ≡ 0 (free), which
										// IS the band's energy neutrality.
										const int lo_b = min(static_cast<int>(catalog->liq[own_mol]),
											core::config::bondwca::P_BAND_BASE);
										const int lp_b = min(static_cast<int>(p_catalog->liq[p_mol2]),
											core::config::bondwca::P_BAND_BASE);
										const float liq_pair2 = static_cast<float>(lo_b + lp_b)
											* (0.5f / static_cast<float>(core::config::bondwca::P_BAND_BASE));
										const float fr2 = bond_pair_r2(ep_own, ep_f);
										const float fr = fr2 > 0.0f ? fr2 * rsqrtf(fr2) : 0.0f;
										const float delta_credit = bond_event_delta_per_side(
											fr, pairs2, liq_pair2);
										if (delta_credit >= 0.0f) {
											delta_ok = true;
											const uint32_t q = static_cast<uint32_t>(
												delta_credit * core::config::energy::E_INT_INV_QUANTUM);
											if (q > 0) {
												data_set::Domain* own_mut = data.get_domain(own_src_idx);
												atomicAdd(&own_mut->molecules.e_int[own_mol], q);
											}
										}
									}
								}
								if (delta_ok)
								{
								// Append the OWN half to the row tail
								// (canonical: <= 1 append per row per round).
								TAG(n_keep) = p_tag;
								ORD(n_keep) = p_ord;
								++n_keep;
								row_dirty = true;

								// The new bond is in the packs the SAME
								// update: the standard resolve chain over
								// the fresh dictionary (the formation window
								// √2σ sits deep inside the H1 coverage — a
								// miss here only delays emission one update,
								// never loses the record).
								const int fb = static_cast<int>(p_tag & BUCKET_MASK);
								const int fseg_end = dict.bucket_start[fb + 1];
								int fe = dict.bucket_start[fb];
								while (fe < fseg_end && dict.entry_tag[fe] != p_tag) ++fe;
								if (fe < fseg_end) {
									int fh2 = dict.entry_mol[fe];
									if (fe + 1 < fseg_end && dict.entry_tag[fe + 1] == p_tag) {
										fh2 = -1;
										for (; fe < fseg_end && dict.entry_tag[fe] == p_tag; ++fe) {
											const data_set::mol_ref cand =
												lj_data.win_molecular.mol_refs[dict.entry_mol[fe]];
											const int src_idx =
												domain_neighbors.neighbor_indices[cand.get_domain_dir()];
											const data_set::Domain* src = data.get_domain(src_idx);
											if (lj::preparation::is_phantom_slot(
												domain_neighbors, cand.get_domain_dir(), src)) continue;
											// Disambiguate by the HOME identity the
											// note already pinned: same active slot
											// AND same molecule index.
											if (src_idx == p_slot &&
												cand.get_mol_idx() == p_sm.start) {
												fh2 = dict.entry_mol[fe];
												break;
											}
										}
									}
									if (fh2 >= 0) {
										const int fslot =
											lj_data.win_molecular.layout.chunks[fh2].start + p_ord;
										if (fslot < data_set::WinH2::LJ_LIMIT) {
											const uint16_t fwin =
												lj_data.win_molecular.to_win_spatial[fslot];
											if (fwin != NO_SITE) {
												const int fdelta = static_cast<int>(fwin)
													- static_cast<int>(own_win);
												if (data_set::PairListPartners6::delta_in_range(fdelta)) {
													const int16_t fd16 = static_cast<int16_t>(fdelta);
													int p = n_emit;
													while (p > 0 && DELTA(p - 1) > fd16) {
														DELTA(p) = DELTA(p - 1);
														--p;
													}
													DELTA(p) = fd16;
													++n_emit;
												}
											}
										}
									}
								}
								}   // if (delta_ok) — the П2 refusal skips append+emit
							}
						}
					}
				}

				// ---- emit the sorted deltas (tic-tac contract per push) ----
				for (int s = 0; s < n_emit; ++s) {
					writer.flush_pending(bond_ws->pairlist, r);
					writer.push(DELTA(s));
				}
				writer.finish(bond_ws->pairlist, r);
				emitted |= (n_emit > 0);

				// ---- dirty-row write-back (ORIGINAL stable order; the row's
				// unique writer by area ownership — plain stores) ----
				if (row_dirty) {
					catalog->partner_count[row] = static_cast<uint8_t>(n_keep);
					for (int s = 0; s < ROW_SLOTS; ++s) {
						catalog->partner_tag[row][s] = (s < n_keep) ? TAG(s) : 0;
						catalog->partner_ord[row][s] = (s < n_keep) ? ORD(s) : 0;
					}
				}
			}

			// ONE block vote, ONE plain store per domain, every update (0 or 1 —
			// no reset rider: the value is always this update's). Legal barrier:
			// one block per domain (StrideTraversal) and no early return in
			// process — every exit above is a `continue` inside the site loop;
			// the framework's domain guard is block-uniform. Reader: the bond
			// render gather (early exit on 0). Intra-update workspace only.
			const int any_emitted = __syncthreads_or(emitted ? 1 : 0);
			if (thread_idx == 0) bond_ws->has_packs = any_emitted;
		}
	};
}
